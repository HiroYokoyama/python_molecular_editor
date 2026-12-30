#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

import logging
from ..utils.suppress_log import suppress_log
import math
import re
import threading
import numpy as np
from typing import (
    Any,
    Callable,
    Dict,
    Iterable,
    List,
    Optional,
    Sequence,
    Set,
    Tuple,
)

from PySide6.QtCore import QObject, Signal, Slot

# RDKit
from rdkit import Chem
from rdkit.Chem import rdDistGeom, rdForceFieldHelpers, rdGeometry
from rdkit.DistanceGeometry import DoTriangleSmoothing

from ..utils.constants import DEFAULT_BOND_LENGTH_ANGSTROM
from ..core.dative_bond import accepts_freely, keep_stated_radicals
from ..core.metal_arrangement import (
    clear_square_planar_tags,
    has_planar_chelate,
    is_square_planar,
    opposite_ligands,
    read_arrangements,
    tag_arrangements,
    tagged_arrangement_margin,
)
from ..core.molecular_data import align_ez_to_cip


# Steps of one minimizer run. A stiff constraint can stall a run for good, and
# only then a restart helps.
_RUN_ITERS = 4000
# Atoms on top of each other, as in a crowded drawing: one long run then tears
# the molecule apart and stops. Single steps first lead out of it.
_HUGE_FORCE = 1.0e3
_FIRST_STEPS = 100
# A minimum has next to none; a run that got stuck has hundreds or more.
_FORCE_AT_MINIMUM = 10.0
# How often to embed a metal complex from random coordinates.
_RANDOM_COORD_TRIES = 10
# Conformers to choose from if the first has cis and trans mixed up.
_ARRANGEMENT_TRIES = 30


class WorkerHaltError(Exception):
    """Custom exception raised when a calculation worker is requested to halt."""

    pass


# Human-readable labels for optimization method keys (mirrors opt3d_method_labels in the UI layer)
_OPT_METHOD_LABELS = {
    "MMFF_RDKIT": "MMFF94s (RDKit)",
    "MMFF94_RDKIT": "MMFF94 (RDKit)",
    "UFF_RDKIT": "UFF (RDKit)",
}


def _resolve_method_key(opt_method: str) -> str:
    """Resolve an optimization method string to the force-field key used by RDKit."""
    upper = opt_method.upper()
    if "UFF" in upper:
        return "UFF"
    if "MMFF94" in upper and "MMFF94S" not in upper:
        return "MMFF94"
    return "MMFF94s"


def _method_that_runs(opt_method: str) -> str:
    """The method key to record: MMFF94s runs for a name that is no force field."""
    if opt_method.upper().startswith(("MMFF", "UFF")):
        return opt_method
    return "UFF_RDKIT" if _resolve_method_key(opt_method) == "UFF" else "MMFF_RDKIT"


def _run_minimizer(
    optimize: Callable[..., int],
    ff: Any,
    mol: Any,
    iters: int,
    is_halted: Callable[[], bool],
) -> Optional[int]:
    """What *optimize* returns, or None as soon as a halt is requested.

    RDKit cannot interrupt a run, so it gets a thread of its own, which a halt
    leaves behind.
    """
    outcome: List[Any] = []

    def _run(_kept_alive: Any = mol) -> None:
        """Run to the end, also when nobody waits for the result any more."""
        try:
            outcome.append(optimize(ff, maxIters=iters))
        except Exception as e:  # raised again on the waiting thread
            logging.debug("Minimization failed: %s", e)
            outcome.append(e)

    if is_halted():
        return None
    runner = threading.Thread(target=_run, daemon=True)
    runner.start()
    while True:
        runner.join(0.1)
        if is_halted():
            return None
        if not runner.is_alive():
            break
    if isinstance(outcome[0], Exception):
        raise outcome[0]
    return int(outcome[0])


def _largest_force(ff: Any) -> float:
    """The largest component of the forces on the atoms, in kcal/mol/A."""
    return float(max(map(abs, ff.CalcGrad()), default=0.0))


def minimize_force_field(
    ff: Any,
    mol: Any,
    max_iters: int,
    is_halted: Callable[[], bool],
    chunk_size: int,
) -> Optional[bool]:
    """Minimize *ff*, set up on *mol*: True if converged, None if halted.

    Every restart begins the search from scratch, so a large molecule only
    converges in one long run.
    """
    # Unlike ff.Minimize it releases Python's lock while it runs. PyPI has it in
    # every version for Python 3.9 and later; an older build may not.
    optimize = getattr(rdForceFieldHelpers, "OptimizeMolecule", None)
    if optimize is not None:
        chunk_size = _RUN_ITERS
        force = _largest_force(ff)
        if not force:
            return True  # nothing left to do, which RDKit answers with an error
        if force > _HUGE_FORCE:
            for _ in range(min(_FIRST_STEPS, max_iters)):
                if _run_minimizer(optimize, ff, mol, 1, is_halted) is None:
                    return None
    for done in range(0, max_iters, chunk_size):
        iters = min(chunk_size, max_iters - done)
        result: Optional[int]
        if optimize is not None:
            result = _run_minimizer(optimize, ff, mol, iters, is_halted)
        else:
            result = None if is_halted() else ff.Minimize(maxIts=iters)
        if result is None:
            return None
        if result == 0:
            return True
    return False


def _place_ligands(
    mol: Chem.Mol, metals: Set[int], constraints: Iterable[Sequence[Any]]
) -> None:
    """Put the ligands of *metals* where *constraints* ask for them.

    Those are the distance of a ligand from its metal, and the angle or the
    distance between two ligands of one metal. Only the ligand atoms move.
    """
    conf = mol.GetConformer()
    points = conf.GetPositions()
    around = {
        m: {n.GetIdx() for n in mol.GetAtomWithIdx(m).GetNeighbors()} for m in metals
    }
    constraints = [
        (kind, atoms, float(value)) for kind, atoms, value, *_ in constraints
    ]
    for _ in range(100):  # one constraint may undo a part of another
        for kind, atoms, value in constraints:
            first, last = atoms[0], atoms[-1]
            for metal, ligands in around.items():
                arms = {i: points[i] - points[metal] for i in ligands & {first, last}}
                length = {i: float(np.linalg.norm(arm)) for i, arm in arms.items()}
                if min(length.values(), default=0.0) < 1e-6:
                    continue
                if kind == "Distance" and len(arms) == 1 and metal in (first, last):
                    (i,) = arms
                    points[i] = points[metal] + arms[i] * value / length[i]
                    continue
                if len(arms) < 2 or (kind == "Angle" and atoms[1] != metal):
                    continue
                a, b = length[first], length[last]
                if kind == "Angle":
                    wanted = math.radians(value)
                elif kind == "Distance" and abs(a - b) <= value <= a + b:
                    wanted = math.acos((a * a + b * b - value * value) / (2 * a * b))
                else:
                    continue
                # Turn both by half in the plane that they span with the metal
                u, v = arms[first] / a, arms[last] / b
                w = v - (v @ u) * u
                if np.linalg.norm(w) < 1e-6:
                    w = np.cross(u, np.eye(3)[np.argmin(np.abs(u))])
                w /= np.linalg.norm(w)
                angle = math.atan2(v @ w, v @ u)
                turn = (wanted - angle) / 2
                points[first] = points[metal] + a * (
                    math.cos(turn) * u - math.sin(turn) * w
                )
                angle += turn
                points[last] = points[metal] + b * (
                    math.cos(angle) * u + math.sin(angle) * w
                )
    for i in set().union(*around.values()) - metals:
        conf.SetAtomPosition(i, points[i].tolist())


def fix_unsupported_atoms(
    ff: Any,
    mol: Chem.Mol,
    constraints: Iterable[Sequence[Any]] = (),
    freeze: bool = True,
) -> str:
    """Fix the metal atoms that UFF cannot handle; return a status note.

    UFF leaves out every term of an atom it has no parameters for (most drawn
    metals), so nothing would hold its ligands or keep them apart, and RDKit's
    UFF bends square-planar atoms out of shape. They and the atoms bonded to
    them stay where they are, unless *freeze* is off.

    *constraints* are those of Constrained Optimization: type, atoms, value.
    The ligands are put where these ask for them before they are fixed.
    """
    untyped, square_planar = set(), set()
    metals: Set[int] = set()
    ligands: Set[int] = set()
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        if rdForceFieldHelpers.GetUFFVdWParams(mol, idx, idx) is None:
            untyped.add(atom.GetSymbol())
        elif atom.GetHybridization() == Chem.HybridizationType.SP2D:
            square_planar.add(atom.GetSymbol())
        else:
            continue
        metals.add(idx)
        ligands.update(n.GetIdx() for n in atom.GetNeighbors())
    notes = []
    if untyped:
        notes.append(f"no UFF parameters for {', '.join(sorted(untyped))}")
    if square_planar:
        notes.append(
            f"UFF cannot treat square-planar {', '.join(sorted(square_planar))}"
        )
    note = "; ".join(notes)
    if not freeze or not ligands:
        return note
    before = mol.GetConformer().GetPositions()
    _place_ligands(mol, metals, constraints)
    moved = not np.allclose(before, mol.GetConformer().GetPositions(), atol=1e-3)
    for idx in metals | ligands:
        ff.AddFixedPoint(idx)
    kept = "moved only for the constraints" if moved else "kept in place"
    return f"{note}: metal and bonded atoms {kept}"


def _adjust_collision_avoidance(
    rd_mol: Chem.Mol,
    check_halted_cb: Callable[[], bool],
    safe_status_cb: Callable[[str], None],
) -> None:
    """Optimized collision avoidance using spatial partitioning (grid-based)."""
    try:
        frags = Chem.GetMolFrags(rd_mol, asMols=False, sanitizeFrags=False)
        if len(frags) <= 1:
            return

        safe_status_cb(
            f"Resolving potential collisions among {len(frags)} fragments..."
        )
        conf = rd_mol.GetConformer()
        pt = Chem.GetPeriodicTable()

        frag_data = []
        for f_indices in frags:
            pos_list, radii_list = [], []
            for idx in f_indices:
                p = conf.GetAtomPosition(idx)
                pos_list.append([p.x, p.y, p.z])
                atomic_num = rd_mol.GetAtomWithIdx(idx).GetAtomicNum()
                radii_list.append(pt.GetRvdw(atomic_num) if atomic_num > 0 else 1.5)

            pos_np = np.array(pos_list)
            radii_np = np.array(radii_list)
            frag_data.append(
                {
                    "indices": f_indices,
                    "positions": pos_np,
                    "radii": radii_np,
                    "max_radius": np.max(radii_np) if len(radii_np) > 0 else 1.5,
                }
            )

        scale, max_iters, grid_size = 1.1, 50, 5.0
        for _ in range(max_iters):
            if check_halted_cb():
                raise WorkerHaltError("Halted")

            moved: bool = False
            grid: Dict[Any, Any] = {}
            for i, fd in enumerate(frag_data):
                fd_min, fd_max = (
                    np.min(fd["positions"], axis=0),
                    np.max(fd["positions"], axis=0),
                )
                margin = fd["max_radius"] * scale
                fd["bbox_min"], fd["bbox_max"] = fd_min - margin, fd_max + margin
                g_min, g_max = (
                    (fd["bbox_min"] / grid_size).astype(int),
                    (fd["bbox_max"] / grid_size).astype(int),
                )
                for gx in range(g_min[0], g_max[0] + 1):
                    for gy in range(g_min[1], g_max[1] + 1):
                        for gz in range(g_min[2], g_max[2] + 1):
                            grid.setdefault((gx, gy, gz), []).append(i)

            all_push_vectors = [np.zeros(3) for _ in range(len(frag_data))]
            processed_pairs = set()

            for cell_indices in grid.values():
                if len(cell_indices) < 2:
                    continue
                for idx_idx_i, i in enumerate(cell_indices):
                    for j in cell_indices[idx_idx_i + 1 :]:
                        pair = tuple(sorted((i, j)))
                        if pair in processed_pairs:
                            continue
                        processed_pairs.add(pair)
                        if np.any(
                            frag_data[i]["bbox_min"] > frag_data[j]["bbox_max"]
                        ) or np.any(
                            frag_data[j]["bbox_min"] > frag_data[i]["bbox_max"]
                        ):
                            continue
                        fd_i, fd_j = frag_data[i], frag_data[j]
                        push_i, push_j, collision_count = np.zeros(3), np.zeros(3), 0
                        for p_idx_i, p_i in enumerate(fd_i["positions"]):
                            r_i = fd_i["radii"][p_idx_i]
                            for p_idx_j, p_j in enumerate(fd_j["positions"]):
                                r_j = fd_j["radii"][p_idx_j]
                                diff = p_i - p_j
                                dist_sq = np.dot(diff, diff)
                                min_dist = (r_i + r_j) * scale
                                if dist_sq < 0.0001:
                                    diff = np.random.uniform(-0.1, 0.1, 3)
                                    dist_sq = np.dot(diff, diff)
                                if dist_sq < min_dist * min_dist:
                                    dist = np.sqrt(dist_sq) or 0.0001
                                    vec = (diff / dist) * ((min_dist - dist) / 2.0)
                                    push_i += vec
                                    push_j -= vec
                                    collision_count += 1
                        if collision_count > 0:
                            all_push_vectors[i] += push_i / collision_count
                            all_push_vectors[j] += push_j / collision_count
                            moved = True

            if not moved:
                break

            for i, push in enumerate(all_push_vectors):
                if np.any(push):
                    frag_data[i]["positions"] += push
                    for p_idx, global_idx in enumerate(frag_data[i]["indices"]):
                        conf.SetAtomPosition(
                            global_idx, frag_data[i]["positions"][p_idx]
                        )

        safe_status_cb("Collision avoidance completed.")
    except WorkerHaltError:
        raise
    except (AttributeError, RuntimeError, TypeError, ValueError):
        # Suppress non-critical errors during fragment collision resolution if state is inconsistent
        # Safe defensive fallback catching AttributeError, RuntimeError, TypeError, ValueError
        logging.debug("Suppressed non-critical error", exc_info=True)


def _iterative_optimize(
    mol: Chem.Mol,
    method: str,
    check_halted_cb: Callable[[], bool],
    safe_status_cb: Callable[[str], None],
    max_iters: int = 4000,
    chunk_size: int = 100,
    options: Optional[Dict[str, Any]] = None,
    notes: Optional[List[str]] = None,
) -> bool:
    """Optimize the molecule with a force field, allowing for responsive halting.

    What the final status should say about the result is appended to *notes*.
    """
    safe_status_cb(f"Optimizing with {method}...")
    try:
        ignore_interfrag = not (options or {}).get(
            "optimize_intermolecular_interaction_rdkit", True
        )
        ff = None
        if method == "UFF":
            ff = rdForceFieldHelpers.UFFGetMoleculeForceField(
                mol, confId=0, ignoreInterfragInteractions=ignore_interfrag
            )
        elif "MMFF94" in method:
            mmff_variant = "MMFF94" if method == "MMFF94" else "MMFF94s"
            props = rdForceFieldHelpers.MMFFGetMoleculeProperties(
                mol, mmffVariant=mmff_variant
            )
            if props:
                ff = rdForceFieldHelpers.MMFFGetMoleculeForceField(
                    mol, props, confId=0, ignoreInterfragInteractions=ignore_interfrag
                )

        if not ff:
            safe_status_cb(f"Failed to setup {method} Force Field.")
            return False

        untyped_note = ""
        if method == "UFF":
            freeze = (options or {}).get("freeze_metals_uff", True)
            untyped_note = fix_unsupported_atoms(ff, mol, freeze=freeze)
        converged = minimize_force_field(
            ff, mol, max_iters, check_halted_cb, chunk_size
        )
        if converged is None:
            raise WorkerHaltError("Halted")
        if notes is not None:
            if untyped_note:
                notes.append(untyped_note)
            # RDKit also calls it converged where a torn structure got stuck.
            if not converged or not _largest_force(ff) < _FORCE_AT_MINIMUM:
                notes.append("not converged")
        return True
    except WorkerHaltError:
        raise
    except (RuntimeError, ValueError, TypeError) as e:
        safe_status_cb(f"Iterative optimization ({method}) error: {e}")
        return False


def _embed_parameters(mol: Chem.Mol) -> Any:
    """ETKDG settings for *mol*."""
    # rdkit's stub declares these EmbedParameters properties with bare
    # `*args, **kwargs` and no annotations, so every assignment through them
    # is reported as a type error. Unchained here so each one can carry the
    # narrowest possible ignore.
    params = rdDistGeom.ETKDGv2()
    params.randomSeed = 42  # type: ignore[assignment]
    params.useExpTorsionAnglePrefs = True  # type: ignore[assignment]
    params.useBasicKnowledge = True  # type: ignore[assignment]
    params.enforceChirality = True  # type: ignore[assignment]
    if has_planar_chelate(mol):
        # These torsion rules are for organic rings; they crush a chelate
        # ring (carboxylate O-C-O of 75 degrees) or make it impossible.
        params.useExpTorsionAnglePrefs = False  # type: ignore[assignment]
        params.useBasicKnowledge = False  # type: ignore[assignment]
    return params


def _embed_as_tagged(mol: Chem.Mol, params: Any) -> bool:
    """Embed anew to get the ligands opposite that are drawn so.

    RDKit does not always follow the tag of a square-planar metal. The best
    conformer of a few is kept; return whether it is as drawn.
    """
    conformers = [Chem.Conformer(mol.GetConformer())]
    rdDistGeom.EmbedMultipleConfs(mol, _ARRANGEMENT_TRIES, params)
    conformers += [Chem.Conformer(conf) for conf in mol.GetConformers()]
    margins = []
    for conf in conformers:
        mol.RemoveAllConformers()
        mol.AddConformer(conf)
        margins.append(tagged_arrangement_margin(mol))
    best = max(margins)
    mol.RemoveAllConformers()
    mol.AddConformer(conformers[margins.index(best)], assignId=True)
    return best >= 0


def _parse_explicit_stereo(mol_block: str) -> Dict[int, Chem.BondStereo]:
    """Parse explicit stereochemistry from the MOL block."""
    explicit_stereo = {}
    mol_lines = mol_block.split("\n")
    for line in mol_lines:
        if line.startswith("M  CFG"):
            parts = line.split()
            if len(parts) >= 4:
                try:
                    bond_idx = int(parts[3]) - 1  # MOL format is 1-indexed
                    cfg_value = int(parts[4])
                    # cfg_value: 1=Z, 2=E in MOL format
                    if cfg_value == 1:
                        explicit_stereo[bond_idx] = Chem.BondStereo.STEREOZ
                    elif cfg_value == 2:
                        explicit_stereo[bond_idx] = Chem.BondStereo.STEREOE
                except (ValueError, IndexError):
                    continue
    return explicit_stereo


def _apply_explicit_stereo(
    mol: Chem.Mol, explicit_stereo: Dict[int, Chem.BondStereo]
) -> None:
    """Apply explicit stereochemistry to the molecule."""
    wanted: Dict[int, str] = {}
    drawn: Dict[int, Tuple[Chem.BondStereo, List[int]]] = {}
    for bond_idx, stereo_type in explicit_stereo.items():
        if bond_idx < mol.GetNumBonds():
            bond = mol.GetBondWithIdx(bond_idx)
            if bond.GetBondType() == Chem.BondType.DOUBLE:
                # Find suitable stereo atoms
                begin_atom = bond.GetBeginAtom()
                end_atom = bond.GetEndAtom()

                # Pick heavy atom neighbors preferentially
                begin_neighbors = [
                    nbr
                    for nbr in begin_atom.GetNeighbors()
                    if nbr.GetIdx() != end_atom.GetIdx()
                ]
                end_neighbors = [
                    nbr
                    for nbr in end_atom.GetNeighbors()
                    if nbr.GetIdx() != begin_atom.GetIdx()
                ]

                if begin_neighbors and end_neighbors:
                    # Prefer heavy atoms
                    begin_heavy = [n for n in begin_neighbors if n.GetAtomicNum() > 1]
                    end_heavy = [n for n in end_neighbors if n.GetAtomicNum() > 1]

                    stereo_atom1 = (
                        begin_heavy[0] if begin_heavy else begin_neighbors[0]
                    ).GetIdx()
                    stereo_atom2 = (
                        end_heavy[0] if end_heavy else end_neighbors[0]
                    ).GetIdx()

                    drawn[bond_idx] = (bond.GetStereo(), list(bond.GetStereoAtoms()))
                    bond.SetStereoAtoms(stereo_atom1, stereo_atom2)
                    bond.SetStereo(stereo_type)
                    wanted[bond_idx] = (
                        "Z" if stereo_type == Chem.BondStereo.STEREOZ else "E"
                    )
    # M  CFG carries CIP E/Z; the heavy neighbors picked above may not be the
    # CIP-higher ones.
    for bond_idx in align_ez_to_cip(mol, wanted):
        stereo, stereo_atoms = drawn[bond_idx]
        if len(stereo_atoms) == 2:
            bond = mol.GetBondWithIdx(bond_idx)
            bond.SetStereoAtoms(*stereo_atoms)
            bond.SetStereo(stereo)


# Typical X-H distances used when placing hydrogens the 2D sketch never had.
_DIRECT_XH_LENGTHS = {6: 1.09, 7: 1.01, 8: 0.97, 15: 1.42, 16: 1.34}
_DIRECT_XH_DEFAULT = 1.10
# Out-of-plane tilt applied to added H and to wedge/hash bonds.
_DIRECT_H_TILT = math.radians(20.0)
_DIRECT_WEDGE_TILT = math.radians(35.0)


def _rescale_2d_layout(
    coords: List[Tuple[float, float, float]],
    mol: Chem.Mol,
    _safe_status: Callable[[str], None],
) -> List[Tuple[float, float, float]]:
    """Scale parsed 2D coordinates so the median bond is a chemically sane length."""
    lengths = []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i < len(coords) and j < len(coords):
            d = math.hypot(coords[i][0] - coords[j][0], coords[i][1] - coords[j][1])
            if d > 1e-6:
                lengths.append(d)
    if not lengths:
        return coords

    median = float(np.median(lengths))
    if median < 1e-6 or abs(median - DEFAULT_BOND_LENGTH_ANGSTROM) < 0.05:
        return coords

    scale = DEFAULT_BOND_LENGTH_ANGSTROM / median
    _safe_status(f"Rescaling 2D layout (x{scale:.3f})...")
    return [(x * scale, y * scale, z * scale) for x, y, z in coords]


def _center_conformer(conf: Chem.Conformer) -> None:
    """Move the conformer's centroid to the origin."""
    n = conf.GetNumAtoms()
    if n == 0:
        return
    pos = np.array(
        [[p.x, p.y, p.z] for p in (conf.GetAtomPosition(i) for i in range(n))],
        dtype=float,
    )
    for i, (x, y, z) in enumerate(pos - pos.mean(axis=0)):
        conf.SetAtomPosition(i, rdGeometry.Point3D(float(x), float(y), float(z)))


def _perform_direct_conversion(
    mol_block: str,
    mol: Chem.Mol,
    options: Optional[Dict[str, Any]],
    _check_halted: Callable[[], bool],
    _safe_status: Callable[[str], None],
    notes: Optional[List[str]] = None,
) -> Chem.Mol:
    """Direct 3D conversion using 2D coordinates and adding missing H without embedding.

    Returns the same molecule it was given: the conversion mutates ``mol`` in
    place and never rebinds it, so the result is never None.
    """
    parsed_coords, stereo_dirs = [], []
    base2d_all: Optional[Chem.Mol] = None
    # Best-effort attempt to parse 2D coordinates from MOL block for direct conversion.
    # We suppress AttributeError/RuntimeError if the block is malformed or RDKit fails internally.
    with suppress_log(AttributeError, RuntimeError, ValueError, TypeError):
        base2d_all = Chem.MolFromMolBlock(
            mol_block, removeHs=False, sanitize=True
        ) or Chem.MolFromMolBlock(mol_block, removeHs=False, sanitize=False)
        if base2d_all and base2d_all.GetNumConformers() > 0:
            oconf = base2d_all.GetConformer()
            for i in range(base2d_all.GetNumAtoms()):
                p = oconf.GetAtomPosition(i)
                parsed_coords.append((float(p.x), float(p.y), 0.0))

            # The parser turned the wedges into chiral tags; ask for them back.
            Chem.ReapplyMolBlockWedging(base2d_all)
            for bond in base2d_all.GetBonds():
                sign = {
                    Chem.BondDir.BEGINWEDGE: 1.0,
                    Chem.BondDir.BEGINDASH: -1.0,
                }.get(bond.GetBondDir())
                if sign is not None:
                    stereo_dirs.append(
                        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), sign)
                    )

    if not parsed_coords:
        # Fallback manual parse of atom coordinates from MOL block text.
        # Suppress IndexError/ValueError if the block format is unexpected.
        with suppress_log(IndexError, ValueError, AttributeError):
            lines = mol_block.splitlines()
            idx = next(
                (
                    i
                    for i, ln in enumerate(lines[:40])
                    if re.match(r"^\s*\d+\s+\d+", ln)
                ),
                None,
            )
            if idx is not None:
                n = int(lines[idx].split()[0])
                for j in range(min(n, len(lines) - (idx + 1))):
                    ln = lines[idx + 1 + j]
                    try:
                        x, y, z = float(ln[0:10]), float(ln[10:20]), float(ln[20:30])
                    except ValueError:
                        f = ln.split()
                        x, y, z = float(f[0]), float(f[1]), float(f[2])
                    parsed_coords.append((x, y, z))

    if not parsed_coords:
        raise ValueError("Failed to parse coordinates for direct conversion.")

    parsed_coords = _rescale_2d_layout(parsed_coords, mol, _safe_status)

    num_existing = len(parsed_coords)
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i in range(mol.GetNumAtoms()):
        if i < num_existing:
            x, y, _ = parsed_coords[i]
            conf.SetAtomPosition(i, rdGeometry.Point3D(float(x), float(y), 0.0))
        else:
            atom = mol.GetAtomWithIdx(i)
            if atom.GetAtomicNum() == 1:
                neighs = [n for n in atom.GetNeighbors() if n.GetIdx() < num_existing]
                if neighs:
                    parent_idx = neighs[0].GetIdx()
                    parent_pos = conf.GetAtomPosition(parent_idx)
                    vecs = []
                    for nbr in mol.GetAtomWithIdx(parent_idx).GetNeighbors():
                        if nbr.GetIdx() < i:
                            p = conf.GetAtomPosition(nbr.GetIdx())
                            vx, vy = (
                                float(p.x) - float(parent_pos.x),
                                float(p.y) - float(parent_pos.y),
                            )
                            nrm = math.hypot(vx, vy)
                            if nrm > 1e-6:
                                vecs.append((vx / nrm, vy / nrm))

                    if vecs:
                        fx, fy = -sum(v[0] for v in vecs), -sum(v[1] for v in vecs)
                        fn = math.hypot(fx, fy)
                        if fn < 1e-6:
                            fx, fy, fn = (
                                -vecs[0][1],
                                vecs[0][0],
                                math.hypot(-vecs[0][1], vecs[0][0]),
                            )
                        n_placed = sum(
                            1
                            for n in mol.GetAtomWithIdx(parent_idx).GetNeighbors()
                            if n.GetIdx() < i and n.GetAtomicNum() == 1
                        )
                        angle = n_placed * (math.pi / 6.0)
                        rx, ry = (
                            (fx / fn) * math.cos(angle) - (fy / fn) * math.sin(angle),
                            (fx / fn) * math.sin(angle) + (fy / fn) * math.cos(angle),
                        )
                        bond_len = _DIRECT_XH_LENGTHS.get(
                            mol.GetAtomWithIdx(parent_idx).GetAtomicNum(),
                            _DIRECT_XH_DEFAULT,
                        )
                        in_plane = bond_len * math.cos(_DIRECT_H_TILT)
                        # Alternate the pucker so a CH2's two hydrogens straddle
                        # the plane instead of stacking on the same side.
                        dz = bond_len * math.sin(_DIRECT_H_TILT)
                        if n_placed % 2:
                            dz = -dz
                        # The first H leans away from the wedges of its center.
                        if sum(s for c, _, s in stereo_dirs if c == parent_idx) > 0:
                            dz = -dz
                        conf.SetAtomPosition(
                            i,
                            rdGeometry.Point3D(
                                float(parent_pos.x) + rx * in_plane,
                                float(parent_pos.y) + ry * in_plane,
                                float(parent_pos.z) + dz,
                            ),
                        )
                    else:
                        bond_len = _DIRECT_XH_LENGTHS.get(
                            mol.GetAtomWithIdx(parent_idx).GetAtomicNum(),
                            _DIRECT_XH_DEFAULT,
                        )
                        conf.SetAtomPosition(
                            i,
                            rdGeometry.Point3D(
                                float(parent_pos.x) + bond_len,
                                float(parent_pos.y),
                                float(parent_pos.z),
                            ),
                        )
                else:
                    conf.SetAtomPosition(i, rdGeometry.Point3D(0.0, 0.0, 0.1))

    # Best-effort application of stereo directions to Z-coordinates for direct conversion.
    with suppress_log(AttributeError, RuntimeError, TypeError, IndexError):
        for b, e, sign in stereo_dirs:
            if b < num_existing and e < num_existing:
                start, pos = conf.GetAtomPosition(b), conf.GetAtomPosition(e)
                vx, vy = float(pos.x) - float(start.x), float(pos.y) - float(start.y)
                length = math.hypot(vx, vy)
                if length < 1e-6:
                    continue
                # Rotate the bond out of plane so it keeps its length; adding a
                # flat +/-1.5 A of z stretched every wedge bond instead.
                scale = math.cos(_DIRECT_WEDGE_TILT)
                conf.SetAtomPosition(
                    e,
                    rdGeometry.Point3D(
                        float(start.x) + vx * scale,
                        float(start.y) + vy * scale,
                        float(start.z) + sign * length * math.sin(_DIRECT_WEDGE_TILT),
                    ),
                )

    # The sketch sits wherever it was drawn on the canvas, which can be hundreds
    # of angstroms from the origin; centre it before handing it to the 3D view.
    _center_conformer(conf)

    mol.RemoveAllConformers()
    mol.AddConformer(conf, assignId=True)

    if (options or {}).get("do_optimize", True):
        _adjust_collision_avoidance(mol, _check_halted, _safe_status)
        if _check_halted():
            raise WorkerHaltError("Halted")

        opt_method = (options or {}).get("optimization_method") or "MMFF94s_RDKIT"
        backend = "RDKIT"
        method_key = _resolve_method_key(opt_method)

        # Best-effort property assignment for UI feedback
        with suppress_log(AttributeError, RuntimeError, TypeError):
            mol.SetProp("_pme_optimization_method", _method_that_runs(opt_method))
            mol.SetProp("_pme_conversion_backend", "Direct")
        _safe_status(f"Optimizing ({method_key} / {backend})...")

        opt_func = _iterative_optimize
        if not opt_func(
            mol,
            method_key,
            _check_halted,
            _safe_status,
            options=options,
            notes=notes,
        ):
            fallback_success = False
            if "MMFF" in method_key:
                _safe_status("MMFF optimization failed. Auto-falling back to UFF...")
                fallback_success = opt_func(
                    mol,
                    "UFF",
                    _check_halted,
                    _safe_status,
                    options=options,
                    notes=notes,
                )
                if fallback_success:
                    with suppress_log(Exception):
                        mol.SetProp("_pme_optimization_method", "UFF_RDKIT")

            if not fallback_success:
                _safe_status(
                    "Warning: Optimization failed. Using unoptimized structure."
                )
                with suppress_log(Exception):
                    mol.ClearProp("_pme_optimization_method")

    if _check_halted():
        raise WorkerHaltError("Halted")
    return mol


def _perform_optimize_only(
    mol: Chem.Mol,
    options: Optional[Dict[str, Any]],
    worker_id: Any,
    _check_halted: Callable[[], bool],
    _safe_status: Callable[[str], None],
    _safe_finished: Callable[[Any], None],
) -> None:
    """Perform optimization on an existing 3D structure."""
    _safe_status("Optimizing existing 3D structure...")
    opt_method = str((options or {}).get("optimization_method") or "MMFF_RDKIT").upper()
    method_key = _resolve_method_key(opt_method)
    opt_method = _method_that_runs(opt_method)

    # Best-effort property assignment for UI feedback
    with suppress_log(AttributeError, RuntimeError, TypeError):
        mol.SetProp("_pme_optimization_method", opt_method)

    notes: List[str] = []
    opt_func = _iterative_optimize
    opt_label = _OPT_METHOD_LABELS.get(opt_method, opt_method)
    if not opt_func(
        mol,
        method_key,
        _check_halted,
        _safe_status,
        options=options,
        notes=notes,
    ):
        raise RuntimeError(f"Optimization with {opt_label} failed.")

    # Final status message before finishing (to ensure it doesn't overwrite error/halt messages)
    result = "; ".join([opt_label, *notes])
    _safe_status(f"Process completed (Existing 3D Structure / {result}).")
    _safe_finished((worker_id, mol))


class CalculationWorker(QObject):
    """QObject worker that runs 3D geometry optimization on a background QThread."""

    status_update = Signal(str)
    finished = Signal(object)
    error = Signal(object)
    start_work = Signal(str, object)

    def __init__(self, parent: Optional[QObject] = None) -> None:
        """Initialize background calculation worker thread."""
        super().__init__(parent)
        self.halt_ids: Optional[Set[Any]] = None
        self.halt_all: bool = False
        self.start_work.connect(self.run_calculation)

    @Slot(str, object)
    def run_calculation(
        self, mol_block: str, options: Optional[Dict[str, Any]] = None
    ) -> None:
        """Main entry point for 3D coordinate generation and optimization."""
        options = options or {}
        w_id = options.get("worker_id")

        def _check_halted() -> bool:
            """Check if current calculation worker has been requested to halt."""
            h_ids = getattr(self, "halt_ids", None)
            if self.halt_all:
                return True  # type: ignore[return-value]
            if not isinstance(h_ids, set):
                return False
            # pylint: disable=unsupported-membership-test
            return bool(
                ("ALL" in h_ids)
                or (None in h_ids)
                or (w_id is not None and w_id in h_ids)
            )
            # pylint: enable=unsupported-membership-test

        def _safe_status(msg: str) -> None:
            """Emit calculation status update checking halt state."""
            if _check_halted():
                raise WorkerHaltError("Halted")
            with suppress_log(AttributeError, RuntimeError):
                self.status_update.emit(msg)

        def _safe_finished(payload: Any) -> None:
            """Emit calculation finished signal checking halt state."""
            if _check_halted():
                raise WorkerHaltError("Halted")
            with suppress_log(AttributeError, RuntimeError, TypeError):
                self.finished.emit(payload)

        def _safe_error(msg: str) -> None:
            """Emit calculation error signal handling graceful halt state."""
            # If we're already halting, don't raise another error
            if msg == "Halted":
                with suppress_log(AttributeError, RuntimeError, TypeError):
                    self.error.emit((w_id, "Halted"))
                return

            # If a new halt was requested during an error, raise it to the local handler
            if _check_halted():
                raise WorkerHaltError("Halted")

            with suppress_log(AttributeError, RuntimeError, TypeError):
                self.error.emit((w_id, msg))

        helpers = {
            "check_halted": _check_halted,
            "status": _safe_status,
            "finished": _safe_finished,
        }

        try:
            if not mol_block:
                raise ValueError("No atoms to convert.")
            _safe_status("Creating 3D structure...")

            # 1. Prepare Molecule (Parsing & Stereo)
            mol, ex_stereo = self._prepare_molecule_for_calc(mol_block, helpers)
            mode = options.get("conversion_mode") or "fallback"

            # 2. Optimization Only Mode
            if mode == "optimize_only":
                _perform_optimize_only(
                    mol, options, w_id, _check_halted, _safe_status, _safe_finished
                )
                return

            # 3. Add Hydrogens for full conversion modes
            tag_arrangements(
                mol,
                {
                    idx: order
                    for idx, order in read_arrangements(mol).items()
                    if is_square_planar(mol.GetAtomWithIdx(idx))
                },
            )
            mol = Chem.AddHs(mol)
            if _check_halted():
                raise WorkerHaltError("Halted")
            _apply_explicit_stereo(mol, ex_stereo)

            # 4. Mode-specific Workflows
            if mode == "direct":
                self._run_direct_workflow(mol_block, mol, options, helpers)
                return

            # 5. RDKit Workflow (Primary)
            if mode in ("fallback", "rdkit"):
                success = self._run_rdkit_workflow(mol, ex_stereo, options, helpers)
                if success:
                    return
                if mode == "rdkit":
                    raise RuntimeError(
                        "RDKit 3D conversion failed: Could not generate (embed) 3D coordinates."
                    )

            # 7. Final Fallback to Direct
            if mode == "fallback":
                _safe_status("Falling back to direct conversion...")
                self._run_direct_workflow(mol_block, mol, options, helpers)
                return

            # 8. Unhandled conversion mode
            raise ValueError(f"Unknown or unhandled conversion mode: {mode}")

        except WorkerHaltError:
            # Swallow here; the loop has already been notified
            with suppress_log(AttributeError, RuntimeError, TypeError):
                self.error.emit((w_id, "Halted"))
        except Exception as e:
            try:
                _safe_error(str(e))
            except WorkerHaltError:
                with suppress_log(AttributeError, RuntimeError, TypeError):
                    self.error.emit((w_id, "Halted"))

    def _prepare_molecule_for_calc(
        self, mol_block: str, helpers: Dict[str, Any]
    ) -> Tuple[Chem.Mol, Dict[int, Chem.BondStereo]]:
        """Parse MOL block and extract explicit stereochemistry info."""
        mol = Chem.MolFromMolBlock(mol_block, removeHs=False)
        if not mol:
            raise ValueError("Failed to parse MOL block.")
        raw = Chem.MolFromMolBlock(mol_block, removeHs=False, sanitize=False)
        keep_stated_radicals(mol, raw)
        if helpers["check_halted"]():
            raise WorkerHaltError("Halted")

        ex_stereo = _parse_explicit_stereo(mol_block)
        _apply_explicit_stereo(mol, ex_stereo)
        if helpers["check_halted"]():
            raise WorkerHaltError("Halted")
        return mol, ex_stereo

    def _run_rdkit_workflow(
        self,
        mol: Chem.Mol,
        ex_stereo: Dict[int, Chem.BondStereo],
        options: Dict[str, Any],
        helpers: Dict[str, Any],
    ) -> bool:
        """Execute RDKit ETKDG embedding and force-field optimization."""
        _check_halted = helpers["check_halted"]
        _safe_status = helpers["status"]
        _safe_finished = helpers["finished"]
        w_id = options.get("worker_id")

        params = _embed_parameters(mol)

        # Track existing/explicit stereo to restore after embedding
        orig_stereo = []
        for b_idx, s_type in ex_stereo.items():
            if b_idx < mol.GetNumBonds():
                b = mol.GetBondWithIdx(b_idx)
                if b.GetBondType() == Chem.BondType.DOUBLE:
                    orig_stereo.append((b.GetIdx(), s_type, b.GetStereoAtoms()))
        for b in mol.GetBonds():
            if (
                b.GetBondType() == Chem.BondType.DOUBLE
                and b.GetStereo() != Chem.BondStereo.STEREONONE
                and b.GetIdx() not in ex_stereo
            ):
                orig_stereo.append((b.GetIdx(), b.GetStereo(), b.GetStereoAtoms()))

        _safe_status("RDKit: Embedding 3D coordinates...")
        if _check_halted():
            raise WorkerHaltError("Halted")

        conf_id = -1
        with suppress_log(RuntimeError, ValueError):
            conf_id = rdDistGeom.EmbedMolecule(mol, params)

        # Many metal complexes embed only from random coordinates.
        notes: List[str] = []
        tagged = {a.GetSymbol() for a in mol.GetAtoms() if opposite_ligands(a)}
        as_drawn, used = True, params
        if conf_id == -1 and any(accepts_freely(a.GetSymbol()) for a in mol.GetAtoms()):
            # A few tries: where they fail (a porphyrin), hundreds do as well.
            # In an object of its own, as the fallback below starts without.
            used = _embed_parameters(mol)
            used.useRandomCoords = True  # type: ignore[assignment]
            used.maxIterations = _RANDOM_COORD_TRIES  # type: ignore[assignment]
            with suppress_log(RuntimeError, ValueError):
                conf_id = rdDistGeom.EmbedMolecule(mol, used)
            if conf_id == -1 and clear_square_planar_tags(mol):
                # A chelate too short to span the metal, although it is drawn so.
                # Bending a rigid one (salen) around the metal takes many tries.
                as_drawn = False
                used.maxIterations = 10 * _RANDOM_COORD_TRIES  # type: ignore[assignment]
                with suppress_log(RuntimeError, ValueError):
                    conf_id = rdDistGeom.EmbedMolecule(mol, used)
        if conf_id != -1 and tagged_arrangement_margin(mol) < 0:
            as_drawn = _embed_as_tagged(mol, used)
        if not as_drawn:
            notes.append(f"ligands at {', '.join(sorted(tagged))} not as drawn")

        # Fallback embedding strategies
        if conf_id == -1:
            with suppress_log(AttributeError, RuntimeError, ValueError, TypeError):
                bm = rdDistGeom.GetMoleculeBoundsMatrix(mol)
                for _b_idx, s, satoms in orig_stereo:
                    if len(satoms) == 2:
                        i, j = sorted(satoms)
                        # Inside the range the matrix allows (upper bound at
                        # [i][j], lower at [j][i]): an E pair cannot reach 5 A.
                        t = 3.0 if s == Chem.BondStereo.STEREOZ else 5.0
                        t = max(min(t, bm[i][j]), bm[j][i])
                        bm[i][j] = bm[j][i] = t
                DoTriangleSmoothing(bm)
                params.SetBoundsMat(bm)
                conf_id = rdDistGeom.EmbedMolecule(mol, params)

        if conf_id == -1:
            return False

        # Restoration and Optimization
        for b_idx, s, satoms in orig_stereo:
            b = mol.GetBondWithIdx(b_idx)
            if len(satoms) == 2:
                b.SetStereoAtoms(satoms[0], satoms[1])
            b.SetStereo(s)

        _adjust_collision_avoidance(mol, _check_halted, _safe_status)
        opt_method = options.get("optimization_method") or "MMFF94s_RDKIT"
        backend = "RDKIT"
        method_key = _resolve_method_key(opt_method)

        with suppress_log(AttributeError, RuntimeError, TypeError):
            mol.SetProp("_pme_optimization_method", _method_that_runs(opt_method))
            mol.SetProp("_pme_conversion_backend", "RDKit")
        _safe_status(f"Optimizing ({method_key} / {backend})...")

        opt_func = _iterative_optimize
        if not opt_func(
            mol,
            method_key,
            _check_halted,
            _safe_status,
            options=options,
            notes=notes,
        ):
            fallback_success = False
            if "MMFF" in method_key:
                _safe_status("MMFF optimization failed. Auto-falling back to UFF...")
                fallback_success = opt_func(
                    mol,
                    "UFF",
                    _check_halted,
                    _safe_status,
                    options=options,
                    notes=notes,
                )
                if fallback_success:
                    with suppress_log(Exception):
                        mol.SetProp("_pme_optimization_method", "UFF_RDKIT")

            if not fallback_success:
                _safe_status(
                    "Warning: Optimization failed. Using unoptimized structure."
                )
                with suppress_log(Exception):
                    mol.ClearProp("_pme_optimization_method")

        # Final stereo restoration check
        clear_square_planar_tags(mol)
        for b_idx, s, satoms in orig_stereo:
            b = mol.GetBondWithIdx(b_idx)
            if len(satoms) == 2:
                b.SetStereoAtoms(satoms[0], satoms[1])
            b.SetStereo(s)

        if _check_halted():
            raise WorkerHaltError("Halted")
        # Final status message before finishing (to ensure it doesn't overwrite error/halt messages)
        final_opt = "Unoptimized"
        if mol.HasProp("_pme_optimization_method"):
            final_opt = mol.GetProp("_pme_optimization_method")
        opt_label = _OPT_METHOD_LABELS.get(final_opt, final_opt)
        result = "; ".join([opt_label, *notes])
        _safe_status(f"Process completed (RDKit Conversion / {result}).")
        _safe_finished((w_id, mol))
        return True

    def _run_direct_workflow(
        self,
        mol_block: str,
        mol: Chem.Mol,
        options: Dict[str, Any],
        helpers: Dict[str, Any],
    ) -> None:
        """Execute direct 2D->3D conversion."""
        notes: List[str] = []
        mol = _perform_direct_conversion(
            mol_block, mol, options, helpers["check_halted"], helpers["status"], notes
        )
        clear_square_planar_tags(mol)
        # Final status message before finishing (to ensure it doesn't overwrite error/halt messages)
        _safe_status = helpers["status"]
        if (options or {}).get("do_optimize", True):
            final_opt = "Unoptimized"
            if mol.HasProp("_pme_optimization_method"):
                final_opt = mol.GetProp("_pme_optimization_method")
            opt_label = _OPT_METHOD_LABELS.get(final_opt, final_opt)
            result = "; ".join([opt_label, *notes])
            _safe_status(f"Process completed (Direct 2D->3D Conversion / {result}).")
        else:
            _safe_status("Process completed (Direct 2D->3D Conversion).")
        helpers["finished"]((options.get("worker_id"), mol))

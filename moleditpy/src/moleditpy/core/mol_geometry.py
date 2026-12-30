#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

from __future__ import annotations
import logging
import math
from collections import deque
from typing import (
    TYPE_CHECKING,
    Any,
    Callable,
    Dict,
    Iterable,
    List,
    Optional,
    Set,
    Tuple,
    Union,
)

if TYPE_CHECKING:
    from rdkit import Chem

import numpy as np

from .dative_bond import is_dative, separate_dative_charges
from .metal_arrangement import lay_out_keeping_arrangements

# ------------------------------------------------------------------
# Primitive geometry helpers
# ------------------------------------------------------------------


def calc_distance(
    pos1: Union[np.ndarray, Tuple[float, float, float], List[float]],
    pos2: Union[np.ndarray, Tuple[float, float, float], List[float]],
) -> float:
    """Return the Euclidean distance between two 3-D positions.

    Parameters
    ----------
    pos1, pos2 : array-like, shape (3,)
        Cartesian coordinates.

    Returns
    -------
    float
        Distance in the same units as the input coordinates.
    """
    return float(
        np.linalg.norm(np.asarray(pos2, dtype=float) - np.asarray(pos1, dtype=float))
    )


def calc_angle_deg(
    pos1: Union[np.ndarray, Tuple[float, float, float], List[float]],
    pos2_vertex: Union[np.ndarray, Tuple[float, float, float], List[float]],
    pos3: Union[np.ndarray, Tuple[float, float, float], List[float]],
) -> float:
    """Return the angle pos1–pos2_vertex–pos3 in degrees.

    The angle is measured at *pos2_vertex* and is always in [0, 180].
    Numerical clipping is applied before ``arccos`` to guard against
    floating-point values slightly outside [−1, 1].

    Parameters
    ----------
    pos1, pos2_vertex, pos3 : array-like, shape (3,)
        Cartesian coordinates of the three atoms.

    Returns
    -------
    float
        Angle in degrees.
    """
    a = np.asarray(pos1, dtype=float)
    b = np.asarray(pos2_vertex, dtype=float)
    c = np.asarray(pos3, dtype=float)
    vec1 = a - b
    vec2 = c - b
    denom = np.linalg.norm(vec1) * np.linalg.norm(vec2)
    if denom == 0.0:
        return 0.0
    cos_a = np.clip(np.dot(vec1, vec2) / denom, -1.0, 1.0)
    return float(np.degrees(np.arccos(cos_a)))


# ------------------------------------------------------------------
# Graph traversal
# ------------------------------------------------------------------


def get_connected_group(
    mol: Chem.Mol, start_atom: int, exclude: Optional[int] = None
) -> Set[int]:
    """Return the set of atom indices reachable from *start_atom*
    without passing through *exclude*.

    Uses breadth-first search on the RDKit ``mol`` bond graph.

    Parameters
    ----------
    mol : rdkit.Chem.Mol
        The molecule whose connectivity is queried.
    start_atom : int
        Index of the atom to start the traversal from.
    exclude : int or None
        If given, this atom is treated as a wall — the traversal
        will not enter or pass through it.

    Returns
    -------
    set[int]
        Indices of all atoms in the connected component containing
        *start_atom* (excluding *exclude* if it was encountered).
    """
    visited = set()
    to_visit = [start_atom]

    while to_visit:
        current = to_visit.pop()
        if current in visited or current == exclude:
            continue

        visited.add(current)

        atom = mol.GetAtomWithIdx(current)
        for bond in atom.GetBonds():
            other_idx = bond.GetOtherAtomIdx(current)
            if other_idx not in visited and other_idx != exclude:
                to_visit.append(other_idx)

    return visited


# ------------------------------------------------------------------
# Bond-angle adjustment (difference-based rotation)
# ------------------------------------------------------------------


def rodrigues_rotate(v: np.ndarray, axis: np.ndarray, angle: float) -> np.ndarray:
    """Rotate vector *v* around a unit *axis* by *angle* radians.

    Implements Rodrigues' rotation formula:

        v_rot = v·cos θ + (axis × v)·sin θ + axis·(axis · v)·(1 − cos θ)

    Parameters
    ----------
    v : ndarray, shape (3,)
        The vector to rotate.
    axis : ndarray, shape (3,)
        Unit rotation axis.
    angle : float
        Rotation angle in radians.

    Returns
    -------
    ndarray, shape (3,)
        The rotated vector.
    """
    cos_a = np.cos(angle)
    sin_a = np.sin(angle)
    return v * cos_a + np.cross(axis, v) * sin_a + axis * np.dot(axis, v) * (1 - cos_a)  # type: ignore[no-any-return]


def adjust_bond_angle(
    positions: np.ndarray,
    idx_a: int,
    idx_b: int,
    idx_c: int,
    target_angle_deg: float,
    atom_indices_to_move: Iterable[int],
) -> float:
    """Adjust the A–B–C bond angle to *target_angle_deg* using a
    difference-based rotation.

    The algorithm avoids 3D rotational ambiguity by computing the
    difference Δθ between the current angle and the target, then
    rotating only by that delta around the normal to the A-B-C plane.

    Steps
    -----
    1. Compute BA = A − B and BC = C − B.
    2. Calculate the current angle θ_current from BA and BC.
    3. Obtain the plane normal  n = BA × BC  (normalised).
       If |n| ≈ 0 the atoms are collinear and no unique rotation
       plane exists; the function returns without modifying anything.
    4. Δθ = target_angle (rad) − θ_current.
    5. Translate all movable atoms so that B is at the origin.
    6. Rotate each movable atom by Δθ around n using Rodrigues'
       rotation formula.
    7. Translate back so that B returns to its original position.

    Parameters
    ----------
    positions : ndarray, shape (N, 3)
        Atom coordinates.  **Modified in-place.**
    idx_a, idx_b, idx_c : int
        Atom indices defining the angle.  *idx_b* is the vertex
        (central) atom.
    target_angle_deg : float
        Desired bond angle in degrees.
    atom_indices_to_move : iterable of int
        Indices of atoms whose coordinates will be rotated (typically
        atom C and its connected sub-structure).

    Returns
    -------
    float
        The applied rotation Δθ in **radians**.  Returns 0.0 when the
        atoms are collinear and no rotation was applied.
    """
    pos_a = positions[idx_a]
    pos_b = positions[idx_b]  # vertex
    pos_c = positions[idx_c]

    # Vectors from vertex to the two arms
    ba = pos_a - pos_b
    bc = pos_c - pos_b

    # Current angle
    norm_ba = np.linalg.norm(ba)
    norm_bc = np.linalg.norm(bc)
    if norm_ba == 0 or norm_bc == 0:
        return 0.0

    cos_current = np.clip(np.dot(ba, bc) / (norm_ba * norm_bc), -1.0, 1.0)
    current_angle_rad = np.arccos(cos_current)

    # Normal vector of the A-B-C plane
    rotation_axis = np.cross(ba, bc)
    axis_norm = np.linalg.norm(rotation_axis)

    if axis_norm < 1e-12:
        # Atoms are collinear — pick an arbitrary axis perpendicular
        # to BA so the rotation can still proceed.
        ba_unit = ba / norm_ba
        # Choose a candidate not parallel to BA
        candidate = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(ba_unit, candidate)) > 0.9:
            candidate = np.array([0.0, 1.0, 0.0])
        rotation_axis = np.cross(ba_unit, candidate)
        rotation_axis = rotation_axis / np.linalg.norm(rotation_axis)
    else:
        rotation_axis = rotation_axis / axis_norm

    # Delta rotation
    target_angle_rad = np.radians(target_angle_deg)
    delta_theta = target_angle_rad - current_angle_rad

    # Translate so B is at origin, rotate, then translate back
    for idx in atom_indices_to_move:
        rel = positions[idx] - pos_b  # step 5: translate
        rotated = rodrigues_rotate(rel, rotation_axis, delta_theta)  # step 6
        positions[idx] = pos_b + rotated  # step 7: translate back

    return float(delta_theta)


# ------------------------------------------------------------------
# Dihedral (torsion) angle
# ------------------------------------------------------------------


def calculate_dihedral(positions: Any, i1: int, i2: int, i3: int, i4: int) -> float:
    """Compute the dihedral angle defined by four atom indices.

    Parameters
    ----------
    positions : array-like, shape (N, 3)
        Atom coordinates indexed by atom index.  Accepts any object
        that supports ``positions[i]`` → 3-element sequence
        (numpy array, list of lists, RDKit conformer positions, …).
    i1, i2, i3, i4 : int
        Atom indices.  The torsion is measured around the *i2–i3*
        central bond.

    Returns
    -------
    float
        Dihedral angle in **degrees**, in the range (−180, 180].
    """
    pos1 = np.asarray(positions[i1], dtype=float)
    pos2 = np.asarray(positions[i2], dtype=float)
    pos3 = np.asarray(positions[i3], dtype=float)
    pos4 = np.asarray(positions[i4], dtype=float)

    # Vectors between consecutive atoms
    v1 = pos2 - pos1  # 1->2
    v2 = pos3 - pos2  # 2->3 (central bond)
    v3 = pos4 - pos3  # 3->4

    # Normalize the central bond vector
    v2_norm = v2 / np.linalg.norm(v2)

    # Plane normal vectors
    n1 = np.cross(v1, v2)  # Normal to plane 1-2-3
    n2 = np.cross(v2, v3)  # Normal to plane 2-3-4

    n1_len = np.linalg.norm(n1)
    n2_len = np.linalg.norm(n2)

    if n1_len == 0 or n2_len == 0:
        return 0.0  # Atoms are collinear

    n1 = n1 / n1_len
    n2 = n2 / n2_len

    cos_angle = np.clip(np.dot(n1, n2), -1.0, 1.0)
    sin_angle = np.dot(np.cross(n1, n2), v2_norm)

    angle_rad = np.arctan2(sin_angle, cos_angle)
    return float(np.degrees(angle_rad))


def adjust_dihedral(
    positions: np.ndarray,
    i1: int,
    i2: int,
    i3: int,
    i4: int,
    target_dihedral_deg: float,
    atom_indices_to_move: Iterable[int],
) -> float:
    """Adjust the dihedral angle defined by i1-i2-i3-i4 to target_dihedral_deg.
    The rotation is performed around the i2-i3 bond axis.

    Parameters
    ----------
    positions : ndarray, shape (N, 3)
        Atom coordinates. **Modified in-place.**
    i1, i2, i3, i4 : int
        Atom indices defining the dihedral.
    target_dihedral_deg : float
        Target dihedral angle in degrees.
    atom_indices_to_move : iterable of int
        Indices of atoms to be rotated.

    Returns
    -------
    float
        Applied rotation in radians.
    """
    # Current dihedral
    current_dihedral = calculate_dihedral(positions, i1, i2, i3, i4)

    # Rotation angle needed
    delta_deg = target_dihedral_deg - current_dihedral

    # Shortest rotation path
    if delta_deg > 180:
        delta_deg -= 360
    elif delta_deg < -180:
        delta_deg += 360

    delta_rad = np.radians(delta_deg)

    if abs(delta_rad) < 1e-9:
        return 0.0

    # Rotation axis (i2 -> i3)
    pos2 = positions[i2]
    pos3 = positions[i3]
    axis = pos3 - pos2
    axis_norm = np.linalg.norm(axis)

    if axis_norm < 1e-12:
        return 0.0

    axis_unit = axis / axis_norm

    # Rotate each movable atom
    for idx in atom_indices_to_move:
        rel = positions[idx] - pos2
        positions[idx] = pos2 + rodrigues_rotate(rel, axis_unit, delta_rad)

    return float(delta_rad)


# ------------------------------------------------------------------
# Valence sanity check
# ------------------------------------------------------------------

# Maximum *total bond order* before the atom is flagged, keyed by
# (symbol, requires_neutral).  Entries with ``requires_neutral=True``
# are only checked when the formal charge is zero.
_VALENCE_LIMITS = {
    "C": (4, False),
    "N": (3, True),
    "O": (2, True),
    "H": (1, False),
    "F": (1, True),
    "Cl": (1, True),
    "Br": (1, True),
    "I": (1, True),
}


def is_problematic_valence(
    symbol: str, bond_count: Union[int, float], charge: int = 0
) -> bool:
    """Return ``True`` if the atom's total bond order exceeds its
    typical maximum valence.

    Parameters
    ----------
    symbol : str
        Atomic symbol (e.g. ``'C'``, ``'N'``).
    bond_count : int or float
        Sum of bond orders attached to this atom.
    charge : int
        Formal charge on the atom.

    Returns
    -------
    bool
    """
    entry = _VALENCE_LIMITS.get(symbol)
    if entry is None:
        return False
    max_bonds, neutral_only = entry
    if neutral_only and charge != 0:
        return False
    return bond_count > max_bonds


# ------------------------------------------------------------------
# MOL Block & Chemical Logic (Pure)
# ------------------------------------------------------------------


def inject_ez_stereo_to_mol_block(
    mol_block: str,
    rdkit_mol: Chem.Mol,
    bonds_data: Dict[Tuple[int, int], Dict[str, Any]],
) -> str:
    """Generate a modified MOL block with 'M CFG' lines for E/Z stereochemistry.

    Parameters
    ----------
    mol_block : str
        The original MOL block string.
    rdkit_mol : rdkit.Chem.Mol
        The RDKit molecule object (must have '_original_atom_id' properties).
    bonds_data : dict
        The bonds dictionary from MolecularData (key is tuple of atom IDs).

    Returns
    -------
    str
        The modified MOL block string.
    """
    mol_lines = mol_block.split("\n")
    if len(mol_lines) > 3 and "V3000" in mol_lines[3]:
        # The line has no place in a V3000 table; RDKit rejects such a block.
        return mol_block
    ez_bond_info = {}

    # Map atom_id -> rdkit_idx once
    atom_id_to_rdkit_idx = {}
    for atom in rdkit_mol.GetAtoms():
        if atom.HasProp("_original_atom_id"):
            atom_id_to_rdkit_idx[atom.GetIntProp("_original_atom_id")] = atom.GetIdx()

    for (id1, id2), bond_info in bonds_data.items():
        stereo_type = bond_info.get("stereo", 0)
        if stereo_type in [3, 4]:  # E/Z labels
            idx1 = atom_id_to_rdkit_idx.get(id1)
            idx2 = atom_id_to_rdkit_idx.get(id2)

            if idx1 is not None and idx2 is not None:
                from rdkit import Chem

                rdkit_bond = rdkit_mol.GetBondBetweenAtoms(idx1, idx2)
                if rdkit_bond and rdkit_bond.GetBondType() == Chem.BondType.DOUBLE:
                    ez_bond_info[rdkit_bond.GetIdx()] = stereo_type

    if not ez_bond_info:
        return mol_block

    # Insert CFG lines before M  END
    insert_idx = -1
    for i, line in enumerate(mol_lines):
        if "M  END" in line:
            insert_idx = i
            break

    if insert_idx == -1:
        insert_idx = len(mol_lines)

    for bond_idx, stereo_type in sorted(ez_bond_info.items()):
        cfg_value = 1 if stereo_type == 3 else 2  # 1=Z, 2=E in MOL format
        cfg_line = f"M  CFG  1 {bond_idx + 1:3d}   {cfg_value}"
        mol_lines.insert(insert_idx, cfg_line)
        insert_idx += 1

    return "\n".join(mol_lines)


def identify_valence_problems(
    atoms_data: Dict[int, Any], bonds_data: Dict[Tuple[int, int], Any]
) -> List[int]:
    """Identify atoms with problematic valence.

    Parameters
    ----------
    atoms_data : dict
        The atoms dictionary from MolecularData.
    bonds_data : dict
        The bonds dictionary from MolecularData.

    Returns
    -------
    list
        IDs of atoms with problematic valence.
    """
    # Preferred: RDKit's own detection on an unsanitized mol. Unlike the
    # heuristic table below, it knows every element and accounts for formal
    # charges and radical electrons (e.g. hypervalent N+, S, B, radicals).
    rdkit_ids = _identify_problems_rdkit(atoms_data, bonds_data)
    if rdkit_ids is not None:
        return rdkit_ids

    # Fallback heuristic when RDKit cannot even construct the atoms
    problem_atom_ids = []

    # Pre-calculate bond orders per atom
    bond_orders: Dict[int, float] = {}
    for (id1, id2), bond in bonds_data.items():
        if is_dative(bond):
            continue
        order = bond.get("order", 1)
        bond_orders[id1] = bond_orders.get(id1, 0) + order
        bond_orders[id2] = bond_orders.get(id2, 0) + order

    for atom_id, data in atoms_data.items():
        symbol = data["symbol"]
        charge = data.get("charge", 0)
        total_order = bond_orders.get(atom_id, 0)

        if is_problematic_valence(symbol, total_order, charge):
            problem_atom_ids.append(atom_id)

    return problem_atom_ids


def _identify_problems_rdkit(
    atoms_data: Dict[int, Any], bonds_data: Dict[Tuple[int, int], Any]
) -> Optional[List[int]]:
    """Find problem atoms via Chem.DetectChemistryProblems (no sanitization).

    Returns None when the molecule cannot be constructed at all (unknown
    symbols etc.), signalling the caller to use the heuristic fallback.
    """
    try:
        from rdkit import Chem as _Chem

        mol, idx_to_id = _build_unsanitized_mol(atoms_data, bonds_data)
        problem_ids = set()
        for prob in _Chem.DetectChemistryProblems(mol.GetMol()):
            if hasattr(prob, "GetAtomIdx"):
                problem_ids.add(idx_to_id[prob.GetAtomIdx()])
            elif hasattr(prob, "GetAtomIndices"):
                problem_ids.update(idx_to_id[i] for i in prob.GetAtomIndices())
        return sorted(problem_ids)
    except (RuntimeError, ValueError, TypeError, KeyError):
        return None


def _build_unsanitized_mol(
    atoms_data: Dict[int, Any], bonds_data: Dict[Tuple[int, int], Any]
) -> Tuple[Chem.RWMol, Dict[int, int]]:
    """Return the drawing as an RDKit molecule, not sanitized, and index -> atom ID.

    Raises if RDKit cannot construct it at all (unknown symbols etc.).
    """
    from rdkit import Chem as _Chem

    mol = _Chem.RWMol()
    id_to_idx = {}
    for atom_id, data in atoms_data.items():
        atom = _Chem.Atom(data["symbol"])
        atom.SetFormalCharge(data.get("charge", 0))
        atom.SetNumRadicalElectrons(data.get("radical", 0))
        atom.SetNoImplicit(False)
        id_to_idx[atom_id] = mol.AddAtom(atom)

    bond_type_map = {
        1.0: _Chem.BondType.SINGLE,
        1.5: _Chem.BondType.AROMATIC,
        2.0: _Chem.BondType.DOUBLE,
        3.0: _Chem.BondType.TRIPLE,
    }
    for (id1, id2), bond in bonds_data.items():
        if id1 not in id_to_idx or id2 not in id_to_idx:
            continue
        order = bond_type_map.get(float(bond.get("order", 1)), _Chem.BondType.SINGLE)
        if is_dative(bond):
            order = _Chem.BondType.DATIVE
        mol.AddBond(id_to_idx[id1], id_to_idx[id2], order)

    separate_dative_charges(mol)
    return mol, {idx: atom_id for atom_id, idx in id_to_idx.items()}


def hydrogen_counts_of_invalid_drawing(
    atoms_data: Dict[int, Any], bonds_data: Dict[Tuple[int, int], Any]
) -> Dict[int, int]:
    """Hydrogens (atom ID -> number) of a drawing that RDKit refuses to sanitize.

    An atom with too many bonds has none; every other atom keeps its own. Empty
    if RDKit cannot construct the drawing at all.
    """
    try:
        mol, idx_to_id = _build_unsanitized_mol(atoms_data, bonds_data)
        mol.UpdatePropertyCache(strict=False)
        return {idx_to_id[a.GetIdx()]: a.GetTotalNumHs() for a in mol.GetAtoms()}
    except (RuntimeError, ValueError, TypeError, KeyError) as e:
        logging.warning("Hydrogens of the invalid drawing not counted: %s", e)
        return {}


_TARGET_BOND_LENGTH = 1.5  # matches RDKit's default (non-CoordGen) bond length


def _normalize_bond_length(mol: Chem.Mol, target_length: float) -> None:
    """Rescale a molecule's 2D conformer so its average bond length matches target_length."""
    if mol.GetNumBonds() == 0:
        return
    conf = mol.GetConformer()
    total_len = 0.0
    for bond in mol.GetBonds():
        p1 = conf.GetAtomPosition(bond.GetBeginAtomIdx())
        p2 = conf.GetAtomPosition(bond.GetEndAtomIdx())
        total_len += ((p1.x - p2.x) ** 2 + (p1.y - p2.y) ** 2) ** 0.5
    avg_len = total_len / mol.GetNumBonds()
    if avg_len <= 1e-6:
        return
    factor = target_length / avg_len
    for i in range(mol.GetNumAtoms()):
        pos = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (pos.x * factor, pos.y * factor, pos.z))


def optimize_2d_coords(
    mol: Chem.Mol,
    prefer_coordgen: bool = False,
    canonical_orientation: bool = True,
    use_ring_templates: bool = False,
    straighten_bonds: bool = False,
    avoid_clashes: bool = False,
) -> Dict[int, Tuple[float, float]]:
    """Generate 2D coordinates using RDKit and return a map of (x, y) tuples."""
    from rdkit.Chem import rdDepictor

    sample_kwargs = (
        {"nFlipsPerSample": 3, "nSample": 200, "sampleSeed": 0xF00D}
        if avoid_clashes
        else {}
    )

    def _lay_out(target: Chem.Mol) -> None:
        """New coordinates for *target* with the chosen settings."""
        rdDepictor.Compute2DCoords(
            target,
            canonOrient=canonical_orientation,
            useRingTemplates=use_ring_templates,
            **sample_kwargs,  # type: ignore[arg-type]  # RDKit's generated overload differs by platform.
        )

    rdDepictor.SetPreferCoordGen(prefer_coordgen)
    try:
        lay_out_keeping_arrangements(mol, _lay_out)
        if straighten_bonds:
            rdDepictor.StraightenDepiction(mol)
    finally:
        rdDepictor.SetPreferCoordGen(False)
    # CoordGen and the default generator use different internal bond-length
    # conventions (~1.0 vs ~1.5), so normalize here to keep the on-screen
    # scale consistent regardless of which algorithm produced the layout.
    _normalize_bond_length(mol, _TARGET_BOND_LENGTH)
    conf = mol.GetConformer()

    new_positions = {}
    for rdkit_atom in mol.GetAtoms():
        if rdkit_atom.HasProp("_original_atom_id"):
            original_id = rdkit_atom.GetIntProp("_original_atom_id")
            pos = conf.GetAtomPosition(rdkit_atom.GetIdx())
            new_positions[original_id] = (pos.x, pos.y)
    return new_positions


def calculate_best_fit_plane_projection(
    centered_positions: np.ndarray, normal: np.ndarray, centroid: np.ndarray
) -> np.ndarray:
    """Project centered points orthogonally onto the plane defined by normal and centroid."""
    projections = centered_positions - np.outer(
        np.dot(centered_positions, normal), normal
    )
    return projections + centroid  # type: ignore[no-any-return]


def rotate_2d_points(
    points_map: Dict[int, Tuple[float, float]],
    center_x: float,
    center_y: float,
    angle_degrees: float,
) -> Dict[int, Tuple[float, float]]:
    """Rotate 2D points (atom_id -> (x, y)) around a center."""
    rad = math.radians(angle_degrees)
    cos_a = math.cos(rad)
    sin_a = math.sin(rad)
    new_positions = {}
    for atom_id, (x, y) in points_map.items():
        dx = x - center_x
        dy = y - center_y
        new_dx = dx * cos_a - dy * sin_a
        new_dy = dx * sin_a + dy * cos_a
        new_positions[atom_id] = (center_x + new_dx, center_y + new_dy)
    return new_positions


def resolve_2d_overlaps(
    atom_ids: Iterable[int],
    positions_map: Dict[int, Tuple[float, float]],
    adjacency_list: Dict[int, List[int]],
    overlap_threshold: float = 0.5,
    move_distance: float = 20,
    has_bond_check_func: Optional[Callable[[int, int], bool]] = None,
) -> List[Tuple[Set[int], Tuple[float, float]]]:
    """Detect and resolve overlapping atom groups in 2D.

    Returns list of (atom_ids_set, translation_vector_tuple).
    """
    overlapping_pairs = []
    ids_list = list(atom_ids)
    for i in range(len(ids_list)):
        for j in range(i + 1, len(ids_list)):
            id1 = ids_list[i]
            id2 = ids_list[j]

            # Skip directly bonded pairs
            if has_bond_check_func and has_bond_check_func(id1, id2):
                continue

            p1 = positions_map[id1]
            p2 = positions_map[id2]
            dist = math.sqrt((p1[0] - p2[0]) ** 2 + (p1[1] - p2[1]) ** 2)
            if dist < overlap_threshold:
                overlapping_pairs.append((id1, id2))

    if not overlapping_pairs:
        return []

    # Union-Find for overlap groups
    parent = {aid: aid for aid in ids_list}

    def find_set(aid: int) -> int:
        """Find representative root for an element in disjoint-set."""
        # Iterative path compression avoids recursion limits
        root = aid
        while parent[root] != root:
            root = parent[root]
        while parent[aid] != root:
            parent[aid], aid = root, parent[aid]
        return root

    def unite_sets(aid1: int, aid2: int) -> None:
        """Unite two sets in disjoint-set forest."""
        root1 = find_set(aid1)
        root2 = find_set(aid2)
        if root1 != root2:
            parent[root2] = root1

    for id1, id2 in overlapping_pairs:
        unite_sets(id1, id2)

    groups_by_root: Dict[int, List[int]] = {}
    for aid in ids_list:
        root = find_set(aid)
        groups_by_root.setdefault(root, []).append(aid)

    move_operations = []
    processed_roots = set()

    for root_id, group_ids in groups_by_root.items():
        if root_id in processed_roots or len(group_ids) < 2:
            continue
        processed_roots.add(root_id)

        # Split into fragments via BFS
        fragments = []
        visited = set()
        group_set = set(group_ids)
        for aid in group_ids:
            if aid not in visited:
                frag = set()
                q = deque([aid])
                visited.add(aid)
                frag.add(aid)
                while q:
                    curr = q.popleft()
                    for neighbor in adjacency_list.get(curr, []):
                        if neighbor in group_set and neighbor not in visited:
                            visited.add(neighbor)
                            frag.add(neighbor)
                            q.append(neighbor)
                fragments.append(frag)

        if len(fragments) < 2:
            continue

        # Find representative pair
        rep_id1, rep_id2 = None, None
        for i1, i2 in overlapping_pairs:
            if find_set(i1) == root_id:
                rep_id1, rep_id2 = i1, i2
                break

        if rep_id1 is None or rep_id2 is None:
            continue

        frag1 = next((f for f in fragments if rep_id1 in f), None)
        frag2 = next((f for f in fragments if rep_id2 in f), None)
        if frag1 is None or frag2 is None or frag1 == frag2:
            continue

        ids_to_move = frag1 if rep_id1 > rep_id2 else frag2
        # Move vector (-move_distance, move_distance)
        move_operations.append((ids_to_move, (-move_distance, move_distance)))

    return move_operations

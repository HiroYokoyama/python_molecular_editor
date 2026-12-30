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
from dataclasses import dataclass
from typing import Any, Collection, Dict, FrozenSet, List, Optional, Set, Tuple

from rdkit import Chem

from .mol_geometry import build_unsanitized_mol
from .molecular_data import RS_LABELS, MolecularData, assign_cip_labels


@dataclass(frozen=True)
class ChiralityMismatch:
    """A stereocenter whose 3D configuration differs from the 2D drawing."""

    atom_id: int
    symbol: str
    rdkit_index: Optional[int]
    drawn: str
    actual: Optional[str]


@dataclass(frozen=True)
class EZMismatch:
    """A labelled double bond whose 3D configuration differs from the label."""

    atom_ids: Tuple[int, int]
    symbols: Tuple[str, str]
    rdkit_bond_index: Optional[int]
    rdkit_atom_indices: Optional[Tuple[int, int]]
    drawn: str
    actual: Optional[str]


def _cip_labels_by_atom_id(
    mol: Chem.Mol, atom_ids: Optional[Collection[int]] = None
) -> Dict[int, str]:
    """Map editor atom IDs to CIP labels ('R'/'S') for every labelled center.

    Only the centers *atom_ids* are labelled, if given.
    """
    if atom_ids is None:
        assign_cip_labels(mol)
    else:
        assign_cip_labels(
            mol,
            atoms=[
                atom.GetIdx()
                for atom in mol.GetAtoms()
                if atom.HasProp("_original_atom_id")
                and atom.GetIntProp("_original_atom_id") in atom_ids
            ],
        )
    labels: Dict[int, str] = {}
    for atom in mol.GetAtoms():
        if atom.HasProp("_CIPCode") and atom.HasProp("_original_atom_id"):
            labels[atom.GetIntProp("_original_atom_id")] = atom.GetProp("_CIPCode")
    return labels


def with_stereo_from_3d(mol: Chem.Mol) -> Chem.Mol:
    """Copy of *mol* whose stereo is what its 3D coordinates really show.

    The stored tags date from the conversion or import and do not follow a
    later edit of the coordinates. A flat (2D) conformer keeps its tags.
    """
    probe = Chem.Mol(mol)
    if probe.GetNumConformers() and probe.GetConformer().Is3D():
        try:
            Chem.AssignStereochemistryFrom3D(probe)
        except (RuntimeError, ValueError):
            logging.warning("Stereo perception from 3D failed", exc_info=True)
            return Chem.Mol(mol)
    return probe


def stereocenter_labels(mol: Chem.Mol) -> List[Tuple[int, str]]:
    """(atom index, CIP label) of every tetrahedral stereocenter in a 3D structure.

    Read from the coordinates with the CIP labeller that the stereo check
    uses; a center without a configuration is labelled "?", but not a bridgehead
    with equal branches, which RDKit's older rules do not list. Cages on which
    the labeller gives up get the letters of those rules.
    """
    probe = with_stereo_from_3d(mol)
    centers = [
        info.centeredOn
        for info in Chem.FindPotentialStereo(probe)
        if info.type == Chem.StereoType.Atom_Tetrahedral
    ]
    if not centers:
        return []
    try:
        assign_cip_labels(probe)
    except RuntimeError as e:
        logging.debug("CIP labels of the 3D structure not read: %s", e)
        return list(Chem.FindMolChiralCenters(probe, includeUnassigned=True))
    older = Chem.FindMolChiralCenters(Chem.Mol(probe), includeUnassigned=True)
    real = {idx for idx, _letter in older}
    labels: List[Tuple[int, str]] = []
    for idx in centers:
        atom = probe.GetAtomWithIdx(idx)
        if atom.HasProp("_CIPCode"):
            labels.append((idx, atom.GetProp("_CIPCode")))
        elif idx in real:
            labels.append((idx, "?"))
    return labels


def drawn_chirality(data: MolecularData, use_rs_labels: bool = True) -> Dict[int, str]:
    """CIP labels of the stereocenters the 2D drawing specifies.

    These come from the wedges and hashes and, unless *use_rs_labels* is
    False, the atoms' R/S labels, which override the wedges at their center.
    """
    # Nothing is specified without a wedge, hash or label; skip CIP labelling.
    has_wedge = any(bond.get("stereo") in (1, 2) for bond in data.bonds.values())
    has_label = use_rs_labels and any(
        atom.get("rs") in RS_LABELS for atom in data.atoms.values()
    )
    if not has_wedge and not has_label:
        return {}
    mol = data.to_rdkit_mol(use_2d_stereo=False, use_rs_labels=use_rs_labels)
    if mol is None:
        return {}
    Chem.AssignChiralTypesFromBondDirs(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    try:
        return _cip_labels_by_atom_id(mol)
    except RuntimeError as e:
        logging.warning("CIP labels of the drawing not read: %s", e)
        return {}


def _potential_stereo(
    data: MolecularData,
) -> Optional[Tuple[Chem.Mol, Dict[int, int], List[Any]]]:
    """(molecule, index -> atom ID, stereogenic units) of the drawing.

    Atoms with too many bonds do not keep the others from being read. None if
    RDKit cannot tell.
    """
    try:
        rwmol, idx_to_id = build_unsanitized_mol(data.atoms, data.bonds)
        rwmol.UpdatePropertyCache(strict=False)
        flags = Chem.SanitizeFlags
        Chem.SanitizeMol(
            rwmol, flags.SANITIZE_ALL ^ flags.SANITIZE_PROPERTIES, catchErrors=True
        )
        # RDKit takes C=NH for stereogenic even with two equal groups on the
        # carbon, and CH2 with an unpaired electron for the same as CH3, unless
        # the hydrogens are atoms of their own
        radical = any(a.GetNumRadicalElectrons() for a in rwmol.GetAtoms())
        with_h = [
            a.GetIdx() for a in rwmol.GetAtoms() if radical or a.GetSymbol() == "N"
        ]
        mol = Chem.AddHs(rwmol, onlyOnAtoms=with_h) if with_h else rwmol
        return mol, idx_to_id, list(Chem.FindPotentialStereo(mol))
    except (RuntimeError, ValueError, TypeError, KeyError) as e:
        logging.debug("Stereogenic atoms and bonds not found: %s", e)
        return None


def can_be_ez(data: MolecularData, id1: int, id2: int) -> bool:
    """Whether the double bond between two atoms can be E or Z.

    Not so for ethylene, or in benzene and other small rings. Atoms with too
    many bonds elsewhere in the drawing do not matter. True if RDKit cannot tell.
    """
    potential = _potential_stereo(data)
    if potential is None:
        return True
    mol, idx_to_id, found = potential
    for info in found:
        if info.type != Chem.StereoType.Bond_Double:
            continue
        bond = mol.GetBondWithIdx(info.centeredOn)
        ends = {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
        if {idx_to_id.get(idx) for idx in ends} == {id1, id2}:
            return True
    return False


def possible_stereocenters(data: MolecularData) -> Set[int]:
    """Atom IDs of the tetrahedral stereocenters, drawn as such or not.

    All atoms if RDKit cannot tell.
    """
    potential = _potential_stereo(data)
    if potential is None:
        return set(data.atoms)
    mol, idx_to_id, found = potential
    centers = set()
    for info in found:
        if info.type != Chem.StereoType.Atom_Tetrahedral:
            continue
        # RDKit counts Si, Ge or P with two H, and P with two neighbors, too
        atom = mol.GetAtomWithIdx(info.centeredOn)
        if atom.GetTotalNumHs(True) < 2 and atom.GetTotalDegree() > 2:
            centers.add(idx_to_id[info.centeredOn])
    return centers


@dataclass(frozen=True)
class WedgeForLabel:
    """How to draw a bond so that the stereocenter at its narrow end reads as R/S."""

    key: Tuple[int, int]  # (stereocenter, other end): data.bonds key, narrow end first
    stereo: int  # 1 = wedge, 2 = hash
    cleared: Tuple[Tuple[int, int], ...]  # other wedges at the center to make plain


def wedge_for_label(
    data: MolecularData,
    bond_key: Tuple[int, int],
    label: str,
    centers: Optional[List[int]] = None,
) -> Optional[WedgeForLabel]:
    """Wedge or hash on *bond_key* that makes one of its ends CIP *label*.

    *centers* is the order in which the bond's ends are tried (default: the
    key order). Each end is tried first with the other wedges kept; if they
    make *label* unreachable, then with this center's other wedges and hashes
    made plain, so the requested label wins. Returns None when neither end
    can be *label* (not a stereocenter). *data* is left unchanged.
    """
    if bond_key not in data.bonds or label not in RS_LABELS:
        return None
    ends = list(centers) if centers else list(bond_key)
    original = list(data.bonds.items())
    template = dict(data.bonds[bond_key], order=1)
    trial_bonds = {k: dict(v) for k, v in original if k != bond_key}
    try:
        for center in ends:
            if center not in bond_key:
                continue
            other = bond_key[1] if center == bond_key[0] else bond_key[0]
            own = tuple(
                k
                for k, v in trial_bonds.items()
                if k[0] == center and v.get("stereo") in (1, 2)
            )
            for cleared in ((), own) if own else ((),):
                stereo = _stereo_reading_as(
                    data, trial_bonds, (center, other), template, cleared, label
                )
                if stereo is not None:
                    return WedgeForLabel((center, other), stereo, cleared)
        return None
    except (RuntimeError, ValueError, TypeError) as e:
        logging.warning("R/S wedge search failed: %s", e)
        return None
    finally:
        data.bonds.clear()
        data.bonds.update(original)


def _stereo_reading_as(
    data: MolecularData,
    base: Dict[Tuple[int, int], Dict[str, Any]],
    key: Tuple[int, int],
    template: Dict[str, Any],
    cleared: Tuple[Tuple[int, int], ...],
    label: str,
) -> Optional[int]:
    """Wedge (1) or hash (2) on *key* that makes its narrow end read *label*.

    Tried on *data* rebuilt from *base* with the *cleared* bonds made plain;
    the caller restores *data*.
    """
    for stereo in (1, 2):
        data.bonds.clear()
        for k, v in base.items():
            data.bonds[k] = dict(v, stereo=0) if k in cleared else dict(v)
        data.bonds[key] = dict(template, stereo=stereo)
        if drawn_chirality(data, use_rs_labels=False).get(key[0]) == label:
            return stereo
    return None


def align_wedges_to_label(
    data: MolecularData, center: int, label: str
) -> Dict[Tuple[int, int], int]:
    """Stereo changes that make the wedges at *center* draw R/S *label*.

    Only the wedges and hashes starting at *center* are touched, and only when
    there are some: a center drawn without them keeps its plain bonds (its
    label alone carries the configuration). If the drawing already reads as
    *label*, nothing changes. Otherwise every stereo bond at the center is
    swapped (wedge <-> hash), which mirrors it; if that still does not read
    as *label* (an ambiguous drawing), one of them is redrawn and the rest
    made plain. Returns {data.bonds key: new stereo}; empty when nothing
    needs to change or no drawing gives *label*.
    """
    own = [
        key
        for key, bond in data.bonds.items()
        if key[0] == center and bond.get("stereo") in (1, 2)
    ]
    if not own or label not in RS_LABELS:
        return {}
    if drawn_chirality(data, use_rs_labels=False).get(center) == label:
        return {}
    original = {key: data.bonds[key]["stereo"] for key in own}
    swapped = {key: 3 - stereo for key, stereo in original.items()}
    try:
        for key, stereo in swapped.items():
            data.bonds[key]["stereo"] = stereo
        if drawn_chirality(data, use_rs_labels=False).get(center) == label:
            return swapped
    finally:
        for key, stereo in original.items():
            data.bonds[key]["stereo"] = stereo
    for key in own:
        found = wedge_for_label(data, key, label, centers=[center])
        if found is not None:
            changes = dict.fromkeys(found.cleared, 0)
            changes[key] = found.stereo
            return changes
    return {}


def actual_chirality(
    mol_3d: Chem.Mol, atom_ids: Optional[Collection[int]] = None
) -> Dict[int, str]:
    """CIP labels of the stereocenters in a 3D structure, read from coordinates.

    Only of the centers *atom_ids*, if given.
    """
    if mol_3d.GetNumConformers() == 0:
        return {}
    mol = Chem.Mol(mol_3d)
    Chem.AssignStereochemistryFrom3D(mol)
    return _cip_labels_by_atom_id(mol, atom_ids)


def find_chirality_mismatches(
    data: MolecularData, mol_3d: Chem.Mol
) -> List[ChiralityMismatch]:
    """Stereocenters drawn in 2D whose configuration the 3D structure does not keep.

    Only centers the drawing specifies (wedge or hash) are compared; an
    unspecified center can come out either way. A center that is no longer a
    stereocenter in 3D is reported with ``actual`` None.
    """
    try:
        drawn = drawn_chirality(data)
        if not drawn:
            return []
        actual = actual_chirality(mol_3d, drawn)
    except (RuntimeError, ValueError) as e:
        logging.warning("Chirality check failed: %s", e)
        return []

    index_of = {
        atom.GetIntProp("_original_atom_id"): atom.GetIdx()
        for atom in mol_3d.GetAtoms()
        if atom.HasProp("_original_atom_id")
    }
    return [
        ChiralityMismatch(
            atom_id=atom_id,
            symbol=str(data.atoms[atom_id]["symbol"]),
            rdkit_index=index_of.get(atom_id),
            drawn=label,
            actual=actual.get(atom_id),
        )
        for atom_id, label in sorted(drawn.items())
        if actual.get(atom_id) != label and atom_id in data.atoms
    ]


def ambiguous_wedge_centers(data: MolecularData) -> List[int]:
    """Atom IDs of stereocenters whose wedges/hashes specify no configuration.

    These are drawings RDKit rejects as ambiguous (for example a wedge and a
    hash on opposite bonds), so the 3D structure gets an arbitrary
    configuration there. Atoms that are not stereocenters are not reported.
    """
    if not any(bond.get("stereo") in (1, 2) for bond in data.bonds.values()):
        return []
    mol = data.to_rdkit_mol(use_2d_stereo=False)
    if mol is None:
        return []
    probe = Chem.Mol(mol)
    Chem.AssignChiralTypesFromBondDirs(probe)
    centers = {
        bond.GetBeginAtomIdx()
        for bond in mol.GetBonds()
        if bond.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH)
    }
    found: List[int] = []
    for idx in sorted(centers):
        atom = probe.GetAtomWithIdx(idx)
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        # A stereocenter keeps an arbitrary tag through perception.
        trial = Chem.Mol(mol)
        trial.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        Chem.AssignStereochemistry(trial, cleanIt=True, force=True)
        trial_atom = trial.GetAtomWithIdx(idx)
        if trial_atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED and (
            trial_atom.HasProp("_original_atom_id")
        ):
            found.append(trial_atom.GetIntProp("_original_atom_id"))
    return found


def find_ambiguous_centers(
    data: MolecularData, mol_3d: Chem.Mol
) -> List[ChiralityMismatch]:
    """Ambiguously wedged stereocenters, with ``drawn`` set to "ambiguous".

    ``actual`` is the configuration the 3D structure happened to get.
    """
    try:
        atom_ids = ambiguous_wedge_centers(data)
        if not atom_ids:
            return []
        actual = actual_chirality(mol_3d, atom_ids)
    except (RuntimeError, ValueError) as e:
        logging.warning("Ambiguous wedge check failed: %s", e)
        return []
    index_of = {
        atom.GetIntProp("_original_atom_id"): atom.GetIdx()
        for atom in mol_3d.GetAtoms()
        if atom.HasProp("_original_atom_id")
    }
    return [
        ChiralityMismatch(
            atom_id=atom_id,
            symbol=str(data.atoms[atom_id]["symbol"]),
            rdkit_index=index_of.get(atom_id),
            drawn="ambiguous",
            actual=actual.get(atom_id),
        )
        for atom_id in atom_ids
        if atom_id in data.atoms
    ]


def _bond_indices(mol: Chem.Mol, pairs: Collection[Tuple[int, int]]) -> List[int]:
    """Indices of the bonds of *mol* between the editor atom IDs *pairs*."""
    wanted = {frozenset(pair) for pair in pairs}
    index_of = {
        atom.GetIdx(): atom.GetIntProp("_original_atom_id")
        for atom in mol.GetAtoms()
        if atom.HasProp("_original_atom_id")
    }
    return [
        bond.GetIdx()
        for bond in mol.GetBonds()
        if {index_of.get(bond.GetBeginAtomIdx()), index_of.get(bond.GetEndAtomIdx())}
        in wanted
    ]


def _bond_cip_by_atom_ids(
    mol: Chem.Mol,
) -> Dict[FrozenSet[int], Tuple[int, str]]:
    """Map editor atom-ID pairs to (bond index, CIP E/Z) for every labelled bond.

    Expects CIP labels already assigned on *mol*.
    """
    out: Dict[FrozenSet[int], Tuple[int, str]] = {}
    for bond in mol.GetBonds():
        begin, end = bond.GetBeginAtom(), bond.GetEndAtom()
        if not (
            bond.HasProp("_CIPCode")
            and begin.HasProp("_original_atom_id")
            and end.HasProp("_original_atom_id")
        ):
            continue
        key = frozenset(
            (begin.GetIntProp("_original_atom_id"), end.GetIntProp("_original_atom_id"))
        )
        out[key] = (bond.GetIdx(), bond.GetProp("_CIPCode"))
    return out


def drawn_ez(data: MolecularData) -> Dict[Tuple[int, int], str]:
    """E/Z labels ("E"/"Z") of the drawn double bonds that have a CIP E/Z.

    A label on a bond with two identical groups at one end is dropped: that
    bond has no E/Z, so the label cannot be checked.
    """
    labelled = {
        (id1, id2): ("Z" if bond["stereo"] == 3 else "E")
        for (id1, id2), bond in data.bonds.items()
        if bond.get("stereo") in (3, 4)
    }
    if not labelled:
        return {}
    drawn_mol = data.to_rdkit_mol(use_2d_stereo=False)
    if drawn_mol is None:
        return {}
    try:
        assign_cip_labels(drawn_mol, bonds=_bond_indices(drawn_mol, labelled))
    except RuntimeError as e:
        logging.warning("CIP labels of the drawing not read: %s", e)
        return {}
    comparable = _bond_cip_by_atom_ids(drawn_mol)
    return {
        pair: label for pair, label in labelled.items() if frozenset(pair) in comparable
    }


def actual_ez(mol_3d: Chem.Mol) -> Dict[int, str]:
    """CIP E/Z ("E"/"Z") of every stereo double bond in a 3D structure.

    Keyed by RDKit bond index and read from the coordinates, with the same
    labeller as find_ez_mismatches, so a label and the check always agree.
    """
    if mol_3d.GetNumConformers() == 0:
        return {}
    probe = Chem.Mol(mol_3d)
    Chem.AssignStereochemistryFrom3D(probe)
    assign_cip_labels(probe)
    return {
        bond.GetIdx(): bond.GetProp("_CIPCode")
        for bond in probe.GetBonds()
        if bond.HasProp("_CIPCode") and bond.GetProp("_CIPCode") in ("E", "Z")
    }


def find_ez_mismatches(data: MolecularData, mol_3d: Chem.Mol) -> List[EZMismatch]:
    """Double bonds labelled E or Z in 2D whose 3D configuration differs.

    Only bonds with a CIP E/Z are compared (see drawn_ez).
    """
    if mol_3d.GetNumConformers() == 0:
        return []
    try:
        drawn = drawn_ez(data)
        if not drawn:
            return []
        probe = Chem.Mol(mol_3d)
        Chem.AssignStereochemistryFrom3D(probe)
        assign_cip_labels(probe, bonds=_bond_indices(probe, drawn))
        actual = _bond_cip_by_atom_ids(probe)
    except (RuntimeError, ValueError) as e:
        logging.warning("E/Z check failed: %s", e)
        return []

    bond_of: Dict[FrozenSet[int], Chem.Bond] = {
        frozenset(
            (
                b.GetBeginAtom().GetIntProp("_original_atom_id"),
                b.GetEndAtom().GetIntProp("_original_atom_id"),
            )
        ): b
        for b in mol_3d.GetBonds()
        if b.GetBeginAtom().HasProp("_original_atom_id")
        and b.GetEndAtom().HasProp("_original_atom_id")
    }
    mismatches: List[EZMismatch] = []
    for (id1, id2), label in sorted(drawn.items()):
        if id1 not in data.atoms or id2 not in data.atoms:
            continue
        key = frozenset((id1, id2))
        got = actual.get(key)
        got_label = got[1] if got else None
        if got_label == label:
            continue
        bond = bond_of.get(key)
        mismatches.append(
            EZMismatch(
                atom_ids=(id1, id2),
                symbols=(
                    str(data.atoms[id1]["symbol"]),
                    str(data.atoms[id2]["symbol"]),
                ),
                rdkit_bond_index=bond.GetIdx() if bond is not None else None,
                rdkit_atom_indices=(
                    (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
                    if bond is not None
                    else None
                ),
                drawn=label,
                actual=got_label,
            )
        )
    return mismatches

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
from typing import Any, Dict, FrozenSet, Iterable, List, Optional, Set, Tuple

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

from .dative_bond import is_arrow, is_dative, wedge_beside_arrows
from .mol_geometry import identify_valence_problems
from .molecular_data import (
    RS_LABELS,
    MolecularData,
    _clear_and_pick_wedges,
    _rdkit_rewedge,
    _rdkit_tags,
)
from .stereo_check import can_be_ez, drawn_ez

Atoms = Dict[int, Dict[str, Any]]
Bonds = Dict[Tuple[int, int], Dict[str, Any]]

_STEREO_OF_DIR = {Chem.BondDir.BEGINWEDGE: 1, Chem.BondDir.BEGINDASH: 2}
_CW, _CCW = Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW

# RDKit: about 0.1 s; labels are re-read while the user draws. Real molecules
# need a few thousand steps, only highly symmetrical cages more.
_MAX_CIP_ITERATIONS = 125_000


def _odd_neighbor_order(atom: Chem.Atom) -> Optional[bool]:
    """Whether sorting *atom*'s neighbors by editor atom ID, H last, is odd.

    None when two neighbors are H: such an atom is no stereocenter.
    """
    keys = [
        (nbr.GetAtomicNum() == 1, nbr.GetIntProp("_original_atom_id"))
        for nbr in atom.GetNeighbors()
    ]
    if sum(is_h for is_h, _ in keys) > 1:
        return None
    swaps = sum(a > b for i, a in enumerate(keys) for b in keys[i + 1 :])
    return bool(swaps % 2)


def _handedness(mol: Chem.Mol) -> Dict[int, bool]:
    """Handedness the wedges of *mol* give each center, by editor atom ID.

    It is counted over the neighbors sorted by atom ID with the H last, which
    is where RDKit counts an implicit H. So it is the same number before and
    after a new layout, a reordering of the bonds, or adding or removing the H.
    """
    out: Dict[int, bool] = {}
    for atom, tag in zip(mol.GetAtoms(), _rdkit_tags(mol)):
        odd = _odd_neighbor_order(atom) if tag in (_CW, _CCW) else None
        if odd is not None:
            out[atom.GetIntProp("_original_atom_id")] = (tag == _CW) != odd
    return out


def _with_bonds(data: MolecularData, bonds: Bonds) -> MolecularData:
    """*data*'s atoms joined by *bonds*, for reading only."""
    other = MolecularData()
    other.atoms = data.atoms
    other.bonds = bonds
    return other


def drawn_handedness(data: MolecularData) -> Dict[int, bool]:
    """Handedness of every center of *data* that is drawn with a wedge or hash.

    Where such a center also has an R/S label, the label decides. A center
    with a label but plain bonds is left out: nothing is drawn there that an
    edit could turn round.
    """
    if not any(bond.get("stereo") in (1, 2) for bond in data.bonds.values()):
        return {}
    mol = data.to_rdkit_mol(use_rs_labels=False)
    if mol is None:
        # Often an atom was bonded to a center that still has its drawn H.
        # Removing the H repairs that; read the other centers without it.
        data = _without_surplus_hydrogens(data)
        mol = data.to_rdkit_mol(use_rs_labels=False)
        if mol is None:
            return {}
    handedness = _handedness(mol)
    if any(atom.get("rs") in RS_LABELS for atom in data.atoms.values()):
        wedged = {
            key[0] for key, b in data.bonds.items() if b.get("stereo") in (1, 2)
        } | handedness.keys()
        labelled = data.to_rdkit_mol()
        if labelled is not None:
            handedness = {
                atom_id: hand
                for atom_id, hand in _handedness(labelled).items()
                if atom_id in wedged
            }
    return handedness


def handedness_without_hydrogens(
    data: MolecularData, atom_ids: Set[int], bonds: Set[FrozenSet[int]]
) -> Dict[int, bool]:
    """drawn_handedness() of the centers of *data* that lose only their H.

    *atom_ids* and *bonds* are about to be deleted. The wedge may be drawn to
    the H, or read the other way once the H opposite to it is gone.
    """
    lose_h: Set[int] = set()
    lose_more: Set[int] = set()
    for key in data.bonds:
        if frozenset(key) not in bonds and atom_ids.isdisjoint(key):
            continue
        for atom_id, other in (key, key[::-1]):
            is_h = data.atoms[other]["symbol"] == "H"
            (lose_h if is_h else lose_more).add(atom_id)
    centers = lose_h - lose_more - atom_ids
    if not centers:
        return {}
    return {i: hand for i, hand in drawn_handedness(data).items() if i in centers}


def _without_surplus_hydrogens(data: MolecularData) -> MolecularData:
    """*data* without the H atoms on atoms that have too many bonds."""
    crowded = set(identify_valence_problems(data.atoms, data.bonds))
    surplus = {
        h_id
        for key in data.bonds
        for h_id, other in (key, key[::-1])
        if data.atoms[h_id]["symbol"] == "H" and other in crowded
    }
    other_data = _with_bonds(
        data, {k: b for k, b in data.bonds.items() if surplus.isdisjoint(k)}
    )
    other_data.atoms = {i: a for i, a in data.atoms.items() if i not in surplus}
    return other_data


def wedges_for_handedness(
    data: MolecularData, wanted: Dict[int, bool]
) -> Dict[Tuple[int, int], int]:
    """Bond stereo changes after which the drawing reads as *wanted* again.

    *wanted* is drawn_handedness() from before an edit that keeps every
    configuration but changes how the drawing reads: a new 2D layout, or
    adding or removing hydrogens. Wedge and hash are swapped at a center
    that reads the other way; where that is not enough (the wedge was on a
    removed H), another bond of the center is wedged. Returns {(narrow end,
    wide end): 0 plain, 1 wedge or 2 hash}; the bond may be stored the other
    way round in *data*, which is not changed.
    """
    if not wanted:
        return {}
    bonds: Bonds = {key: dict(bond) for key, bond in data.bonds.items()}
    try:
        wrong = _wrong_centers(data, bonds, wanted)
        if not wrong:
            return {}
        for key, bond in bonds.items():
            if key[0] in wrong and bond.get("stereo") in (1, 2):
                bond["stereo"] = 3 - bond["stereo"]
        swapped_wrong = _wrong_centers(data, bonds, wanted)
        if swapped_wrong:
            bonds = _rewedged(data, bonds, swapped_wrong, wanted)
            left = _wrong_centers(data, bonds, wanted)
            if left:
                logging.warning("Could not keep the drawn stereo of atoms %s", left)
    except (RuntimeError, ValueError) as e:
        logging.warning("Keeping the drawn stereochemistry failed: %s", e)
        return {}
    return {
        key: bond.get("stereo", 0)
        for key, bond in bonds.items()
        if key not in data.bonds
        or bond.get("stereo", 0) != data.bonds[key].get("stereo", 0)
    }


def _wrong_centers(
    data: MolecularData, bonds: Bonds, wanted: Dict[int, bool]
) -> List[int]:
    """Centers that do not read as *wanted* when *data* has *bonds*."""
    mol = _with_bonds(data, bonds).to_rdkit_mol(use_rs_labels=False)
    if mol is None:
        return []
    read = _handedness(mol)
    return [
        atom_id
        for atom_id, hand in wanted.items()
        if atom_id in data.atoms and read.get(atom_id) != hand
    ]


def _rewedged(
    data: MolecularData, bonds: Bonds, centers: List[int], wanted: Dict[int, bool]
) -> Bonds:
    """*bonds* with a new wedge at each of *centers* for its *wanted* reading."""
    # Only a bond that begins at the center can be wedged there.
    oriented: Bonds = {}
    for (id1, id2), bond in bonds.items():
        plain_single = (
            not bond.get("stereo") and bond.get("order") == 1 and not is_dative(bond)
        )
        turn = plain_single and id2 in centers and id1 not in centers
        oriented[(id2, id1) if turn else (id1, id2)] = bond
    mol = _with_bonds(data, oriented).to_rdkit_mol(use_rs_labels=False)
    if mol is None:
        return bonds

    best, fewest = bonds, len(centers)
    for rewedge in (_rdkit_rewedge, _clear_and_pick_wedges):
        trial = Chem.Mol(mol)
        fixes: Dict[int, Chem.ChiralType] = {}
        for atom in trial.GetAtoms():
            atom_id = atom.GetIntProp("_original_atom_id")
            if atom_id in centers:
                odd = bool(_odd_neighbor_order(atom))
                fixes[atom.GetIdx()] = _CW if wanted[atom_id] != odd else _CCW
        rewedge(trial, fixes)
        candidate = dict(bonds)
        for bond in trial.GetBonds():
            begin, end = (
                atom.GetIntProp("_original_atom_id")
                for atom in (bond.GetBeginAtom(), bond.GetEndAtom())
            )
            stereo = _STEREO_OF_DIR.get(bond.GetBondDir(), 0)
            key = (begin, end) if (begin, end) in candidate else (end, begin)
            old = candidate[key]
            if begin not in centers or (not stereo and old.get("stereo") not in (1, 2)):
                continue
            del candidate[key]
            candidate[(begin, end) if stereo else key] = dict(old, stereo=stereo)
        left = len(_wrong_centers(data, candidate, wanted))
        if left < fewest:
            best, fewest = candidate, left
        if not left:
            break
    return best


def _graph(
    atoms: Atoms, bonds: Bonds, with_h: bool
) -> Tuple[Dict[int, Any], Dict[Any, Any]]:
    """Elements, charges, radicals and bonds; the H atoms are optional."""
    kept = {
        atom_id: (atom["symbol"], atom.get("charge", 0), atom.get("radical", 0))
        for atom_id, atom in atoms.items()
        if with_h or atom["symbol"] != "H"
    }
    return kept, {
        frozenset(key): key if is_dative(bond) else bond["order"]
        for key, bond in bonds.items()
        if key[0] in kept and key[1] in kept
    }


def _drawing_letters(
    atoms: Atoms, bonds: Bonds, centers: List[int], double_bonds: List[FrozenSet[int]]
) -> Optional[Dict[Any, str]]:
    """CIP letters that the drawing alone, without its labels, gives.

    Keyed by atom ID (R/S) and by atom ID pair (E/Z). None when the structure
    cannot be read, for example while an atom has too many bonds.
    """
    plain = MolecularData()
    plain.atoms = atoms
    plain.bonds = {
        key: dict(bond, stereo=0) if bond.get("stereo") in (3, 4) else bond
        for key, bond in bonds.items()
    }
    mol = plain.to_rdkit_mol(use_rs_labels=False)
    if mol is None:
        return None
    wanted_bonds = {}
    for bond in mol.GetBonds():
        pair = frozenset(
            atom.GetIntProp("_original_atom_id")
            for atom in (bond.GetBeginAtom(), bond.GetEndAtom())
        )
        if pair in double_bonds:
            wanted_bonds[bond.GetIdx()] = pair
    wanted_atoms = {
        atom.GetIdx(): atom.GetIntProp("_original_atom_id")
        for atom in mol.GetAtoms()
        if atom.GetIntProp("_original_atom_id") in centers
    }
    if not wanted_atoms and not wanted_bonds:
        return {}
    Chem.AssignChiralTypesFromBondDirs(mol)
    try:
        rdCIPLabeler.AssignCIPLabels(
            mol, list(wanted_atoms), list(wanted_bonds), _MAX_CIP_ITERATIONS
        )
    except (RuntimeError, ValueError) as e:
        logging.debug("CIP labels of the edited structure not read: %s", e)
        return None
    letters: Dict[Any, str] = {}
    for idx, atom_id in wanted_atoms.items():
        atom = mol.GetAtomWithIdx(idx)
        if atom.HasProp("_CIPCode"):
            letters[atom_id] = atom.GetProp("_CIPCode")
    for idx, pair in wanted_bonds.items():
        bond = mol.GetBondWithIdx(idx)
        if bond.HasProp("_CIPCode"):
            letters[pair] = bond.GetProp("_CIPCode")
    return letters


def ez_labels_match_drawing(data: MolecularData) -> bool:
    """Whether every E/Z label of *data* agrees with the drawn cis/trans."""
    labelled = {frozenset(pair): label for pair, label in drawn_ez(data).items()}
    if not labelled:
        return True
    drawn = _drawing_letters(data.atoms, data.bonds, [], list(labelled))
    return drawn is not None and all(
        drawn.get(pair) == label for pair, label in labelled.items()
    )


def wedge_for_import(mol: Chem.Mol) -> Chem.Mol:
    """*mol* with wedges for its stereocenters, on the layout it has.

    RDKit chooses the bonds, but no dative one. On a crowded layout the wedges
    it chooses can read as nothing at a center; there the wedges of the MOL
    file are kept, if those do read right.
    """
    tags = [atom.GetChiralTag() for atom in mol.GetAtoms()]
    wedged = Chem.Mol(mol)
    wedge_beside_arrows(wedged)
    if _rdkit_tags(wedged) != tags:
        as_in_file = Chem.Mol(mol)
        Chem.ReapplyMolBlockWedging(as_in_file)
        on_arrow = any(
            is_arrow(bond) and bond.GetBondDir() != Chem.BondDir.NONE
            for bond in as_in_file.GetBonds()
        )
        if not on_arrow and _rdkit_tags(as_in_file) == tags:
            return as_in_file
    return wedged


def renewed_labels(
    history: Iterable[Tuple[Atoms, Bonds]], atoms: Atoms, bonds: Bonds
) -> Dict[Any, Optional[str]]:
    """R/S and E/Z labels that an edit of elements or bonds made stale.

    *history* holds the earlier states, latest first. A label is renewed when
    it agreed with the drawing before the edit and only the CIP ranking of the
    substituents changed: the drawing still shows the same configuration, but
    its letter is another one now. A label that the user set against the
    drawing, or on a center without wedges, stays, and so does every label
    when only wedges or positions changed; an E/Z label goes in any case when
    its bond cannot be E or Z any more. Returns the new letter by atom ID
    (R/S) or atom ID pair (E/Z), None where the drawing has no letter any more.
    """
    labels: Dict[Any, str] = {
        atom_id: atom["rs"]
        for atom_id, atom in atoms.items()
        if atom.get("rs") in RS_LABELS
    }
    labels.update(
        {
            frozenset(key): "Z" if bond["stereo"] == 3 else "E"
            for key, bond in bonds.items()
            if bond.get("stereo") in (3, 4)
        }
    )
    if not labels:
        return {}
    centers = [key for key in labels if isinstance(key, int)]
    pairs = [key for key in labels if isinstance(key, frozenset)]
    now: Optional[Dict[Any, str]] = None
    for old_atoms, old_bonds in history:
        if not old_atoms:
            return {}  # another document: the same IDs mean other atoms
        if _graph(old_atoms, old_bonds, True) == _graph(atoms, bonds, True):
            return {}
        if now is None:
            now = _drawing_letters(atoms, bonds, centers, pairs)
            if now is None:
                return {}
            centers = [key for key in centers if now.get(key) != labels[key]]
            pairs = [key for key in pairs if now.get(key) != labels[key]]
            if not centers and not pairs:
                return {}
        before = _drawing_letters(old_atoms, old_bonds, centers, pairs)
        if before is None:
            continue  # read the last state that has a structure
        if _graph(old_atoms, old_bonds, False) == _graph(atoms, bonds, False):
            return {}  # drawing or deleting an H changes no CIP letter
        old_stereo = {frozenset(k): b.get("stereo") for k, b in old_bonds.items()}
        code = {"Z": 3, "E": 4}
        kept = [
            key for key in centers if old_atoms.get(key, {}).get("rs") == labels[key]
        ] + [key for key in pairs if old_stereo.get(key) == code[labels[key]]]
        edited, original = MolecularData(), MolecularData()
        edited.atoms, edited.bonds = atoms, bonds
        original.atoms, original.bonds = old_atoms, old_bonds
        return {
            key: now.get(key) if now.get(key) in ("R", "S", "E", "Z") else None
            for key in kept
            if before.get(key) == labels[key]
            or (
                isinstance(key, frozenset)
                and not can_be_ez(edited, *key)
                and can_be_ez(original, *key)
            )
        }
    return {}

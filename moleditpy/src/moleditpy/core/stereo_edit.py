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
from .stereo_check import can_be_ez, drawn_ez, possible_stereocenters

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


def _tag_for_handedness(atom: Chem.Atom, hand: bool) -> Chem.ChiralType:
    """Chiral tag of *atom* that _handedness() reads as *hand*."""
    return _CW if hand != bool(_odd_neighbor_order(atom)) else _CCW


def _with_bonds(data: MolecularData, bonds: Bonds) -> MolecularData:
    """*data*'s atoms joined by *bonds*, for reading only."""
    other = MolecularData()
    other.atoms = data.atoms
    other.bonds = bonds
    return other


def snapshot(data: MolecularData) -> MolecularData:
    """The atoms and bonds *data* has now, to compare with after an edit."""
    copied = _with_bonds(data, {key: dict(bond) for key, bond in data.bonds.items()})
    copied.atoms = {atom_id: dict(atom) for atom_id, atom in data.atoms.items()}
    return copied


def drawn_handedness(data: MolecularData, label_only: bool = False) -> Dict[int, bool]:
    """Handedness of every center of *data* that is drawn with a wedge or hash.

    Where such a center also has an R/S label, the label decides. A center
    with a label but plain bonds is left out, as nothing is drawn there that a
    new layout could turn round; *label_only* includes it.
    """
    has_label = any(atom.get("rs") in RS_LABELS for atom in data.atoms.values())
    if not (label_only and has_label) and not any(
        bond.get("stereo") in (1, 2) for bond in data.bonds.values()
    ):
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
    if has_label:
        wedged = {
            key[0] for key, b in data.bonds.items() if b.get("stereo") in (1, 2)
        } | handedness.keys()
        labelled = data.to_rdkit_mol()
        if labelled is not None:
            handedness = {
                atom_id: hand
                for atom_id, hand in _handedness(labelled).items()
                if label_only or atom_id in wedged
            }
    return handedness


def kept_stereo(
    before: MolecularData, after: MolecularData, renew_all: bool = False
) -> Tuple[Dict[Tuple[int, int], int], Dict[Any, Optional[str]]]:
    """What to redraw so that an edit keeps the configuration of its centers.

    *after* is the drawing *before* with atoms or bonds removed or added by the
    program. A center that lost or got one substituent still has the others
    where they were in space: a hydrogen (or lone pair) takes the place of the
    lost one, or gives its place to the new one. Its wedge may be gone, though,
    or read the other way, and its R/S letter may be another one. Returns the
    bond changes as wedges_for_handedness() does, and the letter by atom ID,
    None where the center has no R/S any more. A center with only a label gets
    no wedge, unless no letter can state its configuration any more. Centers
    whose substituents did not change, and atoms that are no stereocenter after
    the edit, are left alone; with *renew_all* the former get their letter too,
    as a copy has no undo step that compares it with the original.
    """
    old, new = _heavy_neighbors(before), _heavy_neighbors(after)
    changed = {
        atom_id
        for pair in {frozenset(k) for k in before.bonds}
        ^ {frozenset(k) for k in after.bonds}
        for atom_id in pair
        if atom_id in before.atoms and atom_id in after.atoms
    }
    moved = {i: _replacement_is_odd(old[i], new[i]) for i in changed}
    if not renew_all and all(odd is None for odd in moved.values()):
        return {}, {}
    hands = drawn_handedness(before, label_only=True)
    wanted = {
        i: hand != moved[i] for i, hand in hands.items() if moved.get(i) is not None
    }
    if not wanted and not renew_all:
        return {}, {}
    if after.to_rdkit_mol(use_rs_labels=False) is None:
        after = _without_surplus_hydrogens(after)
    possible = possible_stereocenters(after)
    wanted = {i: hand for i, hand in wanted.items() if i in possible}
    wedges = wedges_for_handedness(after, wanted)
    unchanged = {i: hand for i, hand in hands.items() if i in possible - changed}
    known = {**unchanged, **wanted}
    letters = _letters_for_handedness(
        _with_bonds(after, _wedged_bonds(after.bonds, wedges)),
        known,
        known if renew_all else wanted,
    )
    wedged = {key[0] for key, b in before.bonds.items() if b.get("stereo") in (1, 2)}
    label_only = {i for i, letter in letters.items() if letter and i not in wedged}
    # In a copy also a center whose letter went, although it did not change
    nameless = {i: known[i] for i, letter in letters.items() if not letter}
    if label_only or renew_all:
        wedges = wedges_for_handedness(
            after,
            {
                **nameless,
                **{i: hand for i, hand in wanted.items() if i not in label_only},
            },
        )
    return wedges, letters


def _wedged_bonds(bonds: Bonds, changes: Dict[Tuple[int, int], int]) -> Bonds:
    """Copy of *bonds* with the *changes* that wedges_for_handedness() returns."""
    wedged = {key: dict(bond) for key, bond in bonds.items()}
    for (begin, end), stereo in changes.items():
        bond = wedged.pop((begin, end), None) or wedged.pop((end, begin))
        wedged[(begin, end)] = dict(bond, stereo=stereo)
    return wedged


def copied_part(data: MolecularData, atom_ids: Set[int]) -> MolecularData:
    """Copy of the atoms *atom_ids* of *data* and the bonds between them.

    It gets wedges and labels of its own: without the rest of the molecule
    those of *data* may be missing or stand for the other configuration.
    """
    part = snapshot(data)
    if atom_ids.issuperset(data.atoms):
        return part
    part.atoms = {i: atom for i, atom in part.atoms.items() if i in atom_ids}
    part.bonds = {k: bond for k, bond in part.bonds.items() if atom_ids.issuperset(k)}
    wedges, letters = kept_stereo(data, part, renew_all=True)
    part.bonds = _wedged_bonds(part.bonds, wedges)
    _set_labels(part, letters)
    _set_labels(
        part, renewed_labels([(data.atoms, data.bonds)], part.atoms, part.bonds)
    )
    return part


def _set_labels(data: MolecularData, letters: Dict[Any, Optional[str]]) -> None:
    """Store R/S and E/Z letters keyed as renewed_labels() returns them."""
    for target, letter in letters.items():
        if isinstance(target, int):
            data.atoms[target].pop("rs", None)
            if letter:
                data.atoms[target]["rs"] = letter
            continue
        id1, id2 = target
        key = (id1, id2) if (id1, id2) in data.bonds else (id2, id1)
        data.bonds[key]["stereo"] = {"Z": 3, "E": 4}.get(letter or "", 0)


def _heavy_neighbors(data: MolecularData) -> Dict[int, Set[int]]:
    """IDs of the neighbors that are not H, for every atom of *data*."""
    neighbors: Dict[int, Set[int]] = {atom_id: set() for atom_id in data.atoms}
    for key in data.bonds:
        for atom_id, other in (key, key[::-1]):
            if data.atoms[other]["symbol"] != "H":
                neighbors[atom_id].add(other)
    return neighbors


def _replacement_is_odd(old: Set[int], new: Set[int]) -> Optional[bool]:
    """Whether one substituent taking the place of another turns the handedness.

    The handedness counts the neighbors in the order of their atom IDs, the H
    last; the new substituent is counted elsewhere than the one it replaces.
    None when more than one place changed, or for less than three neighbors,
    which are no stereocenter that a wedge can show.
    """
    lost, gained = old - new, new - old
    if len(lost) > 1 or len(gained) > 1 or min(len(old), len(new)) < 3:
        return None
    last = max(old | new) + 1
    gone = lost.pop() if lost else last
    place = gained.pop() if gained else last
    between = range(min(gone, place) + 1, max(gone, place))
    return sum(i in between for i in old & new) % 2 == 1


def _letters_for_handedness(
    data: MolecularData, known: Dict[int, bool], centers: Iterable[int]
) -> Dict[Any, Optional[str]]:
    """R/S letter that each labelled one of *centers* has.

    It can depend on the other centers, so the handedness of all of them is
    *known*: the edit may have made their letters wrong. None where a center has
    none. Empty when the letters cannot be read.
    """
    labelled = [i for i in centers if data.atoms[i].get("rs") in RS_LABELS]
    if not labelled:
        return {}
    others = _with_bonds(data, data.bonds)
    others.atoms = {
        i: {k: v for k, v in atom.items() if k != "rs"} if i in known else atom
        for i, atom in data.atoms.items()
    }
    mol = others.to_rdkit_mol()
    if mol is None:
        return {}
    index: Dict[int, int] = {}
    Chem.AssignChiralTypesFromBondDirs(mol)
    _clear_impossible_tags(mol, data)
    for atom in mol.GetAtoms():
        atom_id = atom.GetIntProp("_original_atom_id")
        if atom_id in known:
            atom.SetChiralTag(_tag_for_handedness(atom, known[atom_id]))
        if atom_id in labelled:
            index[atom.GetIdx()] = atom_id
    try:
        rdCIPLabeler.AssignCIPLabels(mol, list(index), [], _MAX_CIP_ITERATIONS)
    except (RuntimeError, ValueError) as e:
        logging.debug("CIP labels of the edited structure not read: %s", e)
        return {}
    letters: Dict[Any, Optional[str]] = {}
    for idx, atom_id in index.items():
        atom = mol.GetAtomWithIdx(idx)
        code = atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None
        letters[atom_id] = code if code in RS_LABELS else None
    return letters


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
                fixes[atom.GetIdx()] = _tag_for_handedness(atom, wanted[atom_id])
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
    return _wedge_by_trial(data, best, wanted) if fewest else best


def _wedge_by_trial(
    data: MolecularData, bonds: Bonds, wanted: Dict[int, bool]
) -> Bonds:
    """*bonds* with a wedge or hash on the first bond that makes a center right.

    For the centers left over, for example where a wedge of a neighbor ends:
    every free bond is tried, as long as no other center reads differently.
    """
    mol = _with_bonds(data, bonds).to_rdkit_mol(use_rs_labels=False)
    if mol is None:
        return bonds
    read = _handedness(mol)
    for center in _wrong_centers(data, bonds, wanted):
        expected = {**read, center: wanted[center]}
        for key, bond in list(bonds.items()):
            if center not in key or bond.get("stereo") or bond.get("order") != 1:
                continue
            if is_dative(bond):
                continue
            other = key[1] if key[0] == center else key[0]
            rest = {k: b for k, b in bonds.items() if k != key}
            trials = [{**rest, (center, other): dict(bond, stereo=s)} for s in (1, 2)]
            found = [t for t in trials if not _wrong_centers(data, t, expected)]
            if found:
                bonds, read = found[0], expected
                break
    return bonds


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


def _clear_impossible_tags(mol: Chem.Mol, data: MolecularData) -> None:
    """Drop the chiral tags of atoms that are no stereocenter.

    A wedge gives them one as well, and the CIP labeler a letter for it.
    """
    possible = possible_stereocenters(data)
    for atom in mol.GetAtoms():
        if atom.GetIntProp("_original_atom_id") not in possible:
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)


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
    _clear_impossible_tags(mol, plain)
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
    when only wedges or positions changed; a label goes in any case when its
    atom or bond cannot be R/S or E/Z any more. Returns the new letter by atom ID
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
        lost = (
            possible_stereocenters(original) - possible_stereocenters(edited)
            if centers
            else set()
        )
        return {
            key: now.get(key) if now.get(key) in ("R", "S", "E", "Z") else None
            for key in kept
            if before.get(key) == labels[key]
            or (
                key in lost if isinstance(key, int) else _lost_ez(edited, original, key)
            )
        }
    return {}


def _lost_ez(
    edited: MolecularData, original: MolecularData, pair: FrozenSet[int]
) -> bool:
    """Whether the bond could be E or Z in *original* and cannot in *edited*."""
    return not can_be_ez(edited, *pair) and can_be_ez(original, *pair)

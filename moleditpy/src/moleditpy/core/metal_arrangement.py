#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532

Which ligands of a four-coordinate metal stand opposite each other.

That is all that tells cis from trans. A MOL block and the bond records do not
say it, only the coordinates do, so it is read from them and put back whenever
new coordinates are made: as RDKit's square-planar tag, which 3D embedding
follows, and by moving ligands where a 2D layout did not follow it.
"""

from __future__ import annotations

import itertools
import math
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np
from rdkit import Chem

from .dative_bond import accepts_freely

_SQUARE_PLANAR = Chem.ChiralType.CHI_SQUAREPLANAR
_PERMUTATION = "_chiralPermutation"
# RDKit numbers the arrangements by the neighbor opposite the first one.
_PERMUTATION_OF_OPPOSITE = {1: 2, 2: 1, 3: 3}

# Oxidation states in which a four-coordinate metal is square planar (d8).
# Drawings often give Pt and Pd more than two, by neutral ligands on plain bonds.
_PLANAR_STATES = {
    "Pt": (1, 2, 3, 4),
    "Pd": (1, 2, 3, 4),
    "Ni": (2,),
    "Rh": (1,),
    "Ir": (1,),
    "Au": (3,),
    "Ag": (3,),
}
_HALIDES = frozenset({"F", "Cl", "Br", "I"})

# The four ligands of a metal in ring order; first and third are opposite.
RingOrder = Tuple[int, int, int, int]


def _oxidation_state(atom: Chem.Atom) -> float:
    """Charge plus covalent bonds; C=metal (carbene, CO) counts as neutral."""
    state = float(atom.GetFormalCharge())
    for bond in atom.GetBonds():
        order = bond.GetBondTypeAsDouble()
        carbon = bond.GetOtherAtom(atom).GetSymbol() == "C"
        if bond.GetBondType() != Chem.BondType.DATIVE and not (order > 1 and carbon):
            state += order
    return state


def _drawn_tetrahedral(atom: Chem.Atom) -> bool:
    """Whether one to three wedges or hashes lift ligands out of the plane.

    Four of them are the perspective drawing of a square.
    """
    wedges: int = sum(
        bond.GetBeginAtomIdx() == atom.GetIdx()
        and (
            bond.GetPropsAsDict().get("_MolFileBondStereo") in (1, 6)
            or bond.GetPropsAsDict().get("_MolFileBondCfg") in (1, 3)
        )
        for bond in atom.GetBonds()
    )
    return 0 < wedges < 4


def is_square_planar(atom: Chem.Atom) -> bool:
    """Whether *atom*, with its four ligands, is a metal that is square planar.

    True only for d8 metals, for which it is the rule. Ni(II) with four halides
    is tetrahedral, and so are Ni(0), Pd(0) and Pt(0).
    """
    states = _PLANAR_STATES.get(atom.GetSymbol(), ())
    if atom.GetDegree() != 4 or _oxidation_state(atom) not in states:
        return False
    if atom.GetSymbol() == "Ni" and all(
        n.GetSymbol() in _HALIDES for n in atom.GetNeighbors()
    ):
        return False
    return not _drawn_tetrahedral(atom)


def _ring_order(mol: Chem.Mol, idx: int) -> Optional[RingOrder]:
    """The ligands of metal *idx* in ring order, read from the coordinates."""
    ligands = [n.GetIdx() for n in mol.GetAtomWithIdx(idx).GetNeighbors()]
    points = mol.GetConformer().GetPositions()
    arms = [points[i] - points[idx] for i in ligands]
    lengths = [float(np.linalg.norm(arm)) for arm in arms]
    if min(lengths) < 1e-3:
        return None
    if mol.GetConformer().Is3D():
        units = [arm / length for arm, length in zip(arms, lengths)]
        # The two pairs that point away from each other the most.
        pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
        (a, c), (b, d) = min(
            pairings, key=lambda p: sum(float(units[i] @ units[j]) for i, j in p)
        )
        around = [a, b, c, d]
    else:
        around = sorted(range(4), key=lambda i: math.atan2(arms[i][1], arms[i][0]))
    first, second, third, fourth = (ligands[i] for i in around)
    return first, second, third, fourth


def read_arrangements(mol: Chem.Mol) -> Dict[int, RingOrder]:
    """Ring order of the ligands of every four-coordinate metal in *mol*.

    Not of one in a three-membered ring, as in an olefin or peroxo complex: two
    atoms bonded to each other cannot stand 90 degrees apart.
    """
    if mol.GetNumConformers() == 0:
        return {}
    found = {}
    for atom in mol.GetAtoms():
        if (
            atom.GetDegree() == 4
            and accepts_freely(atom.GetSymbol())
            and not any(
                mol.GetBondBetweenAtoms(a.GetIdx(), b.GetIdx())
                for a, b in itertools.combinations(atom.GetNeighbors(), 2)
            )
        ):
            order = _ring_order(mol, atom.GetIdx())
            if order is not None:
                found[atom.GetIdx()] = order
    return found


def tag_arrangements(mol: Chem.Mol, arrangements: Dict[int, RingOrder]) -> None:
    """Give the metals RDKit's square-planar tag for their ring order."""
    for idx, order in arrangements.items():
        atom = mol.GetAtomWithIdx(idx)
        ligands = [bond.GetOtherAtomIdx(idx) for bond in atom.GetBonds()]
        opposite = order[(order.index(ligands[0]) + 2) % 4]
        atom.SetChiralTag(_SQUARE_PLANAR)
        atom.SetIntProp(_PERMUTATION, _PERMUTATION_OF_OPPOSITE[ligands.index(opposite)])


def clear_square_planar_tags(mol: Chem.Mol) -> List[int]:
    """Remove every square-planar tag; return the atoms that had one."""
    tagged = []
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() == _SQUARE_PLANAR:
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            atom.ClearProp(_PERMUTATION)
            tagged.append(atom.GetIdx())
    return tagged


def opposite_ligands(atom: Chem.Atom) -> List[Tuple[int, int]]:
    """The two pairs of ligands that the square-planar tag puts opposite."""
    if atom.GetChiralTag() != _SQUARE_PLANAR or not atom.HasProp(_PERMUTATION):
        return []
    ligands = [bond.GetOtherAtomIdx(atom.GetIdx()) for bond in atom.GetBonds()]
    permutation = atom.GetIntProp(_PERMUTATION)
    k = next((k for k, p in _PERMUTATION_OF_OPPOSITE.items() if p == permutation), 0)
    if len(ligands) != 4 or not k:
        return []  # one is an implicit hydrogen or missing, or a bare "@SP"
    rest = [ligands[i] for i in range(1, 4) if i != k]
    return [(ligands[0], ligands[k]), (rest[0], rest[1])]


def tagged_arrangement_margin(mol: Chem.Mol) -> float:
    """How well the 3D structure has the ligands opposite that the tags name.

    Above zero, those stand farther apart than any two neighbors, at each metal.
    """
    points = mol.GetConformer().GetPositions()
    margin = 2.0
    for atom in mol.GetAtoms():
        pairs = opposite_ligands(atom)
        if pairs:
            arms = points[np.array(pairs).ravel()] - points[atom.GetIdx()]
            a, b, c, d = arms / np.linalg.norm(arms, axis=1)[:, None]
            neighbors = min(a @ c, a @ d, b @ c, b @ d)
            margin = min(margin, float(neighbors - max(a @ b, c @ d)))
    return margin


def has_planar_chelate(mol: Chem.Mol) -> bool:
    """Whether a chelate ring closes at a metal with a square-planar tag."""
    rings = Chem.GetSymmSSSR(Chem.Mol(mol), includeDativeBonds=True)
    in_ring = {idx for ring in rings for idx in ring}
    return any(
        atom.GetChiralTag() == _SQUARE_PLANAR and atom.GetIdx() in in_ring
        for atom in mol.GetAtoms()
    )


def _same_opposites(first: RingOrder, second: RingOrder) -> bool:
    """Whether two ring orders put the same ligands opposite each other."""
    return second[(second.index(first[0]) + 2) % 4] == first[2]


def _rearrange(mol: Chem.Mol, idx: int, wanted: RingOrder) -> None:
    """Move the ligands of metal *idx* in a 2D layout into the *wanted* order.

    Each ligand turns around the metal as it is; a chelating one is mirrored,
    which swaps its two donors. Nothing moves where rings leave no such way.
    """
    cut = Chem.RWMol(mol)
    for ligand in wanted:
        cut.RemoveBond(idx, ligand)
    ligands = [
        (list(part), [i for i in wanted if i in part])
        for part in Chem.GetMolFrags(cut)
        if any(i in part for i in wanted)
    ]
    conf = mol.GetConformer()
    points = conf.GetPositions()
    arms = points[:, :2] - points[idx, :2]
    if all(len(donors) == 1 for _part, donors in ligands):
        angles = {i: math.atan2(arms[i][1], arms[i][0]) for i in wanted}
        now = sorted(wanted, key=lambda i: angles[i])
        start = wanted.index(now[0])
        turned = [*wanted[start:], *wanted[:start]]
        # The same arrangement the other way round may move fewer ligands.
        candidates = (turned, [turned[0], *turned[:0:-1]])
        target = max(candidates, key=lambda c: sum(a == b for a, b in zip(c, now)))
        for part, (donor,) in ligands:
            turn = angles[now[target.index(donor)]] - angles[donor]
            cos, sin = math.cos(turn), math.sin(turn)
            arms[part] = arms[part] @ np.array([[cos, sin], [-sin, cos]])
    else:
        chelate = next((lig for lig in ligands if len(lig[1]) == 2), None)
        if chelate is None:
            return
        part, donors = chelate
        axis = arms[donors[0]] + arms[donors[1]]
        length = float(np.linalg.norm(axis))
        if length < 1e-3:
            return
        axis = axis / length
        arms[part] = 2 * np.outer(arms[part] @ axis, axis) - arms[part]
    for i, (x, y) in enumerate(arms + points[idx, :2]):
        conf.SetAtomPosition(i, [float(x), float(y), 0.0])


def lay_out_keeping_arrangements(
    mol: Chem.Mol, lay_out: Callable[[Chem.Mol], None]
) -> None:
    """Run *lay_out*, which gives *mol* new 2D coordinates, without isomerizing metals.

    The ligands of a four-coordinate metal keep the ring order they have in the
    present coordinates. RDKit's own layout follows the tag except where two
    chelate rings meet, CoordGen never does; those are corrected afterwards.
    """
    arrangements = read_arrangements(mol)
    tags = {idx: mol.GetAtomWithIdx(idx).GetChiralTag() for idx in arrangements}
    tag_arrangements(mol, arrangements)
    try:
        lay_out(mol)
    finally:
        clear_square_planar_tags(mol)
        for idx, tag in tags.items():
            mol.GetAtomWithIdx(idx).SetChiralTag(tag)
    _correct_arrangements(mol, arrangements)


def follow_square_planar_tags(mol: Chem.Mol) -> None:
    """Move the ligands in RDKit's 2D layout of *mol* to where the tags say."""
    pairs = {atom.GetIdx(): opposite_ligands(atom) for atom in mol.GetAtoms()}
    _correct_arrangements(
        mol,
        {idx: (p[0][0], p[1][0], p[0][1], p[1][1]) for idx, p in pairs.items() if p},
    )


def _correct_arrangements(mol: Chem.Mol, arrangements: Dict[int, RingOrder]) -> None:
    """Rearrange the metals whose 2D layout differs from *arrangements*."""
    laid_out = read_arrangements(mol)
    for idx, wanted in arrangements.items():
        if idx in laid_out and not _same_opposites(laid_out[idx], wanted):
            _rearrange(mol, idx, wanted)

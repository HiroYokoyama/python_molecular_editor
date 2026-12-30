#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532

Dative (coordinate) bonds.

In the editor a dative bond is a plain single bond record (order 1, stereo 0)
that also carries ``"dative": True``; its key runs from the donor to the
acceptor, as a wedge's key runs from its narrow end. A reader that does not
know the mark sees an ordinary single bond.
"""

from __future__ import annotations

from typing import Any, Callable, Dict, Optional

from rdkit import Chem

# Marks an RDKit single bond, from donor(+1) to acceptor(-1), that stands for a
# dative bond.
_SEPARATED_PROP = "_moleditpy_dative"


def is_dative(bond: Dict[str, Any]) -> bool:
    """Whether an editor bond record is a dative bond."""
    return bool(
        bond.get("dative") and bond.get("order", 1) == 1 and not bond.get("stereo", 0)
    )


def dative_entry(bond: Dict[str, Any]) -> Dict[str, bool]:
    """{"dative": True} for a dative bond record, else {}.

    Spread into serialized bond records so that any other bond is written
    exactly as before the mark existed.
    """
    return {"dative": True} if is_dative(bond) else {}


def _accepts_freely(symbol: str) -> bool:
    """Whether RDKit puts no valence limit on *symbol*, as for most metals."""
    try:
        table = Chem.GetPeriodicTable()
        return -1 in table.GetValenceList(table.GetAtomicNumber(symbol))
    except RuntimeError:
        return False


def points_to_acceptor(first: str, second: str) -> bool:
    """Whether first -> second is the likely direction of a dative bond.

    Used only where the user gives no direction, on turning an existing bond
    into a dative one: the arrow then points to the metal, or else to the
    group 13 element.
    """
    for likely_acceptor in (
        _accepts_freely,
        lambda symbol: symbol in ("B", "Al", "Ga", "In"),
    ):
        if likely_acceptor(first) != likely_acceptor(second):
            return likely_acceptor(second)
    return True


def separate_dative_charges(mol: Chem.Mol) -> bool:
    """Rewrite the dative bonds RDKit cannot count right; True if there are any.

    RDKit counts a dative bond toward the acceptor's valence. That is harmless
    on a metal, which has no fixed valence, but it rejects F3B<-OEt2 and gives
    H3N->BH3 one H too few. On such an acceptor the bond becomes the
    equivalent single bond from donor(+1) to acceptor(-1), e.g. [NH3+][BH3-],
    which has the right hydrogens and is also what other programs read. Call
    it before sanitizing.
    """
    found = False
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.DATIVE:
            continue
        donor, acceptor = bond.GetBeginAtom(), bond.GetEndAtom()
        if _accepts_freely(acceptor.GetSymbol()):
            continue
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetBoolProp(_SEPARATED_PROP, True)
        donor.SetFormalCharge(donor.GetFormalCharge() + 1)
        acceptor.SetFormalCharge(acceptor.GetFormalCharge() - 1)
        found = True
    return found


def is_arrow(bond: Chem.Bond) -> bool:
    """Whether an RDKit bond is dative, from its begin to its end atom."""
    return bond.GetBondType() == Chem.BondType.DATIVE or bool(
        bond.HasProp(_SEPARATED_PROP)
    )


def drawn_charge(atom: Chem.Atom) -> int:
    """Formal charge of *atom* as the editor shows it, beside its arrows.

    Takes back what separate_dative_charges() put on the atom.
    """
    charge = int(atom.GetFormalCharge())
    for bond in atom.GetBonds():
        if bond.HasProp(_SEPARATED_PROP):
            charge += -1 if bond.GetBeginAtomIdx() == atom.GetIdx() else 1
    return charge


def parse_with_dative(
    parse: Callable[[bool], Optional[Chem.Mol]],
) -> Optional[Chem.Mol]:
    """Molecule from *parse*, which takes RDKit's ``sanitize`` flag.

    A dative bond to a main-group acceptor has to be rewritten before RDKit
    sanitizes the molecule; anything else is left to *parse* itself.
    """
    raw = parse(False)
    if raw is None or not separate_dative_charges(raw):
        return parse(True)
    try:
        Chem.SanitizeMol(raw)
    except (RuntimeError, ValueError):
        return None
    return raw


def wedge_beside_arrows(mol: Chem.Mol) -> None:
    """Wedge the stereocenters of *mol* like RDKit, but never on an arrow.

    The editor draws a dative bond as an arrow, with no room for a wedge, and
    RDKit may reverse a bond that it wedges. It leaves bonds of the dative
    type alone, so every arrow is given that type while it chooses.
    """
    arrows = [bond for bond in mol.GetBonds() if is_arrow(bond)]
    types = [bond.GetBondType() for bond in arrows]
    for bond in arrows:
        bond.SetBondType(Chem.BondType.DATIVE)
        bond.SetBondDir(Chem.BondDir.NONE)
    try:
        Chem.WedgeMolBonds(mol, mol.GetConformer())
    finally:
        for bond, bond_type in zip(arrows, types):
            bond.SetBondType(bond_type)


def without_dative_bonds(mol: Chem.Mol) -> Chem.Mol:
    """Copy of *mol* with its dative bonds cut and every hydrogen kept.

    InChI has no dative bond, and RDKit gives an empty string for a molecule
    that has one. Standard InChI disconnects metals anyway, so the ligands
    and the metal side by side give the same identifier.
    """
    cut = Chem.RWMol(mol)
    donors_and_acceptors = [
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        for bond in cut.GetBonds()
        if bond.GetBondType() == Chem.BondType.DATIVE
    ]
    if not donors_and_acceptors:
        return mol
    hydrogens = {
        idx: cut.GetAtomWithIdx(idx).GetTotalNumHs()
        for pair in donors_and_acceptors
        for idx in pair
    }
    for donor, acceptor in donors_and_acceptors:
        cut.RemoveBond(donor, acceptor)
    for idx, count in hydrogens.items():
        atom = cut.GetAtomWithIdx(idx)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(count)
    result = cut.GetMol()
    result.UpdatePropertyCache(strict=False)
    return result

"""Total charge and spin multiplicity of a 3D structure.

A record is stored with a checksum of the atoms it was made for. An edit by the
host or by any plugin therefore ends it without having to clear it, while
moving atoms keeps it.
"""

from __future__ import annotations

import hashlib
import json
import operator
from typing import Optional, Tuple

from rdkit import Chem

CHARGE_MULTIPLICITY_PROP = "_charge_multiplicity"


def _label(atom: Chem.Atom) -> str:
    """The label plugins show in place of the element symbol, if any."""
    if not atom.HasProp("custom_symbol"):
        return ""
    return str(atom.GetProp("custom_symbol")).strip().lower()


def _has_no_electrons(atom: Chem.Atom) -> bool:
    """Whether the atom is a dummy or carries a ghost label (Bq, H-Bq, H:)."""
    label = _label(atom)
    return (
        atom.GetAtomicNum() == 0
        or label in ("bq", "da", "x")
        or label.endswith(("-bq", ":"))
    )


def _atoms_checksum(mol: Chem.Mol) -> str:
    """Checksum of what fixes the electrons of the atoms, in their order."""
    atoms = [
        (
            atom.GetAtomicNum(),
            atom.GetFormalCharge(),
            atom.GetNumRadicalElectrons(),
            atom.GetNumExplicitHs(),
            _label(atom),
        )
        for atom in mol.GetAtoms()
    ]
    return hashlib.sha256(json.dumps(atoms).encode()).hexdigest()


def record_charge_and_multiplicity(
    mol: Chem.Mol, charge: int, multiplicity: int
) -> None:
    """Record both whole numbers on *mol*, valid until its atoms change."""
    values = [operator.index(charge), operator.index(multiplicity)]
    if values[1] < 1:
        raise ValueError(f"Multiplicity must be at least 1, not {multiplicity}")
    mol.SetProp(CHARGE_MULTIPLICITY_PROP, json.dumps([*values, _atoms_checksum(mol)]))


def recorded_charge_and_multiplicity(mol: Chem.Mol) -> Optional[Tuple[int, int]]:
    """The recorded values, or None if there are none or the atoms have changed."""
    if not mol.HasProp(CHARGE_MULTIPLICITY_PROP):
        return None
    try:
        charge, multiplicity, checksum = json.loads(
            mol.GetProp(CHARGE_MULTIPLICITY_PROP)
        )
        if checksum != _atoms_checksum(mol):
            return None
        return int(charge), int(multiplicity)
    except (TypeError, ValueError):
        return None


def carry_charge_and_multiplicity(source: Chem.Mol, target: Chem.Mol) -> None:
    """Copy a valid record to a molecule rebuilt from the same atoms."""
    recorded = recorded_charge_and_multiplicity(source)
    if recorded and _atoms_checksum(source) == _atoms_checksum(target):
        record_charge_and_multiplicity(target, *recorded)


def _total_charge(mol: Chem.Mol) -> int:
    """The charge an XYZ file was loaded with, else the sum of formal charges."""
    if mol.HasProp("_xyz_charge"):
        return int(mol.GetIntProp("_xyz_charge"))
    return int(Chem.GetFormalCharge(mol))


def estimate_charge_and_multiplicity(
    mol: Chem.Mol, bonds_known: bool = True
) -> Tuple[int, int]:
    """Charge and lowest multiplicity that fit the drawn structure.

    The multiplicity follows from the radical electrons and is corrected if the
    number of electrons rules it out. Hydrogens that are not atoms of their own
    are counted only with *bonds_known*: otherwise RDKit makes them up.
    """
    charge = _total_charge(mol)
    counted = Chem.Mol(mol)
    if bonds_known:
        counted.UpdatePropertyCache(strict=False)
    unpaired = 0
    electrons = -charge
    for atom in counted.GetAtoms():
        if _has_no_electrons(atom):
            continue
        unpaired += atom.GetNumRadicalElectrons()
        electrons += atom.GetAtomicNum()
        if bonds_known:
            electrons += atom.GetTotalNumHs()
    if (electrons - unpaired) % 2:
        unpaired = unpaired - 1 if unpaired else 1
    return charge, unpaired + 1

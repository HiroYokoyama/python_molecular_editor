"""Recorded charge and multiplicity, and the estimate used without a record."""

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from moleditpy.core.spin_state import (
    CHARGE_MULTIPLICITY_PROP,
    carry_charge_and_multiplicity,
    estimate_charge_and_multiplicity,
    record_charge_and_multiplicity,
    recorded_charge_and_multiplicity,
)


@pytest.fixture
def triplet():
    """Methanol with explicit hydrogens, recorded as a triplet."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CO"))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    mol = Chem.RWMol(mol)
    record_charge_and_multiplicity(mol, 0, 3)
    return mol


def _reorder(mol):
    mol.ReplaceAtom(0, Chem.Atom(8))
    mol.ReplaceAtom(1, Chem.Atom(6))


EDITS = {
    "atom added": lambda mol: mol.AddAtom(Chem.Atom(1)),
    "atom removed": lambda mol: mol.RemoveAtom(mol.GetNumAtoms() - 1),
    "element changed": lambda mol: mol.GetAtomWithIdx(1).SetAtomicNum(16),
    "atoms reordered": _reorder,
    "charge changed": lambda mol: mol.GetAtomWithIdx(1).SetFormalCharge(-1),
    "radical changed": lambda mol: mol.GetAtomWithIdx(0).SetNumRadicalElectrons(1),
    "hydrogens changed": lambda mol: mol.GetAtomWithIdx(0).SetNumExplicitHs(1),
    "made a ghost": lambda mol: mol.GetAtomWithIdx(5).SetProp("custom_symbol", "H:"),
}


@pytest.mark.parametrize("edit", EDITS.values(), ids=EDITS.keys())
def test_an_edit_ends_the_record(triplet, edit):
    """The property is still there after the edit, but no longer counts."""
    assert recorded_charge_and_multiplicity(triplet) == (0, 3)
    edit(triplet)
    assert triplet.HasProp(CHARGE_MULTIPLICITY_PROP)
    assert recorded_charge_and_multiplicity(triplet) is None


def test_moving_atoms_keeps_the_record(triplet):
    """New coordinates, a copy and a pickle leave the electrons alone."""
    triplet.GetConformer().SetAtomPosition(0, [5.0, 5.0, 5.0])
    copy = Chem.Mol(triplet)
    restored = Chem.Mol(copy.ToBinary(Chem.PropertyPickleOptions.AllProps))
    for mol in (triplet, copy, restored):
        assert recorded_charge_and_multiplicity(mol) == (0, 3)


@pytest.mark.parametrize("text", ["", "[1]", "[0, 3, 5]", "{}", "not json"])
def test_an_unreadable_record_is_ignored(triplet, text):
    """A property written by something else is no record."""
    triplet.SetProp(CHARGE_MULTIPLICITY_PROP, text)
    assert recorded_charge_and_multiplicity(triplet) is None


@pytest.mark.parametrize(
    "charge, multiplicity, error",
    [(0, 0, ValueError), (0, -1, ValueError), (0, 1.5, TypeError), (0.5, 1, TypeError)],
)
def test_impossible_values_are_refused(triplet, charge, multiplicity, error):
    """A refused value leaves the earlier record in place."""
    with pytest.raises(error):
        record_charge_and_multiplicity(triplet, charge, multiplicity)
    assert recorded_charge_and_multiplicity(triplet) == (0, 3)


def test_carry_needs_the_same_atoms(triplet):
    """A rebuilt molecule takes the record over, a different one does not."""
    rebuilt = Chem.MolFromMolBlock(Chem.MolToMolBlock(triplet), removeHs=False)
    assert recorded_charge_and_multiplicity(rebuilt) is None
    carry_charge_and_multiplicity(triplet, rebuilt)
    assert recorded_charge_and_multiplicity(rebuilt) == (0, 3)

    other = Chem.MolFromSmiles("CC")
    carry_charge_and_multiplicity(triplet, other)
    assert not other.HasProp(CHARGE_MULTIPLICITY_PROP)


@pytest.mark.parametrize(
    "smiles, expected",
    [
        ("O=O", (0, 1)),
        ("C", (0, 1)),
        ("[CH3]", (0, 2)),
        ("[CH2]C[CH2]", (0, 3)),
        ("[NH4+]", (1, 1)),
        ("[O-]C=O", (-1, 1)),
    ],
)
def test_estimate_from_a_drawn_structure(smiles, expected):
    """Radicals give the multiplicity; implicit hydrogens count as electrons."""
    assert estimate_charge_and_multiplicity(Chem.MolFromSmiles(smiles)) == expected


def _atoms(*numbers):
    mol = Chem.RWMol()
    for number in numbers:
        mol.AddAtom(Chem.Atom(number))
    return mol


def test_estimate_corrects_the_parity():
    """An odd number of electrons is never a singlet, an even one no doublet."""
    assert estimate_charge_and_multiplicity(_atoms(7, 8), bonds_known=False) == (0, 2)
    mol = _atoms(8, 8)
    mol.GetAtomWithIdx(0).SetNumRadicalElectrons(1)
    assert estimate_charge_and_multiplicity(mol, bonds_known=False) == (0, 1)


def test_estimate_makes_up_no_hydrogens_without_bonds():
    """RDKit would complete a lone nitrogen to ammonia."""
    mol = _atoms(7)
    assert estimate_charge_and_multiplicity(mol, bonds_known=False) == (0, 2)
    assert estimate_charge_and_multiplicity(mol, bonds_known=True) == (0, 1)


def test_estimate_uses_the_charge_of_an_xyz_file():
    """The loader's charge wins, as in the XYZ export."""
    mol = _atoms(8, 8)
    mol.SetIntProp("_xyz_charge", -1)
    assert estimate_charge_and_multiplicity(mol, bonds_known=False) == (-1, 2)


@pytest.mark.parametrize("label", ["H:", "Bq", "h-bq", " DA ", "X"])
def test_estimate_leaves_out_ghosts(label):
    """A ghost keeps its element but brings no electrons."""
    mol = _atoms(1, 1, 1, 0)
    mol.GetAtomWithIdx(2).SetProp("custom_symbol", label)
    assert estimate_charge_and_multiplicity(mol, bonds_known=False) == (0, 1)

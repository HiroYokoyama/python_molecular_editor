"""Charge and multiplicity stay with a structure through the host's own steps."""

import json
from unittest.mock import MagicMock

import pytest
from PySide6.QtWidgets import QFileDialog
from rdkit import Chem
from rdkit.Chem import AllChem

from moleditpy.plugins.plugin_interface import PluginContext


@pytest.fixture
def context(window, monkeypatch):
    """A plugin context with triplet O2 as the active molecule."""
    manager = MagicMock()
    manager.get_main_window.return_value = window
    context = PluginContext(manager, "TestPlugin")
    monkeypatch.setattr(window.view_3d_manager, "draw_molecule_3d", MagicMock())
    mol = Chem.MolFromSmiles("O=O")
    AllChem.EmbedMolecule(mol, randomSeed=42)
    context.current_molecule = mol
    assert context.get_charge_and_multiplicity() == (0, 1)
    context.set_charge_and_multiplicity(0, 3)
    window.edit_actions_manager.reset_history()
    return context


def _rebuilt(mol):
    return Chem.MolFromMolBlock(Chem.MolToMolBlock(mol), removeHs=False)


def test_undo_restores_the_record_with_the_atoms(window, context):
    """The record ends with a charge edit and returns with its undo."""
    context.current_molecule.GetAtomWithIdx(0).SetFormalCharge(-1)
    window.edit_actions_manager.push_undo_state()
    assert context.get_charge_and_multiplicity() == (-1, 2)
    window.edit_actions_manager.undo()
    assert context.get_charge_and_multiplicity() == (0, 3)
    window.edit_actions_manager.redo()
    assert context.get_charge_and_multiplicity() == (-1, 2)


def test_project_file_keeps_the_record(window, context):
    """Saving and loading a project carries it as a molecule property."""
    data = json.loads(json.dumps(window.state_manager.create_json_data()))
    assert window.edit_actions_manager.clear_all(skip_check=True)
    assert context.get_charge_and_multiplicity() is None
    window.state_manager.load_from_json_data(data)
    assert context.get_charge_and_multiplicity() == (0, 3)


@pytest.mark.parametrize("conversion", [False, True])
def test_only_optimizing_keeps_the_record(window, context, conversion):
    """Optimize 3D moves the same atoms; a conversion starts from the drawing."""
    compute = window.compute_manager
    compute.active_worker_ids.add(7)
    if conversion:
        compute._conversion_run_ids.add(7)
    result = _rebuilt(context.current_molecule)
    compute.on_calculation_finished((7, result))
    # Optimize 3D keeps the molecule and only takes the coordinates of the result.
    assert (context.current_molecule is result) is conversion
    assert context.get_charge_and_multiplicity() == (0, 1 if conversion else 3)


def test_xyz_export_writes_the_record(window, context, monkeypatch, tmp_path):
    """The comment line follows the record, and the old rule once it has ended."""
    path = tmp_path / "o2.xyz"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(path), ""))
    window.io_manager.save_as_xyz()
    assert "chrg = 0  mult = 3" in path.read_text(encoding="utf-8").splitlines()[1]

    context.current_molecule.GetAtomWithIdx(0).SetFormalCharge(-1)
    window.io_manager.save_as_xyz()
    assert "chrg = -1  mult = 1" in path.read_text(encoding="utf-8").splitlines()[1]


def test_unknown_bonds_add_no_hydrogens(window, context):
    """The estimate asks the host whether RDKit's hydrogens mean anything."""
    mol = Chem.RWMol()
    mol.AddAtom(Chem.Atom(7))
    context.current_molecule = mol.GetMol()
    assert context.get_charge_and_multiplicity() == (0, 1)
    window.is_xyz_derived = True
    assert context.get_charge_and_multiplicity() == (0, 2)
    window.is_xyz_derived = False
    context.current_molecule.SetIntProp("_xyz_skip_checks", 1)
    assert context.get_charge_and_multiplicity() == (0, 2)

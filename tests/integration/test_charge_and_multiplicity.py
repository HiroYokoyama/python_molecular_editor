"""Charge and multiplicity stay with a structure through the host's own steps."""

import json
from unittest.mock import MagicMock

import pytest
from PySide6.QtCore import Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QDialog, QFileDialog, QLineEdit, QPushButton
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
    """The comment line follows the record, and the structure once it has ended."""
    path = tmp_path / "o2.xyz"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(path), ""))
    window.io_manager.save_as_xyz()
    assert "chrg = 0  mult = 3" in path.read_text(encoding="utf-8").splitlines()[1]

    context.current_molecule.GetAtomWithIdx(0).SetFormalCharge(-1)
    window.io_manager.save_as_xyz()
    # 17 electrons cannot form the singlet that the structure shows.
    comment = path.read_text(encoding="utf-8").splitlines()[1]
    assert comment.startswith("chrg = -1 | ")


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


NO2 = "N 0 0 0.32\nO 0 1.1 -0.14\nO 0 -1.1 -0.14\n"
CUCL2 = "Cu 0 0 0\nCl 2.1 0 0\nCl -2.1 0 0\n"
O2 = "O 0 0 0\nO 0 0 1.21\n"
SKIP = (None, True, True)


@pytest.mark.parametrize(
    "title,rows,answers,expected",
    [
        # Nobody stated a charge.
        ("nitrogen dioxide", NO2, [SKIP], ""),
        ("copper chloride", CUCL2, [], ""),
        # What versions before 5.5.0 wrote in that case.
        ("chrg = 0  mult = 1 | old", NO2, [SKIP], ""),
        ("chrg = 0  mult = 1 | old", CUCL2, [], ""),
        # The user or the file did.
        ("nitrogen dioxide", NO2, [(-1, True, True)], "chrg = -1 | "),
        ("nitrogen dioxide", NO2, [(-1, True, False)], "chrg = -1  mult = 1 | "),
        ("chrg = -1  mult = 1 | x", NO2, [], "chrg = -1  mult = 1 | "),
        ("chrg = -1 | x", CUCL2, [], "chrg = -1 | "),
        ("chrg = -2  mult = 1 | x", CUCL2, [], "chrg = -2 | "),
        ("chrg = 0  mult = 3 | x", O2, [], "chrg = 0  mult = 3 | "),
        # A stated charge that does not work leads to the question.
        ("chrg = 2 | x", NO2, [(-1, True, False)], "chrg = -1  mult = 1 | "),
        ("chrg = 0  mult = 2 | x", NO2, [SKIP], "chrg = 0  mult = 2 | "),
    ],
)
def test_xyz_charge_is_read_and_written_where_known(
    window, monkeypatch, tmp_path, title, rows, answers, expected
):
    monkeypatch.setattr(window.view_3d_manager, "draw_molecule_3d", MagicMock())
    prompt = MagicMock(side_effect=answers)
    monkeypatch.setattr(window.io_manager, "prompt_for_charge", prompt)
    source = tmp_path / "in.xyz"
    source.write_text(f"{len(rows.splitlines())}\n{title}\n{rows}", encoding="utf-8")
    window.io_manager.load_xyz_for_3d_viewing(str(source))
    assert prompt.call_count == len(answers)

    path = tmp_path / "out.xyz"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(path), ""))
    window.io_manager.save_as_xyz()
    comment = path.read_text(encoding="utf-8").splitlines()[1]
    assert comment.startswith(f"{expected}Generated by MoleditPy Ver. ")


@pytest.mark.parametrize(
    "title,always_ask,keys,proposed",
    [
        ("chrg = -1  mult = 1 | x", True, ["\r"], ["-1"]),
        ("nitrogen dioxide", True, ["-1\r"], ["0"]),
        # One that did not work is not proposed again.
        ("chrg = 2 | x", True, ["\r", "-1\r"], ["2", "0"]),
        ("chrg = 2 | x", False, ["-1\r"], ["0"]),
    ],
)
def test_the_question_proposes_the_charge_stated_in_the_file(
    window, monkeypatch, tmp_path, title, always_ask, keys, proposed
):
    """Enter took 0 and dropped the charge that the file states."""
    monkeypatch.setattr(window.view_3d_manager, "draw_molecule_3d", MagicMock())
    window.init_manager.settings["always_ask_charge"] = always_ask
    source = tmp_path / "in.xyz"
    source.write_text(f"3\n{title}\n{NO2}", encoding="utf-8")
    shown, answers = [], list(keys)

    def _answer(dialog):
        line_edit = dialog.findChild(QLineEdit)
        shown.append(line_edit.text())
        if not answers:
            return QDialog.DialogCode.Rejected
        typed = answers.pop(0).strip()
        if typed:
            line_edit.setText(typed)
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(QDialog, "exec", _answer)
    window.io_manager.load_xyz_for_3d_viewing(str(source))

    assert shown == proposed
    assert window.current_mol.GetIntProp("_xyz_charge") == -1


@pytest.mark.parametrize("smiles", ["Cl[Cu]Cl", "Cl[Fe](Cl)Cl"])
def test_xyz_export_omits_an_impossible_multiplicity(window, smiles):
    """A drawn metal shows no unpaired electrons, but their number is odd."""
    line = window.io_manager._xyz_comment_line(Chem.MolFromSmiles(smiles))
    assert line.startswith("chrg = 0 | ")


@pytest.mark.parametrize("typed,charge", [(None, None), ("-1", -1), ("x", None)])
def test_skip_chemistry_keeps_a_typed_charge(window, typed, charge):
    """The default 0 is not an answer, a typed value is."""

    def _press_skip():
        dialog = QApplication.activeModalWidget()
        if typed is not None:
            line_edit = dialog.findChild(QLineEdit)
            line_edit.selectAll()
            QTest.keyClicks(line_edit, typed)
        skip = [b for b in dialog.findChildren(QPushButton) if "Skip" in b.text()]
        skip[0].click()

    QTimer.singleShot(0, _press_skip)
    assert window.io_manager.prompt_for_charge() == (charge, True, True)


def test_typed_charge_replaces_the_zero(window):
    """-1 typed into the dialog read 0-1 and was refused."""

    def _type():
        dialog = QApplication.activeModalWidget()
        QTest.keyClicks(dialog.findChild(QLineEdit), "-1")
        if not dialog.findChild(QLineEdit).text() == "-1":
            dialog.reject()
        QTest.keyClick(dialog, Qt.Key.Key_Return)

    QTimer.singleShot(0, _type)
    assert window.io_manager.prompt_for_charge() == (-1, True, False)

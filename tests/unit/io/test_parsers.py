"""Unit tests for MOL, SDF, SMILES, and XYZ file parsers."""

import os
import sys
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem
from moleditpy.ui.io_logic import IOManager, XyzLoadCancelled
from PySide6.QtCore import QPointF, QTimer
from PySide6.QtWidgets import QApplication, QDialog
from unittest.mock import MagicMock, patch


@pytest.fixture(autouse=True)
def _defer_ui_timers(monkeypatch):
    """These parser hosts are mocks; native timer delivery is tested separately."""
    monkeypatch.setattr("moleditpy.ui.io_logic.QTimer.singleShot", MagicMock())


# ---------------------------------------------------------------------------
# Module-level patching so dialog calls don't block in headless tests.
# ---------------------------------------------------------------------------
import rdkit.Chem as _rdkit_chem

mock_rd_mod = MagicMock()
sys.modules["rdkit.Chem.rdDetermineBonds"] = mock_rd_mod
_rdkit_chem.rdDetermineBonds = mock_rd_mod

import PySide6.QtWidgets

ACCEPTED_CODE = 1
REJECTED_CODE = 0

PySide6.QtWidgets.QDialog.exec = lambda self: REJECTED_CODE
PySide6.QtWidgets.QDialog.exec_ = lambda self: REJECTED_CODE
PySide6.QtWidgets.QDialog.show = lambda self: None
PySide6.QtWidgets.QInputDialog.getText = lambda *args, **kwargs: ("0", False)
PySide6.QtWidgets.QFileDialog.getOpenFileName = lambda *args, **kwargs: ("", "")
PySide6.QtWidgets.QFileDialog.getSaveFileName = lambda *args, **kwargs: ("", "")
PySide6.QtWidgets.QMessageBox.critical = lambda *args, **kwargs: None
PySide6.QtWidgets.QMessageBox.warning = lambda *args, **kwargs: None
PySide6.QtWidgets.QMessageBox.information = lambda *args, **kwargs: None
PySide6.QtWidgets.QMessageBox.question = lambda *args, **kwargs: 65536  # No

import moleditpy.ui.io_logic as mwm

mwm.QDialog = PySide6.QtWidgets.QDialog
mwm.QInputDialog = PySide6.QtWidgets.QInputDialog
mwm.QFileDialog = PySide6.QtWidgets.QFileDialog
mwm.QMessageBox = PySide6.QtWidgets.QMessageBox


# ---------------------------------------------------------------------------
# DummyParser — minimal proxy used by base tests
# ---------------------------------------------------------------------------


class DummyParser(IOManager):
    def __init__(self, host):
        self._host = host
        IOManager.__init__(self, host)

    def __getattr__(self, name):
        return getattr(self._host, name)

    @property
    def data(self):
        return self.host.state_manager.data

    @property
    def scene(self):
        return self.host.init_manager.scene

    @property
    def settings(self):
        return self.host.init_manager.settings

    @property
    def view_2d(self):
        return self.host.init_manager.view_2d

    @property
    def plotter(self):
        return self.host.view_3d_manager.plotter

    @property
    def current_mol(self):
        return self.host.view_3d_manager.current_mol

    @current_mol.setter
    def current_mol(self, v):
        self.host.view_3d_manager.current_mol = v

    def check_unsaved_changes(self):
        return self._host.check_unsaved_changes()

    def clear_2d_editor(self, push_to_undo=True):
        self._host.clear_2d_editor(push_to_undo)


# ---------------------------------------------------------------------------
# DummyParserExt — extended proxy used by extended tests (more manager proxies)
# ---------------------------------------------------------------------------


class DummyParserExt(IOManager):
    def __init__(self, host):
        self._host = host
        IOManager.__init__(self, host)

        self.chem_check_failed = False
        self.chem_check_tried = False
        self.is_xyz_derived = False

    def __getattr__(self, name):
        return getattr(self._host, name)

    @property
    def state_manager(self):
        return self.host.state_manager

    @property
    def init_manager(self):
        return self.host.init_manager

    @property
    def view_3d_manager(self):
        return self.host.view_3d_manager

    @property
    def ui_manager(self):
        return self.host.ui_manager

    @property
    def edit_actions_manager(self):
        return self.host.edit_actions_manager

    @property
    def edit_3d_manager(self):
        return self.host.edit_3d_manager

    @property
    def data(self):
        return self.host.state_manager.data

    @property
    def scene(self):
        return self.host.init_manager.scene

    @property
    def settings(self):
        return self.host.init_manager.settings

    @property
    def view_2d(self):
        return self.host.init_manager.view_2d

    @property
    def plotter(self):
        return self.host.view_3d_manager.plotter

    @property
    def current_mol(self):
        return self.host.view_3d_manager.current_mol

    @current_mol.setter
    def current_mol(self, v):
        self.host.view_3d_manager.current_mol = v

    @property
    def current_file_path(self):
        return getattr(self._host, "current_file_path", None)

    @current_file_path.setter
    def current_file_path(self, v):
        self._host.current_file_path = v

    def check_unsaved_changes(self):
        return True

    def clear_2d_editor(self, push_to_undo=True):
        pass

    def restore_ui_for_editing(self):
        pass

    def reset_undo_stack(self):
        pass

    def fit_to_view(self):
        pass

    def apply_chem_check_and_set_flags(self, mol, source_desc=None, force_skip=False):
        pass

    def prompt_for_charge(self):
        return None, False, False

    def estimate_bonds_from_distances(self, mol):
        if self.settings.get("force_fallback_fail", False):
            raise RuntimeError("FallbackFailed")
        return super().estimate_bonds_from_distances(mol)


# ---------------------------------------------------------------------------
# Safety fixture — kills any dialogs that slip through in headless mode
# ---------------------------------------------------------------------------


@pytest.fixture(autouse=True)
def kill_all_dialogs():
    timer = QTimer()

    def killer():
        for w in QApplication.topLevelWidgets():
            if isinstance(w, QDialog):
                try:
                    w.reject()
                except Exception:
                    pass

    timer.timeout.connect(killer)
    timer.start(50)
    yield
    timer.stop()


# ---------------------------------------------------------------------------
# Base tests (use DummyParser)
# ---------------------------------------------------------------------------


def test_fix_mol_block(mock_parser_host):
    """Verify the logic that fixes malformed MOL block counts lines."""
    parser = DummyParser(mock_parser_host)
    invalid_counts = " 3 2  0  0  0  0  0  0  0  0\n"
    mol_block = "\n  Title\n\n" + invalid_counts + "  0.0 0.0 0.0 C\n"
    fixed = parser.fix_mol_block(mol_block)
    lines = fixed.splitlines()
    assert "V2000" in lines[3]
    assert len(lines[3]) >= 39


def test_load_mol_file_logic(mock_parser_host, tmp_path):
    """Verify loading of a standard MOL file."""
    parser = DummyParser(mock_parser_host)
    ref_mol = Chem.MolFromSmiles("CC")
    mol_content = Chem.MolToMolBlock(ref_mol)
    mol_file = tmp_path / "test.mol"
    mol_file.write_text(mol_content)

    parser.view_2d.viewport().rect().center.return_value = QPointF(0, 0)
    parser.view_2d.mapToScene.return_value = QPointF(0, 0)

    parser.load_mol_file(str(mol_file))

    assert len(parser.data.atoms) == 2
    assert any(a["symbol"] == "C" for a in parser.data.atoms.values())


def test_xyz_parsing_logic(mock_parser_host, tmp_path):
    """Verify basic XYZ parsing logic."""
    parser = DummyParser(mock_parser_host)
    xyz_content = (
        "3\nWater\nO 0.000 0.000 0.000\nH 0.757 0.586 0.000\nH -0.757 0.586 0.000\n"
    )
    xyz_file = tmp_path / "water.xyz"
    xyz_file.write_text(xyz_content)

    mol = parser.load_xyz_file(str(xyz_file))
    assert mol is not None
    assert mol.GetNumAtoms() == 3
    assert any(a.GetSymbol() == "O" for a in mol.GetAtoms())


def test_load_xyz_file_with_estimation(mock_parser_host, tmp_path):
    """Verify XYZ loading with automatic bond estimation."""
    parser = DummyParser(mock_parser_host)
    xyz_content = "2\nEthane\nC 0.0 0.0 0.0\nC 1.5 0.0 0.0\n"
    xyz_file = tmp_path / "ethane.xyz"
    xyz_file.write_text(xyz_content)

    parser.view_2d.viewport().rect().center.return_value = QPointF(0, 0)
    parser.view_2d.mapToScene.return_value = QPointF(0, 0)

    mol = parser.load_xyz_file(str(xyz_file))
    assert mol is not None
    assert mol.GetNumAtoms() == 2
    assert mol.GetNumBonds() == 1


@pytest.mark.parametrize("dummy_symbol", ["X", "X:", "-"])
def test_load_xyz_with_dummy_atom(mock_parser_host, tmp_path, dummy_symbol):
    """Verify XYZ dummy atoms load as atomic-number-zero placeholders."""
    parser = DummyParser(mock_parser_host)
    xyz_content = f"2\nDummy site\n{dummy_symbol} 0.0 0.0 0.0\nC 1.0 0.0 0.0\n"
    xyz_file = tmp_path / "dummy.xyz"
    xyz_file.write_text(xyz_content)

    mol = parser.load_xyz_file(str(xyz_file))

    assert mol is not None
    assert mol.GetNumAtoms() == 2
    assert mol.GetNumBonds() == 0
    dummy_atom = mol.GetAtomWithIdx(0)
    assert dummy_atom.GetAtomicNum() == 0
    assert dummy_atom.GetSymbol() == "*"
    assert dummy_atom.GetProp("xyz_original_symbol") == dummy_symbol
    assert mol.HasProp("_xyz_skip_checks")


def test_load_headerless_xyz_atom_rows(mock_parser_host, tmp_path):
    """Verify XYZ import also accepts atom coordinate rows without headers."""
    parser = DummyParser(mock_parser_host)
    xyz_file = tmp_path / "headerless.xyz"
    xyz_file.write_text("- 0.0 0.0 0.0\nC 1.0 0.0 0.0\n")

    mol = parser.load_xyz_file(str(xyz_file))

    assert mol is not None
    assert mol.GetNumAtoms() == 2
    assert mol.GetAtomWithIdx(0).GetAtomicNum() == 0
    assert mol.GetAtomWithIdx(0).GetProp("xyz_original_symbol") == "-"


def test_save_as_mol_logic(mock_parser_host, tmp_path):
    """Verify saving a molecule as a MOL file."""
    parser = DummyParser(mock_parser_host)
    parser.data.add_atom("C", QPointF(0, 0))
    save_path = str(tmp_path / "saved.mol")

    with patch(
        "PySide6.QtWidgets.QFileDialog.getSaveFileName",
        return_value=(save_path, "*.mol"),
    ):
        parser.save_as_mol()

    assert os.path.exists(save_path)
    content = open(save_path).read()
    assert "C  " in content


# ---------------------------------------------------------------------------
# Extended tests (use DummyParserExt)
# ---------------------------------------------------------------------------


def test_load_mol_file_fallback_to_sd_supplier(mock_parser_host, tmp_path):
    """Verify fallback to ForwardSDMolSupplier when standard MolBlock reading fails."""
    parser = DummyParserExt(mock_parser_host)
    mol1 = Chem.MolFromSmiles("C")
    sdf_path = tmp_path / "test.sdf"
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(mol1)
    writer.close()
    parser.view_2d.viewport().rect().center.return_value = QPointF(0, 0)
    parser.view_2d.mapToScene.return_value = QPointF(0, 0)
    parser.load_mol_file(str(sdf_path))
    assert len(parser.data.atoms) == 1


def test_load_xyz_always_ask_charge(mock_parser_host, tmp_path):
    """Verify that charge dialog is shown when loading XYZ."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "ask.xyz"
    xyz_path.write_text("1\nC\nC 0 0 0\n")
    mock_rd_mod.DetermineBonds.side_effect = None
    mock_rd_mod.DetermineBonds.return_value = None
    parser.settings["skip_chemistry_checks"] = False
    parser.settings["always_ask_charge"] = True
    parser.prompt_for_charge = lambda: (1, True, False)
    mol = parser.load_xyz_file(str(xyz_path))
    assert mol is not None
    assert mol.GetIntProp("_xyz_charge") == 1


def test_load_xyz_charge_loop_cancel(mock_parser_host, tmp_path):
    """Verify handling of user cancellation during the charge input loop."""
    parser = DummyParserExt(mock_parser_host)
    path = tmp_path / "cancel.xyz"
    path.write_text("1\nC\nC 0 0 0\n")
    parser.settings["skip_chemistry_checks"] = False
    parser.settings["always_ask_charge"] = True
    with pytest.raises(XyzLoadCancelled):
        parser.load_xyz_file(str(path))


def test_load_xyz_unrecognized_symbol_as_dummy(mock_parser_host, tmp_path):
    """Verify unrecognized XYZ symbols load as dummy atom placeholders."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "unknown.xyz"
    xyz_path.write_text("1\nUnknown\nXx 0.0 0.0 0.0\n")
    parser.settings["skip_chemistry_checks"] = False
    mol = parser.load_xyz_file(str(xyz_path))
    assert mol is not None
    assert mol.GetNumAtoms() == 1
    dummy_atom = mol.GetAtomWithIdx(0)
    assert dummy_atom.GetAtomicNum() == 0
    assert dummy_atom.GetSymbol() == "*"
    assert dummy_atom.GetProp("xyz_original_symbol") == "Xx"
    assert mol.HasProp("_xyz_skip_checks")


def test_load_mol_file_with_v2000_fix(mock_parser_host, tmp_path):
    """Verify that malformed V2000 headers are fixed automatically during MOL load."""
    parser = DummyParserExt(mock_parser_host)
    mol = Chem.MolFromSmiles("C")
    AllChem.Compute2DCoords(mol)
    block = Chem.MolToMolBlock(mol).replace("V2000", "     ")
    mol_path = tmp_path / "fixable.mol"
    mol_path.write_text(block)
    parser.view_2d.viewport().rect().center.return_value = QPointF(0, 0)
    parser.view_2d.mapToScene.return_value = QPointF(0, 0)
    parser.load_mol_file(str(mol_path))
    assert len(parser.data.atoms) == 1


def test_load_xyz_recovery_loop_retries(mock_parser_host, tmp_path):
    """Verify that the XYZ load recovery loop handles retries correctly."""
    parser = DummyParserExt(mock_parser_host)
    path = tmp_path / "retry.xyz"
    path.write_text("1\nC\nC 0 0 0\n")
    parser.settings["skip_chemistry_checks"] = False
    mock_rd_mod.DetermineBonds.side_effect = [
        RuntimeError("auto fail"),
        RuntimeError("prompt fail"),
        None,
    ]
    parser.prompt_for_charge = MagicMock(
        side_effect=[(0, True, False), (1, True, False)]
    )
    mol = parser.load_xyz_file(str(path))
    assert mol is not None
    assert mol.GetIntProp("_xyz_charge") == 1


def test_load_mol_file_not_found(mock_parser_host):
    """Verify error handling when a MOL file is not found."""
    parser = DummyParserExt(mock_parser_host)
    parser.load_mol_file("missing_parser_xyz_final.mol")
    parser.statusBar().showMessage.assert_any_call(
        "File not found: missing_parser_xyz_final.mol"
    )


def test_load_mol_file_invalid_format(mock_parser_host, tmp_path):
    """Verify error handling for invalid MOL file content."""
    parser = DummyParserExt(mock_parser_host)
    bad_mol = tmp_path / "bad.mol"
    bad_mol.write_text("GARBAGE")
    parser.load_mol_file(str(bad_mol))
    msgs = [
        str(c.args[0]) for c in parser.statusBar().showMessage.call_args_list if c.args
    ]
    assert any(
        "Invalid MOL" in m or "Failed to read" in m or "Error loading" in m
        for m in msgs
    )


def test_save_as_xyz_charge_mult(mock_parser_host, tmp_path):
    """Verify that charge and multiplicity are written to XYZ file headers."""
    parser = DummyParserExt(mock_parser_host)
    mol = Chem.MolFromSmiles("[C+]")
    AllChem.EmbedMolecule(mol)
    parser.current_mol = mol
    save_path = str(tmp_path / "charge.xyz")
    with patch.object(
        mwm.QFileDialog, "getSaveFileName", return_value=(save_path, "*.xyz")
    ):
        parser.save_as_xyz()
    with open(save_path, "r") as f:
        assert "chrg = 1" in f.read()


def test_load_mol_file_malformed_counts(mock_parser_host, tmp_path):
    """Verify fixing of malformed counts lines in MOL files."""
    parser = DummyParserExt(mock_parser_host)
    mol = Chem.MolFromSmiles("C")
    AllChem.Compute2DCoords(mol)
    block = Chem.MolToMolBlock(mol).splitlines()
    block[3] = "  1  0  0  0  0  0  0  0  0  0999 V2000"
    path = tmp_path / "counts_m.mol"
    path.write_text("\n".join(block))
    parser.view_2d.viewport().rect().center.return_value = QPointF(0, 0)
    parser.view_2d.mapToScene.return_value = QPointF(0, 0)
    parser.load_mol_file(str(path))
    assert len(parser.data.atoms) == 1


def test_load_xyz_complex_recovery_branches(mock_parser_host, tmp_path):
    """Verify complex error recovery branches during XYZ loading."""
    parser = DummyParserExt(mock_parser_host)
    path = tmp_path / "complex.xyz"
    path.write_text("1\nC\nC 0 0 0\n")
    mock_rd_mod.DetermineBonds.side_effect = RuntimeError("Fail")
    calls = iter([(1, True, False), (0, True, True)])
    parser.prompt_for_charge = lambda: next(calls)
    mol = parser.load_xyz_file(str(path))
    assert mol is not None
    assert mol.HasProp("_xyz_skip_checks") or getattr(mol, "_xyz_skip_checks", False)


def test_save_as_mol_no_current_path(mock_parser_host, tmp_path):
    """Verify saving as MOL when no current file path is set."""
    parser = DummyParserExt(mock_parser_host)
    parser.current_file_path = None
    save_path = str(tmp_path / "new_save.mol")
    parser.data.add_atom("C", QPointF(0, 0))
    mol = Chem.MolFromSmiles("C")
    AllChem.Compute2DCoords(mol)
    parser.current_mol = mol
    with patch.object(
        mwm.QFileDialog, "getSaveFileName", return_value=(save_path, "*.mol")
    ):
        parser.save_as_mol()
    assert os.path.exists(save_path)


_CISPLATIN_XYZ = (
    "5\ncis-PtCl2(NH3)2 heavy atoms\n"
    "Pt 0.000 0.000 0.000\n"
    "Cl 2.300 0.000 0.000\n"
    "Cl 0.000 2.300 0.000\n"
    "N -2.050 0.000 0.000\n"
    "N 0.000 -2.050 0.000\n"
)


@pytest.mark.parametrize("always_ask", [False, True])
def test_load_xyz_transition_metal_uses_distance_bonds(
    mock_parser_host, tmp_path, always_ask
):
    """Regression: RDKit's DetermineBonds has no valences for d-block metals and
    fails at every charge, so the charge prompt could only end in Skip or
    Cancel. Such a file now asks once to confirm distance-based bonds; no
    charge is asked for, since it would not change those bonds."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "cisplatin.xyz"
    xyz_path.write_text(_CISPLATIN_XYZ)
    parser.settings["skip_chemistry_checks"] = False
    parser.settings["always_ask_charge"] = always_ask
    mock_rd_mod.DetermineBonds.reset_mock()
    mock_rd_mod.DetermineBonds.side_effect = RuntimeError("no valences defined")
    parser.prompt_for_charge = MagicMock()
    parser.confirm_distance_bonds = MagicMock(return_value=True)
    try:
        mol = parser.load_xyz_file(str(xyz_path))
    finally:
        mock_rd_mod.DetermineBonds.side_effect = None
    assert mol is not None
    parser.confirm_distance_bonds.assert_called_once_with("Pt")
    parser.prompt_for_charge.assert_not_called()
    mock_rd_mod.DetermineBonds.assert_not_called()
    assert mol.GetIntProp("_xyz_skip_checks") == 1
    assert not mol.HasProp("_xyz_charge")  # nobody stated one
    assert sorted(
        b.GetOtherAtom(mol.GetAtomWithIdx(0)).GetSymbol()
        for b in mol.GetAtomWithIdx(0).GetBonds()
    ) == ["Cl", "Cl", "N", "N"]
    assert mol.GetProp("_xyz_no_valence_elements") == "Pt"
    assert "chemistry skipped" in parser._xyz_load_note(mol)


def test_load_xyz_transition_metal_cancel(mock_parser_host, tmp_path):
    """Cancelling the confirmation for a metal complex loads nothing."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "cisplatin.xyz"
    xyz_path.write_text(_CISPLATIN_XYZ)
    parser.settings["skip_chemistry_checks"] = False
    parser.confirm_distance_bonds = MagicMock(return_value=False)
    with pytest.raises(XyzLoadCancelled):
        parser.load_xyz_file(str(xyz_path))
    parser.confirm_distance_bonds.assert_called_once()


def test_load_xyz_for_3d_viewing_cancel_is_not_an_error(mock_parser_host, tmp_path):
    """Cancelling a dialog while opening an XYZ file says so, rather than
    reporting "XYZ Load failed" as if the file could not be read."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "cisplatin.xyz"
    xyz_path.write_text(_CISPLATIN_XYZ)
    parser.settings["skip_chemistry_checks"] = False
    parser.confirm_distance_bonds = MagicMock(return_value=False)
    parser._report_load_error = MagicMock()
    parser.load_xyz_for_3d_viewing(str(xyz_path))
    parser._report_load_error.assert_not_called()
    assert mock_parser_host.statusBar().showMessage.call_args[0][0] == "Open cancelled."


def test_load_xyz_for_3d_viewing_unreadable_file_is_an_error(
    mock_parser_host, tmp_path
):
    """A file that yields no molecule without any cancel is still an error."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "bad.xyz"
    xyz_path.write_text("not an xyz file")
    parser._report_load_error = MagicMock()
    parser.load_xyz_for_3d_viewing(str(xyz_path))
    parser._report_load_error.assert_called_once()
    assert "XYZ Load failed" in parser._report_load_error.call_args[0][1]


def test_load_xyz_for_3d_viewing_charge_dialog_cancel(mock_parser_host, tmp_path):
    """Cancelling the charge dialog (an organic file RDKit rejects at charge 0)
    is reported as a cancel too, not as a load failure."""
    parser = DummyParserExt(mock_parser_host)
    path = tmp_path / "ion.xyz"
    path.write_text("1\nC\nC 0 0 0\n")
    parser.settings["skip_chemistry_checks"] = False
    parser.settings["always_ask_charge"] = True
    parser.prompt_for_charge = MagicMock(return_value=(None, False, False))
    parser._report_load_error = MagicMock()
    parser.load_xyz_for_3d_viewing(str(path))
    parser._report_load_error.assert_not_called()
    assert mock_parser_host.statusBar().showMessage.call_args[0][0] == "Open cancelled."


def test_load_xyz_block_cancel_returns_none(mock_parser_host):
    """load_xyz_block keeps its None-for-nothing-loaded contract on cancel."""
    parser = DummyParserExt(mock_parser_host)
    parser.settings["skip_chemistry_checks"] = False
    parser.confirm_distance_bonds = MagicMock(return_value=False)
    assert parser.load_xyz_block(_CISPLATIN_XYZ) is None
    assert (
        mock_parser_host.statusBar().showMessage.call_args[0][0]
        == "XYZ load cancelled."
    )


def test_load_xyz_several_metals_named_once_in_order(mock_parser_host):
    """Every element without RDKit valences is named once, alphabetically."""
    parser = DummyParserExt(mock_parser_host)
    parser.settings["skip_chemistry_checks"] = False
    parser.confirm_distance_bonds = MagicMock(return_value=True)
    xyz = "4\nmixed\nPt 0 0 0\nFe 5 0 0\nPt 10 0 0\nCl 12.3 0 0\n"
    mol = parser.load_xyz_block(xyz)
    parser.confirm_distance_bonds.assert_called_once_with("Fe, Pt")
    assert mol.GetProp("_xyz_no_valence_elements") == "Fe, Pt"


def test_load_xyz_dummy_atoms_with_metal_skip_without_asking(mock_parser_host):
    """Ghost atoms already skip chemistry silently; a metal does not add a
    question to that path."""
    parser = DummyParserExt(mock_parser_host)
    parser.settings["skip_chemistry_checks"] = False
    parser.confirm_distance_bonds = MagicMock()
    mol = parser.load_xyz_block("2\nghost\nX 0 0 0\nFe 2 0 0\n")
    assert mol is not None
    parser.confirm_distance_bonds.assert_not_called()
    assert not mol.HasProp("_xyz_no_valence_elements")
    assert IOManager._xyz_load_note(mol) == ""


def test_load_xyz_transition_metal_skip_setting_stays_silent(
    mock_parser_host, tmp_path
):
    """With 'skip chemistry checks' on, a metal complex loads without a dialog."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "cisplatin.xyz"
    xyz_path.write_text(_CISPLATIN_XYZ)
    parser.settings["skip_chemistry_checks"] = True
    parser.prompt_for_charge = MagicMock()
    parser.confirm_distance_bonds = MagicMock()
    mol = parser.load_xyz_file(str(xyz_path))
    assert mol is not None and mol.GetAtomWithIdx(0).GetDegree() == 4
    parser.prompt_for_charge.assert_not_called()
    parser.confirm_distance_bonds.assert_not_called()


def test_load_xyz_main_group_metal_still_tries_rdkit(mock_parser_host, tmp_path):
    """Elements RDKit has valences for (Na here) keep the RDKit path."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "nacl.xyz"
    xyz_path.write_text("2\nNaCl\nNa 0.0 0.0 0.0\nCl 2.36 0.0 0.0\n")
    parser.settings["skip_chemistry_checks"] = False
    parser.settings["always_ask_charge"] = False
    mock_rd_mod.DetermineBonds.reset_mock()
    mock_rd_mod.DetermineBonds.side_effect = None
    mol = parser.load_xyz_file(str(xyz_path))
    assert mol is not None
    mock_rd_mod.DetermineBonds.assert_called_once()
    assert not mol.HasProp("_xyz_skip_checks")
    assert parser._xyz_load_note(mol) == ""


def test_load_xyz_skip_chemistry_via_button(mock_parser_host, tmp_path):
    """Verify skip chemistry check flag is set when user chooses to skip."""
    parser = DummyParserExt(mock_parser_host)
    xyz_path = tmp_path / "c2.xyz"
    xyz_path.write_text("2\nC2\nC 0.0 0.0 0.0\nC 1.5 0.0 0.0\n")
    parser.settings["skip_chemistry_checks"] = True
    mol = parser.load_xyz_file(str(xyz_path))
    assert mol is not None
    assert mol.HasProp("_xyz_skip_checks") or getattr(mol, "_xyz_skip_checks", False)


def test_estimate_bonds_heavy_elements_beyond_radii_table(mock_parser_host):
    """Regression: COVALENT_RADII stops at V; missing elements fell back to a
    1.0 A radius, so an I-I bond (~2.66 A) exceeded the 2*1.0*1.3 = 2.6 A
    window and was silently dropped. RDKit's periodic table now backfills."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    parser = DummyParser(mock_parser_host)

    mol = Chem.RWMol()
    for _ in range(2):
        mol.AddAtom(Chem.Atom(53))  # iodine
    conf = Chem.Conformer(2)
    conf.SetAtomPosition(0, Point3D(0.0, 0.0, 0.0))
    conf.SetAtomPosition(1, Point3D(2.66, 0.0, 0.0))
    mol.AddConformer(conf)

    added = parser.estimate_bonds_from_distances(mol)

    assert added == 1
    assert mol.GetBondBetweenAtoms(0, 1) is not None


def test_report_load_error_dialog_gating(mock_parser_host, monkeypatch):
    """Dialog shown in GUI mode, suppressed under MOLEDITPY_HEADLESS."""
    from unittest.mock import patch as _patch

    parser = DummyParser(mock_parser_host)
    with _patch("moleditpy.ui.io_logic.QMessageBox") as mb:
        monkeypatch.setenv("MOLEDITPY_HEADLESS", "1")
        parser._report_load_error("Load Error", "broken file")
        mb.warning.assert_not_called()

        monkeypatch.delenv("MOLEDITPY_HEADLESS")
        parser._report_load_error("Load Error", "broken file")
        mb.warning.assert_called_once()


def test_load_xyz_limits_the_search_for_bond_orders(mock_parser_host):
    """RDKit may try only so many bond orders, whoever chose the charge."""
    parser = DummyParserExt(mock_parser_host)
    parser.settings["skip_chemistry_checks"] = False
    parser.settings["always_ask_charge"] = False
    parser.prompt_for_charge = MagicMock(return_value=(1, True, False))
    mock_rd_mod.DetermineBonds.reset_mock()
    mock_rd_mod.DetermineBonds.side_effect = [RuntimeError("Max Iterations"), None]
    try:
        assert parser.load_xyz_block("1\nC\nC 0 0 0\n") is not None
    finally:
        mock_rd_mod.DetermineBonds.side_effect = None
    calls = [c.kwargs for c in mock_rd_mod.DetermineBonds.call_args_list]
    assert [c["charge"] for c in calls] == [0, 1]
    assert all(0 < c["maxIterations"] <= 100000 for c in calls)


def test_load_xyz_works_with_an_rdkit_without_the_limit(mock_parser_host):
    """Older RDKit versions refuse the maxIterations argument."""
    parser = DummyParserExt(mock_parser_host)
    parser.settings["skip_chemistry_checks"] = False
    parser.settings["always_ask_charge"] = False
    parser.prompt_for_charge = MagicMock()

    def determine_bonds(mol, charge=0):
        pass

    mock_rd_mod.DetermineBonds.side_effect = determine_bonds
    try:
        assert parser.load_xyz_block("1\nC\nC 0 0 0\n") is not None
    finally:
        mock_rd_mod.DetermineBonds.side_effect = None
    parser.prompt_for_charge.assert_not_called()


_WATER_ROWS = "O 0 0 0.117\nH 0 0.757 -0.469\nH 0 -0.757 -0.469\n"


@pytest.mark.parametrize(
    "text,atoms,note",
    [
        ("3\nwater\n" + _WATER_ROWS, 3, ""),
        ("3\n" + _WATER_ROWS, 3, ""),
        ("3\n" + _WATER_ROWS + "\n\n", 3, ""),
        ("8\nwater\n" + _WATER_ROWS, 3, " (file declares 8 atoms, 3 read)"),
        (
            "2\nwater\n" + _WATER_ROWS,
            2,
            " (file declares 2 atoms but lists 3; 2 read)",
        ),
        (("3\nstep\n" + _WATER_ROWS) * 3, 3, " (frame 1 of 3)"),
        (("3\nstep\n" + _WATER_ROWS + "\n") * 2, 3, " (frame 1 of 2)"),
    ],
)
def test_load_xyz_says_which_rows_it_read(mock_parser_host, text, atoms, note):
    """A missing title line loses no atom; other rows not read are named."""
    parser = DummyParserExt(mock_parser_host)
    parser.settings["skip_chemistry_checks"] = True
    mol = parser.load_xyz_block(text)
    assert mol.GetNumAtoms() == atoms
    assert mol.GetAtomWithIdx(0).GetSymbol() == "O"
    assert parser._xyz_load_note(mol) == note


def test_load_xyz_failure_dialog_gives_the_reason(mock_parser_host, tmp_path):
    """The line that cannot be read is named in the final message."""
    parser = DummyParserExt(mock_parser_host)
    path = tmp_path / "bad.xyz"
    path.write_text("# note\n3\nwater\nO 0 0 0\nH 0 abc 1\nH 0 0 1\n")
    parser._report_load_error = MagicMock()
    parser.load_xyz_for_3d_viewing(str(path))
    message = parser._report_load_error.call_args[0][1]
    assert message == "XYZ Load failed: Invalid atom data at line 5"

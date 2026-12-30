"""Unit tests for EditActionsManager 2D edit operations."""

import os
import sys
import pytest
import numpy as np
from PySide6.QtWidgets import QDialog
from PySide6.QtCore import QPointF, Qt
from PySide6.QtTest import QTest
from unittest.mock import MagicMock, call, patch

from moleditpy.ui.edit_actions_logic import EditActionsManager
from moleditpy.ui.atom_item import AtomItem
from moleditpy.ui.bond_item import BondItem
from rdkit import Chem

# Ensure local moleditpy is discoverable
_workspace_src = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "..", "moleditpy", "src")
)
if os.path.isdir(_workspace_src) and _workspace_src not in sys.path:
    sys.path.insert(0, _workspace_src)


class DummyEditActions(EditActionsManager):
    def __init__(self, host):
        super().__init__(host)
        self._host = host
        self.data = host.state_manager.data
        self.scene = host.init_manager.scene
        self.view_2d = host.init_manager.view_2d
        self.edit_actions_manager.undo_stack = MagicMock()
        self.is_xyz_derived = False
        self.main_window_edit_actions = self
        self.ih_update_counter = 0

    def __getattr__(self, name):
        return getattr(self._host, name)

    def statusBar(self):
        return self._host.statusBar()

    def update_window_title(self):
        pass

    def clear_2d_editor(self, push_to_undo=True):
        pass

    def update_edit_menu_actions(self):
        pass

    def create_atom_id_mapping(self):
        return {}

    def push_undo_state(self):
        pass


def test_rotate_molecule_2d_basic(mock_parser_host):
    """Test 2D rotation of the entire molecule."""
    editor = DummyEditActions(mock_parser_host)
    aid1 = mock_parser_host.scene.create_atom("C", QPointF(0, 0))
    aid2 = mock_parser_host.scene.create_atom("C", QPointF(10, 0))
    a1 = mock_parser_host.scene.atom_items[aid1]
    a2 = mock_parser_host.scene.atom_items[aid2]

    editor.scene.selectedItems.return_value = []

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe",
        return_value=False,
    ):
        editor.rotate_molecule_2d(180)

    assert a1.setPos.called
    assert a2.setPos.called


def test_resolve_overlapping_groups_basic(mock_parser_host):
    """Test overlapping group resolution."""
    editor = DummyEditActions(mock_parser_host)

    aid1 = mock_parser_host.scene.create_atom("C", QPointF(0, 0))
    a1 = mock_parser_host.scene.atom_items[aid1]

    aid2 = mock_parser_host.scene.create_atom(
        "O", QPointF(0, 0.1)
    )  # Within 0.5 threshold
    a2 = mock_parser_host.scene.atom_items[aid2]

    editor.scene.items.return_value = [a1, a2]

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe",
        return_value=False,
    ):
        editor.resolve_overlapping_groups()

    assert a2.setPos.called


def test_update_implicit_hydrogens_main_logic(mock_parser_host):
    """Test calculation of implicit hydrogens for display."""
    editor = DummyEditActions(mock_parser_host)
    aid = mock_parser_host.scene.create_atom("C", QPointF(0, 0))
    a_item = mock_parser_host.scene.atom_items[aid]
    # Ensure item.scene() returns something so it's not skipped
    a_item.scene.return_value = MagicMock()

    from rdkit import Chem

    mol = Chem.MolFromSmiles("C")
    for atom in mol.GetAtoms():
        atom.SetIntProp("_original_atom_id", aid)

    # Mock QTimer.singleShot to call the function immediately
    def mock_single_shot(ms, func):
        func()

    with patch.object(editor.data, "to_rdkit_mol", return_value=mol):
        with patch("PySide6.QtCore.QTimer.singleShot", side_effect=mock_single_shot):
            editor.update_implicit_hydrogens()

    assert a_item.implicit_h_count == 4


def test_clipboard_copy_serialization(mock_parser_host):
    """Test copy selection MimeData generation."""
    editor = DummyEditActions(mock_parser_host)

    aid = mock_parser_host.scene.create_atom("C", QPointF(0, 0))
    a_item = mock_parser_host.scene.atom_items[aid]
    editor.scene.selectedItems.return_value = [a_item]

    mock_clipboard = MagicMock()
    with patch("PySide6.QtWidgets.QApplication.clipboard", return_value=mock_clipboard):
        editor.copy_selection()
        assert mock_clipboard.setMimeData.called


# =============================================================================
# Extended tests (merged from test_edit_actions_extended.py)
# =============================================================================


class DummyHost:
    def __init__(self):
        """Build a host stub with the attributes the edit actions read."""
        self.statusBar_mock = MagicMock()
        self.settings = {}
        self.is_xyz_derived = False
        self.chem_check_tried = False
        self.chem_check_failed = False
        self.initialization_complete = True
        self._is_restoring_state = False

        self.init_manager = MagicMock()
        self.init_manager.settings = self.settings
        self.state_manager = MagicMock()
        self.ui_manager = MagicMock()
        self.view_3d_manager = MagicMock()
        self.edit_3d_manager = MagicMock()
        self.plugin_manager = MagicMock()
        self.edit_actions_manager = None
        self.compute_manager = MagicMock()

        self.init_manager.scene = MagicMock()
        self.state_manager.data = MagicMock()
        self.init_manager.scene.data = self.state_manager.data
        self.init_manager.view_2d = MagicMock()
        self.view_3d_manager.plotter = MagicMock()

        self.init_manager.scene.atom_items = {}
        self.init_manager.scene.bond_items = {}

        self.init_manager.cut_action = MagicMock()
        self.init_manager.copy_action = MagicMock()
        self.init_manager.paste_action = MagicMock()
        self.init_manager.undo_action = MagicMock()
        self.init_manager.redo_action = MagicMock()
        self.init_manager.measurement_action = MagicMock()
        self.init_manager.edit_3d_action = MagicMock()
        self.init_manager.optimize_3d_button = MagicMock()

    def statusBar(self):
        return self.statusBar_mock

    def push_undo_state(self):
        pass

    def update_window_title(self):
        pass

    def check_unsaved_changes(self):
        return True

    def restore_ui_for_editing(self):
        pass

    def clear_3d_selection(self):
        pass

    def clear_2d_editor(self, push_to_undo=True):
        pass

    def reset_undo_stack(self):
        pass

    def reset_zoom(self):
        pass

    def update_atom_id_menu_text(self):
        pass

    def update_atom_id_menu_state(self):
        pass

    def toggle_measurement_mode(self, state):
        pass

    def toggle_3d_edit_mode(self, state):
        pass

    def _enable_3d_features(self, state):
        pass

    def clear_2d_measurement_labels(self):
        pass

    def update_2d_measurement_labels(self):
        pass

    def set_current_molecule(self, mol):
        self.view_3d_manager.current_mol = mol

    def clear_3d_view(self):
        self.view_3d_manager.current_mol = None

    def set_constraints_3d(self, constraints):
        self.edit_3d_manager.constraints_3d = constraints

    def get_constraints_3d(self):
        return self.edit_3d_manager.constraints_3d

    def set_has_unsaved_changes(self, value):
        self.state_manager.has_unsaved_changes = value

    def set_current_file_path(self, path):
        self.init_manager.current_file_path = path

    def get_current_file_path(self):
        return self.init_manager.current_file_path

    def set_molecule_data(self, data):
        self.state_manager.data = data
        if self.init_manager.scene:
            self.init_manager.scene.data = data

    def get_molecule_data(self):
        return self.state_manager.data

    def update_status_message(self, message, timeout=0):
        if timeout == 0:
            self.statusBar_mock.showMessage(message)
        else:
            self.statusBar_mock.showMessage(message, timeout)

    def get_settings(self):
        return self.init_manager.settings


class TestEditActionsExtended:
    @pytest.fixture
    def manager(self):
        host = DummyHost()
        mgr = EditActionsManager(host)
        host.edit_actions_manager = mgr

        if not hasattr(sys.modules[mgr.__module__], "CLIPBOARD_MIME_TYPE"):
            sys.modules[
                mgr.__module__
            ].CLIPBOARD_MIME_TYPE = "application/x-moleditpy-pme"

        return mgr

    def test_apply_chem_check_force_skip(self, manager):
        """force_skip=True bypasses the chemistry check without setting any flags."""
        mol = Chem.MolFromSmiles("C")
        manager.apply_chem_check_and_set_flags(mol, force_skip=True)
        assert manager.host.chem_check_tried is False
        assert manager.host.chem_check_failed is False

    def test_apply_chem_check_settings_skip(self, manager):
        """skip_chemistry_checks=True in settings prevents the check from running."""
        manager.host.init_manager.settings["skip_chemistry_checks"] = True
        mol = Chem.MolFromSmiles("C")
        manager.apply_chem_check_and_set_flags(mol)
        assert manager.host.chem_check_tried is False
        assert manager.host.chem_check_failed is False

    def test_apply_chem_check_success(self, manager):
        """A valid molecule sets chem_check_tried=True and chem_check_failed=False."""
        manager.host.init_manager.settings["skip_chemistry_checks"] = False
        mol = Chem.MolFromSmiles("C")
        manager.apply_chem_check_and_set_flags(mol)
        assert manager.host.chem_check_tried is True
        assert manager.host.chem_check_failed is False

    def test_apply_chem_check_failure(self, manager):
        """A sanitization error sets chem_check_failed=True and disables the 3D optimize button."""
        manager.host.init_manager.settings["skip_chemistry_checks"] = False
        mol = Chem.MolFromSmiles("C")
        with patch(
            "rdkit.Chem.SanitizeMol", side_effect=ValueError("Invalid molecule")
        ):
            manager.apply_chem_check_and_set_flags(mol, source_desc="Test")

        assert manager.host.chem_check_tried is True
        assert manager.host.chem_check_failed is True
        assert manager.host.init_manager.optimize_3d_button.setEnabled.called
        manager.host.init_manager.optimize_3d_button.setEnabled.assert_called_with(
            False
        )

    def test_clear_xyz_flags_with_mol_arg(self, manager):
        """_clear_xyz_flags removes XYZ-specific props and clears is_xyz_derived."""
        mol = Chem.MolFromSmiles("C")
        mol.SetProp("_xyz_skip_checks", "1")
        mol._xyz_skip_checks = True
        mol.xyz_atom_data = {}
        manager.host.is_xyz_derived = True
        manager.host.chem_check_failed = False

        manager._clear_xyz_flags(mol)

        assert not mol.HasProp("_xyz_skip_checks")
        assert not hasattr(mol, "_xyz_skip_checks")
        assert not hasattr(mol, "xyz_atom_data")
        assert manager.host.is_xyz_derived is False
        manager.host.init_manager.optimize_3d_button.setEnabled.assert_called_with(True)

    def test_update_edit_menu_actions(self, manager):
        """update_edit_menu_actions enables cut/copy/paste when items are selected."""
        manager.host.init_manager.scene.selectedItems.return_value = [MagicMock()]

        mock_clipboard = MagicMock()
        mock_mime = MagicMock()
        mock_mime.hasFormat.return_value = True
        mock_clipboard.mimeData.return_value = mock_mime

        with patch(
            "PySide6.QtWidgets.QApplication.clipboard", return_value=mock_clipboard
        ):
            manager.update_edit_menu_actions()

        manager.host.init_manager.cut_action.setEnabled.assert_called_with(True)
        manager.host.init_manager.copy_action.setEnabled.assert_called_with(True)
        manager.host.init_manager.paste_action.setEnabled.assert_called_with(True)

    def test_open_rotate_2d_dialog(self, manager):
        """open_rotate_2d_dialog calls rotate_molecule_2d with the user's chosen angle."""
        manager.rotate_molecule_2d = MagicMock()
        mock_dialog = MagicMock()
        mock_dialog.exec.return_value = QDialog.DialogCode.Accepted
        mock_dialog.get_angle.return_value = 45.0

        with patch(
            "moleditpy.ui.edit_actions_logic.Rotate2DDialog", return_value=mock_dialog
        ):
            manager.open_rotate_2d_dialog()

        manager.rotate_molecule_2d.assert_called_with(45.0)
        assert manager.last_rotation_angle == 45.0

    def test_rotate_molecule_2d_full(self, manager):
        """rotate_molecule_2d updates atom positions and stores them in molecule data."""
        manager.host.init_manager.scene.selectedItems.return_value = []
        atom1 = MagicMock(spec=AtomItem)
        atom1.atom_id = 1
        atom1.pos.return_value = QPointF(0, 0)
        manager.host.state_manager.data.atoms = {
            1: {"symbol": "C", "pos": QPointF(0, 0)}
        }
        manager.host.init_manager.scene.atom_items = {1: atom1}

        with patch(
            "moleditpy.core.mol_geometry.rotate_2d_points", return_value={1: (10, 10)}
        ):
            with patch(
                "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
            ):
                manager.rotate_molecule_2d(90.0)

        atom1.setPos.assert_called()
        manager.host.state_manager.data.set_atom_pos.assert_called()

    def test_select_all(self, manager):
        """select_all selects every AtomItem and BondItem in the scene."""
        atom = MagicMock(spec=AtomItem)
        bond = MagicMock(spec=BondItem)
        manager.host.init_manager.scene.items.return_value = [atom, bond, MagicMock()]

        manager.select_all()

        atom.setSelected.assert_called_with(True)
        bond.setSelected.assert_called_with(True)

    def test_clear_all(self, manager):
        """clear_all(skip_check=True) returns True and shows the cleared status message."""
        manager.host.edit_3d_manager.measurement_mode = True
        manager.host.edit_3d_manager.is_3d_edit_mode = True

        result = manager.clear_all(skip_check=True)

        assert result is True
        manager.host.statusBar().showMessage.assert_called_with("Cleared all data.")

    def test_clear_all_restores_launch_zoom(self, manager):
        """clear_all resets the 2D view to the default zoom, not the identity transform.

        resetTransform() left the view at 100% while a freshly launched app
        starts at 75%, so Clear All used to come back zoomed in.
        """
        manager.clear_all(skip_check=True)

        manager.host.view_3d_manager.reset_zoom.assert_called_once()
        manager.host.init_manager.view_2d.resetTransform.assert_not_called()

    def test_cut_selection(self, manager):
        """cut_selection copies then deletes the selected items."""
        manager.copy_selection = MagicMock()
        item = MagicMock()
        manager.host.init_manager.scene.selectedItems.return_value = [item]
        manager.host.init_manager.scene.delete_items.return_value = True

        manager.cut_selection()

        manager.copy_selection.assert_called()
        manager.host.init_manager.scene.delete_items.assert_called()
        manager.host.statusBar().showMessage.assert_called_with("Cut selection.", 2000)

    def test_cut_selection_no_selection(self, manager):
        """cut_selection is a no-op when nothing is selected."""
        manager.copy_selection = MagicMock()
        manager.host.init_manager.scene.selectedItems.return_value = []

        manager.cut_selection()

        manager.copy_selection.assert_not_called()

    def test_adjust_molecule_positions_no_collision(self, manager):
        """Fragments already far apart are not moved by collision avoidance."""
        mol = Chem.MolFromSmiles("C.C")
        from rdkit.Chem import AllChem

        AllChem.EmbedMultipleConfs(mol, numConfs=1)
        conf = mol.GetConformer()

        conf.SetAtomPosition(0, (0.0, 0.0, 0.0))
        conf.SetAtomPosition(1, (10.0, 0.0, 0.0))

        frags = [[0], [1]]
        pos0_before = list(conf.GetAtomPosition(0))
        pos1_before = list(conf.GetAtomPosition(1))

        manager.adjust_molecule_positions_to_avoid_collisions(mol, frags)

        assert list(conf.GetAtomPosition(0)) == pos0_before
        assert list(conf.GetAtomPosition(1)) == pos1_before

    def test_adjust_molecule_positions_with_collision(self, manager):
        """Colliding fragments are separated by collision avoidance."""
        mol = Chem.MolFromSmiles("C.C")
        from rdkit.Chem import AllChem

        AllChem.EmbedMultipleConfs(mol, numConfs=1)
        conf = mol.GetConformer()

        conf.SetAtomPosition(0, (0.0, 0.0, 0.0))
        conf.SetAtomPosition(1, (0.5, 0.0, 0.0))

        frags = [[0], [1]]
        pos0_before = np.array(list(conf.GetAtomPosition(0)))
        pos1_before = np.array(list(conf.GetAtomPosition(1)))

        manager.adjust_molecule_positions_to_avoid_collisions(mol, frags)

        pos0_after = np.array(list(conf.GetAtomPosition(0)))
        pos1_after = np.array(list(conf.GetAtomPosition(1)))

        assert not np.array_equal(pos0_before, pos0_after)
        assert not np.array_equal(pos1_before, pos1_after)
        assert np.linalg.norm(pos0_after - pos1_after) > np.linalg.norm(
            pos0_before - pos1_before
        )

    def test_adjust_molecule_positions_single_fragment(self, manager):
        """A single fragment is not moved by collision avoidance."""
        mol = Chem.MolFromSmiles("C")
        from rdkit.Chem import AllChem

        AllChem.EmbedMolecule(mol)
        conf = mol.GetConformer()

        frags = [[0]]
        pos_before = list(conf.GetAtomPosition(0))

        manager.adjust_molecule_positions_to_avoid_collisions(mol, frags)

        assert list(conf.GetAtomPosition(0)) == pos_before

    def test_apply_chem_check_missing_button(self, manager):
        """apply_chem_check_and_set_flags does not raise when optimize_3d_button is absent."""
        del manager.host.init_manager.optimize_3d_button
        manager.host.init_manager.settings["skip_chemistry_checks"] = False
        mol = Chem.MolFromSmiles("C")

        with patch("rdkit.Chem.SanitizeMol", side_effect=ValueError("Invalid module")):
            manager.apply_chem_check_and_set_flags(mol)

    def test_clear_xyz_flags_current_mol(self, manager):
        """_clear_xyz_flags(mol=None) uses the current_mol from the view manager."""
        mol = Chem.MolFromSmiles("C")
        mol.SetProp("_xyz_skip_checks", "1")
        manager.host.view_3d_manager.current_mol = mol
        manager.host.is_xyz_derived = True

        manager._clear_xyz_flags(mol=None)

        assert not mol.HasProp("_xyz_skip_checks")
        assert manager.host.is_xyz_derived is False

    def test_clear_xyz_flags_missing_zoom(self, manager):
        """_clear_xyz_flags does not raise when reset_zoom is absent."""
        del manager.host.view_3d_manager.reset_zoom

        mol = Chem.MolFromSmiles("C")
        manager._clear_xyz_flags(mol)


def test_push_undo_state_caps_stack_depth(monkeypatch):
    """The undo stack drops its oldest entries beyond UNDO_STACK_MAX_DEPTH."""
    from moleditpy.utils.constants import UNDO_STACK_MAX_DEPTH

    host = MagicMock()
    host.is_restoring_state = False
    host.view_3d_manager.current_mol = None
    host.state_manager.data.atoms = {}
    host.state_manager.data.bonds = {}

    mgr = EditActionsManager(host)
    monkeypatch.setattr(mgr, "update_implicit_hydrogens", lambda: None)
    monkeypatch.setattr(mgr, "update_undo_redo_actions", lambda: None)

    for i in range(UNDO_STACK_MAX_DEPTH + 25):
        host.state_manager.data.next_atom_id = i
        host.state_manager.get_current_state.return_value = {
            "atoms": {},
            "bonds": {},
            "_next_atom_id": i,
        }
        mgr.push_undo_state()

    assert len(mgr.undo_stack) == UNDO_STACK_MAX_DEPTH
    # Newest state kept, oldest dropped
    assert mgr.undo_stack[-1]["_next_atom_id"] == UNDO_STACK_MAX_DEPTH + 24
    assert mgr.undo_stack[0]["_next_atom_id"] == 25


def test_push_undo_state_detects_constraint_change(monkeypatch):
    """Two states identical except for constraints_3d must both be pushed.

    Regression: the dedup comparison ignored constraints_3d, so a
    constraints-only edit (e.g. added in the Constrained Optimization
    dialog and saved on close) was silently deduplicated away.
    """
    host = MagicMock()
    host.is_restoring_state = False
    host.view_3d_manager.current_mol = None
    host.state_manager.data.atoms = {}
    host.state_manager.data.bonds = {}
    host.state_manager.data.next_atom_id = 0
    host.edit_3d_manager.constraints_3d = []
    host.compute_manager.last_successful_optimization_method = None

    mgr = EditActionsManager(host)
    monkeypatch.setattr(mgr, "update_implicit_hydrogens", lambda: None)
    monkeypatch.setattr(mgr, "update_undo_redo_actions", lambda: None)

    def _state():
        return {
            "atoms": {},
            "bonds": {},
            "_next_atom_id": 0,
            "constraints_3d": [list(c) for c in host.edit_3d_manager.constraints_3d],
        }

    host.state_manager.get_current_state.side_effect = _state

    mgr.push_undo_state()
    assert len(mgr.undo_stack) == 1

    # Identical state: deduplicated
    mgr.push_undo_state()
    assert len(mgr.undo_stack) == 1

    # Same atoms/bonds, new constraint: must create a new entry
    host.edit_3d_manager.constraints_3d = [["Distance", [0, 1], 1.54, 1.0e5]]
    mgr.push_undo_state()
    assert len(mgr.undo_stack) == 2


def test_push_undo_state_detects_optimization_method_change(monkeypatch):
    """An optimization that leaves the coordinates as they were still changes
    the recorded method, which the project saves: it must be a new entry."""
    host = MagicMock()
    host.is_restoring_state = False
    host.view_3d_manager.current_mol = None
    host.state_manager.data.atoms = {}
    host.state_manager.data.bonds = {}
    host.state_manager.data.next_atom_id = 0
    host.edit_3d_manager.constraints_3d = []
    host.compute_manager.last_successful_optimization_method = None

    mgr = EditActionsManager(host)
    monkeypatch.setattr(mgr, "update_implicit_hydrogens", lambda: None)
    monkeypatch.setattr(mgr, "update_undo_redo_actions", lambda: None)

    def _state():
        return {
            "atoms": {},
            "bonds": {},
            "_next_atom_id": 0,
            "constraints_3d": [],
            "last_successful_optimization_method": (
                host.compute_manager.last_successful_optimization_method
            ),
        }

    host.state_manager.get_current_state.side_effect = _state

    mgr.push_undo_state()
    mgr.push_undo_state()
    assert len(mgr.undo_stack) == 1

    host.compute_manager.last_successful_optimization_method = "MMFF94s (RDKit)"
    mgr.push_undo_state()
    assert len(mgr.undo_stack) == 2
    assert mgr.undo_stack[-1]["last_successful_optimization_method"] == (
        "MMFF94s (RDKit)"
    )


# ---------------------------------------------------------------------------
# Rotate2DDialog
# ---------------------------------------------------------------------------

import json as _json

from PySide6.QtCore import QByteArray

from moleditpy.ui.edit_actions_logic import Rotate2DDialog, EditActionsManager
from moleditpy.utils.constants import CLIPBOARD_MIME_TYPE


class TestRotate2DDialog:
    def test_initial_angle_and_get_angle(self, app):
        dlg = Rotate2DDialog(initial_angle=45)
        assert dlg.get_angle() == 45
        dlg.destroy()

    def test_spin_updates_slider(self, app):
        dlg = Rotate2DDialog()
        dlg.angle_spin.setValue(90)
        assert dlg.slider.value() == 90
        dlg.destroy()

    def test_slider_updates_spin(self, app):
        dlg = Rotate2DDialog()
        dlg.slider.setValue(-120)
        assert dlg.get_angle() == -120
        dlg.destroy()

    @pytest.mark.parametrize("old", [0, 300, 22.5])
    @pytest.mark.parametrize("typed", ["30", "22.5", "-45", "1234.125"])
    def test_typing_replaces_the_old_angle(self, qtbot, old, typed):
        """30 typed next to the old 0 turned by 300; with 300 nothing went in."""
        dlg = Rotate2DDialog(initial_angle=old)
        qtbot.addWidget(dlg)
        dlg.show()
        dlg.angle_spin.setFocus()
        QTest.keyClicks(dlg.angle_spin, typed)
        assert dlg.get_angle() == float(typed)
        assert dlg.angle_spin.text() == typed

    def test_a_digit_next_to_the_old_angle_is_accepted(self, qtbot):
        """The three digits of 360 left no room, so keys seemed to do nothing."""
        dlg = Rotate2DDialog(initial_angle=300)
        qtbot.addWidget(dlg)
        dlg.show()
        QTest.keyClick(dlg.angle_spin, Qt.Key.Key_End)
        QTest.keyClicks(dlg.angle_spin, "45")
        assert dlg.angle_spin.text() == "30045"

    def test_the_slider_leaves_the_typed_angle_alone(self, app):
        dlg = Rotate2DDialog()
        dlg.angle_spin.setValue(500.25)
        assert (dlg.get_angle(), dlg.slider.value()) == (500.25, 360)
        dlg.angle_spin.setValue(-22.5)
        assert (dlg.get_angle(), dlg.slider.value()) == (-22.5, -22)
        dlg.destroy()


# ---------------------------------------------------------------------------
# Undo / redo stack transitions
# ---------------------------------------------------------------------------


class TestUndoRedo:
    def _manager(self, host):
        mgr = EditActionsManager(host)
        return mgr

    def test_undo_restores_previous_state(self, mock_parser_host):
        mgr = self._manager(mock_parser_host)
        mgr.undo_stack = ["state_1", "state_2"]
        mgr.redo_stack = []
        mock_parser_host.view_3d_manager.current_mol = None

        mgr.undo()

        mock_parser_host.state_manager.set_state_from_data.assert_called_once_with(
            "state_1"
        )
        assert mgr.undo_stack == ["state_1"]
        assert mgr.redo_stack == ["state_2"]
        assert mock_parser_host.is_restoring_state is False
        mock_parser_host.ui_manager.enable_3d_edit_actions.assert_called_with(False)
        mock_parser_host.init_manager.view_2d.setFocus.assert_called()

    def test_undo_with_single_state_is_noop(self, mock_parser_host):
        mgr = self._manager(mock_parser_host)
        mgr.undo_stack = ["only_state"]
        mgr.redo_stack = []

        mgr.undo()

        mock_parser_host.state_manager.set_state_from_data.assert_not_called()
        assert mgr.undo_stack == ["only_state"]

    def test_redo_reapplies_undone_state(self, mock_parser_host):
        mgr = self._manager(mock_parser_host)
        mgr.undo_stack = ["state_1"]
        mgr.redo_stack = ["state_2"]
        mol = MagicMock()
        mol.GetNumAtoms.return_value = 3
        mock_parser_host.view_3d_manager.current_mol = mol

        mgr.redo()

        mock_parser_host.state_manager.set_state_from_data.assert_called_once_with(
            "state_2"
        )
        assert mgr.undo_stack == ["state_1", "state_2"]
        assert mgr.redo_stack == []
        mock_parser_host.ui_manager.enable_3d_edit_actions.assert_called_with(True)

    def test_redo_with_empty_stack_is_noop(self, mock_parser_host):
        mgr = self._manager(mock_parser_host)
        mgr.undo_stack = ["state_1"]
        mgr.redo_stack = []
        mgr.redo()
        mock_parser_host.state_manager.set_state_from_data.assert_not_called()

    def test_update_undo_redo_actions_enables_by_stack_depth(self, mock_parser_host):
        mgr = self._manager(mock_parser_host)
        mgr.undo_stack = ["a", "b"]
        mgr.redo_stack = []
        mgr.update_undo_redo_actions()
        mock_parser_host.init_manager.undo_action.setEnabled.assert_called_with(True)
        mock_parser_host.init_manager.redo_action.setEnabled.assert_called_with(False)


# ---------------------------------------------------------------------------
# paste_from_clipboard
# ---------------------------------------------------------------------------


class _FakeMime:
    def __init__(self, payload=None, has_format=True):
        self._payload = payload
        self._has_format = has_format

    def hasFormat(self, fmt):
        return self._has_format and fmt == CLIPBOARD_MIME_TYPE

    def data(self, fmt):
        return QByteArray(self._payload)


class _FakeClipboard:
    def __init__(self, mime):
        self._mime = mime

    def mimeData(self):
        return self._mime


def _paste_with(mock_parser_host, mime):
    editor = DummyEditActions(mock_parser_host)
    mock_parser_host.init_manager.view_2d.mapToScene.return_value = QPointF(0, 0)
    with patch(
        "moleditpy.ui.edit_actions_logic.QApplication.clipboard",
        return_value=_FakeClipboard(mime),
    ):
        editor.paste_from_clipboard()
    return editor


def test_paste_fragment_recreates_atoms_and_bonds(mock_parser_host):
    payload = _json.dumps(
        {
            "atoms": [
                {"symbol": "C", "rel_pos": [0.0, 0.0]},
                {"symbol": "O", "rel_pos": [50.0, 0.0], "charge": -1},
            ],
            "bonds": [{"idx1": 0, "idx2": 1, "order": 2, "stereo": 0}],
        }
    ).encode("utf-8")

    editor = _paste_with(mock_parser_host, _FakeMime(payload))

    assert len(editor.data.atoms) == 2
    assert len(editor.data.bonds) == 1
    create_bond = mock_parser_host.init_manager.scene.create_bond
    assert create_bond.call_args.kwargs["bond_order"] == 2
    mock_parser_host.edit_actions_manager.push_undo_state.assert_called_once()
    assert any(
        "Pasted 2 atoms and 1 bonds." in str(c.args[0])
        for c in mock_parser_host.statusBar().showMessage.call_args_list
    )
    mock_parser_host.ui_manager.activate_select_mode.assert_called_once()


def test_paste_keeps_rs_labels(mock_parser_host):
    """A pasted atom gets the R/S label it was copied with."""
    payload = _json.dumps(
        {
            "atoms": [
                {"symbol": "C", "rel_pos": [0.0, 0.0], "rs": "S"},
                {"symbol": "O", "rel_pos": [50.0, 0.0]},
            ],
            "bonds": [],
        }
    ).encode("utf-8")
    scene = mock_parser_host.init_manager.scene
    _paste_with(mock_parser_host, _FakeMime(payload))
    assert scene.set_atom_rs_label.call_count == 1
    assert scene.set_atom_rs_label.call_args.args[1] == "S"


def test_paste_rejects_bad_rs_label(mock_parser_host):
    """Clipboard data with an R/S label other than R or S is rejected."""
    payload = _json.dumps(
        {"atoms": [{"symbol": "C", "rel_pos": [0.0, 0.0], "rs": "Q"}], "bonds": []}
    ).encode("utf-8")
    editor = _paste_with(mock_parser_host, _FakeMime(payload))
    assert len(editor.data.atoms) == 0


def test_paste_invalid_json_reports_error(mock_parser_host):
    editor = _paste_with(mock_parser_host, _FakeMime(b"{broken"))
    assert len(editor.data.atoms) == 0
    assert any(
        "Invalid clipboard data format" in str(c.args[0])
        for c in mock_parser_host.statusBar().showMessage.call_args_list
    )


@pytest.mark.parametrize(
    "payload",
    [
        {"atoms": [{"symbol": "C", "rel_pos": [0.0, 0.0]}]},  # no "bonds"
        {
            "atoms": [
                {"symbol": "C", "rel_pos": [0.0, 0.0]},
                {"symbol": "O"},
            ],
            "bonds": [],
        },  # missing atom field
        {
            "atoms": [{"symbol": "C", "rel_pos": [0.0, 0.0]}],
            "bonds": [{"idx1": 0}],
        },  # missing bond field
        {
            "atoms": [{"symbol": "C", "rel_pos": [0.0, 0.0]}],
            "bonds": [{"idx1": 0, "idx2": 1}],
        },  # index out of range
        [1, 2],  # not an object
        {"atoms": {}, "bonds": []},  # atoms not a list
        {"atoms": [1], "bonds": []},  # atom not an object
        {"atoms": [{"symbol": "", "rel_pos": [0, 0]}], "bonds": []},  # no symbol
        {"atoms": [{"symbol": "C", "rel_pos": [0, 0, 0]}], "bonds": []},
        {"atoms": [{"symbol": "C", "rel_pos": [float("inf"), 0]}], "bonds": []},
        {"atoms": [{"symbol": "C", "rel_pos": [0, 0], "charge": "1"}], "bonds": []},
        {"atoms": [{"symbol": "C", "rel_pos": [0, 0]}], "bonds": [1]},
        {
            "atoms": [
                {"symbol": "C", "rel_pos": [0, 0]},
                {"symbol": "C", "rel_pos": [1, 0]},
            ],
            "bonds": [{"idx1": 0, "idx2": 1, "order": 5}],
        },  # impossible bond order
    ],
)
def test_paste_malformed_fragment_reports_error(mock_parser_host, payload):
    """Valid JSON with a broken fragment is reported, not raised."""
    _paste_with(mock_parser_host, _FakeMime(_json.dumps(payload).encode("utf-8")))
    assert any(
        "Error during paste operation." in str(c.args[0])
        for c in mock_parser_host.statusBar().showMessage.call_args_list
    )
    assert len(mock_parser_host.state_manager.data.atoms) == 0
    assert len(mock_parser_host.state_manager.data.bonds) == 0
    mock_parser_host.init_manager.scene.create_atom.assert_not_called()
    mock_parser_host.edit_actions_manager.push_undo_state.assert_not_called()


def test_paste_foreign_clipboard_format_ignored(mock_parser_host):
    editor = _paste_with(mock_parser_host, _FakeMime(b"", has_format=False))
    assert len(editor.data.atoms) == 0
    mock_parser_host.edit_actions_manager.push_undo_state.assert_not_called()


# ---------------------------------------------------------------------------
# Hydrogen counts and chemistry problems
# ---------------------------------------------------------------------------


def test_compute_h_counts_none_mol_resets_to_zero(mock_parser_host):
    editor = DummyEditActions(mock_parser_host)
    editor.data.add_atom("C", QPointF(0, 0))
    editor.data.add_atom("O", QPointF(50, 0))
    counts = editor._compute_h_counts(None)
    assert set(counts.values()) == {0}
    assert set(counts.keys()) == set(editor.data.atoms.keys())


def test_compute_h_counts_maps_original_ids(mock_parser_host):
    editor = DummyEditActions(mock_parser_host)
    mol = Chem.MolFromSmiles("CO")
    mol.GetAtomWithIdx(0).SetIntProp("_original_atom_id", 11)
    mol.GetAtomWithIdx(1).SetIntProp("_original_atom_id", 22)
    counts = editor._compute_h_counts(mol)
    assert counts == {11: 3, 22: 1}  # methanol: CH3-OH


def test_detect_chemistry_problems_flags_overbonded_atom(mock_parser_host):
    editor = DummyEditActions(mock_parser_host)
    mol = Chem.MolFromSmiles("C(C)(C)(C)(C)C", sanitize=False)  # 5-bonded carbon
    mol.UpdatePropertyCache(strict=False)
    mol.GetAtomWithIdx(0).SetIntProp("_original_atom_id", 7)
    problems = editor._detect_chemistry_problems(mol)
    assert problems == {7: True}


def test_detect_chemistry_problems_clean_mol_empty(mock_parser_host):
    editor = DummyEditActions(mock_parser_host)
    mol = Chem.MolFromSmiles("CCO")
    problems = editor._detect_chemistry_problems(mol)
    assert problems == {}


# ---------------------------------------------------------------------------
# add_hydrogen_atoms
# ---------------------------------------------------------------------------


def _status_texts(mock_parser_host):
    return [
        str(c.args[0]) for c in mock_parser_host.statusBar().showMessage.call_args_list
    ]


def test_add_hydrogen_atoms_lone_carbon_adds_four(mock_parser_host):
    """A lone carbon gains its four implicit hydrogens as new H atoms + bonds."""
    editor = DummyEditActions(mock_parser_host)
    editor.scene.create_atom("C", QPointF(0, 0))

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor.add_hydrogen_atoms()

    symbols = [a["symbol"] for a in editor.data.atoms.values()]
    assert symbols.count("H") == 4
    assert editor.scene.create_bond.call_count == 4
    mock_parser_host.edit_actions_manager.push_undo_state.assert_called_once()
    assert any("Added 4 hydrogen atoms." in t for t in _status_texts(mock_parser_host))


def test_add_hydrogen_atoms_uses_neighbor_angles(mock_parser_host):
    """Both carbons of ethane get their three implicit hydrogens (neighbor-gap path)."""
    editor = DummyEditActions(mock_parser_host)
    a1 = editor.scene.create_atom("C", QPointF(0, 0))
    a2 = editor.scene.create_atom("C", QPointF(75, 0))
    editor.scene.create_bond(editor.scene.atom_items[a1], editor.scene.atom_items[a2])

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor.add_hydrogen_atoms()

    symbols = [a["symbol"] for a in editor.data.atoms.values()]
    assert symbols.count("H") == 6
    assert any("Added 6 hydrogen atoms." in t for t in _status_texts(mock_parser_host))


def test_add_hydrogen_atoms_no_molecule(mock_parser_host):
    """With no atoms, to_rdkit_mol yields nothing and a status message is shown."""
    editor = DummyEditActions(mock_parser_host)

    editor.add_hydrogen_atoms()

    assert any(
        "No molecule available to compute hydrogens." in t
        for t in _status_texts(mock_parser_host)
    )
    mock_parser_host.edit_actions_manager.push_undo_state.assert_not_called()


def test_add_hydrogen_atoms_no_implicit_h(mock_parser_host):
    """A saturated O=O has no implicit hydrogens to add."""
    editor = DummyEditActions(mock_parser_host)
    o1 = editor.scene.create_atom("O", QPointF(0, 0))
    o2 = editor.scene.create_atom("O", QPointF(50, 0))
    editor.scene.create_bond(
        editor.scene.atom_items[o1], editor.scene.atom_items[o2], bond_order=2
    )

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor.add_hydrogen_atoms()

    assert [a["symbol"] for a in editor.data.atoms.values()].count("H") == 0
    assert any(
        "No implicit hydrogens found to add." in t
        for t in _status_texts(mock_parser_host)
    )
    mock_parser_host.edit_actions_manager.push_undo_state.assert_not_called()


# ---------------------------------------------------------------------------
# remove_hydrogen_atoms
# ---------------------------------------------------------------------------


def test_remove_hydrogen_atoms_deletes_and_counts(mock_parser_host):
    """Deleting hydrogens (via a real delete side-effect) reports the exact count."""
    editor = DummyEditActions(mock_parser_host)
    c = editor.scene.create_atom("C", QPointF(0, 0))
    h1 = editor.scene.create_atom("H", QPointF(75, 0))
    h2 = editor.scene.create_atom("H", QPointF(-75, 0))
    editor.scene.create_bond(editor.scene.atom_items[c], editor.scene.atom_items[h1])
    editor.scene.create_bond(editor.scene.atom_items[c], editor.scene.atom_items[h2])

    def fake_delete(items):
        for it in items:
            editor.data.atoms.pop(it.atom_id, None)
            editor.scene.atom_items.pop(it.atom_id, None)
        return True

    editor.scene.delete_items.side_effect = fake_delete

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor.remove_hydrogen_atoms()

    assert [a["symbol"] for a in editor.data.atoms.values()] == ["C"]
    assert any(
        "Removed 2 hydrogen atoms." in t for t in _status_texts(mock_parser_host)
    )
    mock_parser_host.edit_actions_manager.push_undo_state.assert_called_once()


def test_remove_hydrogen_atoms_none_present(mock_parser_host):
    """No hydrogen atoms present yields an informative no-op message."""
    editor = DummyEditActions(mock_parser_host)
    editor.scene.create_atom("C", QPointF(0, 0))
    editor.scene.create_atom("O", QPointF(50, 0))

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor.remove_hydrogen_atoms()

    assert any(
        "No hydrogen atoms found to remove." in t
        for t in _status_texts(mock_parser_host)
    )
    mock_parser_host.edit_actions_manager.push_undo_state.assert_not_called()


def test_remove_hydrogen_atoms_count_unknown(mock_parser_host):
    """delete_items succeeds but data is unchanged -> 'count unknown' branch."""
    editor = DummyEditActions(mock_parser_host)
    editor.scene.create_atom("H", QPointF(0, 0))
    editor.scene.delete_items.return_value = True

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor.remove_hydrogen_atoms()

    assert any(
        "Removed hydrogen atoms (count unknown)." in t
        for t in _status_texts(mock_parser_host)
    )


def test_remove_hydrogen_atoms_all_deletions_fail(mock_parser_host):
    """When every deletion attempt fails, the failure message is shown."""
    editor = DummyEditActions(mock_parser_host)
    editor.scene.create_atom("H", QPointF(0, 0))
    editor.scene.delete_items.return_value = False

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor.remove_hydrogen_atoms()

    assert any(
        "Failed to remove hydrogen atoms or none found." in t
        for t in _status_texts(mock_parser_host)
    )


# ---------------------------------------------------------------------------
# clean_up_2d_structure
# ---------------------------------------------------------------------------


def test_clean_up_2d_structure_success(mock_parser_host):
    """A valid molecule is re-laid-out: positions are updated and undo is pushed."""
    editor = DummyEditActions(mock_parser_host)
    a1 = editor.scene.create_atom("C", QPointF(0, 0))
    a2 = editor.scene.create_atom("C", QPointF(10, 0))
    editor.scene.create_bond(editor.scene.atom_items[a1], editor.scene.atom_items[a2])
    mock_parser_host.init_manager.view_2d.mapToScene.return_value = QPointF(0, 0)
    editor.scene.bond_items = {}

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor.clean_up_2d_structure()

    assert editor.scene.atom_items[a1].setPos.called
    assert any(
        "2D structure optimization successful." in t
        for t in _status_texts(mock_parser_host)
    )
    mock_parser_host.edit_actions_manager.push_undo_state.assert_called_once()
    mock_parser_host.init_manager.view_2d.setFocus.assert_called()


def test_clean_up_2d_structure_no_atoms(mock_parser_host):
    """Cleanup with an empty editor reports 'No atoms to optimize'."""
    editor = DummyEditActions(mock_parser_host)

    editor.clean_up_2d_structure()

    assert any(
        "Error: No atoms to optimize." in t for t in _status_texts(mock_parser_host)
    )
    editor.scene.clear_all_problem_flags.assert_called()


def test_clean_up_2d_structure_rdkit_conversion_fails(mock_parser_host):
    """An RDKit-unconvertible symbol routes to the chemistry-problem fallback."""
    editor = DummyEditActions(mock_parser_host)
    editor.scene.create_atom("Xx", QPointF(0, 0))

    editor.clean_up_2d_structure()

    mock_parser_host.compute_manager.check_chemistry_problems_fallback.assert_called_once()


def test_clean_up_2d_structure_no_positions(mock_parser_host):
    """When optimize_2d_coords yields nothing, the failure message is shown."""
    editor = DummyEditActions(mock_parser_host)
    editor.scene.create_atom("C", QPointF(0, 0))

    with patch("moleditpy.core.mol_geometry.optimize_2d_coords", return_value={}):
        editor.clean_up_2d_structure()

    assert any(
        "Optimization failed to generate coordinates." in t
        for t in _status_texts(mock_parser_host)
    )


@pytest.mark.parametrize("prefer_coordgen_setting", [True, False])
def test_clean_up_2d_structure_passes_prefer_coordgen_setting(
    mock_parser_host, prefer_coordgen_setting
):
    """The prefer_coordgen_2d setting is read from the scene and forwarded as a bool."""
    editor = DummyEditActions(mock_parser_host)
    a1 = editor.scene.create_atom("C", QPointF(0, 0))
    a2 = editor.scene.create_atom("C", QPointF(10, 0))
    editor.scene.create_bond(editor.scene.atom_items[a1], editor.scene.atom_items[a2])
    mock_parser_host.init_manager.view_2d.mapToScene.return_value = QPointF(0, 0)
    editor.scene.bond_items = {}
    editor.scene.get_setting.side_effect = lambda key, default=None: (
        prefer_coordgen_setting if key == "prefer_coordgen_2d" else default
    )

    with (
        patch("moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False),
        patch(
            "moleditpy.core.mol_geometry.optimize_2d_coords",
            return_value={a1: (0.0, 0.0), a2: (1.5, 0.0)},
        ) as mock_optimize,
    ):
        editor.clean_up_2d_structure()

    mock_optimize.assert_called_once()
    args, _ = mock_optimize.call_args
    assert args[1] is prefer_coordgen_setting
    editor.scene.get_setting.assert_any_call("prefer_coordgen_2d", False)


def test_clean_up_2d_structure_passes_cleanup_option_settings(mock_parser_host):
    """The four cleanup-option settings are read from the scene and forwarded as bools."""
    editor = DummyEditActions(mock_parser_host)
    a1 = editor.scene.create_atom("C", QPointF(0, 0))
    a2 = editor.scene.create_atom("C", QPointF(10, 0))
    editor.scene.create_bond(editor.scene.atom_items[a1], editor.scene.atom_items[a2])
    mock_parser_host.init_manager.view_2d.mapToScene.return_value = QPointF(0, 0)
    editor.scene.bond_items = {}

    settings = {
        "prefer_coordgen_2d": True,
        "cleanup_canonical_orientation_2d": True,
        "cleanup_use_ring_templates_2d": False,
        "cleanup_straighten_bonds_2d": True,
        "cleanup_avoid_clashes_2d": False,
    }
    editor.scene.get_setting.side_effect = lambda key, default=None: settings.get(
        key, default
    )

    with (
        patch("moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False),
        patch(
            "moleditpy.core.mol_geometry.optimize_2d_coords",
            return_value={a1: (0.0, 0.0), a2: (1.5, 0.0)},
        ) as mock_optimize,
    ):
        editor.clean_up_2d_structure()

    mock_optimize.assert_called_once()
    args, _ = mock_optimize.call_args
    assert args[1] is True  # prefer_coordgen
    assert args[2] is True  # canonical_orientation
    assert args[3] is False  # use_ring_templates
    assert args[4] is True  # straighten_bonds
    assert args[5] is False  # avoid_clashes
    editor.scene.get_setting.assert_any_call("prefer_coordgen_2d", False)
    editor.scene.get_setting.assert_any_call("cleanup_canonical_orientation_2d", True)
    editor.scene.get_setting.assert_any_call("cleanup_use_ring_templates_2d", False)
    editor.scene.get_setting.assert_any_call("cleanup_straighten_bonds_2d", False)
    editor.scene.get_setting.assert_any_call("cleanup_avoid_clashes_2d", False)


# ---------------------------------------------------------------------------
# _apply_ui_h_counts / update_implicit_hydrogens
# ---------------------------------------------------------------------------


def test_apply_ui_h_counts_updates_items(mock_parser_host):
    """Matching token: implicit-H count and problem flag are written and item.update() runs."""
    editor = DummyEditActions(mock_parser_host)
    aid = editor.scene.create_atom("C", QPointF(0, 0))
    item = editor.scene.atom_items[aid]
    item.implicit_h_count = 0
    item.has_problem = False
    mock_parser_host.ih_update_counter = 7

    with patch(
        "moleditpy.ui.edit_actions_logic.sip_isdeleted_safe", return_value=False
    ):
        editor._apply_ui_h_counts({aid: 3}, {aid: True}, 7)

    assert item.implicit_h_count == 3
    assert item.has_problem is True
    item.update.assert_called()


def test_apply_ui_h_counts_stale_token_bails(mock_parser_host):
    """A stale token aborts before touching any item."""
    editor = DummyEditActions(mock_parser_host)
    aid = editor.scene.create_atom("C", QPointF(0, 0))
    item = editor.scene.atom_items[aid]
    mock_parser_host.ih_update_counter = 10

    editor._apply_ui_h_counts({aid: 3}, {}, 9)

    item.update.assert_not_called()


def test_update_implicit_hydrogens_empty_is_noop(mock_parser_host):
    """With no atoms, update_implicit_hydrogens returns without scheduling work."""
    editor = DummyEditActions(mock_parser_host)

    with patch("PySide6.QtCore.QTimer.singleShot") as single_shot:
        editor.update_implicit_hydrogens()

    single_shot.assert_not_called()


@pytest.mark.parametrize("action", ["undo", "redo"])
def test_history_change_after_save_marks_document_dirty(mock_parser_host, action):
    """Changing history after saving must restore the unsaved-work warning."""
    host = mock_parser_host
    host.state_manager.has_unsaved_changes = False
    host.set_has_unsaved_changes.side_effect = lambda value: setattr(
        host.state_manager, "has_unsaved_changes", value
    )
    manager = EditActionsManager(host)
    manager.undo_stack = ["before", "saved"] if action == "undo" else ["saved"]
    manager.redo_stack = ["after"] if action == "redo" else []

    getattr(manager, action)()

    assert host.state_manager.has_unsaved_changes is True
    host.state_manager.update_window_title.assert_called_once()


@pytest.mark.parametrize("action", ["undo", "redo"])
def test_history_noop_preserves_saved_status(mock_parser_host, action):
    """Undo/redo with nothing to apply leaves the saved status untouched."""
    host = mock_parser_host
    manager = EditActionsManager(host)
    manager.undo_stack = ["saved"]
    manager.redo_stack = []

    getattr(manager, action)()

    host.set_has_unsaved_changes.assert_not_called()
    host.state_manager.update_window_title.assert_not_called()


@pytest.mark.parametrize("angle", [-360, -270, -181, 181, 270, 360])
@pytest.mark.parametrize("control", ["angle_spin", "slider"])
def test_rotation_controls_preserve_full_angle_range(app, angle, control):
    """Spin box and slider both accept angles across the full -360..360 range."""
    dialog = Rotate2DDialog()
    try:
        getattr(dialog, control).setValue(angle)
        assert dialog.get_angle() == angle
        assert dialog.slider.value() == angle
    finally:
        dialog.destroy()


@pytest.mark.parametrize("angle", [-360, -270, 270, 360])
def test_rotation_dialog_restores_large_initial_angle(app, angle):
    """An initial angle beyond +/-180 is restored unchanged in the dialog."""
    dialog = Rotate2DDialog(initial_angle=angle)
    try:
        assert dialog.get_angle() == angle
        assert dialog.slider.value() == angle
    finally:
        dialog.destroy()


@pytest.mark.parametrize("resume", [False, True])
def test_document_reset_ignores_previous_calculation_result(resume):
    """Results and errors from a calculation halted by a reset are discarded."""
    from moleditpy.ui.compute_logic import ComputeManager

    host = DummyHost()
    host.edit_3d_manager.measurement_mode = False
    host.edit_3d_manager.is_3d_edit_mode = False
    editor = EditActionsManager(host)
    host.edit_actions_manager = editor
    compute = ComputeManager(host)
    host.compute_manager = compute
    compute.active_worker_ids = {7}
    compute._conversion_run_ids = {7}
    compute._worker_atom_properties = {7: {0: 42}}
    compute._pending_plugin_opt = {7: ("PLUGIN", {})}
    assert editor.clear_all(skip_check=True)
    assert compute.active_worker_ids == set()
    assert 7 in compute.halt_ids
    assert compute._conversion_run_ids == set()
    assert compute._worker_atom_properties == {}
    assert compute._pending_plugin_opt == {}
    if resume:
        compute.active_worker_ids.add(8)
    with (
        patch.object(compute, "_remove_calculating_text") as remove_overlay,
        patch.object(compute, "_restore_button_ui") as restore_buttons,
        patch.object(host, "set_current_molecule") as set_mol,
    ):
        compute.on_calculation_finished((7, Chem.MolFromSmiles("C")))
        compute.on_calculation_error((7, "Halted"))
    set_mol.assert_not_called()
    remove_overlay.assert_not_called()
    restore_buttons.assert_not_called()
    assert host.view_3d_manager.current_mol is None
    assert host.state_manager.data.atoms == {}
    assert compute.active_worker_ids == ({8} if resume else set())


@pytest.mark.parametrize(
    "kwargs, expected", [({}, call()), ({"skip_plugin": "P"}, call(skip_plugin="P"))]
)
def test_document_reset_passes_the_plugin_to_skip(kwargs, expected):
    """clear_all names the plugin whose reset handlers stay out, if there is one."""
    host = DummyHost()
    invoke = MagicMock()
    host.plugin_manager = MagicMock(invoke_document_reset_handlers=invoke)
    assert EditActionsManager(host).clear_all(skip_check=True, **kwargs)
    assert invoke.call_args_list == [expected]


def test_cancelled_document_reset_keeps_calculation_active():
    """Cancelling the unsaved-changes prompt leaves the running calculation alone."""
    host = DummyHost()
    editor = EditActionsManager(host)
    host.state_manager.check_unsaved_changes.return_value = False
    assert editor.clear_all() is False
    host.compute_manager.halt_conversion.assert_not_called()
    host.ui_manager.restore_ui_for_editing.assert_not_called()

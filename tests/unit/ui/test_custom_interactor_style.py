"""Unit tests for CustomInteractorStyle 3D event handling."""

import numpy as np
import pytest

from types import SimpleNamespace
from unittest.mock import MagicMock, patch
from moleditpy.ui.custom_interactor_style import (
    _REALTIME_DRAG_MAX_ATOMS,
    CustomInteractorStyle,
)
from PySide6.QtCore import Qt

_VTK_BASE = "vtkmodules.vtkInteractionStyle.vtkInteractorStyleTrackballCamera"


def _style_at(host, pos=(100, 100)):
    """Style with a mocked interactor at *pos* and neutral VTK state."""
    style = CustomInteractorStyle(host)
    style.GetState = MagicMock(return_value=0)
    style.StopState = MagicMock()
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = pos
    mock_interactor.GetAltKey.return_value = False
    style.GetInteractor = MagicMock(return_value=mock_interactor)
    return style


def _move_dialog(**flags):
    dlg = MagicMock()
    dlg.isVisible.return_value = True
    type(dlg).__name__ = "MoveGroupDialog"
    for name, value in flags.items():
        setattr(dlg, name, value)
    return dlg


def test_custom_interactor_style_left_click_atom_selection(app, mock_parser_host):
    """Verify that left-clicking an atom in 3D edit mode successfully selects it."""
    # Ensure no MoveGroupDialog interferes
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = True

    interactor_style = CustomInteractorStyle(mock_parser_host)

    # Mocking VTK methods
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    interactor_style.GetInteractor = MagicMock(return_value=mock_interactor)

    mock_parser_host.edit_3d_manager.measurement_mode = False

    # Setup mock RDKit Mol
    mock_mol = MagicMock()
    mock_mol.GetNumAtoms.return_value = 1
    mock_atom = MagicMock()
    mock_atom.GetAtomicNum.return_value = 6  # Carbon
    mock_mol.GetAtomWithIdx.return_value = mock_atom
    mock_parser_host.view_3d_manager.current_mol = mock_mol

    # Mock VTK Picker
    mock_picker = MagicMock()
    mock_parser_host.plotter.picker = mock_picker
    mock_parser_host.view_3d_manager.atom_actor = MagicMock()
    mock_picker.GetActor.return_value = mock_parser_host.view_3d_manager.atom_actor
    mock_picker.GetPickPosition.return_value = (0, 0, 0)

    import numpy as np

    mock_parser_host.view_3d_manager.atom_positions_3d = np.array([[0.0, 0.0, 0.0]])

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=0,
        ),
        patch(
            "vtkmodules.vtkInteractionStyle.vtkInteractorStyleTrackballCamera.OnLeftButtonDown"
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.keyboardModifiers.return_value = Qt.KeyboardModifier.NoModifier

        interactor_style.on_left_button_down(None, None)

        # Verify the atom was selected.
        # Note: reset_interactor_state() resets cursor to ArrowCursor at the start
        # of every press, so setCursor is called twice. We verify the final call
        # is ClosedHandCursor (the meaningful state after atom grab).
        assert interactor_style._is_dragging_atom is True
        mock_parser_host.plotter.setCursor.assert_called_with(
            Qt.CursorShape.ClosedHandCursor
        )
        assert mock_parser_host.dragged_atom_info["id"] == 0


def test_custom_interactor_style_background_click(app, mock_parser_host):
    """Verify that clicking the background (no atom selected) allows VTK trackball rotation."""
    mock_parser_host.is_3d_edit_mode = True
    interactor_style = CustomInteractorStyle(mock_parser_host)

    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    interactor_style.GetInteractor = MagicMock(return_value=mock_interactor)

    # Mock VTK Picker returning None (background click)
    mock_picker = MagicMock()
    mock_parser_host.plotter.picker = mock_picker
    mock_picker.GetActor.return_value = None

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "vtkmodules.vtkInteractionStyle.vtkInteractorStyleTrackballCamera.OnLeftButtonDown"
        ) as mock_super_down,
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.keyboardModifiers.return_value = Qt.KeyboardModifier.NoModifier

        interactor_style.on_left_button_down(None, None)

        # Verify drag is false and superclass rotation method was called
        assert interactor_style._is_dragging_atom is False
        mock_super_down.assert_called_once()


def test_measurement_atom_click_suppresses_vtk_release(app, mock_parser_host):
    """Atom measurement clicks consume press and must not leak release to VTK."""
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = False
    mock_parser_host.edit_3d_manager.measurement_mode = True

    interactor_style = CustomInteractorStyle(mock_parser_host)

    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    interactor_style.GetInteractor = MagicMock(return_value=mock_interactor)

    mock_mol = MagicMock()
    mock_mol.GetNumAtoms.return_value = 1
    mock_mol.GetAtomWithIdx.return_value = MagicMock()
    mock_parser_host.view_3d_manager.current_mol = mock_mol

    mock_picker = MagicMock()
    mock_parser_host.plotter.picker = mock_picker
    mock_parser_host.view_3d_manager.atom_actor = MagicMock()
    mock_picker.GetActor.return_value = mock_parser_host.view_3d_manager.atom_actor
    mock_picker.GetPickPosition.return_value = (0, 0, 0)

    import numpy as np

    mock_parser_host.view_3d_manager.atom_positions_3d = np.array([[0.0, 0.0, 0.0]])

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=0,
        ),
        patch(
            "vtkmodules.vtkInteractionStyle.vtkInteractorStyleTrackballCamera.OnLeftButtonUp"
        ) as mock_super_up,
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.keyboardModifiers.return_value = Qt.KeyboardModifier.NoModifier

        interactor_style.on_left_button_down(None, None)
        interactor_style.on_left_button_up(None, None)

        mock_super_up.assert_not_called()


def test_atom_click_without_drag_resets_without_render_updates(app, mock_parser_host):
    """Simple atom clicks should not run drag redraw/update work."""
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = True
    mock_parser_host.edit_3d_manager.measurement_mode = False
    mock_parser_host.edit_3d_manager.update_3d_selection_display = MagicMock()
    mock_parser_host.edit_3d_manager.update_measurement_labels_display = MagicMock()
    mock_parser_host.edit_3d_manager.update_2d_measurement_labels = MagicMock()
    mock_parser_host.view_3d_manager.show_all_atom_info = MagicMock()

    interactor_style = CustomInteractorStyle(mock_parser_host)
    interactor_style.StopState = MagicMock()

    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    interactor_style.GetInteractor = MagicMock(return_value=mock_interactor)

    mock_mol = MagicMock()
    mock_mol.GetNumAtoms.return_value = 1
    mock_mol.GetAtomWithIdx.return_value = MagicMock()
    mock_parser_host.view_3d_manager.current_mol = mock_mol

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=0,
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.keyboardModifiers.return_value = Qt.KeyboardModifier.NoModifier

        interactor_style.on_left_button_down(None, None)
        interactor_style.on_left_button_up(None, None)

    interactor_style.StopState.assert_called()
    mock_parser_host.edit_3d_manager.update_3d_selection_display.assert_not_called()
    mock_parser_host.edit_3d_manager.update_measurement_labels_display.assert_not_called()
    mock_parser_host.edit_3d_manager.update_2d_measurement_labels.assert_not_called()
    mock_parser_host.view_3d_manager.show_all_atom_info.assert_not_called()


def test_custom_interactor_style_move_selected_atoms_no_bfs(app, mock_parser_host):
    """Verify that clicking outside selection in MoveSelectedAtomsDialog toggles only that atom (no BFS)."""
    interactor_style = CustomInteractorStyle(mock_parser_host)

    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    interactor_style.GetInteractor = MagicMock(return_value=mock_interactor)

    mock_dialog = MagicMock()
    mock_dialog.isVisible.return_value = True
    type(mock_dialog).__name__ = "MoveSelectedAtomsDialog"
    mock_dialog.group_atoms = {0}

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch("moleditpy.ui.custom_interactor_style.QTimer.singleShot") as mock_timer,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=1,
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = [mock_dialog]
        mock_qapp.keyboardModifiers.return_value = Qt.KeyboardModifier.NoModifier

        interactor_style.on_left_button_down(None, None)

        mock_timer.assert_called_once()
        callback = mock_timer.call_args[0][1]
        callback()

        mock_dialog.on_atom_picked.assert_called_once_with(1)


def test_heal_resets_stuck_atom_drag_when_left_button_not_held(app, mock_parser_host):
    """A lost release must not leave _is_dragging_atom stuck when no button is held."""
    interactor_style = CustomInteractorStyle(mock_parser_host)
    interactor_style.GetState = MagicMock(return_value=0)
    interactor_style.StopState = MagicMock()
    interactor_style._is_dragging_atom = True

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        interactor_style._heal_stuck_pointer_state(None)

    assert interactor_style._is_dragging_atom is False


def test_heal_resets_stuck_camera_state_when_no_button_held(app, mock_parser_host):
    """A stuck VTK ROTATE/PAN state with no button held must be stopped."""
    interactor_style = CustomInteractorStyle(mock_parser_host)
    interactor_style.GetState = MagicMock(return_value=1)  # VTKIS_ROTATE
    interactor_style.StopState = MagicMock()

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        interactor_style._heal_stuck_pointer_state(None)

    interactor_style.StopState.assert_called()


def test_heal_keeps_active_drag_while_left_button_held(app, mock_parser_host):
    """A genuine in-progress atom drag must not be reset."""
    interactor_style = CustomInteractorStyle(mock_parser_host)
    interactor_style.GetState = MagicMock(return_value=0)
    interactor_style.StopState = MagicMock()
    interactor_style._is_dragging_atom = True

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.LeftButton
        interactor_style._heal_stuck_pointer_state(None)

    assert interactor_style._is_dragging_atom is True
    interactor_style.StopState.assert_not_called()


def test_heal_clears_stuck_move_group_drag_flags(app, mock_parser_host):
    """Stuck Move Group drag/rotate latches are cleared when buttons are not held."""
    interactor_style = CustomInteractorStyle(mock_parser_host)
    interactor_style.GetState = MagicMock(return_value=0)
    interactor_style.StopState = MagicMock()

    mock_dialog = MagicMock()
    mock_dialog.is_dragging_group_vtk = True
    mock_dialog.is_rotating_group_vtk = True

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        interactor_style._heal_stuck_pointer_state(mock_dialog)

    assert mock_dialog.is_dragging_group_vtk is False
    assert mock_dialog.is_rotating_group_vtk is False


def test_custom_interactor_style_right_click_rotation(app, mock_parser_host):
    """Verify right-click triggers group rotation and release finalizes it."""
    interactor_style = CustomInteractorStyle(mock_parser_host)

    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    interactor_style.GetInteractor = MagicMock(return_value=mock_interactor)

    mock_dialog = MagicMock()
    mock_dialog.isVisible.return_value = True
    type(mock_dialog).__name__ = "MoveGroupDialog"
    mock_dialog.group_atoms = {0, 1}
    mock_dialog.is_rotating_group_vtk = False
    mock_dialog.rotation_mouse_moved = False
    mock_dialog.rotation_start_pos = None

    # Mock RDKit Mol and Conformer
    mock_mol = MagicMock()
    mock_conformer = MagicMock()
    mock_pos0 = MagicMock(x=0.0, y=0.0, z=0.0)
    mock_pos1 = MagicMock(x=2.0, y=0.0, z=0.0)
    mock_conformer.GetAtomPosition.side_effect = lambda idx: (
        mock_pos0 if idx == 0 else mock_pos1
    )
    mock_mol.GetConformer.return_value = mock_conformer
    mock_parser_host.view_3d_manager.current_mol = mock_mol

    import numpy as np

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=0,
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = [mock_dialog]

        # 1. Test right-click press starts rotation
        interactor_style.on_right_button_down(None, None)
        assert mock_dialog.is_rotating_group_vtk is True
        assert mock_dialog.rotation_start_pos == (100, 100)
        assert mock_dialog.rotation_atom_idx == 0
        assert mock_dialog.group_centroid is not None

        # 2. Test right-click release with no movement resets state
        mock_dialog.rotation_mouse_moved = False
        interactor_style.on_right_button_up(None, None)
        assert mock_dialog.is_rotating_group_vtk is False
        assert mock_dialog.rotation_start_pos is None

        # 3. Test right-click release with movement applies rotation
        mock_dialog.is_rotating_group_vtk = True
        mock_dialog.rotation_mouse_moved = True
        mock_dialog.rotation_start_pos = (100, 100)
        mock_dialog.rotation_atom_idx = 0
        mock_dialog.initial_positions = {
            0: np.array([0.0, 0.0, 0.0]),
            1: np.array([2.0, 0.0, 0.0]),
        }
        mock_dialog.group_centroid = np.array([1.0, 0.0, 0.0])

        # Mock renderer methods to return coordinate tuples
        mock_interactor.GetEventPosition.return_value = (150, 120)
        mock_renderer = mock_parser_host.view_3d_manager.plotter.renderer
        mock_camera = MagicMock()
        mock_camera.GetViewUp.return_value = (0.0, 1.0, 0.0)
        mock_camera.GetDirectionOfProjection.return_value = (0.0, 0.0, -1.0)
        mock_renderer.GetActiveCamera.return_value = mock_camera
        mock_renderer.GetDisplayPoint.return_value = (100.0, 100.0, 0.5)
        mock_renderer.GetWorldPoint.return_value = (1.0, 1.0, 0.0, 1.0)

        # The redraw + undo push is deferred out of the VTK callback, as on
        # left release (re-entrant render() can deadlock the render window).
        deferred = []
        with patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
            side_effect=lambda _ms, fn: deferred.append(fn),
        ):
            interactor_style.on_right_button_up(None, None)
        assert mock_dialog.is_rotating_group_vtk is False
        assert mock_dialog.rotation_start_pos is None
        mock_parser_host.view_3d_manager.draw_molecule_3d.assert_not_called()
        assert len(deferred) == 1
        # The deferred redraw runs after the event; if the dialog has closed
        # by then, the failure must stay inside and the undo push still run.
        mock_dialog.show_atom_labels.side_effect = RuntimeError("deleted")
        deferred[0]()
        mock_parser_host.view_3d_manager.draw_molecule_3d.assert_called_once()
        mock_parser_host.edit_actions_manager.push_undo_state.assert_called()


# ---------------------------------------------------------------------------
# on_mouse_move
# ---------------------------------------------------------------------------


def test_mouse_move_group_drag_past_threshold_marks_moved(app, mock_parser_host):
    style = _style_at(mock_parser_host, pos=(110, 110))
    dlg = _move_dialog(
        is_dragging_group_vtk=True,
        drag_start_pos_vtk=(100, 100),
        mouse_moved_vtk=False,
    )

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnMouseMove") as mock_super_move,
    ):
        mock_qapp.topLevelWidgets.return_value = [dlg]
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.LeftButton
        style.on_mouse_move(None, None)

    assert dlg.mouse_moved_vtk is True
    mock_super_move.assert_not_called()  # camera rotation stays disabled


def test_mouse_move_group_drag_below_threshold_not_moved(app, mock_parser_host):
    style = _style_at(mock_parser_host, pos=(103, 103))
    dlg = _move_dialog(
        is_dragging_group_vtk=True,
        drag_start_pos_vtk=(100, 100),
        mouse_moved_vtk=False,
    )

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.topLevelWidgets.return_value = [dlg]
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.LeftButton
        style.on_mouse_move(None, None)

    assert dlg.mouse_moved_vtk is False


def test_mouse_move_group_drag_without_start_pos_returns_early(app, mock_parser_host):
    style = _style_at(mock_parser_host)
    dlg = _move_dialog(
        is_dragging_group_vtk=True, drag_start_pos_vtk=None, mouse_moved_vtk=False
    )

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.topLevelWidgets.return_value = [dlg]
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.LeftButton
        style.on_mouse_move(None, None)

    assert dlg.mouse_moved_vtk is False


def test_mouse_move_group_rotation_past_threshold_marks_moved(app, mock_parser_host):
    style = _style_at(mock_parser_host, pos=(90, 120))
    dlg = _move_dialog(
        is_dragging_group_vtk=False,
        is_rotating_group_vtk=True,
        rotation_start_pos=(100, 100),
        rotation_mouse_moved=False,
    )

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnMouseMove") as mock_super_move,
    ):
        mock_qapp.topLevelWidgets.return_value = [dlg]
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.RightButton
        style.on_mouse_move(None, None)

    assert dlg.rotation_mouse_moved is True
    mock_super_move.assert_not_called()


def test_mouse_move_past_press_threshold_sets_moved_during_drag(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = False
    style = _style_at(mock_parser_host, pos=(104, 104))
    style._mouse_press_pos = (100, 100)

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnMouseMove"),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.LeftButton
        style.on_mouse_move(None, None)

    assert style._mouse_moved_during_drag is True


def test_mouse_move_within_press_threshold_keeps_flag_clear(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = False
    style = _style_at(mock_parser_host, pos=(102, 102))
    style._mouse_press_pos = (100, 100)

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnMouseMove"),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.LeftButton
        style.on_mouse_move(None, None)

    assert style._mouse_moved_during_drag is False


def test_mouse_move_during_atom_drag_sets_is_dragging_and_skips_camera(
    app, mock_parser_host
):
    style = _style_at(mock_parser_host)
    style._is_dragging_atom = True
    mock_parser_host.dragged_atom_info = {"id": 0}

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnMouseMove") as mock_super_move,
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.LeftButton
        style.on_mouse_move(None, None)

    assert style.is_dragging is True
    mock_super_move.assert_not_called()


def test_mouse_move_hover_over_atom_shows_open_hand(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = True
    style = _style_at(mock_parser_host)

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnMouseMove") as mock_super_move,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=0,
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        style.on_mouse_move(None, None)

    mock_super_move.assert_called_once()
    mock_parser_host.view_3d_manager.plotter.setCursor.assert_called_with(
        Qt.CursorShape.OpenHandCursor
    )


def test_mouse_move_hover_over_background_shows_arrow(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = True
    style = _style_at(mock_parser_host)

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnMouseMove"),
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=None,
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        style.on_mouse_move(None, None)

    mock_parser_host.view_3d_manager.plotter.setCursor.assert_called_with(
        Qt.CursorShape.ArrowCursor
    )


def test_mouse_move_outside_edit_mode_shows_arrow_without_picking(
    app, mock_parser_host
):
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = False
    style = _style_at(mock_parser_host)

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnMouseMove"),
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen"
        ) as mock_pick,
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        style.on_mouse_move(None, None)

    mock_pick.assert_not_called()
    mock_parser_host.view_3d_manager.plotter.setCursor.assert_called_with(
        Qt.CursorShape.ArrowCursor
    )


# ---------------------------------------------------------------------------
# on_left_button_up
# ---------------------------------------------------------------------------


def test_release_click_only_toggles_group_atom_and_resets_latch(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.measurement_mode = False
    style = _style_at(mock_parser_host)
    dlg = _move_dialog(
        is_dragging_group_vtk=True,
        mouse_moved_vtk=False,
        drag_atom_idx_vtk=3,
        initial_positions={3: np.array([0.0, 0.0, 0.0])},
    )

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnLeftButtonUp"),
    ):
        mock_qapp.topLevelWidgets.return_value = [dlg]
        style.on_left_button_up(None, None)

    dlg.on_atom_picked.assert_called_once_with(3)
    assert dlg.is_dragging_group_vtk is False
    assert dlg.drag_start_pos_vtk is None
    assert dlg.mouse_moved_vtk is False
    assert not hasattr(dlg, "initial_positions")


def test_release_after_group_drag_translates_whole_group(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.measurement_mode = False
    style = _style_at(mock_parser_host, pos=(150, 150))
    dlg = _move_dialog(
        is_dragging_group_vtk=True,
        mouse_moved_vtk=True,
        drag_atom_idx_vtk=0,
        group_atoms={0, 1},
        initial_positions={
            0: np.array([0.0, 0.0, 0.0]),
            1: np.array([2.0, 0.0, 0.0]),
        },
    )

    renderer = mock_parser_host.view_3d_manager.plotter.renderer
    renderer.GetDisplayPoint.return_value = (100.0, 100.0, 0.5)
    renderer.GetWorldPoint.return_value = (1.0, 1.0, 0.0, 1.0)

    mock_conf = MagicMock()
    mock_mol = MagicMock()
    mock_mol.GetConformer.return_value = mock_conf
    mock_parser_host.view_3d_manager.current_mol = mock_mol
    mock_parser_host.view_3d_manager.atom_positions_3d = np.zeros((2, 3))

    deferred = []
    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
            side_effect=lambda _ms, fn: deferred.append(fn),
        ),
        patch(f"{_VTK_BASE}.OnLeftButtonUp"),
    ):
        mock_qapp.topLevelWidgets.return_value = [dlg]
        style.on_left_button_up(None, None)

    # Translation vector is (1, 1, 0): both atoms moved by it
    assert mock_conf.SetAtomPosition.call_count == 2
    assert np.allclose(
        mock_parser_host.view_3d_manager.atom_positions_3d,
        [[1.0, 1.0, 0.0], [3.0, 1.0, 0.0]],
    )

    # Redraw + undo push are deferred out of the VTK callback
    assert len(deferred) == 1
    deferred[0]()
    mock_parser_host.view_3d_manager.draw_molecule_3d.assert_called_once()
    mock_parser_host.view_3d_manager.update_chiral_labels.assert_called_once()
    dlg.show_atom_labels.assert_called_once()
    mock_parser_host.edit_actions_manager.push_undo_state.assert_called_once()


def test_release_background_click_deselects_move_group_deferred(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.measurement_mode = False
    style = _style_at(mock_parser_host)
    style._mouse_press_pos = (100, 100)
    style._mouse_moved_during_drag = False
    dlg = _move_dialog(is_dragging_group_vtk=False)

    deferred = []
    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
            side_effect=lambda _ms, fn: deferred.append(fn),
        ),
        patch(f"{_VTK_BASE}.OnLeftButtonUp"),
    ):
        mock_qapp.topLevelWidgets.return_value = [dlg]
        style.on_left_button_up(None, None)

    assert len(deferred) == 1
    deferred[0]()
    dlg.group_atoms.clear.assert_called_once()
    dlg.selected_atoms.clear.assert_called_once()
    dlg.clear_atom_labels.assert_called_once()
    dlg.update_display.assert_called_once()


def test_release_background_click_in_measurement_mode_clears_selection(
    app, mock_parser_host
):
    mock_parser_host.edit_3d_manager.measurement_mode = True
    style = _style_at(mock_parser_host)
    style._mouse_press_pos = (100, 100)
    style._mouse_moved_during_drag = False

    deferred = []
    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
            side_effect=lambda _ms, fn: deferred.append(fn),
        ),
        patch(f"{_VTK_BASE}.OnLeftButtonUp"),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        style.on_left_button_up(None, None)

    assert len(deferred) == 1
    deferred[0]()
    mock_parser_host.edit_3d_manager.clear_measurement_selection.assert_called_once()


def test_release_after_camera_drag_does_not_clear_measurement(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.measurement_mode = True
    style = _style_at(mock_parser_host)
    style._mouse_press_pos = (100, 100)
    style._mouse_moved_during_drag = True  # camera was rotated, not a click

    deferred = []
    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
            side_effect=lambda _ms, fn: deferred.append(fn),
        ),
        patch(f"{_VTK_BASE}.OnLeftButtonUp"),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        style.on_left_button_up(None, None)

    assert deferred == []


def test_release_after_atom_drag_writes_position_and_defers_redraw(
    app, mock_parser_host
):
    mock_parser_host.edit_3d_manager.measurement_mode = False
    style = _style_at(mock_parser_host, pos=(150, 150))
    style._is_dragging_atom = True
    style.is_dragging = True
    mock_parser_host.dragged_atom_info = {"id": 0}

    mol = MagicMock()
    mock_parser_host.view_3d_manager.current_mol = mol
    mol.GetNumConformers.return_value = 1
    mol.GetNumAtoms.return_value = 1
    mock_conf = MagicMock()
    mock_conf.GetAtomPosition.return_value = MagicMock(x=0.0, y=0.0, z=0.0)
    mol.GetConformer.return_value = mock_conf

    renderer = mock_parser_host.view_3d_manager.plotter.renderer
    renderer.GetDisplayPoint.return_value = (100.0, 100.0, 0.5)
    renderer.GetWorldPoint.return_value = (1.0, 1.0, 0.0, 1.0)
    mock_parser_host.view_3d_manager.atom_positions_3d = np.zeros((1, 3))

    deferred = []
    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
            side_effect=lambda _ms, fn: deferred.append(fn),
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        style.on_left_button_up(None, None)

    assert np.allclose(
        mock_parser_host.view_3d_manager.atom_positions_3d, [[1.0, 1.0, 0.0]]
    )
    mock_conf.SetAtomPosition.assert_called_once()
    assert mock_parser_host.dragged_atom_info is None
    assert style._is_dragging_atom is False
    assert style.is_dragging is False

    # Two deferred jobs: redraw+undo, then display updates
    assert len(deferred) == 2
    for fn in deferred:
        fn()
    mock_parser_host.view_3d_manager.draw_molecule_3d.assert_called_once()
    mock_parser_host.edit_actions_manager.push_undo_state.assert_called_once()
    mock_parser_host.edit_3d_manager.update_3d_selection_display.assert_called_once()
    mock_parser_host.view_3d_manager.show_all_atom_info.assert_called_once()


def test_release_suppressed_after_group_grab_skips_vtk_cleanup(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.measurement_mode = False
    style = _style_at(mock_parser_host)
    style._suppress_next_left_button_up = True

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnLeftButtonUp") as mock_super_up,
    ):
        mock_qapp.topLevelWidgets.return_value = []
        style.on_left_button_up(None, None)

    mock_super_up.assert_not_called()
    style.StopState.assert_called()
    assert style._suppress_next_left_button_up is False


def test_release_delegates_to_vtk_and_restores_focus(app, mock_parser_host):
    mock_parser_host.edit_3d_manager.measurement_mode = False
    style = _style_at(mock_parser_host)
    style._mouse_press_pos = None

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(f"{_VTK_BASE}.OnLeftButtonUp") as mock_super_up,
    ):
        mock_qapp.topLevelWidgets.return_value = []
        style.on_left_button_up(None, None)

    mock_super_up.assert_called_once()
    mock_parser_host.view_3d_manager.plotter.setCursor.assert_called_with(
        Qt.CursorShape.ArrowCursor
    )
    mock_parser_host.init_manager.view_2d.setFocus.assert_called_once()


# ---------------------------------------------------------------------------
# reset_interactor_state
# ---------------------------------------------------------------------------


def test_reset_interactor_state_clears_all_flags_and_cursor(app, mock_parser_host):
    style = _style_at(mock_parser_host)
    style._is_dragging_atom = True
    style.is_dragging = True
    style._mouse_moved_during_drag = True
    style._mouse_press_pos = (10, 10)
    style._suppress_next_left_button_up = True

    style.reset_interactor_state()

    assert style._is_dragging_atom is False
    assert style.is_dragging is False
    assert style._mouse_moved_during_drag is False
    assert style._mouse_press_pos is None
    assert style._suppress_next_left_button_up is False
    assert mock_parser_host.dragged_atom_info is None
    mock_parser_host.view_3d_manager.plotter.setCursor.assert_called_with(
        Qt.CursorShape.ArrowCursor
    )


def test_reset_interactor_state_survives_broken_plotter(app, mock_parser_host):
    style = _style_at(mock_parser_host)
    mock_parser_host.view_3d_manager.plotter.setCursor.side_effect = RuntimeError(
        "render window gone"
    )

    style.reset_interactor_state()  # must not raise

    assert style._is_dragging_atom is False


def test_reset_interactor_state_without_main_window(app):
    style = CustomInteractorStyle(None)
    style.StopState = MagicMock()
    style._is_dragging_atom = True

    style.reset_interactor_state()  # must not raise

    assert style._is_dragging_atom is False


def _rotation_style(sensitivity=1.0, motion_factor=10.0):
    """A style wired for _rotate_size_independent with a fake camera."""
    host = MagicMock()
    host.get_settings.return_value = {"mouse_rotation_sensitivity": sensitivity}
    style = CustomInteractorStyle(host)

    camera = MagicMock()
    renderer = MagicMock()
    renderer.GetActiveCamera.return_value = camera
    interactor = MagicMock()
    interactor.GetEventPosition.return_value = (130, 120)
    interactor.GetLastEventPosition.return_value = (100, 100)  # dx=30, dy=20
    interactor.GetLightFollowCamera.return_value = False

    style.GetCurrentRenderer = MagicMock(return_value=renderer)
    style.GetInteractor = MagicMock(return_value=interactor)
    style.GetMotionFactor = MagicMock(return_value=motion_factor)
    style.GetAutoAdjustCameraClippingRange = MagicMock(return_value=True)
    return style, camera


def test_rotation_speed_is_window_size_independent(app):
    """The applied azimuth/elevation depend only on mouse delta, motion factor,
    sensitivity and a fixed reference size — never on the live render size."""
    from moleditpy.ui.custom_interactor_style import _ROTATION_REFERENCE_SIZE

    style, camera = _rotation_style(sensitivity=1.0, motion_factor=10.0)
    style._rotate_size_independent()

    delta = -20.0 / _ROTATION_REFERENCE_SIZE * 10.0 * 1.0
    camera.Azimuth.assert_called_once_with(30 * delta)
    camera.Elevation.assert_called_once_with(20 * delta)
    camera.OrthogonalizeViewUp.assert_called_once()


def test_rotation_speed_scales_with_sensitivity(app):
    """Doubling the sensitivity setting doubles the rotation applied."""
    s1, cam1 = _rotation_style(sensitivity=1.0)
    s1._rotate_size_independent()
    s2, cam2 = _rotation_style(sensitivity=2.0)
    s2._rotate_size_independent()

    az1 = cam1.Azimuth.call_args[0][0]
    az2 = cam2.Azimuth.call_args[0][0]
    assert az2 == pytest.approx(az1 * 2.0)


def test_rotation_handles_missing_renderer(app):
    """No renderer yet (early startup) must not raise."""
    style, _ = _rotation_style()
    style.GetCurrentRenderer = MagicMock(return_value=None)
    style._rotate_size_independent()  # must not raise


# =============================================================================
# Real-Time Atom & Group Dragging
# =============================================================================


def test_realtime_drag_enabled_setting(app):
    """_realtime_drag_enabled reads realtime_3d_drag from settings."""
    host = MagicMock()
    host.get_settings.return_value = {"realtime_3d_drag": False}
    style = CustomInteractorStyle(host)
    assert style._realtime_drag_enabled() is False

    host.get_settings.return_value = {"realtime_3d_drag": True}
    assert style._realtime_drag_enabled() is True


def test_do_realtime_atom_drag_updates_positions(app):
    """_do_realtime_atom_drag updates atom_positions_3d, conformer, and fires plugin event."""
    host = MagicMock()
    style = CustomInteractorStyle(host)

    host.dragged_atom_info = {"id": 0}
    mol = MagicMock()
    conf = MagicMock()
    mol.GetNumConformers.return_value = 1
    mol.GetConformer.return_value = conf
    conf.GetAtomPosition.return_value = MagicMock(x=0.0, y=0.0, z=0.0)

    host.view_3d_manager.current_mol = mol
    host.view_3d_manager.atom_positions_3d = np.array([[0.0, 0.0, 0.0]])
    host.plugin_manager.invoke_atom_drag_handlers = MagicMock()

    style._world_to_display_depth = MagicMock(return_value=0.5)
    style._display_to_world = MagicMock(return_value=(1.0, 2.0, 3.0))
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (50, 50)
    style.GetInteractor = MagicMock(return_value=mock_interactor)

    style._do_realtime_atom_drag(host)

    assert host.view_3d_manager.atom_positions_3d[0].tolist() == [1.0, 2.0, 3.0]
    conf.SetAtomPosition.assert_called_once()
    host.plugin_manager.invoke_atom_drag_handlers.assert_called_once_with(
        "move", [0], {0: (1.0, 2.0, 3.0)}
    )


def test_rotate_group_follow_mouse_setting(app):
    """Test group rotation matrix computation for rotate_group_follow_mouse True vs False."""
    host = MagicMock()
    host.get_settings.return_value = {"rotate_group_follow_mouse": False}
    style = CustomInteractorStyle(host)

    mock_renderer = MagicMock()
    mock_camera = MagicMock()
    mock_camera.GetViewUp.return_value = (0.0, 1.0, 0.0)
    mock_camera.GetDirectionOfProjection.return_value = (0.0, 0.0, -1.0)
    mock_renderer.GetActiveCamera.return_value = mock_camera
    host.view_3d_manager.plotter.renderer = mock_renderer

    move_group_dialog = _move_dialog(group_atoms={0, 1})
    move_group_dialog.rotation_start_pos = (100, 100)
    move_group_dialog.group_centroid = np.array([1.0, 0.0, 0.0])
    move_group_dialog.initial_positions = {
        0: np.array([0.0, 0.0, 0.0]),
        1: np.array([2.0, 0.0, 0.0]),
    }

    # False -> delta rotation matrix
    rot_mat_delta = style._get_group_rotation_matrix(
        host, move_group_dialog, (120, 100)
    )
    assert rot_mat_delta is not None

    # True -> follow mouse rotation matrix
    host.get_settings.return_value = {"rotate_group_follow_mouse": True}
    move_group_dialog.rotation_atom_idx = 0
    style._world_to_display_depth = MagicMock(return_value=0.5)
    style._display_to_world = MagicMock(return_value=(2.0, 1.0, 0.0))
    rot_mat_follow = style._get_group_rotation_matrix(
        host, move_group_dialog, (120, 100)
    )
    assert rot_mat_follow is not None


def test_rotate_group_follow_mouse_on_right_click(app):
    """rotate_group_follow_mouse=True requires atom click, False allows display click."""
    host = MagicMock()
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (200, 200)

    move_group_dialog = _move_dialog(group_atoms={0, 1})
    mol = MagicMock()
    conf = MagicMock()
    conf.GetAtomPosition.side_effect = [
        MagicMock(x=0.0, y=0.0, z=0.0),
        MagicMock(x=2.0, y=0.0, z=0.0),
    ]
    mol.GetConformer.return_value = conf
    host.view_3d_manager.current_mol = mol
    host.plugin_manager.invoke_atom_drag_handlers = MagicMock()

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=None,
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = [move_group_dialog]

        # Case 1: follow_mouse=True and display click (no atom clicked) -> skips rotation drag
        move_group_dialog.is_rotating_group_vtk = False
        host.get_settings.return_value = {"rotate_group_follow_mouse": True}
        style1 = CustomInteractorStyle(host)
        style1.GetInteractor = MagicMock(return_value=mock_interactor)
        style1.StartRotate = MagicMock()
        style1.on_right_button_down(None, None)
        assert getattr(move_group_dialog, "is_rotating_group_vtk", False) is False

        # Case 2: follow_mouse=False and display click (no atom clicked) -> starts rotation drag anywhere
        host.get_settings.return_value = {"rotate_group_follow_mouse": False}
        style2 = CustomInteractorStyle(host)
        style2.GetInteractor = MagicMock(return_value=mock_interactor)
        style2.on_right_button_down(None, None)
        assert move_group_dialog.is_rotating_group_vtk is True


def test_left_click_in_group_starts_drag(app):
    """Left-clicking an atom in the selected group starts group drag."""
    host = MagicMock()
    style = CustomInteractorStyle(host)
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    style.GetInteractor = MagicMock(return_value=mock_interactor)

    move_group_dialog = _move_dialog(group_atoms={0, 1})
    host.view_3d_manager.current_mol = MagicMock()
    conf = MagicMock()
    conf.GetAtomPosition.return_value = MagicMock(x=0.0, y=0.0, z=0.0)
    host.view_3d_manager.current_mol.GetConformer.return_value = conf

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=0,
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = [move_group_dialog]
        style.on_left_button_down(None, None)

    assert move_group_dialog.is_dragging_group_vtk is True
    assert move_group_dialog.drag_atom_idx_vtk == 0


def test_left_click_outside_group_triggers_bfs(app):
    """Left-clicking outside the selected group triggers BFS selection."""
    host = MagicMock()
    style = CustomInteractorStyle(host)
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    mock_interactor.GetControlKey.return_value = False
    mock_interactor.GetAltKey.return_value = False
    style.GetInteractor = MagicMock(return_value=mock_interactor)

    move_group_dialog = _move_dialog(group_atoms={0, 1}, selected_atoms=set())
    from rdkit import Chem

    # Two fragments: atoms 0-1 and 2-3; clicking atom 2 selects {2, 3}.
    host.view_3d_manager.current_mol = Chem.MolFromSmiles("CC.CC")

    deferred = []
    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=2,
        ),
        patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
            side_effect=lambda _ms, fn: deferred.append(fn),
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = [move_group_dialog]
        mock_qapp.keyboardModifiers.return_value = Qt.KeyboardModifier.NoModifier
        style.on_left_button_down(None, None)

    # BFS should connect 2 and 3
    assert move_group_dialog.group_atoms == {2, 3}
    assert 2 in move_group_dialog.selected_atoms
    assert len(deferred) == 1
    deferred[0]()
    move_group_dialog.show_atom_labels.assert_called_once()


def test_do_realtime_group_translate(app):
    """Real-time group translation updates conformer coordinates."""
    host = MagicMock()
    style = CustomInteractorStyle(host)
    move_group_dialog = _move_dialog(group_atoms={0, 1}, drag_atom_idx_vtk=0)
    move_group_dialog.initial_positions = {
        0: np.array([0.0, 0.0, 0.0]),
        1: np.array([2.0, 0.0, 0.0]),
    }

    renderer = MagicMock()
    renderer.GetDisplayPoint.return_value = (100.0, 100.0, 0.5)
    renderer.GetWorldPoint.return_value = (1.0, 1.0, 0.0, 1.0)
    host.view_3d_manager.plotter.renderer = renderer

    conf = MagicMock()
    host.view_3d_manager.current_mol = MagicMock()
    host.view_3d_manager.current_mol.GetConformer.return_value = conf
    host.view_3d_manager.atom_positions_3d = np.zeros((2, 3))

    style._world_to_display_depth = MagicMock(return_value=0.5)
    style._display_to_world = MagicMock(return_value=(1.0, 1.0, 0.0))

    deferred = []
    with patch(
        "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
        side_effect=lambda _ms, fn: deferred.append(fn),
    ):
        style._do_realtime_group_translate(host, move_group_dialog, (120, 120))

    assert conf.SetAtomPosition.call_count == 2
    assert len(deferred) == 1
    deferred[0]()


def test_do_realtime_group_rotate(app):
    """Real-time group rotation applies the rotation matrix and updates coordinates."""
    host = MagicMock()
    style = CustomInteractorStyle(host)
    move_group_dialog = _move_dialog(group_atoms={0, 1}, rotation_atom_idx=0)
    move_group_dialog.initial_positions = {
        0: np.array([0.0, 0.0, 0.0]),
        1: np.array([2.0, 0.0, 0.0]),
    }
    move_group_dialog.group_centroid = np.array([1.0, 0.0, 0.0])

    renderer = MagicMock()
    host.view_3d_manager.plotter.renderer = renderer

    conf = MagicMock()
    host.view_3d_manager.current_mol = MagicMock()
    host.view_3d_manager.current_mol.GetConformer.return_value = conf
    host.view_3d_manager.atom_positions_3d = np.zeros((2, 3))

    style._get_group_rotation_matrix = MagicMock(return_value=np.eye(3))

    deferred = []
    with patch(
        "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
        side_effect=lambda _ms, fn: deferred.append(fn),
    ):
        style._do_realtime_group_rotate(host, move_group_dialog, (120, 120))

    assert conf.SetAtomPosition.call_count == 2
    assert len(deferred) == 1
    deferred[0]()


# =============================================================================
# Drag Event Lifecycle (start / move / end)
# =============================================================================


def _drag_host(positions=((0.0, 0.0, 0.0), (2.0, 0.0, 0.0))):
    """Host whose conformer reports fixed coordinates and records plugin events."""
    host = MagicMock()
    host.get_settings.return_value = {"realtime_3d_drag": True}
    conf = MagicMock()
    conf.GetAtomPosition.side_effect = lambda idx: MagicMock(
        x=positions[idx][0], y=positions[idx][1], z=positions[idx][2]
    )
    mol = MagicMock()
    mol.GetNumConformers.return_value = 1
    mol.GetConformer.return_value = conf
    host.view_3d_manager.current_mol = mol
    host.plugin_manager.invoke_atom_drag_handlers = MagicMock()
    return host


def _drag_events(host):
    """Positional args of every plugin drag event the host received."""
    return [c[0] for c in host.plugin_manager.invoke_atom_drag_handlers.call_args_list]


def test_end_drag_event_reports_final_positions(app):
    """The 'end' event carries the final coordinates of the dragged atoms."""
    host = _drag_host()
    style = CustomInteractorStyle(host)

    style._begin_drag_event([0, 1])
    style._end_drag_event()

    assert _drag_events(host) == [
        ("start", [0, 1], {}),
        ("end", [0, 1], {0: (0.0, 0.0, 0.0), 1: (2.0, 0.0, 0.0)}),
    ]


def test_end_drag_event_is_emitted_once(app):
    """A second _end_drag_event without a new gesture emits nothing."""
    host = _drag_host()
    style = CustomInteractorStyle(host)

    style._begin_drag_event([0])
    style._end_drag_event()
    style._end_drag_event()

    assert [e[0] for e in _drag_events(host)] == ["start", "end"]


def test_end_drag_event_without_start_is_silent(app):
    """No 'end' is emitted when no gesture was ever started."""
    host = _drag_host()
    style = CustomInteractorStyle(host)

    style._end_drag_event()

    assert _drag_events(host) == []


def test_right_click_without_moving_still_ends_drag(app):
    """A right-click that never moves emits 'end' to match its 'start'."""
    host = _drag_host()
    move_group_dialog = _move_dialog(group_atoms={0, 1}, rotation_mouse_moved=False)
    host.get_settings.return_value = {"rotate_group_follow_mouse": False}

    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (200, 200)

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=None,
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = [move_group_dialog]
        style = CustomInteractorStyle(host)
        style.GetInteractor = MagicMock(return_value=mock_interactor)
        style.OnRightButtonUp = MagicMock()
        style.on_right_button_down(None, None)
        move_group_dialog.rotation_mouse_moved = False
        style.on_right_button_up(None, None)

    assert [e[0] for e in _drag_events(host)] == ["start", "end"]


def test_aborted_group_drag_ends_and_pushes_undo(app):
    """A lost mouse-release still ends the drag and records the moved geometry."""
    host = _drag_host()
    move_group_dialog = _move_dialog(
        group_atoms={0, 1},
        is_dragging_group_vtk=True,
        mouse_moved_vtk=True,
        is_rotating_group_vtk=False,
    )
    style = CustomInteractorStyle(host)
    style._begin_drag_event([0, 1])

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        style.GetState = MagicMock(return_value=0)
        style._heal_stuck_pointer_state(move_group_dialog)

    assert move_group_dialog.is_dragging_group_vtk is False
    host.edit_actions_manager.push_undo_state.assert_called_once()
    assert [e[0] for e in _drag_events(host)] == ["start", "end"]


def test_aborted_unmoved_drag_does_not_push_undo(app):
    """An aborted gesture that never moved leaves the undo stack alone."""
    host = _drag_host()
    move_group_dialog = _move_dialog(
        group_atoms={0, 1},
        is_rotating_group_vtk=True,
        rotation_mouse_moved=False,
        is_dragging_group_vtk=False,
    )
    style = CustomInteractorStyle(host)
    style._begin_drag_event([0, 1])

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        style.GetState = MagicMock(return_value=0)
        style._heal_stuck_pointer_state(move_group_dialog)

    host.edit_actions_manager.push_undo_state.assert_not_called()
    assert [e[0] for e in _drag_events(host)] == ["start", "end"]


def test_reset_interactor_state_ends_active_drag(app):
    """Forcing a state reset closes any drag still open toward plugins."""
    host = _drag_host()
    style = CustomInteractorStyle(host)
    style.StopState = MagicMock()
    style._begin_drag_event([0])

    style.reset_interactor_state()

    assert [e[0] for e in _drag_events(host)] == ["start", "end"]


def test_new_gesture_closes_an_orphaned_one(app):
    """A right press never resets state, so a new start must close the old gesture."""
    host = _drag_host()
    style = CustomInteractorStyle(host)

    style._begin_drag_event([0])
    style._begin_drag_event([1])
    style._end_drag_event()

    assert [(e[0], e[1]) for e in _drag_events(host)] == [
        ("start", [0]),
        ("end", [0]),
        ("start", [1]),
        ("end", [1]),
    ]


def test_abort_without_active_gesture_pushes_no_undo(app):
    """Dialog flags left by something else must not fabricate an undo entry."""
    host = _drag_host()
    style = CustomInteractorStyle(host)

    style._abort_active_drag(moved=True)

    host.edit_actions_manager.push_undo_state.assert_not_called()
    assert _drag_events(host) == []


# =============================================================================
# Real-Time Drag Throttle
# =============================================================================


def test_should_drag_redraw_respects_setting(app):
    """Real-time frames are suppressed when the setting is off."""
    host = _drag_host()
    style = CustomInteractorStyle(host)
    assert style._should_drag_redraw() is True

    host.get_settings.return_value = {"realtime_3d_drag": False}
    assert style._should_drag_redraw() is False


def test_should_drag_redraw_waits_for_pending_frame(app):
    """No new frame is started while a deferred redraw is still queued."""
    host = _drag_host()
    style = CustomInteractorStyle(host)

    style._drag_redraw_pending = True
    assert style._should_drag_redraw() is False

    style._finish_drag_redraw()
    assert style._drag_redraw_pending is False
    # The throttle interval starts counting only once the frame has rendered.
    assert style._should_drag_redraw() is False


def test_realtime_atom_drag_frame_gates_the_next_one(app):
    """A queued drag frame blocks further frames until it has rendered."""
    host = _drag_host()
    style = CustomInteractorStyle(host)
    host.dragged_atom_info = {"id": 0}
    host.view_3d_manager.atom_positions_3d = np.zeros((1, 3))
    style._world_to_display_depth = MagicMock(return_value=0.5)
    style._display_to_world = MagicMock(return_value=(1.0, 2.0, 3.0))
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (50, 50)
    style.GetInteractor = MagicMock(return_value=mock_interactor)

    deferred = []
    with patch(
        "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
        side_effect=lambda _ms, fn: deferred.append(fn),
    ):
        style._do_realtime_atom_drag(host)
        assert style._should_drag_redraw() is False
        deferred[0]()

    assert style._drag_redraw_pending is False
    assert host.view_3d_manager.draw_molecule_3d.call_count == 1


# =============================================================================
# Group Rotation Sensitivity
# =============================================================================


def test_group_rotation_scales_with_sensitivity(app):
    """Group rotation honours the mouse rotation sensitivity setting."""
    host = _drag_host()
    renderer = MagicMock()
    camera = MagicMock()
    camera.GetViewUp.return_value = (0.0, 1.0, 0.0)
    camera.GetDirectionOfProjection.return_value = (0.0, 0.0, -1.0)
    renderer.GetActiveCamera.return_value = camera
    style = CustomInteractorStyle(host)

    def _angle(sensitivity):
        host.get_settings.return_value = {"mouse_rotation_sensitivity": sensitivity}
        mat = style._compute_delta_rotation_matrix(renderer, (100, 100), (140, 100))
        return float(np.arccos((np.trace(mat) - 1.0) / 2.0))

    assert _angle(2.0) == pytest.approx(2 * _angle(1.0), rel=1e-6)


# =============================================================================
# Real-Time Drag Size Limit
# =============================================================================


def _sized_host(num_atoms):
    """Drag host whose molecule reports *num_atoms* atoms."""
    host = _drag_host()
    host.view_3d_manager.current_mol.GetNumAtoms.return_value = num_atoms
    return host


def test_realtime_drag_allowed_up_to_the_size_limit(app):
    """A molecule at the limit still gets real-time frames."""
    host = _sized_host(_REALTIME_DRAG_MAX_ATOMS)
    style = CustomInteractorStyle(host)

    assert style._molecule_too_large_for_realtime() is False
    assert style._should_drag_redraw() is True


def test_realtime_drag_skipped_above_the_size_limit(app):
    """Past the limit the per-frame scene rebuild is skipped entirely."""
    host = _sized_host(_REALTIME_DRAG_MAX_ATOMS + 1)
    style = CustomInteractorStyle(host)

    assert style._molecule_too_large_for_realtime() is True
    assert style._realtime_drag_active() is False
    assert style._should_drag_redraw() is False


def test_large_molecule_drag_emits_no_move_events(app):
    """No real-time frame means no coordinate writes and no 'move' events."""
    host = _sized_host(_REALTIME_DRAG_MAX_ATOMS + 50)
    style = CustomInteractorStyle(host)
    host.dragged_atom_info = {"id": 0}
    host._is_dragging_atom = True
    style._is_dragging_atom = True
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (50, 50)
    style.GetInteractor = MagicMock(return_value=mock_interactor)
    style._mouse_press_pos = (50, 50)

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot"
        ) as mock_single_shot,
    ):
        mock_qapp.topLevelWidgets.return_value = []
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.LeftButton
        style.on_mouse_move(None, None)

    assert [e[0] for e in _drag_events(host)] == []
    mock_single_shot.assert_not_called()
    host.view_3d_manager.current_mol.GetConformer.assert_not_called()


def test_aborted_large_molecule_drag_pushes_no_undo(app):
    """Nothing was moved mid-gesture, so an aborted drag needs no undo entry."""
    host = _sized_host(_REALTIME_DRAG_MAX_ATOMS + 1)
    move_group_dialog = _move_dialog(
        group_atoms={0, 1},
        is_dragging_group_vtk=True,
        mouse_moved_vtk=True,
        is_rotating_group_vtk=False,
    )
    style = CustomInteractorStyle(host)
    style._begin_drag_event([0, 1])

    with patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp:
        mock_qapp.mouseButtons.return_value = Qt.MouseButton.NoButton
        style.GetState = MagicMock(return_value=0)
        style._heal_stuck_pointer_state(move_group_dialog)

    host.edit_actions_manager.push_undo_state.assert_not_called()
    assert [e[0] for e in _drag_events(host)] == ["start", "end"]


def test_unreadable_atom_count_keeps_realtime_drag(app):
    """An unreadable atom count must not silently disable real-time drag."""
    host = _drag_host()
    host.view_3d_manager.current_mol.GetNumAtoms.side_effect = RuntimeError("gone")
    style = CustomInteractorStyle(host)

    assert style._molecule_too_large_for_realtime() is False

    host.view_3d_manager.current_mol = None
    assert style._molecule_too_large_for_realtime() is False


def test_click_on_group_atom_closes_the_drag_gesture():
    """A click (no movement) on a Move Group atom sends plugins both start and end.

    The release reset the drag flag before the block that closed the gesture,
    so "end" only arrived at the next mouse press.
    """
    host = MagicMock()
    style = CustomInteractorStyle(host)
    mock_interactor = MagicMock()
    mock_interactor.GetEventPosition.return_value = (100, 100)
    style.GetInteractor = MagicMock(return_value=mock_interactor)

    move_group_dialog = _move_dialog(group_atoms={0, 1}, selected_atoms=set())
    conf = MagicMock()
    conf.GetAtomPosition.return_value = MagicMock(x=0.0, y=0.0, z=0.0)
    host.view_3d_manager.current_mol.GetConformer.return_value = conf

    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=0,
        ),
        patch("moleditpy.ui.custom_interactor_style.QTimer.singleShot"),
    ):
        mock_qapp.topLevelWidgets.return_value = [move_group_dialog]
        style.on_left_button_down(None, None)
        style.on_left_button_up(None, None)

    events = [
        c.args[0] for c in host.plugin_manager.invoke_atom_drag_handlers.call_args_list
    ]
    assert events == ["start", "end"]
    move_group_dialog.on_atom_picked.assert_called_once_with(0)


def test_measurement_pick_error_is_logged_not_raised():
    """A failing measurement selection in the deferred callback is contained."""
    from rdkit import Chem

    host = MagicMock()
    host.edit_3d_manager.measurement_mode = True
    host.view_3d_manager.current_mol = Chem.MolFromSmiles("CC")
    host.edit_3d_manager.handle_measurement_atom_selection.side_effect = RuntimeError(
        "boom"
    )
    style = CustomInteractorStyle(host)
    style.GetInteractor = MagicMock(return_value=MagicMock())

    deferred = []
    with (
        patch("moleditpy.ui.custom_interactor_style.QApplication") as mock_qapp,
        patch(
            "moleditpy.ui.custom_interactor_style.pick_atom_index_from_screen",
            return_value=0,
        ),
        patch(
            "moleditpy.ui.custom_interactor_style.QTimer.singleShot",
            side_effect=lambda _ms, fn: deferred.append(fn),
        ),
    ):
        mock_qapp.topLevelWidgets.return_value = []
        style.on_left_button_down(None, None)
    assert len(deferred) == 1
    deferred[0]()  # must not raise
    host.edit_3d_manager.handle_measurement_atom_selection.assert_called_once_with(0)


# ---------------------------------------------------------------------------
# Whole gestures on a real conformer: second button
# ---------------------------------------------------------------------------


class _FlatRenderer:
    """Display = world * 50 px, so 50 px of mouse travel are 1 A."""

    def SetWorldPoint(self, x, y, z, _w):
        self._world = (x, y, z)

    def WorldToDisplay(self):
        self._display = (self._world[0] * 50, self._world[1] * 50, self._world[2])

    def GetDisplayPoint(self):
        return self._display

    def SetDisplayPoint(self, x, y, z):
        self._display = (x, y, z)

    def DisplayToWorld(self):
        self._world = (self._display[0] / 50, self._display[1] / 50, self._display[2])

    def GetWorldPoint(self):
        return (*self._world, 1.0)

    def GetActiveCamera(self):
        camera = MagicMock()
        camera.GetViewUp.return_value = (0.0, 1.0, 0.0)
        camera.GetDirectionOfProjection.return_value = (0.0, 0.0, -1.0)
        return camera


class _Gesture:
    """Drive the real event handlers with a tracked mouse button state."""

    def __init__(self, monkeypatch, group=None, realtime=True, follow=False):
        from rdkit import Chem
        from rdkit.Chem import AllChem

        self.mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        AllChem.EmbedMolecule(self.mol, randomSeed=5)
        self.pushed = 0
        self.events = []
        host = MagicMock()
        view = host.view_3d_manager
        view.current_mol = self.mol
        view.atom_positions_3d = self.positions()
        view.plotter.renderer = _FlatRenderer()
        host.edit_3d_manager.is_3d_edit_mode = group is None
        host.edit_3d_manager.measurement_mode = False
        host.edit_3d_manager.active_3d_dialogs = []
        host.edit_actions_manager.push_undo_state = self._push
        host.get_settings.return_value = {
            "realtime_3d_drag": realtime,
            "rotate_group_follow_mouse": follow,
        }
        host.plugin_manager.invoke_atom_drag_handlers = lambda kind, atoms, positions: (
            self.events.append(kind)
        )
        host.dragged_atom_info = None
        self.dialog = None
        if group is not None:
            self.dialog = _move_dialog(
                group_atoms=set(group),
                picking_enabled=True,
                is_dragging_group_vtk=False,
                is_rotating_group_vtk=False,
                mouse_moved_vtk=False,
                rotation_mouse_moved=False,
            )
            host.edit_3d_manager.active_3d_dialogs = [self.dialog]
        self.style = _style_at(host)
        self.held = Qt.MouseButton.NoButton
        qapp = MagicMock()
        qapp.mouseButtons.side_effect = lambda: self.held
        qapp.keyboardModifiers.return_value = Qt.KeyboardModifier.NoModifier
        module = "moleditpy.ui.custom_interactor_style"
        monkeypatch.setattr(f"{module}.QApplication", qapp)
        monkeypatch.setattr(
            f"{module}.QTimer", MagicMock(singleShot=lambda _ms, call: call())
        )
        monkeypatch.setattr(f"{module}._DRAG_REDRAW_INTERVAL", 0.0)
        monkeypatch.setattr(f"{module}.pick_atom_index_from_screen", lambda *a: 1)

    def _push(self):
        self.pushed += 1

    def positions(self):
        return self.mol.GetConformer().GetPositions().copy()

    def screen(self, idx):
        return self.positions()[idx][:2] * 50

    def _at(self, pos):
        self.style.GetInteractor().GetEventPosition.return_value = tuple(pos)

    def press(self, pos, button=Qt.MouseButton.LeftButton):
        self._at(pos)
        self.held |= button
        if button == Qt.MouseButton.LeftButton:
            self.style.on_left_button_down(None, None)
        else:
            self.style.on_right_button_down(None, None)

    def move(self, *path):
        for pos in path:
            self._at(pos)
            self.style.on_mouse_move(None, None)

    def release(self, pos, button=Qt.MouseButton.LeftButton, reported_as=None):
        self._at(pos)
        self.held &= ~button
        if (reported_as or button) == Qt.MouseButton.LeftButton:
            self.style.on_left_button_up(None, None)
        else:
            self.style.on_right_button_up(None, None)


@pytest.mark.parametrize("group", [None, {0, 1, 3}])
def test_right_click_during_a_left_drag_is_ignored(app, monkeypatch, group):
    """The drag goes on and ends as one undo step.

    The VTK widget reports a release for the button pressed last, so the left
    release arrives as a right one.
    """
    g = _Gesture(monkeypatch, group=group)
    before = g.positions()
    start = g.screen(1)
    right = Qt.MouseButton.RightButton
    g.press(start)
    g.move(start + [20, 0])
    g.press(start + [20, 0], right)
    g.release(start + [20, 0], right)
    assert g.pushed == 0
    g.move(start + [50, 0])
    g.release(start + [50, 0], reported_as=right)
    np.testing.assert_allclose(g.positions()[1] - before[1], [1, 0, 0], atol=1e-9)
    assert g.pushed == 1
    assert (g.events.count("start"), g.events.count("end")) == (1, 1)
    assert g.style._is_dragging_atom is False


def test_left_click_during_a_group_rotation_is_ignored(app, monkeypatch):
    """The other way round; the rotation keeps its group and its undo step."""
    g = _Gesture(monkeypatch, group=set(range(9)))
    before = g.positions()
    left, right = Qt.MouseButton.LeftButton, Qt.MouseButton.RightButton
    g.press((0, 0), right)
    g.move((20, 0))
    g.press((20, 0), left)
    g.release((20, 0), left)
    assert g.dialog.is_rotating_group_vtk is True
    g.move((40, 0))
    g.release((40, 0), right, reported_as=left)
    after = g.positions()
    assert np.abs(after - before).max() > 0.1
    np.testing.assert_allclose(after.mean(axis=0), before.mean(axis=0), atol=1e-9)
    assert g.pushed == 1
    assert (g.events.count("start"), g.events.count("end")) == (1, 1)
    assert g.dialog.is_rotating_group_vtk is False


@pytest.mark.parametrize("follow", [False, True])
def test_group_rotation_released_at_its_start_leaves_no_rest(app, monkeypatch, follow):
    """Back on the start pixel the live rotation is taken back completely."""
    g = _Gesture(monkeypatch, group=set(range(9)), follow=follow)
    before = g.positions()
    right = Qt.MouseButton.RightButton
    start = g.screen(1)
    g.press(start, right)
    g.move(start + [20, 0], start + [40, 0], start + [2, 0])
    assert np.abs(g.positions() - before).max() > 1e-4
    g.release(start, right)
    np.testing.assert_allclose(g.positions(), before, atol=1e-9)


@pytest.mark.parametrize("button", ["LeftButton", "RightButton"])
def test_dialog_opened_during_a_group_drag_does_not_take_it_over(
    app, monkeypatch, button
):
    """The group moves on and the drag ends as one undo step."""
    g = _Gesture(monkeypatch, group={0, 1, 3})
    button = Qt.MouseButton[button]
    start = g.screen(1)
    g.press(start, button)
    g.move(start + [20, 0])
    before = g.positions()
    dialogs = g.style.main_window.edit_3d_manager.active_3d_dialogs
    dialogs.append(SimpleNamespace(picking_enabled=True))
    g.move(start + [50, 0])
    g.release(start + [50, 0], button)
    assert np.abs(g.positions() - before).max() > 0.1
    assert g.pushed == 1
    assert (g.events.count("start"), g.events.count("end")) == (1, 1)
    assert g.dialog.is_dragging_group_vtk is False
    assert g.dialog.is_rotating_group_vtk is False
    assert g.style._find_move_dialog() is None

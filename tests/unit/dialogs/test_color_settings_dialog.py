"""Unit tests for ColorSettingsDialog."""

from unittest.mock import patch, MagicMock

import pytest
from moleditpy.ui.color_settings_dialog import ColorSettingsDialog
from moleditpy.utils.default_settings import DEFAULT_SETTINGS


def test_color_settings_dialog_initialization(app, mock_parser_host):
    """Verify ColorSettingsDialog initializes and parses settings correctly."""
    settings = {"cpk_colors": {"C": "#123456"}, "ball_stick_bond_color": "#aabbcc"}
    dialog = ColorSettingsDialog(current_settings=settings, parent=None)
    mock_parser_host.init_manager.settings.clear()
    mock_parser_host.default_settings = {}
    dialog.parent_window = mock_parser_host

    assert dialog.windowTitle() == "CPK Colors"
    assert "C" in dialog.element_buttons
    # Initial color parsing check usually relies on btn styles, we just ensure it didn't crash
    assert dialog.changed_cpk == {}


@patch("moleditpy.ui.color_settings_dialog.QColorDialog.getColor")
def test_color_settings_dialog_pick_color(mock_get_color, app, mock_parser_host):
    """Verify that clicking an element button updates the changed_cpk dictionary."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    mock_parser_host.init_manager.settings.clear()
    mock_parser_host.default_settings = {}
    dialog.parent_window = mock_parser_host

    # Mock valid color return from QColorDialog
    mock_color = MagicMock()
    mock_color.isValid.return_value = True
    mock_color.name.return_value = "#ff0000"
    mock_color.red.return_value = 255
    mock_color.green.return_value = 0
    mock_color.blue.return_value = 0
    mock_get_color.return_value = mock_color

    btn = dialog.element_buttons["C"]

    with patch.object(dialog, "sender", return_value=btn):
        dialog.on_element_clicked()

    assert dialog.changed_cpk["C"] == "#ff0000"
    assert "background-color: #ff0000" in btn.styleSheet()


def test_color_settings_dialog_reset_all(app, mock_parser_host):
    """Verify reset_all clears changes and sets the reset flag."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    mock_parser_host.init_manager.settings.clear()
    mock_parser_host.default_settings = {}
    dialog.parent_window = mock_parser_host
    dialog.changed_cpk["C"] = "#ff0000"

    dialog.reset_all()

    assert dialog._reset_all_flag is True
    assert dialog.changed_cpk == {}


def test_color_settings_dialog_apply_changes(app, mock_parser_host):
    """Verify that apply_changes pushes updates to the parent window settings."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    mock_parser_host.init_manager.settings.clear()
    mock_parser_host.default_settings = {}
    dialog.parent_window = mock_parser_host
    dialog.changed_cpk["O"] = "#00ff00"
    dialog.changed_bs_color = "#112233"

    # Ensure parent settings is a mock dictionary
    mock_parser_host.init_manager.settings.clear()
    mock_parser_host.default_settings = {}

    dialog.apply_changes()

    assert mock_parser_host.init_manager.settings_dirty is True
    assert mock_parser_host.settings["cpk_colors"]["O"] == "#00ff00"
    assert mock_parser_host.settings["ball_stick_bond_color"] == "#112233"


# ---------------------------------------------------------------------------
# Extended tests (merged from test_color_settings_dialog_extended.py)
# ---------------------------------------------------------------------------


def _make_parent():
    parent = MagicMock()
    parent.init_manager.settings = dict(DEFAULT_SETTINGS)
    parent.init_manager.settings["cpk_colors"] = {}
    parent.default_settings = dict(DEFAULT_SETTINGS)
    parent.view_3d_manager.current_mol = None
    parent.statusBar.return_value = MagicMock()
    return parent


@patch("moleditpy.ui.color_settings_dialog.QColorDialog.getColor")
def test_pick_bs_bond_color_valid_updates_changed_bs(mock_get, app):
    """A valid colour from QColorDialog is stored in changed_bs_color."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    mock_color = MagicMock()
    mock_color.isValid.return_value = True
    mock_color.name.return_value = "#aabbcc"
    mock_get.return_value = mock_color

    dialog.pick_bs_bond_color()
    assert dialog.changed_bs_color == "#aabbcc"
    assert "background-color: #aabbcc" in dialog.bs_button.styleSheet()


@patch("moleditpy.ui.color_settings_dialog.QColorDialog.getColor")
def test_pick_bs_bond_color_invalid_no_change(mock_get, app):
    """An invalid colour from QColorDialog leaves changed_bs_color as None."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    mock_color = MagicMock()
    mock_color.isValid.return_value = False
    mock_get.return_value = mock_color

    dialog.pick_bs_bond_color()
    assert dialog.changed_bs_color is None


def test_reset_all_with_parent_uses_default_bond_color(app):
    """reset_all uses the parent's default_settings bond colour when available."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = MagicMock()
    parent.default_settings = {"ball_stick_bond_color": "#123456"}
    dialog.parent_window = parent

    dialog.reset_all()

    assert dialog.changed_bs_color == "#123456"
    assert "background-color: #123456" in dialog.bs_button.styleSheet()


def test_reset_all_without_parent_defaults_to_gray(app):
    """reset_all falls back to #7F7F7F when no parent window is set."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    dialog.parent_window = None

    dialog.reset_all()

    assert dialog.changed_bs_color == "#7F7F7F"
    assert "background-color: #7f7f7f" in dialog.bs_button.styleSheet().lower()


def test_reset_all_restores_element_buttons(app):
    """reset_all clears changed_cpk and sets the reset flag."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    dialog.parent_window = None
    dialog.changed_cpk["C"] = "#ff0000"

    dialog.reset_all()

    assert dialog.changed_cpk == {}
    assert dialog._reset_all_flag is True


def test_apply_changes_no_parent_returns_early(app):
    """apply_changes is a no-op when parent_window is None."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    dialog.parent_window = None
    dialog.apply_changes()  # should not raise


def test_apply_changes_reset_flag_deletes_cpk_colors(app):
    """apply_changes with _reset_all_flag removes cpk_colors from settings."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = _make_parent()
    parent.init_manager.settings["cpk_colors"] = {"C": "#ff0000"}
    dialog.parent_window = parent
    dialog._reset_all_flag = True

    dialog.apply_changes()

    assert "cpk_colors" not in parent.init_manager.settings


def test_apply_changes_with_mol_calls_draw_molecule_3d(app):
    """apply_changes triggers a 3D redraw when a molecule is loaded."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = _make_parent()
    mol = MagicMock()
    parent.view_3d_manager.current_mol = mol
    dialog.parent_window = parent
    dialog.changed_cpk["C"] = "#ff0000"

    dialog.apply_changes()

    parent.view_3d_manager.draw_molecule_3d.assert_called()


def test_apply_changes_reset_flag_resets_bond_color(app):
    """apply_changes with _reset_all_flag resets ball-stick bond colour to default."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = _make_parent()
    dialog.parent_window = parent
    dialog._reset_all_flag = True
    dialog.changed_bs_color = None  # no explicit bs change

    dialog.apply_changes()

    assert parent.init_manager.settings.get("ball_stick_bond_color") == "#7F7F7F"


def test_apply_changes_updates_2d_scene_items(app):
    """apply_changes calls update_style on 2D scene items that support it."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = _make_parent()
    dialog.parent_window = parent

    item_with_style = MagicMock()
    item_with_style.update_style = MagicMock()
    del item_with_style.update  # force update_style path
    item_plain = MagicMock()
    del item_plain.update_style  # no update_style → falls back to update()

    scene = MagicMock()
    scene.items.return_value = [item_with_style, item_plain]
    parent.init_manager.scene = scene

    dialog.apply_changes()

    item_with_style.update_style.assert_called()


def test_apply_changes_calls_update_cpk_colors(app):
    """apply_changes always calls update_cpk_colors_from_settings on the parent."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = _make_parent()
    dialog.parent_window = parent

    dialog.apply_changes()

    parent.init_manager.update_cpk_colors_from_settings.assert_called()


def test_apply_changes_calls_save_settings_when_cpk_changed(app):
    """apply_changes calls save_settings when CPK colours have changed."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = _make_parent()
    dialog.parent_window = parent
    dialog.changed_cpk["N"] = "#0000ff"

    dialog.apply_changes()

    parent.init_manager.save_settings.assert_called()


def test_accept_calls_apply_then_super(app):
    """accept() calls apply_changes before delegating to QDialog.accept."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    dialog.parent_window = None

    with (
        patch.object(dialog, "apply_changes") as mock_apply,
        patch("moleditpy.ui.color_settings_dialog.QDialog.accept") as mock_super,
    ):
        dialog.accept()

    mock_apply.assert_called_once()
    mock_super.assert_called_once()


@patch("moleditpy.ui.color_settings_dialog.QColorDialog.getColor")
def test_on_element_clicked_invalid_color_no_change(mock_get, app):
    """on_element_clicked does not update changed_cpk when the colour dialog is cancelled."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    mock_color = MagicMock()
    mock_color.isValid.return_value = False
    mock_get.return_value = mock_color

    btn = dialog.element_buttons["C"]
    with patch.object(dialog, "sender", return_value=btn):
        dialog.on_element_clicked()

    assert "C" not in dialog.changed_cpk


def test_init_cpk_override_applied_to_button(app):
    """CPK colour overrides in current_settings are reflected in button styles on init."""
    settings = {"cpk_colors": {"C": "#112233"}}
    dialog = ColorSettingsDialog(current_settings=settings, parent=None)
    style = dialog.element_buttons["C"].styleSheet()
    assert "#112233" in style


def test_element_color_change_is_saved_to_disk(app):
    """A changed element colour reaches save_settings() with the dirty flag set.

    The dialog used to set settings_dirty on the main window, a stray
    attribute. InitManager.save_settings() returns early unless its own
    flag is set, so the colour was never written and was lost on restart.
    """
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = _make_parent()
    parent.init_manager.settings_dirty = False
    saved_dirty = []
    parent.init_manager.save_settings.side_effect = lambda: saved_dirty.append(
        parent.init_manager.settings_dirty
    )
    dialog.parent_window = parent
    dialog.changed_cpk["O"] = "#00ff00"

    dialog.apply_changes()

    assert saved_dirty == [True]


@pytest.mark.parametrize("change", ["reset", "bond"])
def test_reset_and_bond_color_are_saved_to_disk(app, change):
    """Both were written only when the program was closed normally."""
    dialog = ColorSettingsDialog(current_settings={}, parent=None)
    parent = _make_parent()
    parent.init_manager.settings = {"cpk_colors": {"C": "#112233"}}
    parent.init_manager.settings_dirty = False
    saved = []
    parent.init_manager.save_settings.side_effect = lambda: saved.append(
        (parent.init_manager.settings_dirty, dict(parent.init_manager.settings))
    )
    dialog.parent_window = parent
    if change == "reset":
        dialog.reset_all()
        expected = {"ball_stick_bond_color": dialog.changed_bs_color}
    else:
        dialog.changed_bs_color = "#445566"
        expected = {
            "cpk_colors": {"C": "#112233"},
            "ball_stick_bond_color": "#445566",
        }

    dialog.apply_changes()

    assert saved == [(True, expected)]

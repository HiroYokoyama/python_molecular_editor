"""Settings reach the disk whole, also those of plugins and after a reset."""

import json
import os
from unittest.mock import MagicMock

import pytest
from PySide6.QtCore import QEvent
from PySide6.QtWidgets import QDialog, QMessageBox

from moleditpy.plugins.plugin_interface import PluginContext


@pytest.fixture
def settings(window):
    """The window's settings manager, a reader of its file and a plugin context."""
    manager = window.init_manager
    plugin_manager = MagicMock()
    plugin_manager.get_main_window.return_value = window

    def disk():
        with open(manager.settings_file, encoding="utf-8") as f:
            return json.load(f)

    return manager, disk, PluginContext(plugin_manager, "Sett")


def test_a_value_json_cannot_write_leaves_the_settings_file_alone(settings):
    manager, disk, context = settings
    context.set_setting("count", 1)
    manager.save_settings()
    before = disk()

    with pytest.raises(TypeError):
        context.set_setting("elements", {"C", "H"})
    assert context.get_setting("elements") is None

    # Stored past the API: the file on the disk stays complete
    manager.settings["elements"] = {"C", "H"}
    manager.settings_dirty = True
    manager.save_settings()
    assert disk() == before


def test_an_interrupted_write_leaves_the_settings_file_alone(settings, monkeypatch):
    manager, disk, context = settings
    context.set_setting("count", 1)
    manager.save_settings()
    before = disk()
    context.set_setting("count", 2)

    monkeypatch.setattr(os, "fsync", MagicMock(side_effect=OSError("disk full")))
    manager.save_settings()
    assert disk() == before
    assert os.listdir(manager.settings_dir) == ["settings.json"]

    monkeypatch.undo()
    manager.save_settings()
    assert disk()["plugin.Sett.count"] == 2


def test_a_protected_settings_file_is_kept(settings, monkeypatch, caplog):
    manager, disk, context = settings
    context.set_setting("count", 1)
    manager.save_settings()
    # Not chmod: root, who may run the tests, can write to any file.
    refuse = MagicMock(side_effect=PermissionError("read-only"))
    monkeypatch.setattr("moleditpy.ui.save_path.open", refuse, raising=False)
    context.set_setting("count", 2)
    manager.save_settings()

    assert disk()["plugin.Sett.count"] == 1
    assert os.listdir(manager.settings_dir) == ["settings.json"]
    assert "Error saving settings: read-only" in caplog.text


@pytest.mark.skipif(os.name == "nt", reason="needs symbolic links and file modes")
def test_a_linked_settings_file_stays_a_link_with_its_mode(settings, tmp_path):
    manager, disk, context = settings
    target = tmp_path / "dotfiles.json"
    target.write_text("{}")
    target.chmod(0o600)
    os.makedirs(manager.settings_dir, exist_ok=True)
    os.symlink(target, manager.settings_file)

    context.set_setting("count", 1)
    manager.save_settings()

    assert os.path.islink(manager.settings_file)
    assert json.loads(target.read_text())["plugin.Sett.count"] == 1
    assert target.stat().st_mode & 0o777 == 0o600


@pytest.mark.skipif(os.name == "nt", reason="needs file modes")
def test_the_temporary_settings_file_is_private(settings, monkeypatch):
    manager, disk, context = settings
    modes = []
    monkeypatch.setattr(
        os, "fsync", lambda fd: modes.append(os.fstat(fd).st_mode & 0o777)
    )
    context.set_setting("count", 1)
    manager.save_settings()

    assert modes == [0o600]
    assert disk()["plugin.Sett.count"] == 1


def test_a_list_changed_in_place_and_stored_again_is_saved(settings):
    manager, disk, context = settings
    context.set_setting("recent", ["a"])
    manager.save_settings()

    recent = context.get_setting("recent")
    recent.append("b")
    context.set_setting("recent", recent)
    manager.save_settings()

    assert disk()["plugin.Sett.recent"] == ["a", "b"]


def test_a_setting_stored_while_a_window_closes_is_saved(window, settings, qtbot):
    _manager, disk, context = settings

    class PluginWindow(QDialog):
        def closeEvent(self, event):
            context.set_setting("geometry", "stored at close")
            super().closeEvent(event)

    dialog = PluginWindow(window)
    qtbot.addWidget(dialog)
    dialog.show()

    assert window.ui_manager.handle_close_event(QEvent(QEvent.Type.Close))

    assert disk()["plugin.Sett.geometry"] == "stored at close"


def test_reset_all_settings_unchecks_show_chiral_labels(window, settings):
    manager, _disk, _context = settings
    manager.toggle_chiral_action.trigger()
    assert window.view_3d_manager.show_chiral_labels

    manager.reset_all_settings_menu()

    assert not window.view_3d_manager.show_chiral_labels
    assert not manager.toggle_chiral_action.isChecked()


def test_reset_reports_a_locked_settings_file(settings, monkeypatch):
    manager, disk, context = settings
    context.set_setting("count", 1)
    manager.save_settings()
    warning, information = MagicMock(), MagicMock()
    monkeypatch.setattr(QMessageBox, "warning", warning)
    monkeypatch.setattr(QMessageBox, "information", information)
    monkeypatch.setattr(os, "remove", MagicMock(side_effect=PermissionError("in use")))

    manager.reset_all_settings_menu()

    assert warning.call_args[0][1] == "Reset Failed"
    information.assert_not_called()
    assert disk()["plugin.Sett.count"] == 1
    assert context.get_setting("count") == 1


def test_a_missing_command_line_file_is_reported(window, tmp_path):
    window.init_manager.load_command_line_file(str(tmp_path / "benzen.mol"))
    assert "File not found" in window.statusBar().currentMessage()
    assert "benzen.mol" in window.statusBar().currentMessage()

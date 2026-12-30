"""Unit tests for PluginManagerWindow drag-and-drop and UI behavior."""

import logging
from unittest.mock import MagicMock, patch

import pytest
from PySide6.QtCore import Qt, QMimeData
from PySide6.QtGui import QDragEnterEvent, QDropEvent
from PySide6.QtWidgets import QCheckBox, QMessageBox, QPushButton, QWidget

from moleditpy.plugins.plugin_manager_window import PluginManagerWindow


@pytest.fixture
def mock_plugin_manager():
    manager = MagicMock()
    manager.plugin_dir = "/fake/plugins"
    manager.last_installed_entries = []
    manager.plugins = [
        {
            "name": "Test Plugin 1",
            "version": "1.0",
            "author": "Author A",
            "status": "Loaded",
            "filepath": "/fake/plugins/plugin1.py",
            "description": "Desc 1",
        },
        {
            "name": "Test Plugin 2",
            "version": "2.0",
            "author": "Author B",
            "status": "Error",
            "filepath": "/fake/plugins/plugin2.py",
            "description": "Desc 2",
        },
        {
            "name": "Package Plugin",
            "version": "1.1",
            "author": "Author C",
            "status": "No Entry Point",
            "filepath": "/fake/plugins/pkg_plugin/__init__.py",
            "description": "Desc 3",
        },
    ]
    return manager


def test_init_and_refresh(mock_plugin_manager, qtbot):
    """PluginManagerWindow initialises with correct title, row count, and status colours."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    assert window.windowTitle() == "Plugin Manager"
    assert window.table.rowCount() == 3
    assert window.table.columnCount() == 7

    # Check status column (index 1) colors
    assert window.table.item(0, 1).text() == "Loaded"
    assert window.table.item(0, 1).foreground().color() == Qt.GlobalColor.darkGreen
    assert window.table.item(1, 1).text() == "Error"
    assert window.table.item(1, 1).foreground().color() == Qt.GlobalColor.red
    assert window.table.item(2, 1).text() == "No Entry Point"
    assert window.table.item(2, 1).foreground().color() == Qt.GlobalColor.gray

    # Check relative path resolution (column 5)
    assert window.table.item(0, 5).text() == "plugin1.py"
    # Column 0 is the Enabled checkbox
    checkbox = window._status_checkbox(0)
    assert isinstance(checkbox, QCheckBox)
    assert checkbox.isChecked()


def test_status_checkbox_is_horizontal_cell_widget(mock_plugin_manager, qtbot):
    """The status toggle is a clean centered QCheckBox in the Enabled column."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    checkbox = window._status_checkbox(0)
    assert isinstance(checkbox, QCheckBox)
    assert checkbox.text() == ""
    assert checkbox.toolTip() == "Enable or disable this plugin"


def test_refresh_relative_path_error(mock_plugin_manager, qtbot):
    """When os.path.relpath raises ValueError, the filepath column falls back to basename."""
    # If relpath throws exception it shows basename
    mock_plugin_manager.plugins = [{"filepath": "plugin3.py"}]
    with patch("os.path.relpath", side_effect=ValueError):
        window = PluginManagerWindow(mock_plugin_manager)
        qtbot.addWidget(window)
        assert window.table.item(0, 5).text() == "plugin3.py"


def test_update_button_state(mock_plugin_manager, qtbot):
    """Remove button is disabled initially and enabled after a row is selected."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    assert not window.btn_remove.isEnabled()
    window.table.selectRow(0)
    window.table.itemSelectionChanged.emit()
    assert window.btn_remove.isEnabled()


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
def test_on_reload_main_window_present(mock_info, mock_plugin_manager, qtbot):
    """on_reload discovers plugins with the main window and shows an info message."""
    mock_plugin_manager.main_window = MagicMock()
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.on_reload()
    mock_plugin_manager.discover_plugins.assert_called_with(
        mock_plugin_manager.main_window
    )
    mock_info.assert_called_once()

    # test silent reload
    mock_info.reset_mock()
    window.on_reload(silent=True)
    mock_info.assert_not_called()


def test_on_reload_no_main_window(mock_plugin_manager, qtbot):
    """on_reload calls discover_plugins without arguments when main_window is None."""
    mock_plugin_manager.main_window = None
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    with patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information"):
        window.on_reload()
    mock_plugin_manager.discover_plugins.assert_called_with()


@patch("moleditpy.plugins.plugin_manager_window.QDesktopServices.openUrl")
def test_explore_plugins_online(mock_open_url, mock_plugin_manager, qtbot):
    """The Explore button opens the plugin explorer URL in the system browser."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    children = window.findChildren(type(window.btn_remove))
    btn = [b for b in children if "Explore" in b.text()][0]
    btn.click()
    mock_open_url.assert_called_once()
    assert (
        "https://hiroyokoyama.github.io/moleditpy-plugins/explorer/"
        in mock_open_url.call_args[0][0].url()
    )


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.warning")
def test_on_remove_plugin_no_selection(mock_warn, mock_plugin_manager, qtbot):
    """on_remove_plugin shows a warning when no plugin row is selected."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.on_remove_plugin()
    mock_warn.assert_called_with(window, "Warning", "Please select a plugin to remove.")


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
@patch("os.path.exists", return_value=True)
@patch("os.remove")
def test_on_remove_plugin_single_file(
    mock_remove, mock_exists, mock_info, mock_question, mock_plugin_manager, qtbot
):
    """on_remove_plugin removes a single-file plugin by calling os.remove."""
    mock_question.return_value = QMessageBox.StandardButton.Yes
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.table.selectRow(0)
    window.on_remove_plugin()

    mock_remove.assert_called_with("/fake/plugins/plugin1.py")
    mock_info.assert_called()


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.critical")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
@patch("os.path.exists", return_value=True)
@patch("os.remove", side_effect=PermissionError("file is in use"))
def test_on_remove_plugin_failure_is_reported(
    mock_remove,
    mock_exists,
    mock_info,
    mock_question,
    mock_critical,
    mock_plugin_manager,
    qtbot,
):
    """A delete that fails (locked or read-only file) tells the user.

    It used to be logged only, so clicking Yes appeared to do nothing.
    """
    mock_question.return_value = QMessageBox.StandardButton.Yes
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.table.selectRow(0)
    window.on_remove_plugin()

    mock_critical.assert_called_once()
    assert "file is in use" in mock_critical.call_args[0][2]
    mock_info.assert_not_called()


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
@patch("os.path.exists", return_value=True)
@patch("shutil.rmtree")
def test_on_remove_plugin_package(
    mock_rmtree, mock_exists, mock_info, mock_question, mock_plugin_manager, qtbot
):
    """on_remove_plugin removes a package plugin by calling shutil.rmtree on its directory."""
    mock_question.return_value = QMessageBox.StandardButton.Yes
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.table.selectRow(2)
    window.on_remove_plugin()

    mock_rmtree.assert_called_with("/fake/plugins/pkg_plugin")
    mock_info.assert_called()


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.critical")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("os.path.exists", return_value=True)
@patch("os.remove", side_effect=PermissionError("Remove error"))
def test_on_remove_plugin_error(
    mock_remove,
    mock_exists,
    mock_question,
    mock_critical,
    mock_plugin_manager,
    qtbot,
    caplog,
):
    """on_remove_plugin logs the error when os.remove raises OSError.

    It now also shows an error dialog (patched here, or it would block).
    """
    mock_question.return_value = QMessageBox.StandardButton.Yes
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.table.selectRow(0)
    with caplog.at_level(logging.ERROR):
        window.on_remove_plugin()

    assert "Failed to delete plugin: Remove error" in caplog.text
    mock_critical.assert_called_once()


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.warning")
@patch("os.path.exists", return_value=False)
def test_on_remove_plugin_not_exists(
    mock_exists, mock_warn, mock_plugin_manager, qtbot
):
    """on_remove_plugin shows a warning when the plugin file does not exist."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.table.selectRow(0)
    window.on_remove_plugin()

    # Needs to match the call
    mock_warn.assert_called()


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
def test_show_plugin_details(mock_info, mock_plugin_manager, qtbot):
    """show_plugin_details displays an information dialog containing the plugin name."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    item = window.table.item(0, 0)
    window.show_plugin_details(item)
    mock_info.assert_called_once()
    assert "Test Plugin 1" in mock_info.call_args[0][2]


def test_drag_enter_event(mock_plugin_manager, qtbot):
    """dragEnterEvent accepts URLs and ignores non-URL mime data."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    event = MagicMock(spec=QDragEnterEvent)
    mime_data = MagicMock(spec=QMimeData)
    mime_data.hasUrls.return_value = True
    event.mimeData.return_value = mime_data

    window.dragEnterEvent(event)
    event.accept.assert_called_once()

    mime_data.hasUrls.return_value = False
    event.reset_mock()
    window.dragEnterEvent(event)
    event.ignore.assert_called_once()


@patch("os.path.isfile")
@patch("os.path.isdir")
@patch("os.path.exists")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
def test_drop_event_valid_files(
    mock_info,
    mock_question,
    mock_exists,
    mock_isdir,
    mock_isfile,
    mock_plugin_manager,
    qtbot,
):
    """Dropping a .py file installs it and shows a success info message."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    mock_plugin_manager.compute_sha256 = MagicMock(return_value="abc")

    mock_plugin_manager.get_plugin_info_safe.return_value = {
        "name": "Dropped",
        "version": "1.0",
        "author": "me",
        "description": "desc",
    }
    mock_plugin_manager.install_plugin.return_value = (True, "Installed fine")

    mock_question.return_value = QMessageBox.StandardButton.Yes

    # Make dropping a .py file valid
    mock_isfile.return_value = True
    mock_isdir.return_value = False

    event = MagicMock(spec=QDropEvent)
    mime_data = MagicMock(spec=QMimeData)
    url_mock = MagicMock()
    url_mock.toLocalFile.return_value = "/some/file.py"
    mime_data.urls.return_value = [url_mock]
    event.mimeData.return_value = mime_data

    window.dropEvent(event)

    mock_plugin_manager.install_plugin.assert_called_once_with(
        "/some/file.py", reload_plugins=False
    )
    mock_info.assert_called_once()
    assert "Installed fine" in mock_info.call_args[0][2]


@patch("os.path.isfile")
@patch("os.path.isdir")
@patch("os.path.exists")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
def test_drop_event_init_py_package(
    mock_info,
    mock_question,
    mock_exists,
    mock_isdir,
    mock_isfile,
    mock_plugin_manager,
    qtbot,
):
    """Dropping an __init__.py file installs its parent folder as a package."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    mock_plugin_manager.compute_sha256 = MagicMock(return_value="abc")

    mock_plugin_manager.get_plugin_info_safe.return_value = {
        "name": "Pkg",
        "version": "1.0",
        "author": "me",
        "description": "",
    }
    mock_plugin_manager.install_plugin.return_value = (False, "Error inst")

    mock_question.return_value = QMessageBox.StandardButton.Yes

    # __init__.py converts to folder
    def isfile_side(x):
        return True

    def isdir_side(x):
        return False

    def exists_side(x):
        return True

    mock_isfile.side_effect = isfile_side
    mock_isdir.side_effect = isdir_side
    mock_exists.side_effect = exists_side

    event = MagicMock(spec=QDropEvent)
    mime_data = MagicMock(spec=QMimeData)
    url_mock = MagicMock()
    url_mock.toLocalFile.return_value = "/some/folder/__init__.py"
    mime_data.urls.return_value = [url_mock]
    event.mimeData.return_value = mime_data

    window.dropEvent(event)

    mock_plugin_manager.install_plugin.assert_called_once_with(
        "/some/folder", reload_plugins=False
    )
    assert "Error inst" in mock_info.call_args[0][2]


@patch("os.path.isfile")
@patch("os.path.isdir")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
def test_drop_event_zip_file(
    mock_info, mock_question, mock_isdir, mock_isfile, mock_plugin_manager, qtbot
):
    """Dropping a .zip file installs it via install_plugin."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    mock_plugin_manager.compute_sha256 = MagicMock(return_value="abc")
    mock_plugin_manager.install_plugin.return_value = (True, "")
    mock_question.return_value = QMessageBox.StandardButton.Yes

    mock_isfile.return_value = True
    mock_isdir.return_value = False

    event = MagicMock(spec=QDropEvent)
    url_mock = MagicMock()
    url_mock.toLocalFile.return_value = "/some/file.zip"
    event.mimeData.return_value = MagicMock(urls=lambda: [url_mock])

    window.dropEvent(event)
    mock_plugin_manager.install_plugin.assert_called_with(
        "/some/file.zip", reload_plugins=False
    )


@patch("os.path.isdir")
@patch("os.path.isfile")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
def test_drop_event_pure_folder(
    mock_info, mock_question, mock_isfile, mock_isdir, mock_plugin_manager, qtbot
):
    """Dropping a directory installs it directly via install_plugin."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    mock_plugin_manager.compute_sha256 = MagicMock(return_value="abc")
    mock_plugin_manager.install_plugin.return_value = (True, "Installed folder")
    mock_question.return_value = QMessageBox.StandardButton.Yes

    mock_isfile.return_value = False
    mock_isdir.return_value = True

    event = MagicMock(spec=QDropEvent)
    url_mock = MagicMock()
    url_mock.toLocalFile.return_value = "/some/plugin_folder"
    event.mimeData.return_value = MagicMock(urls=lambda: [url_mock])

    window.dropEvent(event)
    mock_plugin_manager.install_plugin.assert_called_with(
        "/some/plugin_folder", reload_plugins=False
    )


def test_close_persists_disabled_paths_and_reloads_once(mock_plugin_manager, qtbot):
    """Persists disabled plugin paths and reloads only once when closing."""
    mock_plugin_manager.main_window = None
    mock_plugin_manager.plugin_path_key.side_effect = lambda filepath: filepath.rsplit(
        "/", 1
    )[-1]
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window._status_checkbox(0).setChecked(False)
    window.done(0)
    window.done(0)

    mock_plugin_manager.save_disabled_plugins.assert_called_once_with({"plugin1.py"})
    mock_plugin_manager.discover_plugins.assert_called_once_with()
    mock_plugin_manager.rebuild_plugin_menus.assert_not_called()


def test_close_with_main_window_reloads_and_rebuilds_menus(mock_plugin_manager, qtbot):
    """Persists preferences and rebuilds plugin menus when closing."""
    mock_main_window = MagicMock()
    mock_plugin_manager.main_window = mock_main_window
    mock_plugin_manager.plugin_path_key.side_effect = lambda filepath: filepath.rsplit(
        "/", 1
    )[-1]
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window._status_checkbox(0).setChecked(False)
    window.done(0)

    mock_plugin_manager.save_disabled_plugins.assert_called_once_with({"plugin1.py"})
    mock_plugin_manager.discover_plugins.assert_called_once_with(mock_main_window)
    mock_plugin_manager.rebuild_plugin_menus.assert_called_once_with()


def test_close_hides_the_dialog_before_rediscovering(mock_plugin_manager, qtbot):
    """The dialog must be closed before discovery re-runs plugin initialize().

    Discovery executes every plugin's initialize(); one that raises its own
    dialog would sit behind this window while it is still modal and visible.
    """
    mock_plugin_manager.main_window = MagicMock()
    visible_during_discovery = []
    mock_plugin_manager.discover_plugins.side_effect = lambda *a, **k: (
        visible_during_discovery.append(window.isVisible())
    )
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    window.show()

    window._status_checkbox(0).setChecked(False)
    window.done(0)

    assert visible_during_discovery == [False]


def test_close_without_changes_saves_but_does_not_reload(mock_plugin_manager, qtbot):
    """Closing an unchanged dialog must not re-run plugin discovery.

    Discovery re-runs every plugin's initialize(); the Plugin Installer
    only pays that on close when something was installed, and this
    dialog now follows the same rule.
    """
    mock_plugin_manager.main_window = MagicMock()
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.done(0)

    mock_plugin_manager.save_disabled_plugins.assert_called_once()
    mock_plugin_manager.discover_plugins.assert_not_called()
    mock_plugin_manager.rebuild_plugin_menus.assert_not_called()


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
@patch("os.path.exists", return_value=True)
@patch("os.remove")
def test_remove_defers_the_reload_to_close(
    mock_remove, mock_exists, mock_info, mock_question, mock_plugin_manager, qtbot
):
    """A removal deletes the file at once but reloads only on close."""
    mock_question.return_value = QMessageBox.StandardButton.Yes
    mock_plugin_manager.main_window = MagicMock()
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.table.selectRow(0)
    window.on_remove_plugin()

    mock_remove.assert_called_once_with("/fake/plugins/plugin1.py")
    mock_plugin_manager.discover_plugins.assert_not_called()
    assert window.table.rowCount() == 2

    window.done(0)
    mock_plugin_manager.discover_plugins.assert_called_once_with(
        mock_plugin_manager.main_window
    )


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
@patch("os.path.exists", return_value=True)
@patch("os.remove")
def test_remove_preserves_pending_checkbox_choices(
    mock_remove, mock_exists, mock_info, mock_question, mock_plugin_manager, qtbot
):
    """Removing one plugin must not re-enable another the user unchecked.

    The table is rebuilt from the registry on removal; without carrying
    the pending choices over, an unchecked plugin became checked again
    and closing the dialog saved it as enabled.
    """
    mock_question.return_value = QMessageBox.StandardButton.Yes
    mock_plugin_manager.main_window = None
    mock_plugin_manager.plugin_path_key.side_effect = lambda filepath: filepath.rsplit(
        "/", 1
    )[-1]
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window._status_checkbox(1).setChecked(False)
    window.table.selectRow(0)
    window.on_remove_plugin()

    assert window.table.rowCount() == 2
    # Plugin 2 is now the first row, and it is still unchecked.
    assert window.table.item(0, 2).text() == "Test Plugin 2"
    assert not window._status_checkbox(0).isChecked()

    window.done(0)
    mock_plugin_manager.save_disabled_plugins.assert_called_once_with({"plugin2.py"})


def test_reload_button_applies_changes_so_close_does_not_repeat_them(
    mock_plugin_manager, qtbot
):
    """After an explicit reload, closing must not discover a second time."""
    mock_plugin_manager.main_window = None
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window._status_checkbox(0).setChecked(False)
    window.on_reload(silent=True)
    window.done(0)

    mock_plugin_manager.discover_plugins.assert_called_once_with()


def test_drop_install_flags_a_reload_on_close(mock_plugin_manager, qtbot):
    """A successful drop-install is applied when the dialog closes."""
    mock_plugin_manager.main_window = MagicMock()
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    mock_plugin_manager.compute_sha256 = MagicMock(return_value="abc")
    mock_plugin_manager.get_plugin_info_safe.return_value = {
        "name": "Dropped",
        "version": "1.0",
        "author": "me",
        "description": "desc",
    }
    mock_plugin_manager.install_plugin.return_value = (True, "Installed fine")

    event = MagicMock(spec=QDropEvent)
    url_mock = MagicMock()
    url_mock.toLocalFile.return_value = "/some/file.py"
    event.mimeData.return_value = MagicMock(urls=lambda: [url_mock])

    with (
        patch.object(QMessageBox, "question") as ask,
        patch.object(QMessageBox, "information"),
    ):
        ask.return_value = QMessageBox.StandardButton.Yes
        with (
            patch("os.path.isfile", return_value=True),
            patch("os.path.isdir", return_value=False),
        ):
            window.dropEvent(event)

    assert window._needs_plugin_reload
    window.done(0)
    mock_plugin_manager.discover_plugins.assert_called_once_with(
        mock_plugin_manager.main_window
    )


def test_drop_install_lists_a_pending_row_until_close(mock_plugin_manager, qtbot):
    """A drop-installed plugin is listed as Pending in the same session.

    Discovery stays deferred to close; the row is built from the safe
    metadata parse, so no plugin code runs before the reload.
    """
    mock_plugin_manager.main_window = None
    mock_plugin_manager.last_installed_path = "/fake/plugins/file.py"
    mock_plugin_manager.compute_sha256 = MagicMock(return_value="abc")
    mock_plugin_manager.get_plugin_info_safe.return_value = {
        "name": "Dropped",
        "version": "1.0",
        "author": "me",
        "description": "desc",
    }
    mock_plugin_manager.install_plugin.return_value = (True, "Installed fine")
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    rows_before = window.table.rowCount()

    event = MagicMock(spec=QDropEvent)
    url_mock = MagicMock()
    url_mock.toLocalFile.return_value = "/some/file.py"
    event.mimeData.return_value = MagicMock(urls=lambda: [url_mock])

    with (
        patch.object(QMessageBox, "question") as ask,
        patch.object(QMessageBox, "information"),
        patch("os.path.isfile", return_value=True),
        patch("os.path.isdir", return_value=False),
    ):
        ask.return_value = QMessageBox.StandardButton.Yes
        window.dropEvent(event)

    assert window.table.rowCount() == rows_before + 1
    pending_row = rows_before
    assert window.table.item(pending_row, 1).text() == "Pending"
    assert window.table.item(pending_row, 2).text() == "Dropped"
    assert window._plugin_for_row(pending_row)["filepath"] == "/fake/plugins/file.py"
    mock_plugin_manager.discover_plugins.assert_not_called()


def test_drop_install_over_a_loaded_plugin_stays_pending(mock_plugin_manager, qtbot):
    """Reinstalling over a discovered plugin shadows the stale entry.

    The replacement is not loaded until close, so the row must show the
    new plugin as Pending rather than the old discovery as Loaded.
    """
    mock_plugin_manager.main_window = None
    mock_plugin_manager.last_installed_path = "/fake/plugins/plugin1.py"
    mock_plugin_manager.compute_sha256 = MagicMock(return_value="abc")
    mock_plugin_manager.get_plugin_info_safe.return_value = {
        "name": "Test Plugin 1",
        "version": "1.1",
        "author": "Author A",
        "description": "Desc 1",
    }
    mock_plugin_manager.install_plugin.return_value = (True, "Installed fine")
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    rows_before = window.table.rowCount()

    event = MagicMock(spec=QDropEvent)
    url_mock = MagicMock()
    url_mock.toLocalFile.return_value = "/some/plugin1.py"
    event.mimeData.return_value = MagicMock(urls=lambda: [url_mock])

    with (
        patch.object(QMessageBox, "question") as ask,
        patch.object(QMessageBox, "information"),
        patch("os.path.isfile", return_value=True),
        patch("os.path.isdir", return_value=False),
    ):
        ask.return_value = QMessageBox.StandardButton.Yes
        window.dropEvent(event)

    assert window.table.rowCount() == rows_before
    rows = [
        row
        for row in range(window.table.rowCount())
        if window._plugin_for_row(row)["filepath"] == "/fake/plugins/plugin1.py"
    ]
    assert len(rows) == 1
    assert window.table.item(rows[0], 1).text() == "Pending"
    assert window._plugin_for_row(rows[0])["version"] == "1.1"
    mock_plugin_manager.discover_plugins.assert_not_called()

    window.done(0)
    mock_plugin_manager.discover_plugins.assert_called_once_with()
    assert window._pending_plugins == []


def test_remove_a_pending_install_deletes_its_file(mock_plugin_manager, qtbot):
    """A pending row can be removed in the session that installed it."""
    mock_plugin_manager.main_window = None
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    window._pending_plugins = [
        {
            "name": "Dropped",
            "version": "1.0",
            "author": "me",
            "description": "desc",
            "filepath": "/fake/plugins/file.py",
            "status": "Pending",
            "disabled": False,
        }
    ]
    window.refresh_plugin_list()
    row = window.table.rowCount() - 1
    window.table.selectRow(row)

    with (
        patch.object(QMessageBox, "question") as ask,
        patch.object(QMessageBox, "information"),
        patch("os.path.exists", return_value=True),
        patch("os.remove") as remove,
    ):
        ask.return_value = QMessageBox.StandardButton.Yes
        window.on_remove_plugin()

    remove.assert_called_once_with("/fake/plugins/file.py")
    assert window._pending_plugins == []
    assert window.table.rowCount() == row


def test_checkbox_states_fall_back_to_the_row_plugin(mock_plugin_manager, qtbot):
    """A row whose location item carries no filepath still reports its choice.

    The filepath is then taken from the plugin behind the row, so a
    refresh cannot lose the pending choice.
    """
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    window._status_checkbox(1).setChecked(False)
    window.table.item(1, 5).setData(Qt.ItemDataRole.UserRole, None)

    states = window._current_checkbox_states()

    assert states["/fake/plugins/plugin2.py"] is False
    assert states["/fake/plugins/plugin1.py"] is True


def test_checkbox_states_skip_rows_without_a_checkbox(mock_plugin_manager, qtbot):
    """Rows with no checkbox (mid-rebuild) and a missing table are tolerated."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    window.table.setRowCount(window.table.rowCount() + 1)

    states = window._current_checkbox_states()

    assert len(states) == 3
    window.table = None
    assert window._current_checkbox_states() == {}


def test_pending_install_from_a_package_folder(mock_plugin_manager, qtbot, tmp_path):
    """A pending row for a folder install points at the package __init__."""
    mock_plugin_manager.get_plugin_info_safe.return_value = {
        "name": "Pkg",
        "version": "1.0",
        "author": "me",
        "description": "desc",
    }
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    dest = tmp_path / "pkg_plugin"
    dest.mkdir()
    (dest / "__init__.py").write_text("")
    fallback = {
        "name": "pkg_plugin",
        "version": "Unknown",
        "author": "Unknown",
        "description": "",
    }

    window._note_pending_install(str(dest), fallback)

    (entry,) = window._pending_plugins
    assert entry["filepath"] == str(dest / "__init__.py")
    assert entry["name"] == "Pkg"
    assert entry["status"] == "Pending"
    mock_plugin_manager.get_plugin_info_safe.assert_called_once_with(
        str(dest / "__init__.py"), fallback_name="pkg_plugin"
    )


def test_pending_install_from_a_folder_with_one_python_file(
    mock_plugin_manager, qtbot, tmp_path
):
    """A pending row for an extracted folder points at its single .py file."""
    mock_plugin_manager.get_plugin_info_safe.return_value = {
        "name": "Solo",
        "version": "0.1",
        "author": "me",
        "description": "desc",
    }
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    dest = tmp_path / "flat_zip"
    dest.mkdir()
    (dest / "solo.py").write_text("")
    (dest / "notes.txt").write_text("")
    mock_plugin_manager.last_installed_entries = [str(dest / "solo.py")]
    fallback = {
        "name": "flat_zip",
        "version": "Unknown",
        "author": "Unknown",
        "description": "",
    }

    window._note_pending_install(str(dest), fallback)

    (entry,) = window._pending_plugins
    assert entry["filepath"] == str(dest / "solo.py")
    assert entry["name"] == "Solo"


def test_pending_install_from_a_folder_without_entry_point(
    mock_plugin_manager, qtbot, tmp_path
):
    """A folder with no single entry file keeps the folder path and fallback info."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    dest = tmp_path / "multi"
    dest.mkdir()
    (dest / "a.py").write_text("")
    (dest / "b.py").write_text("")
    fallback = {
        "name": "multi",
        "version": "Unknown",
        "author": "Unknown",
        "description": "fb",
    }

    window._note_pending_install(str(dest), fallback)

    (entry,) = window._pending_plugins
    assert entry["filepath"] == str(dest)
    assert entry["name"] == "multi"
    assert entry["description"] == "fb"


def test_saving_skips_rows_the_plugin_list_no_longer_backs(mock_plugin_manager, qtbot):
    """A table row with no plugin behind it must not break the save."""
    mock_plugin_manager.main_window = None
    mock_plugin_manager.plugin_path_key.side_effect = lambda filepath: filepath.rsplit(
        "/", 1
    )[-1]
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    window._status_checkbox(0).setChecked(False)

    # Plugins removed from under a table that has not been refreshed yet
    mock_plugin_manager.plugins = mock_plugin_manager.plugins[:1]

    assert window._save_checkbox_preferences() == {"plugin1.py"}


def test_filtering_disarms_remove_for_a_hidden_selection(mock_plugin_manager, qtbot):
    """Remove Plugin must not stay aimed at a row the search box has hidden.

    Qt keeps a hidden row current, so filtering to another plugin used to leave
    the button armed against the one no longer on screen.
    """
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.table.selectRow(0)
    assert window.btn_remove.isEnabled()

    window.search_input.setText("Test Plugin 2")

    assert window.table.isRowHidden(0)
    assert window.table.currentRow() == -1
    assert not window.btn_remove.isEnabled()
    assert window._plugin_for_row(window.table.currentRow()) is None


def test_reload_button_does_not_feed_clicked_into_silent(mock_plugin_manager, qtbot):
    """The Reload button must reach on_reload as a non-silent reload.

    clicked(bool) carries an argument; connected directly it would bind to the
    *silent* flag, so a checkable button would one day suppress the
    confirmation without anyone touching on_reload.
    """
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)
    btn_reload = next(
        b for b in window.findChildren(QPushButton) if b.text() == "Reload Plugins"
    )

    with patch.object(window, "on_reload") as mock_reload:
        btn_reload.click()

    mock_reload.assert_called_once_with()


def test_folder_drop_keeps_the_folder_name_and_the_category_note(
    mock_plugin_manager, qtbot, tmp_path
):
    """A dropped package plugin with no PLUGIN_NAME is named for its folder.

    The basename of __init__.py is not a name the user recognises, and the
    "Folder Plugin / Category" note used to be overwritten by the parsed
    metadata rather than extended.
    """
    from moleditpy.plugins.plugin_manager import PluginManager

    pkg = tmp_path / "my_pkg"
    pkg.mkdir()
    (pkg / "__init__.py").write_text(
        '"""Does a thing."""'
        + chr(10)
        + "def run(mw):"
        + chr(10)
        + "    pass"
        + chr(10)
    )
    mock_plugin_manager.get_plugin_info_safe.side_effect = (
        PluginManager.get_plugin_info_safe.__get__(mock_plugin_manager)
    )
    mock_plugin_manager.compute_sha256.return_value = "abc"

    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    event = MagicMock(spec=QDropEvent)
    url_mock = MagicMock()
    url_mock.toLocalFile.return_value = str(pkg)
    event.mimeData.return_value = MagicMock(urls=lambda: [url_mock])

    with patch.object(QMessageBox, "question") as ask:
        ask.return_value = QMessageBox.StandardButton.No
        window.dropEvent(event)

    msg = ask.call_args[0][2]
    assert "Name: my_pkg" in msg
    assert "Folder Plugin / Category (Package: my_pkg) - Does a thing." in msg


def test_on_reload_persists_checkbox_changes(mock_plugin_manager, qtbot):
    """Saves checkbox changes before reloading plugins without a main window."""
    mock_plugin_manager.main_window = None
    mock_plugin_manager.plugin_path_key.side_effect = lambda filepath: filepath.rsplit(
        "/", 1
    )[-1]
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window._status_checkbox(0).setChecked(False)
    window.on_reload(silent=True)

    mock_plugin_manager.save_disabled_plugins.assert_called_with({"plugin1.py"})
    mock_plugin_manager.discover_plugins.assert_called_with()


def test_on_reload_with_main_window_persists_and_rebuilds_menus(
    mock_plugin_manager, qtbot
):
    """Saves checkbox changes and rebuilds menus during a main-window reload."""
    mock_main_window = MagicMock()
    mock_plugin_manager.main_window = mock_main_window
    mock_plugin_manager.plugin_path_key.side_effect = lambda filepath: filepath.rsplit(
        "/", 1
    )[-1]
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window._status_checkbox(0).setChecked(False)
    window.on_reload(silent=True)

    mock_plugin_manager.save_disabled_plugins.assert_called_with({"plugin1.py"})
    mock_plugin_manager.discover_plugins.assert_called_with(mock_main_window)
    mock_plugin_manager.rebuild_plugin_menus.assert_called_with()


def test_status_preserves_status_colors(mock_plugin_manager, qtbot):
    """Applies status foreground colors to the status column item."""
    mock_plugin_manager.plugins[1]["status"] = "Error"
    mock_plugin_manager.plugins[2]["status"] = "Disabled"
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    assert window.table.item(0, 1).foreground().color() == Qt.GlobalColor.darkGreen
    assert window.table.item(1, 1).foreground().color() == Qt.GlobalColor.red
    assert window.table.item(2, 1).foreground().color() == Qt.GlobalColor.gray


def test_search_filter_by_name(mock_plugin_manager, qtbot):
    """Typing in search box filters plugins by name."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    # Initially all 3 rows visible
    assert not window.table.isRowHidden(0)
    assert not window.table.isRowHidden(1)
    assert not window.table.isRowHidden(2)

    # Search for "Plugin 2"
    window.search_input.setText("Plugin 2")
    assert window.table.isRowHidden(0)
    assert not window.table.isRowHidden(1)
    assert window.table.isRowHidden(2)

    # Clear search
    window.search_input.setText("")
    assert not window.table.isRowHidden(0)
    assert not window.table.isRowHidden(1)
    assert not window.table.isRowHidden(2)


def test_search_filter_by_author_and_description(mock_plugin_manager, qtbot):
    """Search box filters plugins by author or description."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    # Filter by Author C
    window.search_input.setText("Author C")
    assert window.table.isRowHidden(0)
    assert window.table.isRowHidden(1)
    assert not window.table.isRowHidden(2)

    # Filter by description substring
    window.search_input.setText("Desc 1")
    assert not window.table.isRowHidden(0)
    assert window.table.isRowHidden(1)
    assert window.table.isRowHidden(2)


def test_search_filter_by_location_and_status(mock_plugin_manager, qtbot):
    """Search box filters plugins by location relative path or status."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    # Filter by status "Error"
    window.search_input.setText("Error")
    assert window.table.isRowHidden(0)
    assert not window.table.isRowHidden(1)
    assert window.table.isRowHidden(2)

    # Filter by relative path part
    window.search_input.setText("pkg_plugin")
    assert window.table.isRowHidden(0)
    assert window.table.isRowHidden(1)
    assert not window.table.isRowHidden(2)


def test_checkbox_toggle_and_save_with_search_filter(mock_plugin_manager, qtbot):
    """Disabling a plugin while search filter is active persists correctly."""
    mock_plugin_manager.main_window = None
    mock_plugin_manager.plugin_path_key.side_effect = lambda filepath: filepath.rsplit(
        "/", 1
    )[-1]
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    # Filter to only show Package Plugin (row 2)
    window.search_input.setText("Package")
    assert window.table.isRowHidden(0)
    assert window.table.isRowHidden(1)
    assert not window.table.isRowHidden(2)

    # Uncheck row 2's enabled checkbox
    checkbox = window._status_checkbox(2)
    assert checkbox is not None
    checkbox.setChecked(False)

    # Done saves the disabled preference for the right plugin
    window.done(0)
    mock_plugin_manager.save_disabled_plugins.assert_called_once_with({"__init__.py"})


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
def test_show_plugin_details_with_search_filter(mock_info, mock_plugin_manager, qtbot):
    """Double-clicking a filtered row shows correct plugin metadata."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window.search_input.setText("Plugin 2")
    item = window.table.item(1, 0)
    window.show_plugin_details(item)

    mock_info.assert_called_once()
    assert "Test Plugin 2" in mock_info.call_args[0][2]
    assert "Author B" in mock_info.call_args[0][2]


@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.question")
@patch("moleditpy.plugins.plugin_manager_window.QMessageBox.information")
@patch("os.path.exists", return_value=True)
@patch("os.remove")
def test_on_remove_plugin_with_search_filter(
    mock_remove, mock_exists, mock_info, mock_question, mock_plugin_manager, qtbot
):
    """Removing a plugin when filtered resolves the correct file path."""
    mock_question.return_value = QMessageBox.StandardButton.Yes
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    # Filter to show only row 1
    window.search_input.setText("Plugin 2")
    window.table.selectRow(1)
    window.on_remove_plugin()

    mock_remove.assert_called_with("/fake/plugins/plugin2.py")
    mock_info.assert_called()


def test_status_checkbox_direct_and_none(mock_plugin_manager, qtbot):
    """_status_checkbox handles direct QCheckBox and missing/empty widgets."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    # When a cell contains directly a QCheckBox (not wrapped in a QWidget container)
    direct_cb = QCheckBox()
    window.table.setCellWidget(0, 0, direct_cb)
    assert window._status_checkbox(0) is direct_cb

    # When a cell contains a QWidget with no QCheckBox child
    empty_widget = QWidget()
    window.table.setCellWidget(0, 0, empty_widget)
    assert window._status_checkbox(0) is None

    # When a cell widget is completely None
    window.table.setCellWidget(0, 0, None)
    assert window._status_checkbox(0) is None


def test_plugin_for_row_boundary_conditions(mock_plugin_manager, qtbot):
    """_plugin_for_row returns None outside the rows the plugin list can back."""
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    # Negative row or beyond rowCount
    assert window._plugin_for_row(-1) is None
    assert window._plugin_for_row(999) is None

    # Rows the plugin list no longer reaches: a plugin removed from under a
    # table that has not been refreshed yet.
    assert window._plugin_for_row(2)["name"] == "Package Plugin"
    mock_plugin_manager.plugins = mock_plugin_manager.plugins[:1]
    assert window.table.rowCount() == 3
    assert window._plugin_for_row(2) is None


def test_a_category_folder_gets_a_pending_row_for_each_plugin(
    mock_plugin_manager, qtbot, tmp_path
):
    """Each one can be switched off or removed before it was ever loaded."""
    dest = tmp_path / "Pack"
    (dest / "p2").mkdir(parents=True)
    single, package = dest / "p1.py", dest / "p2" / "__init__.py"
    for path in (single, package, dest / "older.py"):
        path.write_text("")
    mock_plugin_manager.last_installed_entries = [str(single), str(package)]
    mock_plugin_manager.get_plugin_info_safe.side_effect = lambda path, fallback_name: {
        "name": fallback_name
    }
    mock_plugin_manager.plugin_path_key.side_effect = lambda path: path
    window = PluginManagerWindow(mock_plugin_manager)
    qtbot.addWidget(window)

    window._note_pending_install(str(dest), {"name": "Pack"})
    window.refresh_plugin_list()

    assert [p["name"] for p in window._pending_plugins] == ["p1.py", "p2"]
    window._status_checkbox(3).setChecked(False)
    assert window._save_checkbox_preferences() == {str(single)}

    window.table.setCurrentCell(4, 1)
    with (
        patch.object(
            QMessageBox, "question", return_value=QMessageBox.StandardButton.Yes
        ),
        patch.object(QMessageBox, "information"),
    ):
        window.on_remove_plugin()
    assert not package.exists()
    assert [p["name"] for p in window._pending_plugins] == ["p1.py"]

"""Unit tests for the Qt message handler and startup logging helpers in moleditpy.main."""

import json
import logging
import sys
import os
from unittest.mock import MagicMock, patch

import pytest

_SRC = os.path.normpath(
    os.path.join(os.path.dirname(__file__), "..", "..", "..", "moleditpy", "src")
)
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

from PySide6.QtCore import QtMsgType

import moleditpy.main as main_mod
from moleditpy.main import (
    _DOWNGRADED_QT_PATTERNS,
    _ErrorDialogHandler,
    _qt_message_handler,
    _read_startup_log_settings,
)


def _record(message="boom", level=logging.ERROR, exc_info=None, **extra):
    """Build a logging.LogRecord as the handler would receive it."""
    rec = logging.LogRecord(
        name="test",
        level=level,
        pathname=__file__,
        lineno=1,
        msg=message,
        args=(),
        exc_info=exc_info,
    )
    for key, value in extra.items():
        setattr(rec, key, value)
    return rec


# ---------------------------------------------------------------------------
# _ErrorDialogHandler.emit — guards, dedup, deferral (state is per-instance)
# ---------------------------------------------------------------------------


def test_handler_skips_without_qapplication():
    """No GUI event loop → nothing is queued (the log record is the surface)."""
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QTimer") as qtimer,
    ):
        qapp.instance.return_value = None
        _ErrorDialogHandler().emit(_record())
    qtimer.singleShot.assert_not_called()


def test_handler_skips_off_gui_thread():
    """A worker-thread record must not queue a dialog (QMessageBox unsafe)."""
    app = MagicMock()
    app.thread.return_value = "gui"
    app.property.return_value = None
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QThread") as qthread,
        patch.object(main_mod, "QTimer") as qtimer,
    ):
        qapp.instance.return_value = app
        qthread.currentThread.return_value = "worker"
        _ErrorDialogHandler().emit(_record())
    qtimer.singleShot.assert_not_called()


def test_handler_honors_no_dialog_extra():
    """extra={'no_dialog': True} opts a record out entirely."""
    with patch.object(main_mod, "QTimer") as qtimer:
        _ErrorDialogHandler().emit(_record(no_dialog=True))
    qtimer.singleShot.assert_not_called()


def test_handler_suppressed_during_shutdown():
    """Benign teardown errors must not pop a dialog once the app is closing."""
    app = MagicMock()
    app.thread.return_value = "gui"
    app.property.return_value = True  # moleditpy_shutting_down
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QThread") as qthread,
        patch.object(main_mod, "QTimer") as qtimer,
    ):
        qapp.instance.return_value = app
        qthread.currentThread.return_value = "gui"
        _ErrorDialogHandler().emit(_record())
    qtimer.singleShot.assert_not_called()


def test_handler_dedups_rapid_repeat_within_window():
    """A fast repeat of the same error (within the dedup window) is collapsed
    to one dialog, so a per-tick error can't storm the user with modals."""
    app = MagicMock()
    app.thread.return_value = "gui"
    app.property.return_value = None
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QThread") as qthread,
        patch.object(main_mod, "QTimer") as qtimer,
        patch.object(main_mod.time, "monotonic") as mono,
    ):
        qapp.instance.return_value = app
        qthread.currentThread.return_value = "gui"
        mono.side_effect = [100.0, 102.0]  # 2s apart, inside the 10s window
        handler = _ErrorDialogHandler()
        handler.emit(_record("same error"))
        handler.emit(_record("same error"))
    assert qtimer.singleShot.call_count == 1


def test_handler_reshows_same_error_after_window():
    """The same error surfacing again after the dedup window DOES show a new
    dialog, so a genuine retry is not silently swallowed."""
    app = MagicMock()
    app.thread.return_value = "gui"
    app.property.return_value = None
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QThread") as qthread,
        patch.object(main_mod, "QTimer") as qtimer,
        patch.object(main_mod.time, "monotonic") as mono,
    ):
        qapp.instance.return_value = app
        qthread.currentThread.return_value = "gui"
        # 2nd occurrence is 15s later — past the 10s window.
        mono.side_effect = [100.0, 115.0]
        handler = _ErrorDialogHandler()
        handler.emit(_record("same error"))
        handler.emit(_record("same error"))
    assert qtimer.singleShot.call_count == 2


def test_handler_emit_never_raises():
    """emit must swallow internal failures (logging contract)."""
    app = MagicMock()
    app.thread.return_value = "gui"
    app.property.return_value = None
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QThread") as qthread,
        patch.object(main_mod, "QTimer") as qtimer,
    ):
        qapp.instance.return_value = app
        qthread.currentThread.return_value = "gui"
        qtimer.singleShot.side_effect = RuntimeError("boom")
        handler = _ErrorDialogHandler()
        with patch.object(handler, "handleError") as handle_err:
            handler.emit(_record())  # must not raise
        handle_err.assert_called_once()


# ---------------------------------------------------------------------------
# _ErrorDialogHandler._show — duplicate suppression + safety
# ---------------------------------------------------------------------------


def test_show_yields_to_existing_modal():
    """If a site/plugin QMessageBox.critical is already up, stay quiet."""
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QMessageBox") as qmb,
    ):
        qapp.activeModalWidget.return_value = MagicMock()  # a modal is showing
        _ErrorDialogHandler()._show("boom", "")
    qmb.assert_not_called()


def test_show_displays_non_blocking_when_no_modal():
    """With no other modal up, the dialog is shown non-blocking (show, not exec)
    and held alive so it is not garbage-collected away."""
    handler = _ErrorDialogHandler()
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QMessageBox") as qmb,
    ):
        qapp.activeModalWidget.return_value = None
        handler._show("boom", "Traceback (most recent call last): ...")
    qmb.return_value.setDetailedText.assert_called_once()
    qmb.return_value.show.assert_called_once()
    qmb.return_value.exec.assert_not_called()  # never blocks the event loop
    assert qmb.return_value in handler._open_boxes


def test_show_swallows_its_own_errors():
    """A failure while building the dialog must not propagate."""
    handler = _ErrorDialogHandler()
    with (
        patch.object(main_mod, "QApplication") as qapp,
        patch.object(main_mod, "QMessageBox") as qmb,
    ):
        qapp.activeModalWidget.return_value = None
        qmb.side_effect = RuntimeError("Qt is gone")
        handler._show("boom", "")  # must not raise


def test_details_names_log_file_when_file_logging_on():
    """The informative text points at the log file only when one is active."""
    with_file = _ErrorDialogHandler(log_path="/home/u/.moleditpy/moleditpy.log")
    assert "/home/u/.moleditpy/moleditpy.log" in with_file._details()

    without_file = _ErrorDialogHandler()
    hint = without_file._details()
    assert "terminal" in hint.lower()
    assert "moleditpy.log" not in hint


# ---------------------------------------------------------------------------
# setup_logging — the dialog handler is a GUI feature, skipped when headless
# ---------------------------------------------------------------------------


def _dialog_handlers():
    return [
        h for h in logging.getLogger().handlers if isinstance(h, _ErrorDialogHandler)
    ]


def test_dialog_handler_not_attached_when_headless(monkeypatch, tmp_path):
    """MOLEDITPY_HEADLESS must suppress the modal dialog handler entirely,
    otherwise an offscreen test run hangs on box.exec()."""
    monkeypatch.setenv("MOLEDITPY_HEADLESS", "1")
    monkeypatch.setattr("os.path.expanduser", lambda _p: str(tmp_path))
    existing = _dialog_handlers()
    for handler in existing:
        logging.getLogger().removeHandler(handler)
    try:
        main_mod.setup_logging()
        assert _dialog_handlers() == []
    finally:
        for handler in _dialog_handlers():
            logging.getLogger().removeHandler(handler)


def test_dialog_handler_attached_when_not_headless(monkeypatch, tmp_path):
    """A real (non-headless) run installs exactly one dialog handler."""
    monkeypatch.delenv("MOLEDITPY_HEADLESS", raising=False)
    monkeypatch.setattr("os.path.expanduser", lambda _p: str(tmp_path))
    for handler in _dialog_handlers():
        logging.getLogger().removeHandler(handler)
    try:
        main_mod.setup_logging()
        assert len(_dialog_handlers()) == 1
    finally:
        for handler in _dialog_handlers():
            logging.getLogger().removeHandler(handler)


@pytest.mark.parametrize("pattern", _DOWNGRADED_QT_PATTERNS)
def test_downgraded_pattern_routes_to_debug(pattern):
    """Messages matching a downgraded pattern are logged at DEBUG, not WARNING."""
    msg = f"Qt: {pattern} details"
    with patch("logging.debug") as mock_debug, patch("logging.log") as mock_log:
        _qt_message_handler(QtMsgType.QtWarningMsg, MagicMock(), msg)
    mock_debug.assert_called_once_with("Qt: %s", msg)
    mock_log.assert_not_called()


@pytest.mark.parametrize(
    "mode, expected_level",
    [
        (QtMsgType.QtDebugMsg, logging.DEBUG),
        (QtMsgType.QtInfoMsg, logging.INFO),
        (QtMsgType.QtWarningMsg, logging.WARNING),
        (QtMsgType.QtCriticalMsg, logging.ERROR),
        (QtMsgType.QtFatalMsg, logging.CRITICAL),
    ],
)
def test_known_mode_maps_to_correct_level(mode, expected_level):
    """Each Qt message type is routed to the corresponding Python logging level."""
    msg = "some Qt message"
    with patch("logging.log") as mock_log, patch("logging.debug") as mock_debug:
        _qt_message_handler(mode, MagicMock(), msg)
    mock_log.assert_called_once_with(expected_level, "Qt: %s", msg)
    mock_debug.assert_not_called()


def test_unknown_mode_falls_back_to_warning():
    """Unknown Qt message type defaults to logging.WARNING."""
    msg = "unknown mode message"
    with patch("logging.log") as mock_log:
        _qt_message_handler(999, MagicMock(), msg)
    mock_log.assert_called_once_with(logging.WARNING, "Qt: %s", msg)


# ---------------------------------------------------------------------------
# _read_startup_log_settings
# ---------------------------------------------------------------------------


def test_read_startup_log_settings_both_true(tmp_path):
    """Returns (True, True) when both keys are set in settings.json."""
    settings_dir = tmp_path / ".moleditpy"
    settings_dir.mkdir()
    (settings_dir / "settings.json").write_text(
        json.dumps({"log_to_file": True, "log_level_debug": True}), encoding="utf-8"
    )
    with patch("os.path.expanduser", return_value=str(tmp_path)):
        result = _read_startup_log_settings()
    assert result == (True, True)


def test_read_startup_log_settings_defaults_false(tmp_path):
    """Returns (False, False) when keys are absent from settings.json."""
    settings_dir = tmp_path / ".moleditpy"
    settings_dir.mkdir()
    (settings_dir / "settings.json").write_text(json.dumps({}), encoding="utf-8")
    with patch("os.path.expanduser", return_value=str(tmp_path)):
        result = _read_startup_log_settings()
    assert result == (False, False)


def test_read_startup_log_settings_missing_file(tmp_path):
    """Returns (False, False) when settings.json does not exist."""
    with patch("os.path.expanduser", return_value=str(tmp_path)):
        result = _read_startup_log_settings()
    assert result == (False, False)


def test_read_startup_log_settings_invalid_json(tmp_path):
    """Returns (False, False) on malformed JSON."""
    settings_dir = tmp_path / ".moleditpy"
    settings_dir.mkdir()
    (settings_dir / "settings.json").write_text("not json{{", encoding="utf-8")
    with patch("os.path.expanduser", return_value=str(tmp_path)):
        result = _read_startup_log_settings()
    assert result == (False, False)


@pytest.mark.parametrize("content", ["[]", "null", "1", '"text"'])
def test_read_startup_log_settings_non_object_json(tmp_path, content):
    """Valid JSON that is not an object falls back instead of crashing startup.

    data.get() raised AttributeError, which the except clause did not cover,
    so the app died before any window opened.
    """
    settings_dir = tmp_path / ".moleditpy"
    settings_dir.mkdir()
    (settings_dir / "settings.json").write_text(content, encoding="utf-8")
    with patch("os.path.expanduser", return_value=str(tmp_path)):
        result = _read_startup_log_settings()
    assert result == (False, False)


def test_main_module_getattr_lazy_imports_mainwindow(monkeypatch):
    """moleditpy.main.MainWindow resolves lazily via PEP 562."""
    import moleditpy.main as main_mod

    # If it was already cached in globals, delete it temporarily for the test
    monkeypatch.delattr(main_mod, "MainWindow", raising=False)

    cls = main_mod.MainWindow
    from moleditpy.ui.main_window import MainWindow as RealMainWindow

    assert cls is RealMainWindow
    assert main_mod.MainWindow is RealMainWindow


def test_main_module_getattr_raises_on_unknown_attribute():
    """Accessing an unknown attribute raises AttributeError."""
    import moleditpy.main as main_mod

    with pytest.raises(AttributeError, match="has no attribute 'NoSuchAttribute'"):
        _ = main_mod.NoSuchAttribute


def test_main_opens_the_window_through_the_lazy_module_attribute(monkeypatch):
    """main() resolves MainWindow through the module, so a replacement is used."""
    import moleditpy.main as main_mod

    window = MagicMock()
    window_class = MagicMock(return_value=window)
    app = MagicMock()
    app.exec.return_value = 0
    monkeypatch.setattr(main_mod, "MainWindow", window_class, raising=False)
    monkeypatch.setattr(main_mod, "QApplication", MagicMock(return_value=app))
    monkeypatch.setattr(main_mod, "qInstallMessageHandler", MagicMock())
    monkeypatch.setattr(main_mod, "setup_logging", MagicMock())
    monkeypatch.setattr(main_mod, "ctypes", MagicMock())
    monkeypatch.setattr(main_mod, "QTimer", MagicMock())
    monkeypatch.setattr(main_mod.sys, "argv", ["moleditpy", "--safe", "example.mol"])
    with pytest.raises(SystemExit) as exited:
        main_mod.main()
    assert exited.value.code == 0
    window_class.assert_called_once_with(initial_file="example.mol", safe_mode=True)
    window.show.assert_called_once()
    app.exec.assert_called_once()


# ---------------------------------------------------------------------------
# Command-line runs (-r / --list-plugins) keep log records off stdout
# ---------------------------------------------------------------------------


@pytest.fixture
def restore_root_logger():
    root = logging.getLogger()
    saved_handlers, saved_level = root.handlers[:], root.level
    yield root
    for handler in root.handlers[:]:
        if handler not in saved_handlers:
            root.removeHandler(handler)
            handler.close()
    for handler in saved_handlers:
        if handler not in root.handlers:
            root.addHandler(handler)
    root.setLevel(saved_level)


def _stream_handlers(root):
    return [h for h in root.handlers if type(h) is logging.StreamHandler]


def _write_log_settings(tmp_path, **values):
    folder = tmp_path / ".moleditpy"
    folder.mkdir(exist_ok=True)
    (folder / "settings.json").write_text(json.dumps(values), encoding="utf-8")


def test_command_line_logging_goes_to_stderr_without_a_dialog(
    monkeypatch, tmp_path, restore_root_logger
):
    monkeypatch.delenv("MOLEDITPY_HEADLESS", raising=False)
    monkeypatch.setattr("os.path.expanduser", lambda _p: str(tmp_path))
    main_mod.setup_logging(command_line=True)
    root = restore_root_logger
    streams = [h.stream for h in _stream_handlers(root)]
    assert streams == [sys.stderr]
    assert root.level == logging.WARNING
    assert _dialog_handlers() == []


def test_gui_logging_is_unchanged(monkeypatch, tmp_path, restore_root_logger):
    monkeypatch.setenv("MOLEDITPY_HEADLESS", "1")
    monkeypatch.setattr("os.path.expanduser", lambda _p: str(tmp_path))
    main_mod.setup_logging()
    root = restore_root_logger
    assert [h.stream for h in _stream_handlers(root)] == [sys.stdout]
    assert root.level == logging.INFO


def test_command_line_honours_debug_logging(monkeypatch, tmp_path, restore_root_logger):
    monkeypatch.setenv("MOLEDITPY_HEADLESS", "1")
    monkeypatch.setattr("os.path.expanduser", lambda _p: str(tmp_path))
    _write_log_settings(tmp_path, log_level_debug=True)
    main_mod.setup_logging(command_line=True)
    assert restore_root_logger.level == logging.DEBUG
    assert [h.stream for h in _stream_handlers(restore_root_logger)] == [sys.stderr]


def test_command_line_file_logging_announces_nothing_on_stdout(
    monkeypatch, tmp_path, restore_root_logger, capsys
):
    """With file logging on, the 'File logging enabled' INFO line used to be the
    first line of `moleditpy -r ... > out`."""
    monkeypatch.setenv("MOLEDITPY_HEADLESS", "1")
    monkeypatch.setattr("os.path.expanduser", lambda _p: str(tmp_path))
    _write_log_settings(tmp_path, log_to_file=True)
    main_mod.setup_logging(command_line=True)
    logging.getLogger("plugin").warning("Not using the checkpoint")
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "Not using the checkpoint" in captured.err
    assert "File logging enabled" not in captured.err
    assert (tmp_path / ".moleditpy" / "moleditpy.log").exists()


@pytest.mark.parametrize(
    "argv, command_line",
    [
        (["moleditpy", "-r", "demo", "parse", "x.log", "--json"], True),
        (["moleditpy", "--run-plugin", "demo"], True),
        (["moleditpy", "--list-plugins"], True),
        (["moleditpy", "example.mol"], False),
    ],
)
def test_main_configures_logging_for_the_kind_of_run(monkeypatch, argv, command_line):
    setup = MagicMock()
    monkeypatch.setattr(main_mod, "setup_logging", setup)
    monkeypatch.setattr(main_mod, "ctypes", MagicMock())
    monkeypatch.setattr(main_mod, "_run_plugin_command", MagicMock(return_value=0))
    monkeypatch.setattr(main_mod, "MainWindow", MagicMock(), raising=False)
    app = MagicMock()
    app.exec.return_value = 0
    monkeypatch.setattr(main_mod, "QApplication", MagicMock(return_value=app))
    monkeypatch.setattr(main_mod, "qInstallMessageHandler", MagicMock())
    monkeypatch.setattr(main_mod, "QTimer", MagicMock())
    monkeypatch.setattr(main_mod.sys, "argv", argv)
    with pytest.raises(SystemExit):
        main_mod.main()
    setup.assert_called_once_with(command_line=command_line)


def test_plugin_warning_does_not_reach_redirected_stdout(
    monkeypatch, tmp_path, restore_root_logger, capsys
):
    """The issue's case end to end: a plugin logs a warning while printing
    JSON under `moleditpy -r`; stdout must stay parseable."""
    monkeypatch.setenv("MOLEDITPY_HEADLESS", "1")
    monkeypatch.setattr("os.path.expanduser", lambda _p: str(tmp_path))
    monkeypatch.setattr(main_mod, "ctypes", MagicMock())

    def fake_run(_args):
        logging.getLogger("gaussian_result_analyzer").warning(
            "Not using the checkpoint"
        )
        print(json.dumps({"scf_energy": -1.0}))
        return 0

    monkeypatch.setattr(main_mod, "_run_plugin_command", fake_run)
    monkeypatch.setattr(
        main_mod.sys, "argv", ["moleditpy", "-r", "demo", "parse", "a.log", "--json"]
    )
    with pytest.raises(SystemExit) as exited:
        main_mod.main()
    assert exited.value.code == 0
    captured = capsys.readouterr()
    assert json.loads(captured.out) == {"scf_energy": -1.0}
    assert "Not using the checkpoint" in captured.err

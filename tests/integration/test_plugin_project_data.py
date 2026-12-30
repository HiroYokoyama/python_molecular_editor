"""Project data of plugins survives reloads, missing plugins and failing handlers."""

import json
import textwrap

import pytest
from PySide6.QtCore import QPointF
from PySide6.QtWidgets import QMessageBox

from moleditpy.plugins.plugin_manager import PluginManager

# Text in an object made in initialize(), as Project Notes keeps it
NOTES = """
    PLUGIN_NAME = "Notes"
    calls = []
    class Store:
        text = ""
    def initialize(context):
        global store, ctx
        store, ctx = Store(), context
        def save():
            return {"text": store.text} if store.text else {}
        def load(data):
            calls.append(data)
            store.text = data.get("text", "")
            context.mark_project_modified()
        context.register_save_handler(save)
        context.register_load_handler(load)
        context.register_document_reset_handler(lambda: setattr(store, "text", ""))
"""

# A plugin with one of its handlers switched to fail, or to return bad data
PICKY = """
    PLUGIN_NAME = "Picky"
    import sys
    state = {"v": 0}
    mode = "ok"
    def save():
        if mode == "raise":
            raise ValueError("boom")
        if mode == "exit":
            sys.exit(1)
        if mode == "surrogate":
            return {"log": "caf" + chr(0xDCE9) + ".log"}
        return {"ids": {1, 2}} if mode == "set" else dict(state)
    def load(data):
        if data.get("schema", 1) > 1:
            data.clear()
            raise ValueError("newer schema")
        state.update(data)
    def initialize(context):
        context.register_save_handler(save)
        context.register_load_handler(load)
"""


@pytest.fixture
def plugins(window, monkeypatch, tmp_path):
    """The window with a real plugin manager on an empty plugin folder."""
    manager = PluginManager()
    manager.plugin_dir = str(tmp_path / "plugins")
    manager.disabled_plugins_path = str(tmp_path / "disabled.json")
    monkeypatch.setattr(window, "plugin_manager", manager)
    # Loading a project queues this for a plotter the stub does not have
    monkeypatch.setattr(window.io_manager, "_plotter_view_isometric", lambda: None)
    window.edit_actions_manager.clear_all(skip_check=True)
    return manager


def _write(manager, name, source):
    path = manager.plugin_dir + f"/{name}.py"
    manager.ensure_plugin_dir()
    with open(path, "w", encoding="utf-8") as f:
        f.write(textwrap.dedent(source))
    return path


def _module(manager, name):
    return next(p["module"] for p in manager.plugins if p["name"] == name)


def _open(window, tmp_path, entries, name="project.pmeprj"):
    """Open a project with one carbon and the plugin *entries*."""
    path = tmp_path / name
    window.edit_actions_manager.clear_all(skip_check=True)
    window.init_manager.scene.create_atom("C", QPointF(0, 0))
    data = window.state_manager.create_json_data()
    data["plugins"] = entries
    path.write_text(json.dumps(data), encoding="utf-8")
    window.set_has_unsaved_changes(False)
    window.io_manager.load_json_data(str(path))
    assert not window.state_manager.has_unsaved_changes
    return path


def _saved(window, path):
    window.io_manager.save_project()
    return json.loads(path.read_text(encoding="utf-8")).get("plugins", {})


# --- H9: reload -------------------------------------------------------------


def test_reload_keeps_the_plugin_data_of_the_open_project(window, plugins, tmp_path):
    _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    path = _open(window, tmp_path, {"Notes": {"text": "old"}, "Missing": {"x": 1}})
    _module(plugins, "Notes").store.text = "edited"

    _write(plugins, "other", "PLUGIN_NAME = 'Other'\ndef initialize(c): pass\n")
    plugins.discover_plugins(window)

    assert _module(plugins, "Notes").store.text == "edited"
    # The load handler marks the project modified; restoring is no change
    assert not window.state_manager.has_unsaved_changes
    assert not window.windowTitle().startswith("*")
    assert _saved(window, path) == {"Notes": {"text": "edited"}, "Missing": {"x": 1}}


def test_reload_keeps_an_unsaved_document_modified(window, plugins):
    _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    _module(plugins, "Notes").store.text = "never saved"
    _module(plugins, "Notes").ctx.mark_project_modified()

    plugins.discover_plugins(window)

    assert _module(plugins, "Notes").store.text == "never saved"
    assert window.state_manager.has_unsaved_changes


def test_disabled_removed_and_enabled_plugins_keep_their_entry(
    window, plugins, tmp_path
):
    notes = _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    entries = {"Notes": {"text": "important"}}
    path = _open(window, tmp_path, entries)

    plugins.save_disabled_plugins({"notes.py"})
    plugins.discover_plugins(window)
    assert _saved(window, path) == entries

    plugins.save_disabled_plugins(set())
    plugins.discover_plugins(window)
    assert _module(plugins, "Notes").store.text == "important"
    assert _saved(window, path) == entries

    (tmp_path / "plugins" / "notes.py").unlink()
    plugins.discover_plugins(window)
    assert plugins.plugins == []
    assert _saved(window, path) == entries

    # An update whose import fails is a missing plugin until it is repaired
    _write(plugins, "notes", "raise RuntimeError('broken release')")
    plugins.discover_plugins(window)
    assert _saved(window, path) == entries
    _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    assert _module(plugins, "Notes").store.text == "important"
    assert notes.endswith("notes.py")


# Returns data that nobody entered, as Metadata Saver does with the user name
AUTHOR = """
    PLUGIN_NAME = "Author"
    def initialize(context):
        context.register_save_handler(lambda: {"user": "me"})
        context.register_load_handler(lambda data: None)
"""


@pytest.mark.parametrize("reloads", [0, 2])
@pytest.mark.parametrize("remove", [False, True])
def test_a_plugin_that_goes_adds_nothing_to_a_project_without_its_data(
    window, plugins, tmp_path, remove, reloads
):
    path = _open(window, tmp_path, {"Missing": {"x": 1}})
    _write(plugins, "author", AUTHOR)
    plugins.discover_plugins(window)
    for _ in range(reloads):
        plugins.discover_plugins(window)

    if remove:
        (tmp_path / "plugins" / "author.py").unlink()
    else:
        plugins.save_disabled_plugins({"author.py"})
    plugins.discover_plugins(window)
    assert _saved(window, path) == {"Missing": {"x": 1}}
    plugins.discover_plugins(window)
    assert _saved(window, path) == {"Missing": {"x": 1}}


def test_a_saved_entry_of_a_plugin_that_goes_stays_with_the_last_edits(
    window, plugins, tmp_path
):
    """The project holds it since the save, though not since it was opened."""
    path = _open(window, tmp_path, {})
    _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    _module(plugins, "Notes").store.text = "saved"
    assert _saved(window, path) == {"Notes": {"text": "saved"}}
    _module(plugins, "Notes").store.text = "not saved yet"

    plugins.save_disabled_plugins({"notes.py"})
    plugins.discover_plugins(window)

    assert _saved(window, path) == {"Notes": {"text": "not saved yet"}}


def test_a_plugin_that_comes_back_gets_its_unsaved_data_again(
    window, plugins, tmp_path
):
    """The project never held it, but the user may have written it."""
    path = _open(window, tmp_path, {})
    _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    _module(plugins, "Notes").store.text = "never saved"
    plugins.save_disabled_plugins({"notes.py"})
    plugins.discover_plugins(window)
    assert _saved(window, path) == {}

    plugins.save_disabled_plugins(set())
    plugins.discover_plugins(window)
    assert _saved(window, path) == {"Notes": {"text": "never saved"}}

    # but not in another document
    plugins.save_disabled_plugins({"notes.py"})
    plugins.discover_plugins(window)
    window.edit_actions_manager.clear_all(skip_check=True)
    plugins.save_disabled_plugins(set())
    plugins.discover_plugins(window)
    assert _module(plugins, "Notes").store.text == ""


def test_unsaved_data_of_a_plugin_that_no_longer_loads_is_saved(
    window, plugins, tmp_path
):
    """It was left out without a word, as if the user had disabled the plugin."""
    path = _open(window, tmp_path, {})
    _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    _module(plugins, "Notes").store.text = "never saved"
    _write(plugins, "notes", "PLUGIN_NAME = 'Notes'\nraise RuntimeError('broken')")
    plugins.discover_plugins(window)
    assert _saved(window, path) == {"Notes": {"text": "never saved"}}


def test_a_failed_save_does_not_put_the_data_into_the_next_one(
    window, plugins, tmp_path, monkeypatch
):
    path = _open(window, tmp_path, {})
    _write(plugins, "author", AUTHOR)
    plugins.discover_plugins(window)
    with monkeypatch.context() as patch:
        patch.setattr(window.io_manager, "_write_project_json", _raise_oserror)
        window.io_manager.save_project()
    plugins.save_disabled_plugins({"author.py"})
    plugins.discover_plugins(window)
    assert _saved(window, path) == {}


def _raise_oserror(*_args):
    raise OSError("disk full")


def test_reload_hands_over_nothing_that_is_already_there(window, plugins):
    """No project open, or data kept outside the module: no load handler runs."""
    _write(plugins, "notes", NOTES)
    _write(
        plugins,
        "default",
        """
        PLUGIN_NAME = "Default"
        calls = []
        def initialize(context):
            context.register_save_handler(lambda: {"schema": 1, "items": (1, 2)})
            context.register_load_handler(calls.append)
        """,
    )
    plugins.discover_plugins(window)
    plugins.discover_plugins(window)

    assert _module(plugins, "Notes").calls == []
    assert _module(plugins, "Default").calls == []
    assert not window.state_manager.has_unsaved_changes


def test_reload_hands_over_emptied_data_to_a_plugin_with_a_default(window, plugins):
    """The default of the new module would replace the emptied data on a save."""
    _write(
        plugins,
        "tags",
        """
        PLUGIN_NAME = "Tags"
        tags = {"draft": 1}
        def load(data):
            tags.clear()
            tags.update(data)
        def initialize(context):
            context.register_save_handler(lambda: tags)
            context.register_load_handler(load)
        """,
    )
    plugins.discover_plugins(window)
    _module(plugins, "Tags").tags.clear()

    plugins.discover_plugins(window)

    assert _module(plugins, "Tags").tags == {}


def test_reload_with_a_failing_save_handler_keeps_the_last_known_data(
    window, plugins, tmp_path
):
    _write(plugins, "picky", PICKY)
    plugins.discover_plugins(window)
    path = _open(window, tmp_path, {"Picky": {"v": 5}})
    _module(plugins, "Picky").mode = "raise"

    plugins.discover_plugins(window)

    assert _module(plugins, "Picky").state == {"v": 5}
    assert "'Picky'" in window.statusBar().currentMessage()
    assert _saved(window, path) == {"Picky": {"v": 5}}


# --- M34, L42: failing handlers ---------------------------------------------


def test_data_a_load_handler_cannot_read_is_saved_unchanged(
    window, plugins, tmp_path, caplog
):
    _write(plugins, "picky", PICKY)
    plugins.discover_plugins(window)
    entry = {"schema": 2, "v": 77, "jobs": ["a", "b"]}
    path = _open(window, tmp_path, {"Picky": entry})
    # An ERROR record is what the application shows in a dialog
    assert [r for r in caplog.records if "'Picky'" in r.message][0].levelname == (
        "ERROR"
    )

    assert _saved(window, path) == {"Picky": entry}

    # A repaired plugin gets it on the reload (of another size, as Python would
    # take the cached bytecode for a file of the same size and second)
    _write(plugins, "picky", PICKY.replace("> 1", "> 20"))
    plugins.discover_plugins(window)
    assert _module(plugins, "Picky").state == entry
    assert _saved(window, path) == {"Picky": entry}


@pytest.mark.parametrize("mode", ["raise", "exit", "set", "surrogate"])
def test_a_failing_save_handler_keeps_the_entry_and_the_save(
    window, plugins, tmp_path, caplog, mode
):
    _write(plugins, "picky", PICKY)
    plugins.discover_plugins(window)
    path = _open(window, tmp_path, {"Picky": {"v": 5}})
    module = _module(plugins, "Picky")
    module.state["v"] = 6
    assert _saved(window, path) == {"Picky": {"v": 6}}

    module.mode = mode
    window.init_manager.scene.create_atom("O", QPointF(75, 0))
    window.edit_actions_manager.push_undo_state()
    assert _saved(window, path) == {"Picky": {"v": 6}}

    assert not window.state_manager.has_unsaved_changes
    atoms = json.loads(path.read_text(encoding="utf-8"))["2d_structure"]["atoms"]
    assert [a["symbol"] for a in atoms] == ["C", "O"]
    assert any(
        r.levelname == "ERROR" and "'Picky' could not save" in r.message
        for r in caplog.records
    )


# --- M32, M33: between documents --------------------------------------------


def test_data_of_a_missing_plugin_stays_out_of_the_next_document(
    window, plugins, tmp_path
):
    _open(window, tmp_path, {"Missing": {"cell": [10, 10, 10]}})
    assert "plugins" in window.state_manager.create_json_data()

    assert window.edit_actions_manager.clear_all()

    assert "plugins" not in window.state_manager.create_json_data()


def test_a_plugin_starting_a_document_drops_the_old_entries(window, plugins, tmp_path):
    _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    _open(window, tmp_path, {"Missing": {"x": 1}, "Notes": {"text": "mine"}})
    module = _module(plugins, "Notes")

    assert module.ctx.new_document() is True

    # Its own reset handler is skipped, the other project's data still goes
    assert module.store.text == "mine"
    assert window.state_manager.create_json_data()["plugins"] == {
        "Notes": {"text": "mine"}
    }


def test_unsaved_plugin_data_alone_is_asked_about(window, plugins, monkeypatch):
    _write(plugins, "notes", NOTES)
    plugins.discover_plugins(window)
    asked = []

    def question(*args, **_kwargs):
        asked.append(args[1])
        return QMessageBox.StandardButton.Cancel

    monkeypatch.setattr(QMessageBox, "question", question)
    # A fresh document, and New twice, never ask
    assert window.edit_actions_manager.clear_all()
    assert window.edit_actions_manager.clear_all()
    assert asked == []

    module = _module(plugins, "Notes")
    module.store.text = "my text"
    module.ctx.mark_project_modified()

    assert window.edit_actions_manager.clear_all() is False
    assert asked == ["Unsaved Changes"]
    assert module.store.text == "my text"


def test_a_started_editor_does_not_ask(window, monkeypatch):
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: pytest.fail("asked"))
    assert window.state_manager.check_unsaved_changes() is True

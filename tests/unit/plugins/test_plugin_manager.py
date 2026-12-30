"""Tests for PluginManager — metadata extraction, registration, and discovery."""

import os
import json
import shutil
import sys
import ast
import zipfile
import pytest
import textwrap
from moleditpy.plugins.plugin_manager import PluginManager
from unittest.mock import MagicMock, patch


def _write_files(folder, files):
    """Create *folder* with the given relative paths and texts."""
    for name, text in files.items():
        path = folder / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return folder


def _read_files(folder):
    """The files of *folder* as relative path -> text."""
    return {
        path.relative_to(folder).as_posix(): path.read_text(encoding="utf-8")
        for path in sorted(folder.rglob("*"))
        if path.is_file()
    }


def test_installing_own_package_preserves_source(tmp_path):
    manager = PluginManager()
    manager.plugin_dir = str(tmp_path / "plugins")
    package = tmp_path / "plugins" / "sample"
    package.mkdir(parents=True)
    source = package / "__init__.py"
    source.write_text("PLUGIN_NAME = 'Sample'\n", encoding="utf-8")

    success, message = manager.install_plugin(str(package))

    assert not success
    assert "same" in message.lower()
    assert source.read_text(encoding="utf-8") == "PLUGIN_NAME = 'Sample'\n"


def test_installing_parent_of_plugin_directory_preserves_source(tmp_path):
    manager = PluginManager()
    package = tmp_path / "sample"
    package.mkdir()
    source = package / "__init__.py"
    source.write_text("PLUGIN_NAME = 'Sample'\n", encoding="utf-8")
    manager.plugin_dir = str(package / "plugins")

    success, message = manager.install_plugin(str(package))

    assert not success
    assert "inside" in message.lower()
    assert source.read_text(encoding="utf-8") == "PLUGIN_NAME = 'Sample'\n"
    assert not (package / "plugins" / "sample").exists()


# =============================================================================
# get_plugin_info_safe (AST-based metadata extraction)
# =============================================================================


def test_plugin_info_extracts_all_fields(tmp_path):
    """Verify AST parser extracts PLUGIN_NAME, VERSION, AUTHOR, DESCRIPTION."""
    plugin_file = tmp_path / "test_plugin.py"
    plugin_file.write_text(
        textwrap.dedent("""\
        PLUGIN_NAME = "My Cool Plugin"
        PLUGIN_VERSION = "1.2.3"
        PLUGIN_AUTHOR = "Test Author"
        PLUGIN_DESCRIPTION = "Does amazing things"
        PLUGIN_CATEGORY = "Analysis"

        def run(ctx):
            pass
    """)
    )

    pm = PluginManager()
    info = pm.get_plugin_info_safe(str(plugin_file))

    assert info["name"] == "My Cool Plugin"
    assert info["version"] == "1.2.3"
    assert info["author"] == "Test Author"
    assert info["description"] == "Does amazing things"
    assert info["category"] == "Analysis"


def test_plugin_info_version_tuple(tmp_path):
    """Version tuples like (1, 0, 0) should be joined as '1.0.0'."""
    plugin_file = tmp_path / "tuple_ver.py"
    plugin_file.write_text(
        textwrap.dedent("""\
        PLUGIN_NAME = "Tuple Version"
        PLUGIN_VERSION = (2, 3, 1)
    """)
    )

    pm = PluginManager()
    info = pm.get_plugin_info_safe(str(plugin_file))
    assert info["version"] == "2.3.1"


def test_plugin_info_fallback_dunder(tmp_path):
    """__version__ and __author__ should be used when PLUGIN_ variants are missing."""
    plugin_file = tmp_path / "dunder_plugin.py"
    plugin_file.write_text(
        textwrap.dedent("""\
        __version__ = "0.5.0"
        __author__ = "Dunder Author"
        PLUGIN_NAME = "Dunder Plugin"
    """)
    )

    pm = PluginManager()
    info = pm.get_plugin_info_safe(str(plugin_file))
    assert info["version"] == "0.5.0"
    assert info["author"] == "Dunder Author"


def test_plugin_info_docstring_fallback(tmp_path):
    """Module docstring should be used as description if PLUGIN_DESCRIPTION is missing."""
    plugin_file = tmp_path / "docstring_plugin.py"
    plugin_file.write_text(
        textwrap.dedent('''\
        """This is the plugin description from docstring."""
        PLUGIN_NAME = "Docstring Plugin"
    ''')
    )

    pm = PluginManager()
    info = pm.get_plugin_info_safe(str(plugin_file))
    assert info["description"] == "This is the plugin description from docstring."


def test_plugin_info_missing_file(tmp_path):
    """Non-existent file should return defaults, not crash."""
    pm = PluginManager()
    info = pm.get_plugin_info_safe(str(tmp_path / "nonexistent.py"))
    assert info["name"] == "nonexistent.py"
    assert info["version"] == "Unknown"


def test_plugin_info_syntax_error(tmp_path):
    """File with syntax errors should return defaults, not crash."""
    plugin_file = tmp_path / "broken.py"
    plugin_file.write_text("def foo(:\n    pass\n")

    pm = PluginManager()
    info = pm.get_plugin_info_safe(str(plugin_file))
    assert info["version"] == "Unknown"


def test_plugin_info_empty_file(tmp_path):
    """Empty file should return defaults."""
    plugin_file = tmp_path / "empty.py"
    plugin_file.write_text("")

    pm = PluginManager()
    info = pm.get_plugin_info_safe(str(plugin_file))
    assert info["name"] == "empty.py"


# =============================================================================
# Registration methods
# =============================================================================


def test_register_menu_action():
    """register_menu_action should store action metadata."""
    pm = PluginManager()
    pm.register_menu_action(
        "TestPlugin", "Tools/Test", lambda: None, "Test", None, None
    )
    assert len(pm.menu_actions) == 1
    assert pm.menu_actions[0]["plugin"] == "TestPlugin"


def test_register_toolbar_action():
    """register_toolbar_action stores the action in toolbar_actions."""
    pm = PluginManager()
    pm.register_toolbar_action("TestPlugin", lambda: None, "Test", None, "Tooltip")
    assert len(pm.toolbar_actions) == 1


def test_register_export_action():
    """register_export_action stores the action with its label in export_actions."""
    pm = PluginManager()
    pm.register_export_action("TestPlugin", "Export as PDF", lambda: None)
    assert len(pm.export_actions) == 1
    assert pm.export_actions[0]["label"] == "Export as PDF"


def test_register_optimization_method():
    """register_optimization_method stores the callback under its method name."""
    pm = PluginManager()

    # Mock main_window and init_manager
    class MockInitManager:
        def __init__(self):
            self.added_methods = []

        def add_optimization_method(self, label, key):
            self.added_methods.append((label, key))

    class MockMainWindow:
        def __init__(self):
            self.init_manager = MockInitManager()

    pm.main_window = MockMainWindow()

    pm.register_optimization_method("TestPlugin", "MMFF94", lambda: None)

    assert "MMFF94" in pm.optimization_methods
    assert len(pm.main_window.init_manager.added_methods) == 1
    assert pm.main_window.init_manager.added_methods[0] == ("MMFF94", "MMFF94")


def test_register_file_opener():
    """register_file_opener stores a callback under the given extension key."""
    pm = PluginManager()
    pm.register_file_opener("TestPlugin", ".cif", lambda: None, priority=10)
    assert ".cif" in pm.file_openers


def test_register_file_opener_priority():
    """Higher priority opener should replace lower priority one in sorted order."""
    pm = PluginManager()

    def cb_low():
        return "low"

    def cb_high():
        return "high"

    pm.register_file_opener("Plugin1", ".xyz", cb_low, priority=0)
    pm.register_file_opener("Plugin2", ".xyz", cb_high, priority=10)
    # It's a list, sorted by priority descending
    assert pm.file_openers[".xyz"][0]["callback"] == cb_high


def test_register_analysis_tool():
    """register_analysis_tool appends a tool entry to analysis_tools."""
    pm = PluginManager()
    pm.register_analysis_tool("TestPlugin", "NMR Analysis", lambda: None)
    assert len(pm.analysis_tools) == 1


def test_register_save_handler():
    """register_save_handler stores the callback under the plugin name."""
    pm = PluginManager()
    pm.register_save_handler("TestPlugin", lambda: None)
    assert "TestPlugin" in pm.save_handlers


def test_register_load_handler():
    """register_load_handler stores the callback under the plugin name."""
    pm = PluginManager()
    pm.register_load_handler("TestPlugin", lambda: None)
    assert "TestPlugin" in pm.load_handlers


def test_register_3d_style():
    """register_3d_style stores the callback under the style name."""
    pm = PluginManager()
    pm.register_3d_style("TestPlugin", "Wireframe", lambda: None)
    assert "Wireframe" in pm.custom_3d_styles


def test_register_document_reset_handler():
    """register_document_reset_handler appends to document_reset_handlers."""
    pm = PluginManager()
    pm.register_document_reset_handler("TestPlugin", lambda: None)
    assert len(pm.document_reset_handlers) == 1


def test_invoke_document_reset_handlers():
    """All registered reset handlers should be called."""
    pm = PluginManager()
    called = []
    pm.register_document_reset_handler("P1", lambda: called.append("P1"))
    pm.register_document_reset_handler("P2", lambda: called.append("P2"))

    pm.invoke_document_reset_handlers()
    assert called == ["P1", "P2"]


def test_invoke_document_reset_handlers_skips_one_plugin():
    """skip_plugin leaves out every handler of that plugin and no other."""
    pm = PluginManager()
    called = []
    pm.register_document_reset_handler("P1", lambda: called.append("P1 a"))
    pm.register_document_reset_handler("P2", lambda: called.append("P2"))
    pm.register_document_reset_handler("P1", lambda: called.append("P1 b"))

    pm.invoke_document_reset_handlers(skip_plugin="P1")
    assert called == ["P2"]


# =============================================================================
# Discovery
# =============================================================================


def test_discover_plugins_empty_dir(tmp_path):
    """Empty plugin directory should return no plugins."""
    pm = PluginManager()
    pm.plugin_dir = str(tmp_path)
    plugins = pm.discover_plugins()
    assert plugins == []


def test_discover_plugins_single_file(tmp_path):
    """Single .py file in plugin dir should be discovered."""
    plugin_file = tmp_path / "hello_plugin.py"
    plugin_file.write_text(
        textwrap.dedent("""\
        PLUGIN_NAME = "Hello"
        PLUGIN_VERSION = "1.0"

        def register(ctx):
            pass
    """)
    )

    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(tmp_path)
    plugins = pm.discover_plugins()

    assert len(plugins) >= 1
    names = [p["name"] for p in plugins]
    assert "Hello" in names


def test_discover_plugins_package(tmp_path):
    """Folder with __init__.py should be discovered as package plugin."""
    pkg_dir = tmp_path / "my_package"
    pkg_dir.mkdir()
    init_file = pkg_dir / "__init__.py"
    init_file.write_text(
        textwrap.dedent("""\
        PLUGIN_NAME = "Package Plugin"
        PLUGIN_VERSION = "2.0"

        def register(ctx):
            pass
    """)
    )

    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(tmp_path)
    plugins = pm.discover_plugins()

    assert len(plugins) >= 1
    names = [p["name"] for p in plugins]
    assert "Package Plugin" in names


def test_discover_plugins_ignores_dunder_files(tmp_path):
    """Files starting with __ should be ignored, and root __init__.py shouldn't count as a plugin."""
    cat_dir = tmp_path / "category"
    cat_dir.mkdir()
    (cat_dir / "__init__.py").write_text("# Not a plugin")

    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(tmp_path)
    plugins = pm.discover_plugins()

    (cat_dir / "__trash.py").write_text("# ignore me")
    assert len(plugins) == 1  # The 'category' package itself
    names = [p["name"] for p in plugins]
    assert "__trash" not in names


def test_ensure_plugin_dir_creates_directory(tmp_path):
    """ensure_plugin_dir should create the directory if it doesn't exist."""
    pm = PluginManager()
    new_dir = str(tmp_path / "new_plugins")
    pm.plugin_dir = new_dir
    pm.ensure_plugin_dir()
    assert os.path.isdir(new_dir)


# =============================================================================
# install_plugin + full discover flow (merged from test_plugin_manager_redundant)
# =============================================================================


def test_install_and_discover_single_file(tmp_path):
    """install_plugin copies a .py file; discover_plugins returns its metadata."""
    plugin_dir = tmp_path / "plugins"
    plugin_dir.mkdir()
    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(plugin_dir)

    source = tmp_path / "test_plugin.py"
    source.write_text(
        textwrap.dedent("""\
        PLUGIN_NAME = "Test Plugin"
        PLUGIN_VERSION = "1.0"
        PLUGIN_DESCRIPTION = "A simple test plugin"

        def initialize(context):
            pass
    """)
    )

    success, msg = pm.install_plugin(str(source))
    assert success, f"Installation failed: {msg}"
    assert (plugin_dir / "test_plugin.py").exists()

    plugins = pm.discover_plugins()
    assert len(plugins) == 1
    p = plugins[0]
    assert p["name"] == "Test Plugin"
    assert p["version"] == "1.0"
    assert p["description"] == "A simple test plugin"
    assert p["status"] == "Loaded"


def test_install_plugin_can_defer_the_reload(tmp_path):
    """reload_plugins=False copies the file without running discovery.

    The Plugin Manager dialog uses this so a drop-install is not
    initialized once on the drop and again when the dialog closes.
    """
    plugin_dir = tmp_path / "plugins"
    plugin_dir.mkdir()
    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(plugin_dir)
    pm.discover_plugins = MagicMock()
    pm.rebuild_plugin_menus = MagicMock()

    source = tmp_path / "deferred_plugin.py"
    source.write_text("PLUGIN_NAME = 'Deferred'\n")

    success, msg = pm.install_plugin(str(source), reload_plugins=False)
    assert success, f"Installation failed: {msg}"
    assert (plugin_dir / "deferred_plugin.py").exists()
    pm.discover_plugins.assert_not_called()
    pm.rebuild_plugin_menus.assert_not_called()

    success, msg = pm.install_plugin(str(source))
    assert success, f"Installation failed: {msg}"
    pm.discover_plugins.assert_called_once_with(pm.main_window)
    pm.rebuild_plugin_menus.assert_called_once_with()


def test_install_plugin_registers_menu_action(tmp_path):
    """A plugin that calls context.add_menu_action in initialize() should register it."""
    plugin_dir = tmp_path / "plugins"
    plugin_dir.mkdir()
    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(plugin_dir)

    source = tmp_path / "action_plugin.py"
    source.write_text(
        textwrap.dedent("""\
        PLUGIN_NAME = "Action Plugin"

        def initialize(context):
            context.add_menu_action(
                path="Test > Action",
                callback=lambda: None,
                text="Test Action",
                icon=None,
                shortcut=None
            )
    """)
    )

    pm.install_plugin(str(source))
    pm.discover_plugins()

    assert len(pm.menu_actions) == 1
    assert pm.menu_actions[0]["plugin"] == "Action Plugin"
    assert pm.menu_actions[0]["text"] == "Test Action"


def test_install_zip_extracts_and_discovers(tmp_path):
    """install_plugin accepts a .zip file; extracted package is discovered."""
    import zipfile

    plugin_dir = tmp_path / "plugins"
    plugin_dir.mkdir()
    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(plugin_dir)

    zip_source = tmp_path / "zip_source"
    zip_source.mkdir()
    (zip_source / "__init__.py").write_text(
        "PLUGIN_NAME='Zipped Plugin'", encoding="utf-8"
    )

    zip_file = tmp_path / "plugin.zip"
    with zipfile.ZipFile(zip_file, "w") as zf:
        zf.write(zip_source / "__init__.py", "MyPlugin/__init__.py")

    success, msg = pm.install_plugin(str(zip_file))
    assert success, f"ZIP installation failed: {msg}"
    assert (plugin_dir / "MyPlugin" / "__init__.py").exists()

    plugins = pm.discover_plugins()
    assert any(p["name"] == "Zipped Plugin" for p in plugins)


# =============================================================================
# SHA-256 Calculation
# =============================================================================


def test_compute_sha256(tmp_path):
    """Test SHA-256 calculation for files and directories."""
    pm = PluginManager()

    # 1. Non-existent path
    assert pm.compute_sha256("/non/existent/path") == "N/A"

    # 2. Single file
    f = tmp_path / "test.txt"
    f.write_text("hello-sha256", encoding="utf-8")
    sha1 = pm.compute_sha256(str(f))
    assert sha1 != "N/A"
    assert len(sha1) == 64

    # 3. Directory
    d = tmp_path / "sha_dir"
    d.mkdir()
    (d / "a.txt").write_text("data-a", encoding="utf-8")
    (d / "b.txt").write_text("data-b", encoding="utf-8")
    sha_dir = pm.compute_sha256(str(d))
    assert sha_dir != "N/A"
    assert len(sha_dir) == 64

    # 4. Error handling (OSError)
    with patch("builtins.open", side_effect=OSError):
        assert pm._sha256_for_file(str(f)) == "N/A"
        assert pm._sha256_for_directory(str(d)) == "N/A"


# =============================================================================
# Extended tests (merged from test_plugin_manager_extended.py)
# =============================================================================


class TestPluginManagerExtended:
    def test_imports_fallback(self):
        """PluginManager import does not crash when plugin_interface module is unavailable."""
        code = """
import sys
sys.modules['moleditpy.plugins.plugin_interface'] = None
try:
    from moleditpy.plugins.plugin_manager import PluginManager
except BaseException:
    pass
"""
        with patch.dict(sys.modules):
            exec(code)

    def test_imports_fallback_restores_module_state(self):
        """The fallback probe cannot disable plugin APIs in subsequent tests."""
        from moleditpy.plugins import plugin_interface

        self.test_imports_fallback()
        assert sys.modules["moleditpy.plugins.plugin_interface"] is plugin_interface

    def test_get_set_main_window(self):
        """get_main_window returns the value set by set_main_window."""
        pm = PluginManager()
        pm.set_main_window("mw")
        assert pm.get_main_window() == "mw"

    @patch("os.makedirs", side_effect=OSError("test mkdir err"))
    @patch("os.path.exists", return_value=False)
    @patch("logging.warning")
    def test_ensure_plugin_dir_error(self, mock_log, mock_exists, mock_makedirs):
        """ensure_plugin_dir logs a warning when os.makedirs raises OSError."""
        pm = PluginManager()
        pm.ensure_plugin_dir()
        mock_log.assert_called_with("Error creating plugin directory: test mkdir err")

    @patch("moleditpy.plugins.plugin_manager.QDesktopServices.openUrl")
    def test_open_plugin_folder(self, mock_open_url):
        """open_plugin_folder calls QDesktopServices.openUrl with the plugin folder URL."""
        pm = PluginManager()
        pm.ensure_plugin_dir = MagicMock()
        pm.open_plugin_folder()
        mock_open_url.assert_called_once()

    def test_install_plugin_folder(self, tmp_path):
        """A folder source replaces the installed package, or a file of that name."""
        pm = PluginManager()
        pm.plugin_dir = str(tmp_path / "plugins")
        installed = tmp_path / "plugins" / "folder"
        _write_files(installed, {"__init__.py": "V = 1", "stale.py": ""})
        source = _write_files(tmp_path / "src" / "folder", {"__init__.py": "V = 2"})

        success, msg = pm.install_plugin(str(source))
        assert success
        assert "package" in msg
        assert _read_files(installed) == {"__init__.py": "V = 2"}

        (installed / "__init__.py").unlink()
        installed.rmdir()
        installed.write_text("a file")
        success, msg = pm.install_plugin(str(source))
        assert success
        assert _read_files(installed) == {"__init__.py": "V = 2"}

    def test_install_plugin_file_existing_dir(self, tmp_path):
        """install_plugin replaces an existing directory with the same name as the file."""
        pm = PluginManager()
        pm.plugin_dir = str(tmp_path / "plugins")
        _write_files(tmp_path / "plugins" / "plugin.py", {"x.txt": ""})
        source = _write_files(tmp_path / "src", {"plugin.py": "V = 1"}) / "plugin.py"
        assert pm.install_plugin(str(source))[0]
        assert (tmp_path / "plugins" / "plugin.py").read_text() == "V = 1"

    @patch("os.path.basename", side_effect=RuntimeError("Install err"))
    def test_install_plugin_exception(self, mock_basename):
        """install_plugin returns (False, message) when an unexpected exception is raised."""
        pm = PluginManager()
        pm.ensure_plugin_dir = MagicMock()
        with patch("moleditpy.plugins.plugin_manager.logging.warning") as warning:
            success, msg = pm.install_plugin("any")
            warning.assert_called_once()
        assert not success
        assert "Install err" in msg

    def test_zip_extraction(self, tmpdir):
        """install_plugin correctly extracts nested, flat, and edge-case ZIP structures."""
        pm = PluginManager()
        pm.plugin_dir = str(tmpdir.mkdir("plugins"))
        pm.main_window = MagicMock()
        pm.discover_plugins = MagicMock()

        # Case A: nested folder
        zip1 = str(tmpdir.join("single.zip"))
        with zipfile.ZipFile(zip1, "w") as zf:
            zf.writestr("TopFolder/test.py", "print(1)")
        os.makedirs(os.path.join(pm.plugin_dir, "TopFolder"))
        success, _ = pm.install_plugin(zip1)
        assert success

        zip1a = str(tmpdir.join("single2.zip"))
        with zipfile.ZipFile(zip1a, "w") as zf:
            zf.writestr("Top2/test.py", "print(1)")
        with open(os.path.join(pm.plugin_dir, "Top2"), "w") as f:
            f.write("hello")
        success, _ = pm.install_plugin(zip1a)
        assert success

        zip_init = str(tmpdir.join("init_only.zip"))
        with zipfile.ZipFile(zip_init, "w") as zf:
            zf.writestr("__init__.py/file.txt", "print")
        success, _ = pm.install_plugin(zip_init)
        assert success

        # Flat ZIP: more than 1 root -> is_nested = False
        zip2 = str(tmpdir.join("flat.zip"))
        with zipfile.ZipFile(zip2, "w") as zf:
            zf.writestr("f1.py", "")
            zf.writestr("f2.py", "")
        os.makedirs(os.path.join(pm.plugin_dir, "flat"))
        success, _ = pm.install_plugin(zip2)
        assert success

        zip3 = str(tmpdir.join("flat2.zip"))
        with zipfile.ZipFile(zip3, "w") as zf:
            zf.writestr("f1.py", "")
            zf.writestr("f2.py", "")
        with open(os.path.join(pm.plugin_dir, "flat2"), "w") as f:
            f.write("hi")
        success, _ = pm.install_plugin(zip3)
        assert success

    def test_discover_plugins_not_exists(self):
        """discover_plugins returns an empty list when the plugin directory does not exist."""
        pm = PluginManager()
        pm.plugin_dir = "/non/existent/dir"
        with patch("os.path.exists", side_effect=[True, False]):
            assert pm.discover_plugins() == []

    @patch("importlib.util.spec_from_file_location")
    def test_load_single_plugin_exceptions_and_stub(self, mock_spec):
        """_load_single_plugin logs warnings on RuntimeError and handles a None spec."""
        pm = PluginManager()
        mock_spec.side_effect = RuntimeError("Load err")
        with patch("logging.warning") as mock_log:
            pm._load_single_plugin("test.py", "test", "cat")
            mock_log.assert_called()

        mock_spec.side_effect = None
        mock_spec.return_value = None
        pm._load_single_plugin("__init__.py", "plugin", "Cat.SubCat")
        assert "Cat" in sys.modules
        assert "Cat.SubCat" in sys.modules
        sys.modules.pop("Cat", None)
        sys.modules.pop("Cat.SubCat", None)

    def test_plugin_init_exceptions(self, tmpdir):
        """Plugins raising in initialize or autorun are recorded with an error status."""
        pm = PluginManager()
        pm.plugin_dir = str(tmpdir.mkdir("plugins"))

        badinit = tmpdir.join("plugins").join("badinit.py")
        badinit.write("def initialize(ctx):\n    raise RuntimeError('INIT_ERR')")
        pm.discover_plugins()
        plugin = next((p for p in pm.plugins if "badinit" in p["filepath"]), None)
        assert plugin and "Error (Init): INIT_ERR" in plugin["status"]

        badauto = tmpdir.mkdir("plugins2").join("badauto.py")
        badauto.write("def autorun(mw):\n    raise ValueError('AUTO_ERR')")
        pm.plugin_dir = str(tmpdir.join("plugins2"))
        pm.discover_plugins("MW")
        plugin2 = next((p for p in pm.plugins if "badauto" in p["filepath"]), None)
        assert plugin2 and "Error (Autorun): AUTO_ERR" in plugin2["status"]

    def test_plugin_import_failure_is_listed_with_error(self, tmpdir):
        """A plugin that fails to import is listed with its error, not dropped.

        It used to vanish from the Plugin Manager, leaving the user no way to
        see why, and its half-executed module stayed in sys.modules.
        """
        pm = PluginManager()
        pm.plugin_dir = str(tmpdir.mkdir("plugins"))
        broken = tmpdir.join("plugins").join("broken_import_plugin.py")
        broken.write(
            "PLUGIN_NAME = 'Broken'\nPLUGIN_VERSION = '1.2'\n"
            "import no_such_module_xyz\n"
        )
        pm.discover_plugins()

        plugin = next(p for p in pm.plugins if p["filepath"] == str(broken))
        assert plugin["name"] == "Broken"
        assert plugin["version"] == "1.2"
        assert plugin["status"].startswith("Error (Load):")
        assert "no_such_module_xyz" in plugin["status"]
        assert plugin["module"] is None
        assert "broken_import_plugin" not in sys.modules

    @patch("importlib.util.spec_from_file_location")
    @patch("importlib.util.module_from_spec")
    def test_load_plugin_version_tuple(self, mock_mod, mock_spec):
        """_load_single_plugin converts a PLUGIN_VERSION tuple to a dotted string."""
        pm = PluginManager()
        module = MagicMock()
        module.PLUGIN_NAME = "VPlugin"
        module.PLUGIN_VERSION = (3, 1, 4)
        del module.initialize
        del module.autorun
        mock_mod.return_value = module

        spec = MagicMock()
        spec.name = "VPlugin"
        mock_spec.return_value = spec

        pm._load_single_plugin("a.py", "VPlugin", "")
        assert pm.plugins[0]["version"] == "3.1.4"

    def test_folder_overrides_declared_category(self, tmpdir):
        """The containing folder wins over a plugin's own PLUGIN_CATEGORY.

        Folder placement is the user's ordering decision, so a plugin filed
        under a category folder stays there even if its source declares
        something else.
        """
        pm = PluginManager()
        root = tmpdir.mkdir("cat_plugins")
        pm.plugin_dir = str(root)
        root.mkdir("Tools").join("filed.py").write(
            "PLUGIN_NAME = 'Filed'\n"
            "PLUGIN_CATEGORY = 'AuthorChoice'\n"
            "def run(mw):\n    pass\n"
        )

        pm.discover_plugins()

        plugin = next(p for p in pm.plugins if p["name"] == "Filed")
        assert plugin["category"] == "Tools"

    def test_declared_category_applies_at_plugin_root(self, tmpdir):
        """PLUGIN_CATEGORY still applies when the file sits at the plugins root."""
        pm = PluginManager()
        root = tmpdir.mkdir("root_plugins")
        pm.plugin_dir = str(root)
        root.join("loose.py").write(
            "PLUGIN_NAME = 'Loose'\n"
            "PLUGIN_CATEGORY = 'AuthorChoice'\n"
            "def run(mw):\n    pass\n"
        )

        pm.discover_plugins()

        plugin = next(p for p in pm.plugins if p["name"] == "Loose")
        assert plugin["category"] == "AuthorChoice"

    @patch("moleditpy.plugins.plugin_manager.QMessageBox.critical")
    def test_run_plugin_exceptions(self, mock_crit):
        """run_plugin shows a critical dialog when the plugin run() raises."""
        pm = PluginManager()
        module = MagicMock()
        module.run.side_effect = RuntimeError("Run Err")
        pm.run_plugin(module, "mw")
        mock_crit.assert_called_once()

    def test_register_drop_handler(self):
        """register_drop_handler inserts handlers sorted by priority descending."""
        pm = PluginManager()
        pm.register_drop_handler("A", "c1", 1)
        pm.register_drop_handler("B", "c2", 5)
        assert pm.drop_handlers[0]["plugin"] == "B"

    def test_manager_api_helpers(self):
        """Status, undo, 3D-render, and camera-reset helpers delegate to main_window objects."""
        pm = PluginManager()

        pm.register_file_opener("P1", "txt", lambda x: None)
        mw = MagicMock()
        pm.main_window = mw
        pm.show_status_message("test", 1000)
        mw.statusBar().showMessage.assert_called_with("test", 1000)

        pm.push_undo_checkpoint()
        mw.state_manager.push_undo_state.assert_called()

        pm.refresh_3d_view()
        mw.plotter.render.assert_called()

        pm.reset_3d_camera()
        mw.plotter.reset_camera.assert_called()
        mw.plotter.render.assert_called()

    def test_get_selected_atom_indices_complex(self):
        """get_selected_atom_indices handles None main_window, missing atom_id, and type errors."""
        pm = PluginManager()

        pm.main_window = None
        assert pm.get_selected_atom_indices() == []

        pm.main_window = MagicMock()

        pm.main_window.scene = MagicMock()
        item1 = MagicMock()
        item1.atom_id = 99
        item2 = MagicMock()
        del item2.atom_id
        pm.main_window.scene.selectedItems.return_value = [item1, item2]

        mol = MagicMock()
        mol.GetNumAtoms.return_value = 1
        atom = MagicMock()
        atom.HasProp.return_value = True
        atom.GetIntProp.return_value = 99
        mol.GetAtomWithIdx.return_value = atom

        pm.main_window.view_3d_manager = MagicMock()
        pm.main_window.view_3d_manager.current_mol = mol

        indices = pm.get_selected_atom_indices()
        assert indices == [0]

        atom.HasProp.return_value = False
        assert pm.get_selected_atom_indices() == []

        atom.HasProp.return_value = True
        atom.GetIntProp.side_effect = TypeError("err")
        assert pm.get_selected_atom_indices() == []

    def test_register_get_window(self):
        """register_window stores and get_window retrieves a plugin's named window."""
        pm = PluginManager()
        pm.register_window("P1", "w1", "WIN")
        assert pm.plugin_windows["P1"]["w1"] == "WIN"
        assert pm.get_window("P1", "w1") == "WIN"

    def test_invoke_document_reset_handlers_logs_error(self):
        """invoke_document_reset_handlers logs a warning when a handler raises."""
        pm = PluginManager()

        def bad_cb():
            raise RuntimeError("Reset err")

        pm.register_document_reset_handler("P1", bad_cb)
        with patch("logging.warning") as mock_log:
            pm.invoke_document_reset_handlers()
            mock_log.assert_called()

    def test_get_plugin_info_safe_exceptions_and_ast(self, tmpdir):
        """get_plugin_info_safe returns Unknown version for non-constant AST nodes and OSError."""
        pm = PluginManager()

        f = tmpdir.join("a.py")
        f.write("""
__version__: str = "1.0"
a = (1, "x")
PLUGIN_VERSION = (1, ("x",))
""")

        with patch("ast.parse") as mock_parse:

            class FakeNode:
                def __init__(self):
                    self.targets = []
                    self.target = ast.Name(id="PLUGIN_VERSION", ctx=ast.Store())

                    self.value = ast.Tuple(
                        elts=[ast.Name(id="x", ctx=ast.Load())], ctx=ast.Load()
                    )

            class FakeTree:
                body = [FakeNode()]

            mock_parse.return_value = FakeTree()
            info = pm.get_plugin_info_safe(str(f))
            assert info["version"] == "Unknown"

        with patch("builtins.open", side_effect=OSError("Err")):
            pm.get_plugin_info_safe(str(f))


# =============================================================================
# ZIP install: single-file archives must get a wrapper folder
# =============================================================================


def test_install_zip_single_file_gets_wrapper_folder(tmp_path):
    """A ZIP whose only entry is one top-level .py file is a flat ZIP:
    it must be extracted into a folder named after the archive."""
    plugin_dir = tmp_path / "plugins"
    plugin_dir.mkdir()
    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(plugin_dir)
    pm.discover_plugins = MagicMock()

    zip_file = tmp_path / "solo.zip"
    with zipfile.ZipFile(zip_file, "w") as zf:
        zf.writestr("myplugin.py", "PLUGIN_NAME='Solo'")

    success, msg = pm.install_plugin(str(zip_file))
    assert success, msg
    assert (plugin_dir / "solo" / "myplugin.py").exists()
    assert not (plugin_dir / "myplugin.py").exists()


def test_install_zip_single_folder_stays_nested(tmp_path):
    """A ZIP with one top-level folder still extracts directly (Case A)."""
    plugin_dir = tmp_path / "plugins"
    plugin_dir.mkdir()
    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(plugin_dir)
    pm.discover_plugins = MagicMock()

    zip_file = tmp_path / "pkg.zip"
    with zipfile.ZipFile(zip_file, "w") as zf:
        zf.writestr("MyPlugin/__init__.py", "PLUGIN_NAME='Pkg'")

    success, msg = pm.install_plugin(str(zip_file))
    assert success, msg
    assert (plugin_dir / "MyPlugin" / "__init__.py").exists()


# =============================================================================
# discover_plugins: hidden (dot) directories are skipped
# =============================================================================


def test_discover_plugins_skips_dot_directories(tmp_path):
    """Plugins inside hidden directories like .git must not be loaded."""
    plugin_dir = tmp_path / "plugins"
    hidden = plugin_dir / ".git"
    hidden.mkdir(parents=True)
    (hidden / "sneaky.py").write_text(
        "PLUGIN_NAME='Sneaky'\ndef initialize(context):\n    pass\n",
        encoding="utf-8",
    )

    pm = PluginManager(main_window=MagicMock())
    pm.plugin_dir = str(plugin_dir)
    plugins = pm.discover_plugins()
    assert all(p["name"] != "Sneaky" for p in plugins)


# =============================================================================
# Atom Drag Handlers & Status
# =============================================================================


def test_register_and_invoke_atom_drag_handlers():
    """Verify registration and invocation of atom drag handlers."""
    pm = PluginManager()
    callback = MagicMock()
    pm.register_atom_drag_handler("TestPlugin", callback)

    assert len(pm.atom_drag_handlers) == 1
    assert pm.atom_drag_handlers[0]["plugin"] == "TestPlugin"

    pm.invoke_atom_drag_handlers("move", [0, 1], {0: (1.0, 2.0, 3.0)})
    callback.assert_called_once_with("move", [0, 1], {0: (1.0, 2.0, 3.0)})


def test_invoke_atom_drag_handlers_exception_handling():
    """Faulty drag handler should not raise exception."""
    pm = PluginManager()
    bad_cb = MagicMock(side_effect=RuntimeError("Plugin error"))
    good_cb = MagicMock()
    pm.register_atom_drag_handler("BadPlugin", bad_cb)
    pm.register_atom_drag_handler("GoodPlugin", good_cb)

    pm.invoke_atom_drag_handlers("end", [0], {})
    bad_cb.assert_called_once()
    good_cb.assert_called_once()


def test_after_draw_handlers_all_run_after_an_error(caplog):
    """A failing after-draw handler is logged and the next one still runs."""
    pm = PluginManager()
    good_cb = MagicMock()
    pm.register_after_draw_handler("Bad", MagicMock(side_effect=RuntimeError("bug")))
    pm.register_after_draw_handler("Good", good_cb)

    pm.invoke_after_draw_handlers("mol")

    good_cb.assert_called_once_with("mol")
    assert "after-draw handler for Bad" in caplog.text


def test_is_dragging_atom_status():
    """Verify is_dragging_atom status calculation."""
    mw = MagicMock()
    pm = PluginManager(main_window=mw)

    mw.dragged_atom_info = None
    assert pm.is_dragging_atom() is False

    mw.dragged_atom_info = {"id": 0}
    assert pm.is_dragging_atom() is True


def test_discover_plugins_clears_atom_drag_handlers(tmp_path):
    """Rediscovery drops handlers of the previous load so they cannot fire twice."""
    pm = PluginManager()
    pm.plugin_dir = str(tmp_path)
    pm.register_atom_drag_handler("StalePlugin", MagicMock())

    pm.discover_plugins()

    assert pm.atom_drag_handlers == []


def test_is_dragging_atom_reports_group_gestures():
    """A group translate / rotate counts as dragging, like a single atom does."""
    mw = MagicMock()
    mw.dragged_atom_info = None
    pm = PluginManager(main_window=mw)

    dialog = MagicMock()
    type(dialog).__name__ = "MoveGroupDialog"
    dialog.is_dragging_group_vtk = False
    dialog.is_rotating_group_vtk = False

    with patch("moleditpy.plugins.plugin_manager.QApplication") as mock_qapp:
        mock_qapp.topLevelWidgets.return_value = [dialog]
        assert pm.is_dragging_atom() is False

        dialog.is_rotating_group_vtk = True
        assert pm.is_dragging_atom() is True

        dialog.is_rotating_group_vtk = False
        dialog.is_dragging_group_vtk = True
        assert pm.is_dragging_atom() is True


def test_is_dragging_atom_ignores_unrelated_windows():
    """Windows that are not move dialogs never report a drag."""
    mw = MagicMock()
    mw.dragged_atom_info = None
    pm = PluginManager(main_window=mw)

    other = MagicMock()
    type(other).__name__ = "SomePluginWindow"
    other.is_dragging_group_vtk = True

    with patch("moleditpy.plugins.plugin_manager.QApplication") as mock_qapp:
        mock_qapp.topLevelWidgets.return_value = [other]
        assert pm.is_dragging_atom() is False


def test_disabled_plugin_is_listed_without_execution(tmp_path):
    plugin_dir = tmp_path / "plugins"
    plugin_dir.mkdir()
    plugin = plugin_dir / "unsafe.py"
    plugin.write_text(
        """PLUGIN_NAME = "Disabled Plugin"
raise RuntimeError("must not execute")
""",
        encoding="utf-8",
    )
    disabled_file = tmp_path / "disabled_plugins.json"
    disabled_file.write_text(json.dumps(["unsafe.py"]), encoding="utf-8")

    pm = PluginManager()
    pm.plugin_dir = str(plugin_dir)
    pm.disabled_plugins_path = str(disabled_file)

    plugins = pm.discover_plugins()

    assert len(plugins) == 1
    assert plugins[0]["name"] == "Disabled Plugin"
    assert plugins[0]["status"] == "Disabled"
    assert plugins[0]["module"] is None


def test_disabled_plugin_without_plugin_name_keeps_the_loaded_name(tmp_path):
    """Disabling a plugin must not rename it to its file name in the manager.

    Neither plugin here declares PLUGIN_NAME, so the disabled entries used to
    be listed under their file names -- every disabled package showing as
    "__init__.py", indistinguishable from the others and no longer findable by
    the name the user knows.
    """
    source = "def run(mw):" + chr(10) + "    pass" + chr(10)
    plugin_dir = tmp_path / "plugins"
    (plugin_dir / "my_pkg").mkdir(parents=True)
    (plugin_dir / "my_pkg" / "__init__.py").write_text(source, encoding="utf-8")
    (plugin_dir / "solo.py").write_text(source, encoding="utf-8")
    disabled_file = tmp_path / "disabled_plugins.json"

    pm = PluginManager()
    pm.plugin_dir = str(plugin_dir)
    pm.disabled_plugins_path = str(disabled_file)

    enabled_names = {p["name"] for p in pm.discover_plugins()}
    assert enabled_names == {"my_pkg", "solo"}

    disabled_file.write_text(
        json.dumps(["my_pkg/__init__.py", "solo.py"]), encoding="utf-8"
    )
    disabled = pm.discover_plugins()

    assert {p["status"] for p in disabled} == {"Disabled"}
    assert {p["name"] for p in disabled} == enabled_names


def test_save_disabled_plugins_writes_normalized_paths(tmp_path):
    pm = PluginManager()
    pm.disabled_plugins_path = str(tmp_path / "disabled_plugins.json")

    pm.save_disabled_plugins({r"category\plugin.py", "root.py"})

    assert json.loads(
        (tmp_path / "disabled_plugins.json").read_text(encoding="utf-8")
    ) == ["category/plugin.py", "root.py"]


def test_plugin_manager_initializes_disabled_plugins_path(monkeypatch, tmp_path):
    monkeypatch.setattr(os.path, "expanduser", lambda _: str(tmp_path))

    pm = PluginManager()

    assert pm.disabled_plugins_path == str(
        tmp_path / ".moleditpy" / "disabled_plugins.json"
    )


def test_read_disabled_plugins_formats(tmp_path):
    pm = PluginManager()
    disabled_file = tmp_path / "disabled_plugins.json"
    pm.disabled_plugins_path = str(disabled_file)

    # Test dictionary format
    disabled_file.write_text(
        json.dumps({"disabled_plugins": [r"nested\plugin.py", ""]}),
        encoding="utf-8",
    )
    assert pm._read_disabled_plugins() == {"nested/plugin.py"}

    # Test dictionary with non-list disabled_plugins (e.g. string)
    disabled_file.write_text(
        json.dumps({"disabled_plugins": "some_plugin.py"}),
        encoding="utf-8",
    )
    assert pm._read_disabled_plugins() == set()

    # Test invalid root type (e.g. integer or unexpected primitive)
    disabled_file.write_text(json.dumps(42), encoding="utf-8")
    assert pm._read_disabled_plugins() == set()


def test_save_disabled_plugins_handles_write_error(tmp_path, monkeypatch):
    pm = PluginManager()
    pm.disabled_plugins_path = str(tmp_path / "disabled_plugins.json")

    def mock_open(*args, **kwargs):
        raise OSError("Disk full")

    monkeypatch.setattr("builtins.open", mock_open)
    # Should not raise exception
    pm.save_disabled_plugins({"test_plugin.py"})


def test_disabled_package_plugin_is_listed_without_execution(tmp_path):
    plugin_dir = tmp_path / "plugins"
    pkg_dir = plugin_dir / "test_package"
    pkg_dir.mkdir(parents=True)
    init_file = pkg_dir / "__init__.py"
    init_file.write_text(
        """PLUGIN_NAME = "Disabled Package Plugin"
raise RuntimeError("must not execute")
""",
        encoding="utf-8",
    )
    disabled_file = tmp_path / "disabled_plugins.json"
    disabled_file.write_text(json.dumps(["test_package/__init__.py"]), encoding="utf-8")

    pm = PluginManager()
    pm.plugin_dir = str(plugin_dir)
    pm.disabled_plugins_path = str(disabled_file)

    plugins = pm.discover_plugins()

    assert len(plugins) == 1
    assert plugins[0]["name"] == "Disabled Package Plugin"
    assert plugins[0]["status"] == "Disabled"
    assert plugins[0]["module"] is None
    assert plugins[0]["disabled"] is True


@pytest.mark.parametrize(
    "member_name",
    [
        "../victim.py",
        "..\\victim.py",
        "./victim.py",
        "/victim.py",
        "C:/victim.py",
        "C:victim.py",
        "\\\\server\\share\\victim.py",
        "Package/../../victim.py",
        "Package/..\\victim.py",
        "Package/.. /victim.py",
        "Package./victim.py",
        "Package/file.py:stream",
        "CON/victim.py",
        "Package/NUL.txt",
    ],
)
@pytest.mark.parametrize("include_valid_member", [False, True])
def test_unsafe_zip_is_rejected_before_any_cleanup(
    tmp_path, member_name, include_valid_member
):
    """An unsafe member path aborts the install before anything is removed."""
    manager = PluginManager()
    manager.plugin_dir = str(tmp_path / "plugins")
    installed = tmp_path / "plugins" / "Package"
    installed.mkdir(parents=True)
    sentinel = installed / "existing.py"
    sentinel.write_text("keep existing plugin", encoding="utf-8")
    outside = tmp_path / "victim.py"
    outside.write_text("keep outside file", encoding="utf-8")
    archive_path = tmp_path / "payload.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        if include_valid_member:
            archive.writestr("Package/__init__.py", "replacement")
        archive.writestr(member_name, "unsafe")

    with patch("shutil.rmtree") as remove_tree, patch("os.remove") as remove_file:
        success, message = manager.install_plugin(str(archive_path))
        remove_tree.assert_not_called()
        remove_file.assert_not_called()

    assert not success
    assert "Unsafe plugin path" in message
    assert sentinel.read_text(encoding="utf-8") == "keep existing plugin"
    assert outside.read_text(encoding="utf-8") == "keep outside file"
    assert not (installed / "__init__.py").exists()


def test_zip_symbolic_link_is_rejected_before_cleanup(tmp_path):
    """A ZIP containing a symbolic link is rejected before cleanup."""
    manager = PluginManager()
    manager.plugin_dir = str(tmp_path / "plugins")
    archive_path = tmp_path / "symlink.zip"
    link = zipfile.ZipInfo("Package/link")
    link.create_system = 3
    link.external_attr = 0o120777 << 16
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr("Package/__init__.py", "safe")
        archive.writestr(link, "../../outside")

    with patch("shutil.rmtree") as remove_tree:
        success, message = manager.install_plugin(str(archive_path))
        remove_tree.assert_not_called()

    assert not success
    assert "symbolic links" in message
    assert list((tmp_path / "plugins").iterdir()) == []


def test_zip_normalizes_windows_path_separators(tmp_path):
    """Backslash-separated member names install into the right subdirectories."""
    manager = PluginManager()
    manager.plugin_dir = str(tmp_path / "plugins")
    archive_path = tmp_path / "windows.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr("Package\\__init__.py", "plugin contents")
        archive.writestr("Package\\assets\\data.txt", "asset contents")

    success, _ = manager.install_plugin(str(archive_path))

    assert success
    assert (
        tmp_path / "plugins" / "Package" / "__init__.py"
    ).read_text() == "plugin contents"
    assert (
        tmp_path / "plugins" / "Package" / "assets" / "data.txt"
    ).read_text() == "asset contents"


def test_zip_rejects_existing_link_outside_plugin_directory(tmp_path, monkeypatch):
    """An existing link that resolves outside the plugin directory is rejected."""
    manager = PluginManager()
    manager.plugin_dir = str(tmp_path / "plugins")
    archive_path = tmp_path / "package.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr("Package/__init__.py", "replacement")
    original_realpath = os.path.realpath
    linked_package = os.path.normcase(str(tmp_path / "plugins" / "Package"))

    def resolve_link(path):
        """Pretend the installed package directory links outside the plugin directory."""
        if os.path.normcase(str(path)).startswith(linked_package):
            return str(tmp_path / "outside")
        return original_realpath(path)

    monkeypatch.setattr(os.path, "realpath", resolve_link)
    with patch("shutil.rmtree") as remove_tree:
        success, message = manager.install_plugin(str(archive_path))
        remove_tree.assert_not_called()

    assert not success
    assert "escapes install directory" in message


def test_empty_zip_preserves_installed_plugins(tmp_path):
    """An empty ZIP is rejected without touching installed plugins."""
    manager = PluginManager()
    manager.plugin_dir = str(tmp_path / "plugins")
    existing = tmp_path / "plugins" / "empty"
    existing.mkdir(parents=True)
    sentinel = existing / "__init__.py"
    sentinel.write_text("existing plugin", encoding="utf-8")
    archive_path = tmp_path / "empty.zip"
    with zipfile.ZipFile(archive_path, "w"):
        pass

    with patch("shutil.rmtree") as remove_tree:
        success, message = manager.install_plugin(str(archive_path))
        remove_tree.assert_not_called()

    assert not success
    assert "empty" in message
    assert sentinel.read_text(encoding="utf-8") == "existing plugin"


def test_zip_explicit_directories_are_created_inside_package(tmp_path):
    """Explicit directory entries are created inside the package directory."""
    manager = PluginManager()
    manager.plugin_dir = str(tmp_path / "plugins")
    archive_path = tmp_path / "directories.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr("Package/", "")
        archive.writestr("Package/assets/", "")
        archive.writestr("Package/__init__.py", "plugin contents")
        archive.writestr("Package/assets/data.txt", "asset contents")

    success, _ = manager.install_plugin(str(archive_path))

    assert success
    package = tmp_path / "plugins" / "Package"
    assert (package / "assets").is_dir()
    assert (package / "assets" / "data.txt").read_text() == "asset contents"
    assert (package / "__init__.py").read_text() == "plugin contents"
    assert list((tmp_path / "plugins").iterdir()) == [package]


# =============================================================================
# Installing over an existing plugin
# =============================================================================


@pytest.fixture
def installer(tmp_path):
    """A manager on a real plugin folder, and that folder."""
    pm = PluginManager()
    pm.plugin_dir = str(tmp_path / "plugins")
    pm.disabled_plugins_path = str(tmp_path / "disabled.json")
    (tmp_path / "plugins").mkdir()
    return pm, tmp_path / "plugins"


def _source(tmp_path, kind, name, files):
    """The same package as a folder or a ZIP archive."""
    if kind == "folder":
        return str(_write_files(tmp_path / "src" / name, files))
    path = tmp_path / f"{name}.zip"
    with zipfile.ZipFile(path, "w") as archive:
        for file_name, text in files.items():
            archive.writestr(f"{name}/{file_name}", text)
    return str(path)


@pytest.mark.parametrize("kind", ["folder", "zip"])
def test_a_category_folder_is_merged(installer, tmp_path, kind):
    """The other plugins of the category, and their files, stay."""
    pm, plugins = installer
    _write_files(
        plugins / "Analysis",
        {
            "a.py": "A = 1",
            "a.json": "{}",
            "b/__init__.py": "B = 1",
            "b/old.py": "",
            "b/settings.json": '{"mine": 1}',
        },
    )
    files = {"new.py": "N = 1", "a.py": "A = 2", "b/__init__.py": "B = 2"}

    success, msg = pm.install_plugin(_source(tmp_path, kind, "Analysis", files))

    assert success, msg
    assert _read_files(plugins) == {
        "Analysis/a.py": "A = 2",
        "Analysis/a.json": "{}",
        "Analysis/new.py": "N = 1",
        "Analysis/b/__init__.py": "B = 2",
        "Analysis/b/settings.json": '{"mine": 1}',
    }
    assert sorted(os.path.relpath(p, plugins) for p in pm.last_installed_entries) == [
        os.path.join("Analysis", "a.py"),
        os.path.join("Analysis", "b", "__init__.py"),
        os.path.join("Analysis", "new.py"),
    ]


def test_a_package_does_not_take_over_a_category_folder(installer, tmp_path):
    """With an __init__.py in it, the plugins of the category would disappear."""
    pm, plugins = installer
    _write_files(plugins / "Analysis", {"a.py": "A = 1"})
    source = _source(tmp_path, "folder", "Analysis", {"__init__.py": ""})

    success, msg = pm.install_plugin(source)

    assert not success
    assert "'Analysis' already holds other plugins" in msg
    assert _read_files(plugins) == {"Analysis/a.py": "A = 1"}


def test_a_refused_category_install_changes_nothing(installer, tmp_path):
    """The conflict is in the last folder, after files that could be replaced."""
    pm, plugins = installer
    old = {"Analysis/a.py": "A = 1", "Analysis/z/existing.py": "Z = 1"}
    _write_files(plugins, old)
    files = {"a.py": "A = 2", "z/__init__.py": ""}

    success, msg = pm.install_plugin(_source(tmp_path, "folder", "Analysis", files))

    assert not success
    assert "'z' already holds other plugins" in msg
    assert _read_files(plugins) == old
    assert pm.last_installed_entries == []


def test_a_package_update_may_turn_its_folder_into_a_subpackage(installer, tmp_path):
    """Files inside a package are not plugins, so they are no conflict."""
    pm, plugins = installer
    _write_files(plugins / "tool", {"__init__.py": "V = 1", "sub/part.py": ""})
    files = {"__init__.py": "V = 2", "sub/__init__.py": ""}

    success, msg = pm.install_plugin(_source(tmp_path, "folder", "tool", files))

    assert success, msg
    assert _read_files(plugins) == {
        "tool/__init__.py": "V = 2",
        "tool/sub/__init__.py": "",
    }


@pytest.mark.parametrize("kind", ["folder", "zip"])
def test_a_package_update_keeps_the_settings(installer, tmp_path, kind):
    pm, plugins = installer
    _write_files(
        plugins / "tool",
        {"__init__.py": "V = 1", "old.py": "", "settings.json": '{"mine": 1}'},
    )
    files = {"__init__.py": "V = 2", "settings.json": '{"shipped": 1}'}

    assert pm.install_plugin(_source(tmp_path, kind, "tool", files))[0]

    assert _read_files(plugins) == {
        "tool/__init__.py": "V = 2",
        "tool/settings.json": '{"mine": 1}',
    }


@pytest.mark.parametrize("damage", ["checksum", "password", "copy", "exchange"])
def test_a_failed_update_keeps_the_old_plugin(installer, tmp_path, monkeypatch, damage):
    pm, plugins = installer
    old = {"tool/__init__.py": "V = 1", "tool/settings.json": "{}"}
    _write_files(plugins, old)
    files = {"__init__.py": "V = 2", "core.py": "SENTINEL_AAAA"}
    kind = "zip" if damage in ("checksum", "password") else "folder"
    source = _source(tmp_path, kind, "tool", files)
    if damage == "checksum":
        data = open(source, "rb").read()
        open(source, "wb").write(data.replace(b"SENTINEL_AAAA", b"SENTINEL_AAAX"))
    elif damage == "password":
        data = bytearray(open(source, "rb").read())
        for signature, offset in ((b"PK\x03\x04", 6), (b"PK\x01\x02", 8)):
            start = 0
            while (start := data.find(signature, start)) >= 0:
                data[start + offset] |= 1
                start += 4
        open(source, "wb").write(bytes(data))
    elif damage == "copy":
        real_copy = shutil.copytree

        def copytree(src, dst, **kwargs):
            real_copy(src, dst, **kwargs)
            raise shutil.Error("one file could not be read")

        monkeypatch.setattr(shutil, "copytree", copytree)
    else:
        real = os.replace

        def replace(src, dst):
            if str(src).endswith("new"):
                raise PermissionError("in use")
            real(src, dst)

        monkeypatch.setattr(os, "replace", replace)

    success, msg = pm.install_plugin(source)

    assert not success
    assert msg
    assert _read_files(plugins) == old
    assert os.listdir(plugins) == ["tool"]  # no temporary folder left


def test_installing_an_init_file_installs_its_package(installer, tmp_path):
    """Copied alone it would turn the whole plugin folder into one package."""
    pm, plugins = installer
    _write_files(plugins, {"one.py": "V = 1"})
    files = {"__init__.py": "from .logic import k", "logic.py": "k = 1"}
    source = _source(tmp_path, "folder", "MyTool", files)

    success, msg = pm.install_plugin(os.path.join(source, "__init__.py"))

    assert success, msg
    assert _read_files(plugins) == {
        "one.py": "V = 1",
        "MyTool/__init__.py": "from .logic import k",
        "MyTool/logic.py": "k = 1",
    }


# =============================================================================
# Discovery and reload
# =============================================================================


def test_an_init_file_in_the_plugin_folder_itself_is_ignored(installer):
    pm, plugins = installer
    _write_files(plugins, {"__init__.py": "1/0", "one.py": "", "two/__init__.py": ""})
    pm.discover_plugins()
    assert sorted(p["name"] for p in pm.plugins) == ["one", "two"]


def test_discovery_order_does_not_depend_on_the_file_system(installer, monkeypatch):
    pm, plugins = installer
    _write_files(plugins, {"b.py": "", "a.py": "", "D/d.py": "", "C/c.py": ""})
    real_walk = os.walk

    def backwards(top, *args, **kwargs):
        for root, dirs, files in real_walk(top, *args, **kwargs):
            dirs.sort(reverse=True)
            files.sort(reverse=True)
            yield root, dirs, files

    monkeypatch.setattr(os, "walk", backwards)
    assert [p["name"] for p in pm.discover_plugins()] == ["a", "b", "c", "d"]


@pytest.mark.parametrize(
    ("source", "status"),
    [
        ("import sys\nsys.exit('ase is required')", "Error (Load): SystemExit('ase is"),
        ("import pytest\npytest.importorskip('not_there')", "Error (Load): "),
        ("import sys\ndef initialize(c): sys.exit(1)", "Error (Init): SystemExit(1)"),
        ("import sys\ndef autorun(mw): sys.exit(1)", "Error (Autorun): SystemExit(1)"),
    ],
)
def test_a_plugin_that_exits_does_not_end_the_application(installer, source, status):
    pm, plugins = installer
    _write_files(plugins, {"bad.py": source, "good.py": "def run(mw): pass"})
    pm.discover_plugins(MagicMock())
    bad, good = pm.plugins
    assert bad["status"].startswith(status)
    assert good["status"] == "Loaded"


def test_an_interrupt_is_not_swallowed(installer):
    pm, plugins = installer
    _write_files(plugins, {"bad.py": "raise KeyboardInterrupt"})
    with pytest.raises(KeyboardInterrupt):
        pm.discover_plugins()


def test_run_that_exits_is_reported(monkeypatch):
    pm = PluginManager()
    critical = MagicMock()
    monkeypatch.setattr(
        "moleditpy.plugins.plugin_manager.QMessageBox.critical", critical
    )
    module = MagicMock(PLUGIN_NAME="Leg")
    module.run.side_effect = SystemExit("dependency missing")
    pm.run_plugin(module, None)
    assert "'Leg'" in critical.call_args[0][2]
    assert "dependency missing" in critical.call_args[0][2]


def test_reload_forgets_closed_windows_of_the_old_version(installer):
    pm, _plugins = installer
    closed, shown = MagicMock(), MagicMock()
    closed.isVisible.return_value = False
    deleted = MagicMock()
    deleted.isVisible.side_effect = RuntimeError("already deleted")
    for key, window in (("closed", closed), ("shown", shown), ("deleted", deleted)):
        pm.register_window("P", key, window)

    pm.discover_plugins()

    assert pm.get_window("P", "closed") is None
    assert pm.get_window("P", "deleted") is None
    assert pm.get_window("P", "shown") is shown


def test_plugin_info_reads_a_file_with_a_byte_order_mark(tmp_path):
    path = tmp_path / "bom.py"
    path.write_bytes(b"\xef\xbb\xbfPLUGIN_NAME = 'Nice'\nPLUGIN_VERSION = '7'\n")
    info = PluginManager().get_plugin_info_safe(str(path))
    assert (info["name"], info["version"]) == ("Nice", "7")

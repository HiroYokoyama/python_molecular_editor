"""Unit tests for PluginContext and Plugin3DController delegation API."""

import pytest
from unittest.mock import MagicMock
from moleditpy.plugins.plugin_interface import PluginContext, Plugin3DController


class TestPluginInterface:
    """PluginContext delegation and the Plugin3DController scene helpers."""

    @pytest.fixture
    def mock_manager(self):
        """A stand-in PluginManager for building a PluginContext."""
        return MagicMock()

    @pytest.fixture
    def mock_main_window(self):
        """A main window whose 3D manager reports a loaded molecule."""
        mw = MagicMock()
        mw.view_3d_manager.current_mol = "mock_molecule"
        mw.set_current_molecule.side_effect = lambda mol: setattr(
            mw.view_3d_manager, "current_mol", mol
        )
        return mw

    def test_plugin_context_init(self, mock_manager):
        """Test PluginContext initialization."""
        ctx = PluginContext(mock_manager, "TestPlugin")
        assert ctx._manager == mock_manager
        assert ctx._plugin_name == "TestPlugin"

    @pytest.mark.parametrize(
        "invoke,check",
        [
            (
                lambda ctx, cb: ctx.add_menu_action(
                    "File/Test", cb, "Test Action", "icon.png", "Ctrl+T"
                ),
                lambda mgr, cb: mgr.register_menu_action.assert_called_once_with(
                    "TestPlugin",
                    "File/Test",
                    cb,
                    "Test Action",
                    "icon.png",
                    "Ctrl+T",
                    None,
                ),
            ),
            (
                lambda ctx, cb: ctx.add_toolbar_action(
                    cb, "Toolbar Action", "icon.png", "Tooltip"
                ),
                lambda mgr, cb: mgr.register_toolbar_action.assert_called_once_with(
                    "TestPlugin", cb, "Toolbar Action", "icon.png", "Tooltip"
                ),
            ),
            (
                lambda ctx, cb: ctx.register_drop_handler(cb, 5),
                lambda mgr, cb: mgr.register_drop_handler.assert_called_once_with(
                    "TestPlugin", cb, 5
                ),
            ),
            (
                lambda ctx, cb: ctx.add_export_action("Export Plugin", cb),
                lambda mgr, cb: mgr.register_export_action.assert_called_once_with(
                    "TestPlugin", "Export Plugin", cb
                ),
            ),
            (
                lambda ctx, cb: ctx.register_optimization_method("My Opt", cb),
                lambda mgr, cb: (
                    mgr.register_optimization_method.assert_called_once_with(
                        "TestPlugin", "My Opt", cb
                    )
                ),
            ),
            (
                lambda ctx, cb: ctx.register_file_opener(".ext", cb, 10),
                lambda mgr, cb: mgr.register_file_opener.assert_called_once_with(
                    "TestPlugin", ".ext", cb, 10
                ),
            ),
            (
                lambda ctx, cb: ctx.add_analysis_tool("Analyze This", cb),
                lambda mgr, cb: mgr.register_analysis_tool.assert_called_once_with(
                    "TestPlugin", "Analyze This", cb
                ),
            ),
            (
                lambda ctx, cb: ctx.register_save_handler(cb),
                lambda mgr, cb: mgr.register_save_handler.assert_called_once_with(
                    "TestPlugin", cb
                ),
            ),
            (
                lambda ctx, cb: ctx.register_load_handler(cb),
                lambda mgr, cb: mgr.register_load_handler.assert_called_once_with(
                    "TestPlugin", cb
                ),
            ),
            (
                lambda ctx, cb: ctx.register_3d_style("My Style", cb),
                lambda mgr, cb: mgr.register_3d_style.assert_called_once_with(
                    "TestPlugin", "My Style", cb
                ),
            ),
            (
                lambda ctx, cb: ctx.register_document_reset_handler(cb),
                lambda mgr, cb: (
                    mgr.register_document_reset_handler.assert_called_once_with(
                        "TestPlugin", cb
                    )
                ),
            ),
            (
                lambda ctx, _: ctx.push_undo_checkpoint(),
                lambda mgr, _: mgr.push_undo_checkpoint.assert_called_once(),
            ),
            (
                lambda ctx, _: ctx.get_selected_atom_indices(),
                lambda mgr, _: mgr.get_selected_atom_indices.assert_called_once(),
            ),
            (
                lambda ctx, cb: ctx.register_window("win1", cb),
                lambda mgr, cb: mgr.register_window.assert_called_once_with(
                    "TestPlugin", "win1", cb
                ),
            ),
            (
                lambda ctx, _: ctx.get_window("win1"),
                lambda mgr, _: mgr.get_window.assert_called_once_with(
                    "TestPlugin", "win1"
                ),
            ),
            (
                lambda ctx, _: ctx.show_status_message("hello", 1000),
                lambda mgr, _: mgr.show_status_message.assert_called_once_with(
                    "hello", 1000
                ),
            ),
            (
                lambda ctx, cb: ctx.register_after_draw_handler(cb),
                lambda mgr, cb: mgr.register_after_draw_handler.assert_called_once_with(
                    "TestPlugin", cb
                ),
            ),
            (
                lambda ctx, cb: ctx.register_atom_drag_handler(cb),
                lambda mgr, cb: mgr.register_atom_drag_handler.assert_called_once_with(
                    "TestPlugin", cb
                ),
            ),
        ],
        ids=[
            "add_menu_action",
            "add_toolbar_action",
            "register_drop_handler",
            "add_export_action",
            "register_optimization_method",
            "register_file_opener",
            "add_analysis_tool",
            "register_save_handler",
            "register_load_handler",
            "register_3d_style",
            "register_document_reset_handler",
            "push_undo_checkpoint",
            "get_selected_atom_indices",
            "register_window",
            "get_window",
            "show_status_message",
            "register_after_draw_handler",
            "register_atom_drag_handler",
        ],
    )
    def test_delegates_to_manager(self, mock_manager, invoke, check):
        """Each PluginContext API call delegates to the corresponding manager method."""
        cb = MagicMock()
        ctx = PluginContext(mock_manager, "TestPlugin")
        invoke(ctx, cb)
        check(mock_manager, cb)

    def test_is_dragging_atom_property(self, mock_manager):
        """is_dragging_atom property delegates to manager.is_dragging_atom."""
        mock_manager.is_dragging_atom.return_value = True
        ctx = PluginContext(mock_manager, "TestPlugin")
        assert ctx.is_dragging_atom is True
        mock_manager.is_dragging_atom.assert_called_once()

    def test_get_3d_controller(self, mock_manager, mock_main_window):
        """Test get_3d_controller returns a controller linked to main window."""
        mock_manager.get_main_window.return_value = mock_main_window
        ctx = PluginContext(mock_manager, "TestPlugin")
        controller = ctx.get_3d_controller()
        assert isinstance(controller, Plugin3DController)
        assert controller._mw == mock_main_window

    def test_moleditpy_version_is_the_application_version(self, mock_manager):
        from moleditpy.utils.constants import VERSION

        version = PluginContext(mock_manager, "TestPlugin").moleditpy_version
        assert version == VERSION
        assert version.split(".")[0].isdigit()

    def test_get_main_window(self, mock_manager, mock_main_window):
        """Test get_main_window delegation."""
        mock_manager.get_main_window.return_value = mock_main_window
        ctx = PluginContext(mock_manager, "TestPlugin")
        assert ctx.get_main_window() == mock_main_window

    def test_current_molecule_property(self, mock_manager, mock_main_window):
        """Test current_molecule getter and setter."""
        mock_manager.get_main_window.return_value = mock_main_window
        # Ensure view_3d_manager has the value
        mock_main_window.view_3d_manager.current_mol = "mock_molecule"
        ctx = PluginContext(mock_manager, "TestPlugin")

        # Test getter (PluginContext.current_mol accesses mw.view_3d_manager.current_mol)
        assert ctx.current_molecule == "mock_molecule"

        # Test setter (sets mw.view_3d_manager.current_mol and calls view_3d_manager.draw_molecule_3d)
        ctx.current_molecule = "new_molecule"
        assert mock_main_window.view_3d_manager.current_mol == "new_molecule"
        mock_main_window.view_3d_manager.draw_molecule_3d.assert_called_once_with(
            "new_molecule"
        )

    def test_current_molecule_no_window(self, mock_manager):
        """Test current_molecule when main window is None."""
        mock_manager.get_main_window.return_value = None
        ctx = PluginContext(mock_manager, "TestPlugin")

        assert ctx.current_molecule is None

        # Setter should safely do nothing
        ctx.current_molecule = "fail"
        # No error raised is the pass condition

    def test_register_3d_context_menu(self, mock_manager):
        """Test deprecated register_3d_context_menu emits DeprecationWarning."""
        import pytest

        ctx = PluginContext(mock_manager, "TestPlugin")
        with pytest.warns(DeprecationWarning, match="deprecated"):
            ctx.register_3d_context_menu(MagicMock(), "Label")

    def test_3d_controller_set_atom_color(self, mock_main_window):
        """Test Plugin3DController.set_atom_color."""
        controller = Plugin3DController(mock_main_window)
        mock_main_window.view_3d_manager = MagicMock()

        controller.set_atom_color(1, "#FF0000")

        mock_main_window.view_3d_manager.update_atom_color_override.assert_called_once_with(
            1, "#FF0000"
        )
        mock_main_window.view_3d_manager.plotter.render.assert_called_once()

    def test_3d_controller_set_bond_color(self, mock_main_window):
        """Test Plugin3DController.set_bond_color."""
        controller = Plugin3DController(mock_main_window)
        mock_main_window.view_3d_manager = MagicMock()

        controller.set_bond_color(2, "#00FF00")

        mock_main_window.view_3d_manager.update_bond_color_override.assert_called_once_with(
            2, "#00FF00"
        )
        mock_main_window.view_3d_manager.plotter.render.assert_called_once()

    def test_3d_controller_set_atom_colors(self, mock_main_window):
        """set_atom_colors hands the whole batch over and renders once."""
        controller = Plugin3DController(mock_main_window)
        mock_main_window.view_3d_manager = MagicMock()
        colors = {1: "#FF0000", 2: None}

        controller.set_atom_colors(colors)

        mock_main_window.view_3d_manager.update_atom_color_overrides.assert_called_once_with(
            colors
        )
        mock_main_window.view_3d_manager.update_atom_color_override.assert_not_called()
        mock_main_window.view_3d_manager.plotter.render.assert_called_once()

    def test_3d_controller_set_bond_colors(self, mock_main_window):
        """set_bond_colors hands the whole batch over and renders once."""
        controller = Plugin3DController(mock_main_window)
        mock_main_window.view_3d_manager = MagicMock()
        colors = dict.fromkeys(range(240), "#00FF00")

        controller.set_bond_colors(colors)

        mock_main_window.view_3d_manager.update_bond_color_overrides.assert_called_once_with(
            colors
        )
        mock_main_window.view_3d_manager.update_bond_color_override.assert_not_called()
        mock_main_window.view_3d_manager.plotter.render.assert_called_once()

    def test_3d_controller_batch_colors_without_3d_manager(self, mock_main_window):
        """No 3D manager: the batch calls are a quiet no-op."""
        mock_main_window.view_3d_manager = None
        controller = Plugin3DController(mock_main_window)
        controller.set_atom_colors({1: "#FF0000"})
        controller.set_bond_colors({1: "#00FF00"})

    # ------------------------------------------------------------------
    # Tests for methods added in V3.1
    # ------------------------------------------------------------------

    def test_add_plugin_menu(self, mock_manager):
        """add_plugin_menu prepends 'Plugin/' to the path."""
        ctx = PluginContext(mock_manager, "TestPlugin")
        callback = MagicMock()
        ctx.add_plugin_menu("Utility/My Tool...", callback)
        mock_manager.register_menu_action.assert_called_once_with(
            "TestPlugin", "Plugin/Utility/My Tool...", callback, None, None, None, None
        )

    def test_add_plugin_menu_strips_leading_slash(self, mock_manager):
        """add_plugin_menu strips a leading slash from the path."""
        ctx = PluginContext(mock_manager, "TestPlugin")
        callback = MagicMock()
        ctx.add_plugin_menu("/Analysis/Viewer", callback)
        mock_manager.register_menu_action.assert_called_once_with(
            "TestPlugin", "Plugin/Analysis/Viewer", callback, None, None, None, None
        )

    def test_add_plugin_menu_with_text_and_shortcut(self, mock_manager):
        """add_plugin_menu passes optional text/icon/shortcut through."""
        ctx = PluginContext(mock_manager, "TestPlugin")
        callback = MagicMock()
        ctx.add_plugin_menu(
            "File/Export...", callback, text="Export", shortcut="Ctrl+E"
        )
        mock_manager.register_menu_action.assert_called_once_with(
            "TestPlugin",
            "Plugin/File/Export...",
            callback,
            "Export",
            None,
            "Ctrl+E",
            None,
        )

    def test_register_menu_action_new_style(self, mock_manager):
        """register_menu_action (new style: path, callback) delegates correctly."""
        ctx = PluginContext(mock_manager, "TestPlugin")
        callback = MagicMock()
        ctx.register_menu_action("File/Open", callback)
        mock_manager.register_menu_action.assert_called_once_with(
            "TestPlugin", "File/Open", callback, None, None, None, None
        )

    def test_register_menu_action_old_style(self, mock_manager):
        """register_menu_action (old style: path, text, callback) delegates correctly."""
        ctx = PluginContext(mock_manager, "TestPlugin")
        callback = MagicMock()
        ctx.register_menu_action("File/Import", "Import PubChem...", callback)
        mock_manager.register_menu_action.assert_called_once_with(
            "TestPlugin", "File/Import", callback, "Import PubChem...", None, None, None
        )

    # ------------------------------------------------------------------
    # get_setting / set_setting
    # ------------------------------------------------------------------

    def _ctx_with_settings(self, settings_dict=None):
        """Helper: build a PluginContext whose main_window has init_manager.settings."""
        manager = MagicMock()
        mw = MagicMock()
        mw.init_manager.settings = settings_dict if settings_dict is not None else {}
        mw.init_manager.settings_dirty = False
        manager.get_main_window.return_value = mw
        ctx = PluginContext(manager, "MyPlugin")
        return ctx, mw

    def test_get_setting_returns_default_when_missing(self):
        """get_setting returns the default if the key is absent."""
        ctx, _ = self._ctx_with_settings({})
        assert ctx.get_setting("theme", "light") == "light"

    def test_get_setting_returns_stored_value(self):
        """get_setting returns the stored value when the namespaced key exists."""
        ctx, _ = self._ctx_with_settings({"plugin.MyPlugin.theme": "dark"})
        assert ctx.get_setting("theme", "light") == "dark"

    def test_get_setting_namespacing(self):
        """get_setting is namespaced — same key for different plugins is independent."""
        manager = MagicMock()
        mw = MagicMock()
        mw.init_manager.settings = {
            "plugin.PluginA.color": "red",
            "plugin.PluginB.color": "blue",
        }
        manager.get_main_window.return_value = mw

        ctx_a = PluginContext(manager, "PluginA")
        ctx_b = PluginContext(manager, "PluginB")

        assert ctx_a.get_setting("color") == "red"
        assert ctx_b.get_setting("color") == "blue"

    def test_get_setting_no_main_window(self):
        """get_setting returns default when main window is None."""
        manager = MagicMock()
        manager.get_main_window.return_value = None
        ctx = PluginContext(manager, "MyPlugin")
        assert ctx.get_setting("key", "fallback") == "fallback"

    def test_set_setting_writes_namespaced_key(self):
        """set_setting writes to init_manager.settings with correct namespace."""
        ctx, mw = self._ctx_with_settings({})
        ctx.set_setting("theme", "dark")
        assert mw.init_manager.settings["plugin.MyPlugin.theme"] == "dark"

    def test_set_setting_marks_dirty(self):
        """set_setting sets settings_dirty = True."""
        ctx, mw = self._ctx_with_settings({})
        ctx.set_setting("x", 42)
        assert mw.init_manager.settings_dirty is True

    def test_set_setting_overwrites_existing(self):
        """set_setting overwrites an existing value."""
        ctx, mw = self._ctx_with_settings({"plugin.MyPlugin.x": 1})
        ctx.set_setting("x", 99)
        assert mw.init_manager.settings["plugin.MyPlugin.x"] == 99

    def test_set_setting_no_main_window(self):
        """set_setting is a no-op when main window is None."""
        manager = MagicMock()
        manager.get_main_window.return_value = None
        ctx = PluginContext(manager, "MyPlugin")
        ctx.set_setting("key", "value")  # Must not raise

    def test_get_after_set_roundtrip(self):
        """Value written with set_setting can be read back with get_setting."""
        ctx, _ = self._ctx_with_settings({})
        ctx.set_setting("count", 7)
        assert ctx.get_setting("count", 0) == 7

    def test_plotter(self, mock_manager, mock_main_window):
        """ctx.plotter proxies to view_3d_manager.plotter, or None if no window."""
        mock_manager.get_main_window.return_value = mock_main_window
        mock_main_window.view_3d_manager.plotter = "mock_plotter"
        ctx = PluginContext(mock_manager, "TestPlugin")
        assert ctx.plotter == "mock_plotter"

        # Test no window
        mock_manager.get_main_window.return_value = None
        assert ctx.plotter is None

    def test_scene(self, mock_manager, mock_main_window):
        """ctx.scene proxies to init_manager.scene, or None if no window."""
        mock_manager.get_main_window.return_value = mock_main_window
        mock_main_window.init_manager = MagicMock()
        mock_main_window.init_manager.scene = "mock_scene"
        ctx = PluginContext(mock_manager, "TestPlugin")
        assert ctx.scene == "mock_scene"

        # Test no window
        mock_manager.get_main_window.return_value = None
        assert ctx.scene is None

    def test_draw_molecule_3d(self, mock_manager, mock_main_window):
        """draw_molecule_3d delegates to view_3d_manager and is safe with no window."""
        mock_manager.get_main_window.return_value = mock_main_window
        ctx = PluginContext(mock_manager, "TestPlugin")
        ctx.draw_molecule_3d("mol")
        mock_main_window.view_3d_manager.draw_molecule_3d.assert_called_once_with("mol")

        mock_manager.get_main_window.return_value = None
        ctx.draw_molecule_3d("mol")  # should not raise

    def test_refresh_3d_view(self, mock_manager, mock_main_window):
        """refresh_3d_view redraws the molecule, or just renders if no mol."""
        mock_manager.get_main_window.return_value = mock_main_window
        mock_main_window.view_3d_manager.current_mol = "mol"
        ctx = PluginContext(mock_manager, "TestPlugin")
        ctx.refresh_3d_view()
        mock_main_window.view_3d_manager.draw_molecule_3d.assert_called_once_with("mol")

        # No mol, has plotter
        mock_main_window.view_3d_manager.current_mol = None
        mock_main_window.view_3d_manager.plotter = MagicMock()
        ctx.refresh_3d_view()
        mock_main_window.view_3d_manager.plotter.render.assert_called_once()

        # No window
        mock_manager.get_main_window.return_value = None
        ctx.refresh_3d_view()

    def test_reset_3d_camera(self, mock_manager, mock_main_window):
        """reset_3d_camera calls plotter.reset_camera."""
        mock_manager.get_main_window.return_value = mock_main_window
        mock_main_window.view_3d_manager.plotter = MagicMock()
        ctx = PluginContext(mock_manager, "TestPlugin")
        ctx.reset_3d_camera()
        mock_main_window.view_3d_manager.plotter.reset_camera.assert_called_once()

    def test_enter_3d_viewer_mode(self, mock_manager, mock_main_window):
        """enter_3d_viewer_mode delegates to ui_manager.enter_3d_viewer_mode."""
        mock_manager.get_main_window.return_value = mock_main_window
        mock_main_window.ui_manager = MagicMock()
        ctx = PluginContext(mock_manager, "TestPlugin")
        ctx.enter_3d_viewer_mode()
        mock_main_window.ui_manager.enter_3d_viewer_mode.assert_called_once()

    def test_enter_3d_mode(self, mock_manager, mock_main_window):
        """enter_3d_mode is an alias for enter_3d_viewer_mode."""
        mock_manager.get_main_window.return_value = mock_main_window
        mock_main_window.ui_manager = MagicMock()
        ctx = PluginContext(mock_manager, "TestPlugin")
        ctx.enter_3d_mode()
        mock_main_window.ui_manager.enter_3d_viewer_mode.assert_called_once()

    def test_load_from_smiles(self, mock_manager, mock_main_window):
        """load_from_smiles delegates to string_importer_manager and is safe when absent."""
        mock_manager.get_main_window.return_value = mock_main_window
        mock_main_window.string_importer_manager = MagicMock()
        ctx = PluginContext(mock_manager, "TestPlugin")
        ctx.load_from_smiles("C")
        mock_main_window.string_importer_manager.load_from_smiles.assert_called_once_with(
            "C"
        )

        # Test safe handling when no manager exists
        del mock_main_window.string_importer_manager
        ctx.load_from_smiles("C")  # Should not raise

    def test_show_xyz_data(self, mock_manager, mock_main_window):
        """show_xyz_data delegates to IOManager and returns the loaded molecule."""
        mock_manager.get_main_window.return_value = mock_main_window
        mock_main_window.io_manager = MagicMock()
        mock_main_window.io_manager.show_xyz_data.return_value = "mol"
        ctx = PluginContext(mock_manager, "TestPlugin")
        xyz_text = "1\nGenerated\n- 0.0 0.0 0.0\n"

        mol = ctx.show_xyz_data(xyz_text, source_name="plugin result")

        assert mol == "mol"
        mock_main_window.io_manager.show_xyz_data.assert_called_once_with(
            xyz_text, source_name="plugin result"
        )

    def test_to_xyz_block(self, mock_manager, mock_main_window):
        """to_xyz_block returns an XYZ string from current_mol, or None if no mol."""
        from rdkit import Chem
        from rdkit.Chem import rdGeometry

        mol = Chem.RWMol()
        atom = Chem.Atom("C")
        mol.AddAtom(atom)
        conf = Chem.Conformer(1)
        conf.SetAtomPosition(0, rdGeometry.Point3D(1.23, 4.56, 7.89))
        mol.AddConformer(conf)

        mock_main_window.view_3d_manager.current_mol = mol.GetMol()
        mock_manager.get_main_window.return_value = mock_main_window
        ctx = PluginContext(mock_manager, "TestPlugin")

        xyz = ctx.to_xyz_block()
        assert xyz is not None
        assert "C" in xyz
        assert "1.23" in xyz
        assert "4.56" in xyz
        assert "7.89" in xyz

        # Test no mol
        mock_main_window.view_3d_manager.current_mol = None
        assert ctx.to_xyz_block() is None

    def test_set_bond_color_by_atoms(self, mock_main_window):
        """set_bond_color_by_atoms looks up the bond and applies the color override."""
        controller = Plugin3DController(mock_main_window)
        mock_mol = MagicMock()
        mock_bond = MagicMock()
        mock_bond.GetIdx.return_value = 5
        mock_mol.GetBondBetweenAtoms.return_value = mock_bond

        mock_main_window.view_3d_manager = MagicMock()
        mock_main_window.view_3d_manager.current_mol = mock_mol

        controller.set_bond_color_by_atoms(1, 2, "#112233")
        mock_mol.GetBondBetweenAtoms.assert_called_once_with(1, 2)
        mock_main_window.view_3d_manager.update_bond_color_override.assert_called_once_with(
            5, "#112233"
        )
        mock_main_window.view_3d_manager.plotter.render.assert_called_once()

        # test no mol
        mock_main_window.view_3d_manager.current_mol = None
        controller.set_bond_color_by_atoms(1, 2, "#112233")


def test_to_xyz_block_returns_none_when_the_mol_has_no_conformer():
    """A molecule RDKit cannot give coordinates for yields None, not a crash."""
    from rdkit import Chem

    manager = MagicMock()
    manager.get_main_window.return_value.view_3d_manager.current_mol = (
        Chem.MolFromSmiles("CC")
    )
    ctx = PluginContext(manager, "Test")
    assert ctx.to_xyz_block() is None

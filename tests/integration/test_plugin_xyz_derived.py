"""When the host changes the flag behind PluginContext.is_xyz_derived."""

from unittest.mock import MagicMock

from rdkit import Chem

from moleditpy.plugins.plugin_interface import PluginContext


def test_flag_through_loading_and_clearing(window, monkeypatch):
    """It disables Optimize 3D, outlasts a new molecule and ends with the document."""
    manager = MagicMock()
    manager.get_main_window.return_value = window
    context = PluginContext(manager, "TestPlugin")
    monkeypatch.setattr(window.view_3d_manager, "draw_molecule_3d", MagicMock())
    button = window.init_manager.optimize_3d_button

    context.current_molecule = Chem.MolFromSmiles("C")
    context.is_xyz_derived = True
    context.enter_3d_viewer_mode()
    assert not button.isEnabled()

    context.current_molecule = Chem.MolFromSmiles("CC")
    assert context.is_xyz_derived is True

    assert window.edit_actions_manager.clear_all(skip_check=True)
    assert context.is_xyz_derived is False

    context.current_molecule = Chem.MolFromSmiles("C")
    context.enter_3d_viewer_mode()
    assert button.isEnabled()

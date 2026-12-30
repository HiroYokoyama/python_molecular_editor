"""The charge and multiplicity methods of PluginContext without a molecule."""

from unittest.mock import MagicMock

import pytest

from moleditpy.plugins.plugin_interface import PluginContext


@pytest.mark.parametrize("has_window", [True, False])
def test_without_a_molecule(caplog, has_window):
    """Reading gives None, and recording says that nothing was recorded."""
    mw = MagicMock() if has_window else None
    if mw is not None:
        mw.view_3d_manager.current_mol = None
    manager = MagicMock()
    manager.get_main_window.return_value = mw
    context = PluginContext(manager, "TestPlugin")

    assert context.get_charge_and_multiplicity() is None
    context.set_charge_and_multiplicity(0, 3)
    assert "no 3D molecule" in caplog.text

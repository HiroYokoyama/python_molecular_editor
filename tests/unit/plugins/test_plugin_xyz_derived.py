"""PluginContext.is_xyz_derived is a plain proxy for the main window's flag."""

from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from moleditpy.plugins.plugin_interface import PluginContext


def _context(mw):
    manager = MagicMock()
    manager.get_main_window.return_value = mw
    return PluginContext(manager, "TestPlugin")


@pytest.mark.parametrize("value", [True, False])
def test_reads_and_sets_the_main_window(value):
    """Both directions reach the attribute existing plugins use."""
    mw = SimpleNamespace(is_xyz_derived=not value)
    context = _context(mw)
    assert context.is_xyz_derived is not value

    context.is_xyz_derived = value
    assert mw.is_xyz_derived is value

    mw.is_xyz_derived = not value
    assert context.is_xyz_derived is not value


def test_without_a_main_window():
    """Reading gives False and setting does nothing."""
    context = _context(None)
    context.is_xyz_derived = True
    assert context.is_xyz_derived is False

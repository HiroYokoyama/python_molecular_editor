"""Plugins hear about each 3D redraw and can add their overlays again."""

import pytest
from PySide6.QtCore import QPointF
from rdkit import Chem
from rdkit.Chem import AllChem

from moleditpy.plugins.plugin_interface import PluginContext
from moleditpy.plugins.plugin_manager import PluginManager


@pytest.fixture
def drawn(window, monkeypatch):
    """A plugin context and the molecules its after-draw handler received."""
    manager = PluginManager()
    manager.set_main_window(window)
    monkeypatch.setattr(window, "plugin_manager", manager)
    context = PluginContext(manager, "Overlay")
    seen = []
    context.register_after_draw_handler(seen.append)
    return context, seen


@pytest.fixture
def ethane():
    mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    return mol


def test_redraws_reach_the_handler_after_the_scene_was_cleared(window, drawn, ethane):
    """Loading, a style change and an undo each report the molecule they drew."""
    context, seen = drawn
    plotter = window.view_3d_manager.plotter
    cleared = []
    context.register_after_draw_handler(
        lambda _mol: cleared.append(plotter.clear.call_count)
    )

    context.current_molecule = ethane
    assert seen == [ethane]
    window.view_3d_manager.set_3d_style("stick")
    assert seen == [ethane, ethane]
    assert cleared == sorted(set(cleared)) and cleared[0] > 0

    window.edit_actions_manager.reset_history()
    ethane.GetConformer().SetAtomPosition(0, [9.0, 9.0, 9.0])
    context.push_undo_checkpoint()
    window.edit_actions_manager.undo()
    assert seen[-1] is window.current_mol
    assert seen[-1].GetNumAtoms() == ethane.GetNumAtoms()


def test_clearing_the_document_reports_none(window, drawn, ethane):
    """File > New leaves no molecule for an overlay."""
    context, seen = drawn
    context.current_molecule = ethane
    window.init_manager.scene.create_atom("N", QPointF(0, 0))
    assert window.edit_actions_manager.clear_all(skip_check=True)
    assert seen[0] is ethane
    assert set(seen[1:]) == {None}

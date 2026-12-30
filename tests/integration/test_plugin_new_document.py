"""A plugin opening a file starts a new document through PluginContext."""

from unittest.mock import MagicMock

import numpy as np
import pytest
from PySide6.QtCore import QPointF
from rdkit import Chem
from rdkit.Chem import AllChem

from moleditpy.plugins.plugin_interface import PluginContext
from moleditpy.plugins.plugin_manager import PluginManager


@pytest.fixture
def opener(window, monkeypatch, tmp_path):
    """The opening plugin's context and the plugins whose reset handler ran."""
    manager = PluginManager()
    manager.set_main_window(window)
    monkeypatch.setattr(window, "plugin_manager", manager)
    monkeypatch.setattr(window.view_3d_manager, "draw_molecule_3d", MagicMock())
    resets = []
    contexts = {name: PluginContext(manager, name) for name in ("Opener", "Other")}
    for name, context in contexts.items():
        context.register_document_reset_handler(lambda name=name: resets.append(name))

    window.init_manager.scene.create_atom("N", QPointF(0, 0))
    window.edit_actions_manager.push_undo_state()
    window.set_current_file_path(str(tmp_path / "old.pmeprj"))
    assert window.state_manager.has_unsaved_changes
    return contexts["Opener"], resets


def _ethane():
    mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    return mol


def test_opened_file_is_a_saved_document(window, monkeypatch, opener):
    """The opened structure is the first undo state of a saved, named document."""
    context, resets = opener
    monkeypatch.setattr(window.state_manager, "check_unsaved_changes", lambda: True)

    assert context.new_document() is True
    assert resets == ["Other"]
    assert not window.state_manager.data.atoms
    assert context.get_current_file() is None

    mol = _ethane()
    original = mol.GetConformer().GetPositions().copy()
    context.current_molecule = mol
    context.enter_3d_viewer_mode()
    context.finish_new_document("job.out")

    assert context.get_current_file() == "job.out"
    assert window.windowTitle().startswith("job.out - ")
    assert not window.state_manager.has_unsaved_changes
    assert len(window.edit_actions_manager.undo_stack) == 1

    window.edit_actions_manager.undo()
    assert window.current_mol is mol
    mol.GetConformer().SetAtomPosition(0, original[0] + 1.0)
    context.push_undo_checkpoint()
    assert window.windowTitle().startswith("*job.out - ")
    window.edit_actions_manager.undo()
    np.testing.assert_allclose(
        window.current_mol.GetConformer().GetPositions(), original
    )


def test_cancel_keeps_the_document(window, monkeypatch, opener):
    """Cancelling the unsaved-changes prompt changes nothing."""
    context, resets = opener
    before = window.state_manager.get_current_state()
    history = list(window.edit_actions_manager.undo_stack)
    monkeypatch.setattr(window.state_manager, "check_unsaved_changes", lambda: False)

    assert context.new_document() is False
    assert resets == []
    assert window.state_manager.get_current_state() == before
    assert window.edit_actions_manager.undo_stack == history
    assert context.get_current_file().endswith("old.pmeprj")
    assert window.state_manager.has_unsaved_changes


def test_file_new_still_resets_every_plugin(window, opener):
    """Leaving out the opening plugin applies to that call alone."""
    context, resets = opener
    assert window.edit_actions_manager.clear_all(skip_check=True)
    assert resets == ["Opener", "Other"]

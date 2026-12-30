"""Settings > 3D Optimization Settings > Freeze Metals (UFF)."""

import pytest
from PySide6.QtCore import QEvent, QPoint
from PySide6.QtGui import QHelpEvent
from PySide6.QtWidgets import QApplication, QToolTip
from rdkit import Chem
from rdkit.Chem import AllChem

from moleditpy.ui.calculation_worker import CalculationWorker
from moleditpy.ui.compute_logic import ComputeManager
from moleditpy.utils.default_settings import DEFAULT_SETTINGS

REAL_TRIGGER_CONVERSION = ComputeManager.trigger_conversion
KEY = "freeze_metals_uff"


def test_it_is_on_by_default_and_stored(window):
    action = window.freeze_metals_uff_action
    assert action.text() == "Freeze Metals (UFF)"
    assert action.isChecked() and DEFAULT_SETTINGS[KEY] is True
    action.trigger()
    assert not action.isChecked()
    assert window.init_manager.settings[KEY] is False
    window.init_manager.settings.update(DEFAULT_SETTINGS)  # Reset All Settings
    window.init_manager._sync_settings_to_menu_actions()
    assert action.isChecked()


def test_settings_without_the_key_count_as_on(window):
    window.freeze_metals_uff_action.setChecked(False)
    window.init_manager.settings.pop(KEY)
    window.init_manager._sync_settings_to_menu_actions()
    assert window.freeze_metals_uff_action.isChecked()


def test_only_this_entry_shows_a_tooltip(window):
    menu = window.init_manager.optimization_menu
    menu.popup(QPoint(0, 0))
    shown = {}
    for action in menu.actions():
        if not action.isSeparator():
            pos = menu.actionGeometry(action).center()
            QToolTip.hideText()
            QApplication.processEvents()
            event = QHelpEvent(QEvent.Type.ToolTip, pos, menu.mapToGlobal(pos))
            QApplication.sendEvent(menu, event)
            shown[action.text()] = QToolTip.text() if QToolTip.isVisible() else ""
    menu.close()
    assert "in place" in shown.pop("Freeze Metals (UFF)")
    assert set(shown.values()) == {""}


@pytest.mark.parametrize("checked", [True, False])
@pytest.mark.parametrize("step", ["conversion", "optimization"])
def test_the_calculation_follows_the_menu(window, monkeypatch, checked, step):
    mol = Chem.MolFromSmiles("[NH3]->[Pt](<-[NH3])(Cl)Cl")
    AllChem.Compute2DCoords(mol)
    if step == "optimization":
        mol = Chem.AddHs(mol)
        assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
        window.view_3d_manager.current_mol = mol
    else:
        monkeypatch.setattr(
            ComputeManager, "trigger_conversion", REAL_TRIGGER_CONVERSION
        )
        window.string_importer_manager.load_from_smiles("N->[Pt](<-N)(Cl)Cl")
    if window.freeze_metals_uff_action.isChecked() is not checked:
        window.freeze_metals_uff_action.trigger()

    started = []
    monkeypatch.setattr(
        window.compute_manager,
        "_start_calculation_worker",
        lambda block, options, _run_id: started.append((block, options)),
    )
    if step == "optimization":
        window.compute_manager.optimize_3d_structure()
    else:
        window.compute_manager.trigger_conversion()
    [(block, options)] = started
    assert options[KEY] is checked

    results, messages = [], []
    worker = CalculationWorker()
    worker.finished.connect(results.append)
    worker.status_update.connect(messages.append)
    worker.run_calculation(block, {**options, "optimization_method": "UFF_RDKIT"})
    assert "no UFF parameters for Pt" in messages[-1]
    assert ("kept in place" in messages[-1]) is checked
    chlorines = [a.GetIdx() for a in results[0][1].GetAtoms() if a.GetSymbol() == "Cl"]
    assert len(chlorines) == 2

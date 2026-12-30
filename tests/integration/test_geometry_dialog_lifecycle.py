"""Real Qt/RDKit regressions for stale dialogs and private optimization results."""

from unittest.mock import MagicMock

import numpy as np
import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from moleditpy.plugins.plugin_interface import PluginContext

from moleditpy.ui.angle_dialog import AngleDialog
from moleditpy.ui.bond_length_dialog import BondLengthDialog
from moleditpy.ui.alignment_dialog import AlignmentDialog
from moleditpy.ui.dihedral_dialog import DihedralDialog
from moleditpy.ui.dialog_3d_picking_mixin import newest_picking_dialog
from moleditpy.ui.constrained_optimization_dialog import (
    ConstrainedOptimizationDialog,
    ConstrainedOptimizationThread,
)


def test_close_defers_until_conversion_thread_finishes(window, monkeypatch):
    from PySide6.QtCore import QEvent

    thread = MagicMock()
    thread.isRunning.return_value = True
    compute = window.compute_manager
    compute._active_calc_threads.append(thread)
    compute.active_worker_ids.add(41)
    window.set_has_unsaved_changes(False)
    try:
        assert not window.ui_manager.handle_close_event(QEvent(QEvent.Type.Close))
        assert 41 in compute.halt_ids
        assert not compute.active_worker_ids
        thread.wait.assert_not_called()
        thread.quit.assert_not_called()
    finally:
        compute._active_calc_threads.clear()


def test_calculation_shutdown_resumes_close_after_native_thread_cleanup(
    window, monkeypatch, qtbot
):
    import threading
    from PySide6.QtCore import QCoreApplication, QEvent
    from moleditpy.ui.calculation_worker import CalculationWorker

    entered = threading.Event()
    release = threading.Event()
    completed = threading.Event()

    def controlled_calculation(worker, _block, options):
        entered.set()
        try:
            if not release.wait(10):
                worker.error.emit((options["worker_id"], "Test gate timed out"))
                return
            worker.finished.emit((options["worker_id"], None))
        finally:
            completed.set()

    monkeypatch.setattr(CalculationWorker, "run_calculation", controlled_calculation)
    close = MagicMock()
    monkeypatch.setattr(window, "close", close)
    compute = window.compute_manager
    compute.active_worker_ids.add(41)
    compute._start_calculation_worker("unused", {"worker_id": 41}, 41)
    try:
        qtbot.waitUntil(entered.is_set, timeout=5000)
        assert not window.ui_manager.handle_close_event(QEvent(QEvent.Type.Close))
        assert 41 in compute.halt_ids
        assert not compute.active_worker_ids
        close.assert_not_called()
    finally:
        release.set()
        qtbot.waitUntil(lambda: not compute._active_calc_threads, timeout=5000)
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    qtbot.waitUntil(lambda: close.call_count == 1, timeout=5000)
    assert completed.is_set()
    assert not compute._calc_objects
    assert not compute._close_after_calculation


def install_molecule(window, monkeypatch, smiles="CCCC"):
    """Install a real embedded molecule while isolating GPU rendering."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    monkeypatch.setattr(window.view_3d_manager, "draw_molecule_3d", MagicMock())
    window.set_current_molecule(mol)
    window.set_3d_atom_positions(mol.GetConformer().GetPositions().copy())
    window.edit_actions_manager.reset_history()
    window.set_has_unsaved_changes(False)
    return mol


def test_alignment_dialog_cannot_edit_replaced_molecule(window, monkeypatch):
    mol = install_molecule(window, monkeypatch)
    dialog = AlignmentDialog(mol, window, "x", [0, 1], parent=window)
    window.dialog_manager._open_3d_edit_dialog(dialog)
    original = mol.GetConformer().GetPositions().copy()
    replacement = Chem.Mol(mol)

    window.set_current_molecule(replacement)

    assert dialog._invalidated
    assert not dialog.isEnabled()
    assert not dialog.isVisible()
    assert not window.edit_3d_manager.active_3d_dialogs
    history = list(window.edit_actions_manager.undo_stack)
    window.view_3d_manager.draw_molecule_3d.reset_mock()
    dialog.apply_alignment()
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), original)
    np.testing.assert_array_equal(replacement.GetConformer().GetPositions(), original)
    assert window.edit_actions_manager.undo_stack == history
    window.view_3d_manager.draw_molecule_3d.assert_not_called()


@pytest.mark.parametrize(
    "replacement", ["undo", "redo", "clear", "file", "calculation", "setter", "plugin"]
)
def test_replacing_molecule_invalidates_geometry_dialog(
    window, monkeypatch, replacement
):
    """Every replacement closes the old tool and prevents later edits/history pushes."""
    mol = install_molecule(window, monkeypatch)
    mol.GetConformer().SetAtomPosition(0, (3, 4, 5))
    window.edit_actions_manager.push_undo_state()
    if replacement == "redo":
        window.edit_actions_manager.undo()
        mol = window.current_mol
    dialog = BondLengthDialog(mol, window, [0, 1], parent=window)
    window.dialog_manager._open_3d_edit_dialog(dialog)
    dialog._molecule_modified = True
    old_positions = mol.GetConformer().GetPositions().copy()
    if replacement == "undo":
        window.edit_actions_manager.undo()
    elif replacement == "redo":
        window.edit_actions_manager.redo()
    elif replacement == "clear":
        window.edit_actions_manager.clear_all(skip_check=True)
    elif replacement == "file":
        monkeypatch.setattr(window.state_manager, "check_unsaved_changes", lambda: True)
        monkeypatch.setattr(
            window.io_manager, "load_xyz_block", lambda _: Chem.Mol(mol)
        )
        window.io_manager.show_xyz_data("data")
    elif replacement == "calculation":
        window.compute_manager.on_calculation_finished(Chem.Mol(mol))
    elif replacement == "plugin":
        manager = MagicMock()
        manager.get_main_window.return_value = window
        PluginContext(manager, "Test plugin").current_mol = Chem.Mol(mol)
    else:
        window.current_mol = Chem.Mol(mol)
    assert dialog._invalidated
    assert not dialog.isVisible()
    assert not window.edit_3d_manager.active_3d_dialogs
    history = list(window.edit_actions_manager.undo_stack)
    current = window.current_mol
    positions = current.GetConformer().GetPositions().copy() if current else None
    dialog._update_molecule_geometry(old_positions + 10)
    dialog._push_undo()
    dialog.on_slider_released()
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), old_positions)
    if current:
        np.testing.assert_array_equal(current.GetConformer().GetPositions(), positions)
    assert window.edit_actions_manager.undo_stack == history


@pytest.mark.parametrize(
    "outcome",
    ["close", "replace", "unregistered_replace", "geometry_changed", "commit"],
)
def test_constrained_optimization_only_commits_valid_private_result(
    window, monkeypatch, outcome
):
    """Real UFF never modifies the live conformer until a valid completion."""
    mol = install_molecule(window, monkeypatch)
    original = mol.GetConformer().GetPositions().copy()
    dialog = ConstrainedOptimizationDialog(mol, window, parent=window)
    if outcome != "unregistered_replace":
        window.dialog_manager._open_3d_edit_dialog(dialog)
    dialog.ff_combo.setCurrentText("UFF")
    threads = []
    monkeypatch.setattr(
        ConstrainedOptimizationThread, "start", lambda worker: threads.append(worker)
    )
    dialog.apply_optimization()
    worker = threads[0]
    assert worker.mol is not mol
    redraw = window.view_3d_manager.draw_molecule_3d
    redraw.reset_mock()
    if outcome == "close":
        dialog.reject()
    elif outcome in ("replace", "unregistered_replace"):
        window.set_current_molecule(Chem.Mol(mol))
    elif outcome == "geometry_changed":
        mol.GetConformer().SetAtomPosition(0, (10, 20, 30))
    before_run = mol.GetConformer().GetPositions().copy()
    history_size = len(window.edit_actions_manager.undo_stack)
    worker.run()
    optimized = worker.mol.GetConformer().GetPositions()
    assert not np.allclose(optimized, original)
    if outcome == "commit":
        np.testing.assert_allclose(mol.GetConformer().GetPositions(), optimized)
        np.testing.assert_allclose(window.view_3d_manager.atom_positions_3d, optimized)
        assert window.state_manager.has_unsaved_changes
        assert len(window.edit_actions_manager.undo_stack) == history_size + 1
        redraw.assert_called_once_with(mol)
        window.edit_actions_manager.undo()
        np.testing.assert_allclose(
            window.current_mol.GetConformer().GetPositions(), original
        )
    else:
        np.testing.assert_array_equal(mol.GetConformer().GetPositions(), before_run)
        assert len(window.edit_actions_manager.undo_stack) == history_size
        assert not window.state_manager.has_unsaved_changes
        redraw.assert_not_called()
    worker.finished.emit()
    dialog.reject()


def test_closing_running_optimization_cancels_worker(window, monkeypatch, qtbot):
    """Closing a real running QThread cannot destroy a worker still minimizing."""
    mol = install_molecule(window, monkeypatch)
    original = mol.GetConformer().GetPositions().copy()
    dialog = ConstrainedOptimizationDialog(mol, window, parent=window)
    dialog.ff_combo.setCurrentText("UFF")
    dialog.apply_optimization()
    dialog.reject()
    qtbot.waitUntil(lambda: dialog._opt_thread is None, timeout=5000)
    assert not window.edit_3d_manager._optimization_threads
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), original)
    assert not window.state_manager.has_unsaved_changes


def test_running_optimization_commits_on_gui_thread(window, monkeypatch, qtbot):
    """An actual QThread result is applied and undoable through the Qt event loop."""
    mol = install_molecule(window, monkeypatch)
    original = mol.GetConformer().GetPositions().copy()
    dialog = ConstrainedOptimizationDialog(mol, window, parent=window)
    window.dialog_manager._open_3d_edit_dialog(dialog)
    dialog.ff_combo.setCurrentText("UFF")
    dialog.apply_optimization()
    qtbot.waitUntil(
        lambda: len(window.edit_actions_manager.undo_stack) == 2, timeout=5000
    )
    assert not np.allclose(mol.GetConformer().GetPositions(), original)
    assert window.state_manager.has_unsaved_changes
    dialog.reject()
    qtbot.waitUntil(lambda: dialog._opt_thread is None, timeout=5000)
    window.edit_actions_manager.undo()
    np.testing.assert_allclose(
        window.current_mol.GetConformer().GetPositions(), original
    )


def test_mirror_dialog_cannot_edit_replaced_molecule(window, monkeypatch):
    """Replacement disables a real mirror dialog and preserves both conformers."""
    mol = install_molecule(window, monkeypatch)
    window.dialog_manager.open_mirror_dialog()
    dialog = window.edit_3d_manager.active_3d_dialogs[0]
    replacement = Chem.Mol(mol)
    old_positions = mol.GetConformer().GetPositions().copy()
    window.set_current_molecule(replacement)
    assert dialog._invalidated
    assert not dialog.isEnabled()
    assert not dialog.isVisible()
    history = list(window.edit_actions_manager.undo_stack)
    window.view_3d_manager.draw_molecule_3d.reset_mock()
    dialog.apply_mirror()
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), old_positions)
    np.testing.assert_array_equal(
        replacement.GetConformer().GetPositions(), old_positions
    )
    assert window.edit_actions_manager.undo_stack == history
    window.view_3d_manager.draw_molecule_3d.assert_not_called()


def test_completed_optimization_can_restart_then_close(window, monkeypatch, qtbot):
    """A new run retires the finished QThread, and a closed dialog cannot restart."""
    mol = install_molecule(window, monkeypatch)
    dialog = ConstrainedOptimizationDialog(mol, window, parent=window)
    window.dialog_manager._open_3d_edit_dialog(dialog)
    dialog.ff_combo.setCurrentText("UFF")
    dialog.apply_optimization()
    first_worker = dialog._opt_thread
    assert first_worker.wait(5000)
    held = []
    monkeypatch.setattr(
        ConstrainedOptimizationThread, "start", lambda worker: held.append(worker)
    )
    dialog.apply_optimization()
    second_worker = dialog._opt_thread
    assert second_worker is not first_worker
    qtbot.waitUntil(
        lambda: first_worker not in window.edit_3d_manager._optimization_threads,
        timeout=5000,
    )
    assert len(window.edit_actions_manager.undo_stack) == 1
    assert dialog._opt_thread is second_worker
    dialog.reject()
    positions = mol.GetConformer().GetPositions().copy()
    history = list(window.edit_actions_manager.undo_stack)
    dialog.apply_optimization()
    assert dialog._opt_thread is second_worker
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), positions)
    assert window.edit_actions_manager.undo_stack == history
    assert held == [second_worker]
    second_worker.run()
    second_worker.finished.emit()
    qtbot.waitUntil(lambda: dialog._opt_thread is None, timeout=5000)


@pytest.mark.parametrize(
    "action", ["close", "delete_on_close", "undo", "application_close"]
)
def test_slow_optimization_close_keeps_gui_responsive_and_worker_alive(
    window, monkeypatch, qtbot, action
):
    """A blocked minimization cannot freeze close/undo or die with its dialog."""
    from threading import Event
    from shiboken6 import isValid
    from PySide6.QtCore import Qt, QTimer
    from PySide6.QtGui import QCloseEvent
    from rdkit.Chem import rdForceFieldHelpers

    mol = install_molecule(window, monkeypatch)
    original = mol.GetConformer().GetPositions().copy()
    if action == "undo":
        mol.GetConformer().SetAtomPosition(0, (10, 20, 30))
        window.edit_actions_manager.push_undo_state()
    entered = Event()
    release = Event()
    pulse = Event()
    ff = MagicMock()

    def slow_minimization(maxIts):
        entered.set()
        if not release.wait(timeout=5):
            raise RuntimeError("test did not release minimization")
        return 0

    ff.Minimize.side_effect = slow_minimization
    # A fake force field only runs where RDKit lacks OptimizeMolecule.
    monkeypatch.delattr(rdForceFieldHelpers, "OptimizeMolecule")
    monkeypatch.setattr(
        rdForceFieldHelpers, "UFFGetMoleculeForceField", lambda *a, **k: ff
    )
    dialog = ConstrainedOptimizationDialog(mol, window, parent=window)
    window.dialog_manager._open_3d_edit_dialog(dialog)
    dialog.ff_combo.setCurrentText("UFF")
    dialog.apply_optimization()
    worker = dialog._opt_thread
    retry_close = MagicMock()
    try:
        qtbot.waitUntil(entered.is_set, timeout=5000)
        assert worker.parent() is window
        if action == "delete_on_close":
            dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
            dialog.close()
            qtbot.waitUntil(lambda: not isValid(dialog), timeout=1000)
        elif action == "undo":
            window.edit_actions_manager.undo()
        elif action == "application_close":
            monkeypatch.setattr(window, "close", retry_close)
            assert not window.ui_manager.handle_close_event(QCloseEvent())
            retry_close.assert_not_called()
        else:
            dialog.close()
        assert worker.isRunning()
        assert worker in window.edit_3d_manager._optimization_threads
        QTimer.singleShot(0, pulse.set)
        qtbot.waitUntil(pulse.is_set, timeout=500)
    finally:
        release.set()
        qtbot.waitUntil(
            lambda: not window.edit_3d_manager._optimization_threads, timeout=5000
        )
    if action == "undo":
        np.testing.assert_allclose(
            window.current_mol.GetConformer().GetPositions(), original
        )
    else:
        np.testing.assert_array_equal(mol.GetConformer().GetPositions(), original)
        assert not window.state_manager.has_unsaved_changes
    if action == "application_close":
        qtbot.waitUntil(lambda: retry_close.call_count == 1, timeout=1000)


def open_tool(window, name, atoms=()):
    """Open a 3D edit dialog as the menu does and pick *atoms*."""
    getattr(window.dialog_manager, f"open_{name}_dialog")()
    dialog = window.edit_3d_manager.active_3d_dialogs[-1]
    for idx in atoms:
        dialog.on_atom_picked(idx)
    return dialog


def drag_slider(slider, *values):
    """One slider gesture: press, move through *values*, release."""
    slider.setSliderDown(True)
    for value in values:
        slider.setSliderPosition(value)
    slider.setSliderDown(False)


def positions_of(window):
    return window.current_mol.GetConformer().GetPositions().copy()


@pytest.mark.parametrize("typed", ["180", "-120", "200"])
def test_angle_dialog_applied_angle_is_not_called_unchanged(window, monkeypatch, typed):
    """The measured angle is always positive; the request may be signed."""
    install_molecule(window, monkeypatch)
    dialog = open_tool(window, "angle", (0, 1, 2))
    window.statusBar().clearMessage()
    dialog.angle_input.setText(typed)
    dialog.apply_button.click()
    assert window.statusBar().currentMessage() == ""


@pytest.mark.parametrize("preselected", [False, True])
def test_angle_dialog_keeps_the_side_of_a_negative_angle(
    window, monkeypatch, preselected
):
    """Apply after the slider, or one more degree, must not mirror the arm."""
    install_molecule(window, monkeypatch)
    if preselected:
        window.edit_3d_manager.selected_atoms_for_measurement = [0, 1, 2]
        window.edit_3d_manager.measurement_mode = True
        dialog = open_tool(window, "angle")
        assert dialog.atom3_idx == 2
    else:
        dialog = open_tool(window, "angle", (0, 1, 2))
    drag_slider(dialog.angle_slider, -100)
    dialog._refresh_geometry_display()
    assert dialog.angle_input.text() == "-100.00"
    before = positions_of(window)
    dialog.apply_button.click()
    np.testing.assert_allclose(positions_of(window), before, atol=1e-6)
    drag_slider(dialog.angle_slider, -101)
    assert np.linalg.norm(positions_of(window)[2] - before[2]) < 0.1
    # The side survives a new baseline too.
    dialog.rotate_atom_radio.setChecked(True)
    before = positions_of(window)
    drag_slider(dialog.angle_slider, -102)
    assert np.linalg.norm(positions_of(window)[2] - before[2]) < 0.1


def test_angle_dialog_both_arms_turn_steadily_through_all_angles(window, monkeypatch):
    """No jump where the first arm passes the start direction of the second."""
    from moleditpy.core.mol_geometry import calc_angle_deg

    install_molecule(window, monkeypatch)
    dialog = open_tool(window, "angle", (0, 1, 2))
    dialog.both_groups_radio.setChecked(True)
    previous = None
    for angle in range(110, -141, -10):
        dialog.apply_geometry_update(float(angle))
        now = positions_of(window)
        achieved = calc_angle_deg(now[0], now[1], now[2])
        assert achieved == pytest.approx(abs(angle), abs=1e-4)
        if previous is not None:
            assert np.linalg.norm(now[[0, 2]] - previous[[0, 2]], axis=1).max() < 0.2
        previous = now


@pytest.mark.parametrize("third_x, target", [(2.0, 10), (2.0, -10), (-1.5, 170)])
def test_both_arms_open_from_a_straight_start(window, monkeypatch, third_x, target):
    """Arms on top of each other must not turn the same way round."""
    from moleditpy.core.mol_geometry import calc_angle_deg

    mol = install_molecule(window, monkeypatch)
    for idx, x in enumerate([1.0, 0.0, third_x]):
        mol.GetConformer().SetAtomPosition(idx, (x, 0.0, 0.0))
    dialog = open_tool(window, "angle", (0, 1, 2))
    dialog.both_groups_radio.setChecked(True)
    dialog.apply_geometry_update(float(target))
    now = positions_of(window)
    assert calc_angle_deg(now[0], now[1], now[2]) == pytest.approx(
        abs(target), abs=1e-4
    )


@pytest.mark.parametrize("tool, count", [("angle", 3), ("dihedral", 4)])
@pytest.mark.parametrize("end", [180, -180])
def test_apply_after_a_slider_end_turns_nothing(window, monkeypatch, tool, count, end):
    """The box shows the sign of the slider end, and Apply must keep it."""
    mol = install_molecule(window, monkeypatch)
    # Flat and exactly cis, so that both ways round to 180 are equally long.
    for idx, pos in enumerate([(-1, 1, 0), (0, 0, 0), (1.5, 0, 0), (2.5, 1, 0)]):
        mol.GetConformer().SetAtomPosition(idx, tuple(map(float, pos)))
    dialog = open_tool(window, tool, range(count))
    dialog.both_groups_radio.setChecked(True)
    drag_slider(getattr(dialog, f"{tool}_slider"), 90 if end > 0 else -90, end)
    dialog._refresh_geometry_display()
    before = positions_of(window)
    dialog.apply_button.click()
    np.testing.assert_allclose(positions_of(window), before, atol=1e-3)
    # The same from a new baseline.
    dialog.rotate_atom_radio.setChecked(True)
    dialog.both_groups_radio.setChecked(True)
    dialog.apply_button.click()
    np.testing.assert_allclose(positions_of(window), before, atol=1e-3)


@pytest.mark.parametrize("tool, count", [("angle", 3), ("dihedral", 4)])
def test_typed_180_stays_180(window, monkeypatch, tool, count):
    install_molecule(window, monkeypatch)
    dialog = open_tool(window, tool, range(count))
    box = getattr(dialog, f"{tool}_input")
    box.setText("180")
    assert getattr(dialog, f"{tool}_slider").value() == 180
    dialog.apply_button.click()
    assert box.text() == "180.00"


@pytest.mark.parametrize(
    "tool, atoms, box, first, second",
    [
        ("angle", (0, 1, 2), "angle_input", "125", "126"),
        ("dihedral", (0, 1, 2, 3), "dihedral_input", "60", "62"),
    ],
)
def test_changing_the_movement_option_keeps_the_last_edit(
    window, monkeypatch, tool, atoms, box, first, second
):
    """ "Atom only" after "connected group" moves that one atom, nothing back."""
    install_molecule(window, monkeypatch)
    dialog = open_tool(window, tool, atoms)
    getattr(dialog, box).setText(first)
    dialog.apply_button.click()
    before = positions_of(window)
    getattr(dialog, box).setText(second)
    dialog.rotate_atom_radio.setChecked(True)
    assert getattr(dialog, box).text() == second  # the typed value survives
    dialog.apply_button.click()
    moved = np.linalg.norm(positions_of(window) - before, axis=1) > 1e-6
    assert np.flatnonzero(moved).tolist() == [atoms[-1]]


@pytest.mark.parametrize(
    "tool, atoms, slider, values",
    [
        ("bond_length", (0, 1), "distance_slider", (170, 180)),
        ("angle", (0, 1, 2), "angle_slider", (120, 130)),
        ("dihedral", (0, 1, 2, 3), "dihedral_slider", (90, 100)),
    ],
)
def test_slider_gesture_is_one_undo_step(
    window, monkeypatch, tool, atoms, slider, values
):
    """Known to Undo and to the unsaved-changes question with the dialog open."""
    install_molecule(window, monkeypatch)
    start = positions_of(window)
    dialog = open_tool(window, tool, atoms)

    drag_slider(getattr(dialog, slider), *values)

    assert len(window.edit_actions_manager.undo_stack) == 2
    assert window.state_manager.has_unsaved_changes
    first = positions_of(window)
    getattr(dialog, slider).setValue(values[0])  # a click on the slider rail
    assert len(window.edit_actions_manager.undo_stack) == 3
    dialog.close()
    assert len(window.edit_actions_manager.undo_stack) == 3

    window.edit_actions_manager.undo()
    np.testing.assert_allclose(positions_of(window), first, atol=1e-6)
    window.edit_actions_manager.undo()
    np.testing.assert_allclose(positions_of(window), start, atol=1e-6)
    window.edit_actions_manager.redo()
    np.testing.assert_allclose(positions_of(window), first, atol=1e-6)


def test_changing_the_option_of_bond_length_keeps_the_last_edit(window, monkeypatch):
    install_molecule(window, monkeypatch)
    dialog = open_tool(window, "bond_length", (0, 1))
    dialog.distance_slider.setValue(180)
    before = positions_of(window)
    dialog.atom1_fix_radio.setChecked(True)
    dialog.distance_slider.setValue(190)
    moved = np.linalg.norm(positions_of(window) - before, axis=1) > 1e-6
    assert np.flatnonzero(moved).tolist() == [1]
    dialog.reject()


def test_a_held_arrow_key_is_one_undo_step(window, monkeypatch):
    """100 steps pushed all older work out of the undo history."""
    install_molecule(window, monkeypatch)
    start = positions_of(window)
    dialog = open_tool(window, "angle", (0, 1, 2))
    stack = window.edit_actions_manager.undo_stack
    slider = dialog.angle_slider
    begin = slider.value()
    for _ in range(5):
        QTest.keyClick(slider, Qt.Key.Key_Right)
    assert slider.value() == begin + 5
    assert len(stack) == 2
    held = positions_of(window)
    QTest.qWait(550)
    QTest.keyClick(slider, Qt.Key.Key_Right)
    assert len(stack) == 3
    window.edit_actions_manager.undo()
    np.testing.assert_allclose(positions_of(window), held, atol=1e-6)
    window.edit_actions_manager.undo()
    np.testing.assert_allclose(positions_of(window), start, atol=1e-6)


def test_steps_that_end_where_they_began_leave_the_history_alone(window, monkeypatch):
    install_molecule(window, monkeypatch)
    first = open_tool(window, "bond_length", (0, 1))
    first.distance_input.setText("1.9")
    first.apply_button.click()
    dialog = open_tool(window, "dihedral", (0, 1, 2, 3))
    stack = window.edit_actions_manager.undo_stack
    before = list(stack)
    for step in (1, -1, 1, -1):
        slider = dialog.dihedral_slider
        slider.setValue(slider.value() + step)
    assert stack[: len(before)] == before
    assert len(stack) <= len(before) + 1


def test_the_other_open_dialogs_follow_an_edit(window, labels_in_3d):
    labels_in_3d()
    length = open_tool(window, "bond_length", (0, 1))
    translation = open_tool(window, "translation", (1,))
    translation.dx_input.setText("0.5")
    translation.apply_translation()
    real = np.linalg.norm(np.subtract(*positions_of(window)[:2]))
    assert float(length.distance_input.text()) == pytest.approx(real, abs=0.001)
    translation.reject()
    length.reject()


def test_align_to_plane_is_an_undo_step_at_once(window, monkeypatch):
    install_molecule(window, monkeypatch)
    window.dialog_manager.open_align_plane_dialog("xy")
    dialog = window.edit_3d_manager.active_3d_dialogs[-1]
    for idx in (0, 1, 2):
        dialog.on_atom_picked(idx)
    dialog.apply_PlaneAlign()
    assert len(window.edit_actions_manager.undo_stack) == 2
    assert window.state_manager.has_unsaved_changes


def test_constraint_list_is_written_to_the_document_at_each_change(window, monkeypatch):
    """Saving, New and Undo see the constraints while the dialog is open."""
    install_molecule(window, monkeypatch)
    dialog = open_tool(window, "constrained_optimization", (0, 1))
    manager = window.edit_3d_manager
    history = window.edit_actions_manager.undo_stack

    dialog.add_constraint()
    assert manager.constraints_3d[0][:2] == ["Distance", [0, 1]]
    assert window.state_manager.has_unsaved_changes
    assert len(history) == 2
    saved = window.state_manager.create_json_data()
    assert len(saved["3d_structure"]["constraints_3d"]) == 1

    dialog.constraint_table.item(0, 2).setText("1.700")
    assert manager.constraints_3d[0][2] == pytest.approx(1.7)
    assert len(history) == 3

    dialog.constraint_table.selectRow(0)
    dialog.remove_constraint()
    assert manager.constraints_3d == []
    for idx in (0, 1, 2):
        dialog.on_atom_picked(idx)
    dialog.add_constraint()
    dialog.remove_all_constraints()
    assert manager.constraints_3d == []
    assert len(history) == 6
    dialog.close()
    assert len(history) == 6

    window.edit_actions_manager.undo()
    assert [c[0] for c in manager.constraints_3d] == ["Angle"]


def test_constrained_optimization_opens_only_once(window, monkeypatch):
    """A second dialog would write its older copy of the constraints back."""
    install_molecule(window, monkeypatch)
    first = open_tool(window, "constrained_optimization", (0, 1))
    first.add_constraint()
    angle = open_tool(window, "angle")
    again = open_tool(window, "constrained_optimization")
    assert again is first
    assert window.edit_3d_manager.active_3d_dialogs == [angle, first]
    assert newest_picking_dialog(window) is first
    first.close()
    assert open_tool(window, "constrained_optimization") is not first


def test_only_the_newest_edit_dialog_takes_picks_and_drags(window, monkeypatch):
    """Clicks and drags in the 3D view never act in a dialog below the newest."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent
    from moleditpy.ui.custom_interactor_style import CustomInteractorStyle

    for module in ("dialog_3d_picking_mixin", "move_group_dialog"):
        monkeypatch.setattr(
            f"moleditpy.ui.{module}.pick_atom_index_from_screen", lambda *a, **k: 1
        )
    install_molecule(window, monkeypatch)
    interactor = window.view_3d_manager.plotter.interactor
    monkeypatch.setattr(interactor, "GetEventPosition", lambda: (5, 5), raising=False)
    style = CustomInteractorStyle(window)
    press = QMouseEvent(
        QEvent.Type.MouseButtonPress,
        QPointF(5, 5),
        QPointF(5, 5),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )

    bond = open_tool(window, "bond_length")
    group = open_tool(window, "move_group", (0,))
    assert bond.eventFilter(interactor, press) is False
    assert group.eventFilter(interactor, press) is False  # left to the style
    assert style._find_move_dialog() is group

    atoms = open_tool(window, "move_selected_atoms", (2,))
    assert style._find_move_dialog() is atoms
    atoms.close()
    assert style._find_move_dialog() is group

    angle = open_tool(window, "angle")
    assert style._find_move_dialog() is None
    group.clear_selection()
    assert group.eventFilter(interactor, press) is False
    assert angle.eventFilter(interactor, press) is True
    angle.close()
    group.close()
    assert bond.eventFilter(interactor, press) is True


def test_no_atom_numbers_in_an_empty_3d_view(window, monkeypatch):
    """The coordinates go with the molecule, so nothing is left to label."""
    install_molecule(window, monkeypatch)
    window.edit_actions_manager.clear_all(skip_check=True)
    assert window.view_3d_manager.atom_positions_3d is None
    window.view_3d_manager.plotter.add_point_labels.reset_mock()
    window.view_3d_manager.atom_info_display_mode = "rdkit_index"
    window.view_3d_manager.show_all_atom_info()
    window.view_3d_manager.plotter.add_point_labels.assert_not_called()


@pytest.mark.parametrize(
    "dialog_class,atoms,field",
    [
        (BondLengthDialog, [0, 1], "distance_input"),
        (AngleDialog, [0, 1, 2], "angle_input"),
        (DihedralDialog, [0, 1, 2, 3], "dihedral_input"),
        (ConstrainedOptimizationDialog, None, "force_const_input"),
    ],
)
def test_typing_after_a_click_replaces_the_value(window, dialog_class, atoms, field):
    """A click into "1.515" and 1.7 made 1.5151.7."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCCC"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    window.view_3d_manager.current_mol = mol
    picked = [atoms] if atoms else []
    dialog = dialog_class(mol, window, *picked, parent=window)
    dialog.show()
    try:
        line_edit = getattr(dialog, field)
        assert line_edit.text()
        QTest.mouseClick(line_edit, Qt.MouseButton.LeftButton)
        QTest.keyClicks(line_edit, "1.7")
        assert line_edit.text() == "1.7"
    finally:
        dialog.reject()


def optimize_3d(window, run_id=7, plugin=False):
    """Let Optimize 3D move every atom, by a worker or by a plugin."""
    mol = window.current_mol
    optimized = Chem.Mol(mol)
    AllChem.EmbedMolecule(optimized, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(optimized)
    compute = window.compute_manager
    if plugin:
        entry = {
            "label": "Test",
            "callback": lambda m: compute._take_coordinates(m, optimized) or True,
        }
        assert compute._run_plugin_optimization("TEST", entry)
    else:
        compute.active_worker_ids.add(run_id)
        compute._optimized_from[run_id] = (mol, positions_of(window))
        compute.on_calculation_finished((run_id, optimized))
    assert window.current_mol is mol
    np.testing.assert_allclose(
        positions_of(window), optimized.GetConformer().GetPositions()
    )


@pytest.fixture
def labels_in_3d(window, monkeypatch):
    """Positions of the labels in the 3D view, which a redraw takes away."""
    shown = {}

    def add(points, texts, **_kwargs):
        actor = object()
        shown[actor] = [(text, *np.round(p, 3)) for p, text in zip(points, texts)]
        return actor

    def draw(mol):
        shown.clear()
        window.set_3d_atom_positions(mol.GetConformer().GetPositions())

    plotter = window.view_3d_manager.plotter
    monkeypatch.setattr(plotter, "add_point_labels", add, raising=False)
    monkeypatch.setattr(
        plotter, "remove_actor", lambda a, **_k: shown.pop(a, None), raising=False
    )

    def install(smiles="CCCO"):
        mol = install_molecule(window, monkeypatch, smiles)
        monkeypatch.setattr(window.view_3d_manager, "draw_molecule_3d", draw)
        return mol

    install.shown = lambda: sorted(entry for actor in shown.values() for entry in actor)
    return install


def expected_labels(window, *labels):
    positions = positions_of(window)
    return sorted((text, *np.round(positions[idx], 3)) for text, idx in labels)


@pytest.mark.parametrize("plugin", [False, True])
@pytest.mark.parametrize(
    "tool, atoms, field, typed, value",
    [
        ("bond_length", (0, 1), "distance", "2.2", rdMolTransforms.GetBondLength),
        ("angle", (0, 1, 2), "angle", "-100", rdMolTransforms.GetAngleDeg),
        ("dihedral", (0, 1, 2, 3), "dihedral", "20", rdMolTransforms.GetDihedralDeg),
    ],
)
def test_value_dialog_follows_optimize_3d(
    window, labels_in_3d, tool, atoms, field, typed, value, plugin
):
    """It shows the optimized value, and Apply does not undo the optimization."""
    labels_in_3d()
    dialog = open_tool(window, tool, atoms)
    box, slider = getattr(dialog, f"{field}_input"), getattr(dialog, f"{field}_slider")
    box.setText(typed)
    dialog.apply_changes()
    box.setText("55")

    optimize_3d(window, plugin=plugin)

    assert dialog.isVisible()
    optimized = positions_of(window)
    real = value(window.current_mol.GetConformer(), *atoms)
    assert float(box.text()) == pytest.approx(real, abs=0.006)
    assert f"{real:.2f}" in getattr(dialog, f"{field}_label").text()
    scale = 100 if tool == "bond_length" else 1
    assert slider.value() == pytest.approx(real * scale, abs=1)
    assert labels_in_3d.shown() == expected_labels(
        window, *((str(i), idx) for i, idx in enumerate(atoms, 1))
    )
    dialog.apply_changes()
    np.testing.assert_allclose(positions_of(window), optimized, atol=0.02)
    dialog.reject()


def test_translation_dialog_targets_the_optimized_position(window, labels_in_3d):
    labels_in_3d()
    dialog = open_tool(window, "translation", (1,))
    optimize_3d(window)
    x, y, z = positions_of(window)[1]
    assert float(dialog.abs_x_input.text()) == pytest.approx(x, abs=1e-3)
    assert float(dialog.abs_z_input.text()) == pytest.approx(z, abs=1e-3)
    assert f"{y:.3f}" in dialog.abs_selection_label.text()
    assert labels_in_3d.shown() == expected_labels(window, ("1", 1))
    dialog.reject()


def test_the_refresh_after_an_edit_leaves_the_number_being_typed(
    window, labels_in_3d, monkeypatch
):
    """The rest of the typing became the whole number: 5 instead of 95."""
    labels_in_3d()
    dialog = open_tool(window, "angle", (0, 1, 2))
    dialog.angle_input.setFocus()
    monkeypatch.setattr(dialog.angle_input, "hasFocus", lambda: True)
    dialog.angle_input.selectAll()
    QTest.keyClicks(dialog.angle_input, "110")
    QTest.keyClick(dialog.angle_input, Qt.Key.Key_Return)
    QTest.keyClicks(dialog.angle_input, "9")
    QTest.qWait(300)  # the refresh comes 200 ms after the edit
    assert "110.00" in dialog.angle_label.text()
    QTest.keyClicks(dialog.angle_input, "5")
    assert dialog.angle_input.text() == "95"
    QTest.keyClick(dialog.angle_input, Qt.Key.Key_Return)
    angle = rdMolTransforms.GetAngleDeg(window.current_mol.GetConformer(), 0, 1, 2)
    assert angle == pytest.approx(95, abs=0.01)
    QTest.qWait(300)
    assert "95.00" in dialog.angle_label.text()
    assert not dialog.angle_input.isModified()
    dialog.reject()


def test_optimize_3d_leaves_what_is_being_typed(window, labels_in_3d):
    labels_in_3d()
    dialog = open_tool(window, "bond_length", (0, 1))
    box = dialog.distance_input
    box.setFocus()
    box.selectAll()
    QTest.keyClicks(box, "1.")
    optimize_3d(window)
    QTest.keyClicks(box, "6")
    assert box.text() == "1.6"
    real = rdMolTransforms.GetBondLength(window.current_mol.GetConformer(), 0, 1)
    assert f"{real:.2f}" in dialog.distance_label.text()
    dialog.reject()


def test_optimize_3d_leaves_a_typed_target_of_translation(window, labels_in_3d):
    labels_in_3d()
    dialog = open_tool(window, "translation", (1,))
    boxes = (dialog.abs_x_input, dialog.abs_y_input, dialog.abs_z_input)
    for box, number in zip(boxes, "001"):
        box.setFocus()
        box.selectAll()
        QTest.keyClicks(box, number)
    optimize_3d(window)
    assert [box.text() for box in boxes] == ["0", "0", "1"]
    dialog.reject()


def test_optimize_3d_updates_the_targets_that_were_not_typed(window, labels_in_3d):
    """Apply moved the atom back in y and z when only x had been typed."""
    labels_in_3d()
    dialog = open_tool(window, "translation", (1,))
    dialog.abs_x_input.setFocus()
    dialog.abs_x_input.selectAll()
    QTest.keyClicks(dialog.abs_x_input, "7")
    optimize_3d(window)
    _x, y, z = positions_of(window)[1]
    assert dialog.abs_x_input.text() == "7"
    assert float(dialog.abs_y_input.text()) == pytest.approx(y, abs=1e-3)
    assert float(dialog.abs_z_input.text()) == pytest.approx(z, abs=1e-3)
    dialog.reject()


def test_translation_survives_a_plugin_that_puts_in_a_smaller_molecule(
    window, labels_in_3d
):
    labels_in_3d()
    dialog = open_tool(window, "translation", (3,))
    window.view_3d_manager.current_mol = Chem.MolFromSmiles("C")
    dialog.refresh_after_move()
    dialog.reject()


@pytest.mark.parametrize("tool", ["planarize", "align_plane", "alignment"])
def test_selection_labels_come_back_after_optimize_3d(window, labels_in_3d, tool):
    labels_in_3d()
    if tool == "align_plane":
        window.dialog_manager.open_align_plane_dialog("xy")
    elif tool == "alignment":
        window.dialog_manager.open_alignment_dialog("x")
    else:
        window.dialog_manager.open_planarize_dialog()
    dialog = window.edit_3d_manager.active_3d_dialogs[-1]
    dialog.on_atom_picked(0)
    dialog.on_atom_picked(3)
    before = [text for text, *_position in labels_in_3d.shown()]
    assert len(before) == 2
    optimize_3d(window)
    assert labels_in_3d.shown() == expected_labels(window, *zip(before, (0, 3)))
    dialog.reject()


def test_move_group_highlight_comes_back_after_optimize_3d(
    window, labels_in_3d, monkeypatch
):
    labels_in_3d()
    dialog = open_tool(window, "move_group", (0,))
    dialog.x_trans_input.setText("1.5")
    highlights = []
    monkeypatch.setattr(
        window.view_3d_manager.plotter,
        "add_mesh",
        lambda *_a, **kwargs: highlights.append(kwargs.get("name")),
        raising=False,
    )
    optimize_3d(window)
    assert dialog.HIGHLIGHT_ACTOR in highlights
    assert dialog.x_trans_input.text() == "1.5"  # a shift, not a position
    dialog.reject()


def test_constrained_optimization_labels_come_back_after_optimize_3d(
    window, labels_in_3d
):
    labels_in_3d()
    dialog = open_tool(window, "constrained_optimization", (0, 1))
    dialog.add_constraint()
    dialog.constraint_table.selectRow(0)
    dialog.on_atom_picked(2)
    optimize_3d(window)
    assert labels_in_3d.shown() == expected_labels(
        window, ("A1", 0), ("A2", 1), ("A1", 2)
    )
    dialog.reject()


def test_other_dialogs_follow_a_constrained_optimization(window, labels_in_3d):
    labels_in_3d()
    length = open_tool(window, "bond_length", (0, 1))
    length.distance_input.setText("2.2")
    length.apply_changes()
    dialog = open_tool(window, "constrained_optimization")
    dialog._on_optimization_finished("MMFF94s", _optimized_conformer(window))
    real = np.linalg.norm(np.subtract(*positions_of(window)[:2]))
    assert real < 1.7
    assert float(length.distance_input.text()) == pytest.approx(real, abs=0.001)
    dialog.reject()
    length.reject()


def _optimized_conformer(window):
    optimized = Chem.Mol(window.current_mol)
    AllChem.MMFFOptimizeMolecule(optimized)
    return optimized.GetConformer()


def test_failed_plugin_that_replaced_the_molecule_is_not_drawn_over(
    window, monkeypatch
):
    mol = install_molecule(window, monkeypatch)
    other = Chem.Mol(mol)

    def swap(given):
        given.GetConformer().SetAtomPosition(0, (9.0, 9.0, 9.0))
        window.set_current_molecule(other)
        window.view_3d_manager.draw_molecule_3d(other)
        return False

    entry = {"label": "Test", "callback": swap}
    assert not window.compute_manager._run_plugin_optimization("TEST", entry)
    assert window.current_mol is other
    assert window.view_3d_manager.draw_molecule_3d.call_args[0][0] is other


def test_refused_negative_angle_in_a_ring_keeps_the_sign(window, monkeypatch):
    """Applying again what the box shows then restores the ring."""
    install_molecule(window, monkeypatch, "C1CCCCC1")
    start = positions_of(window)
    dialog = open_tool(window, "angle", (0, 1, 2))
    shown = float(dialog.angle_input.text())
    dialog.angle_input.setText("-60")
    dialog.apply_changes()
    dialog.update_display()
    assert float(dialog.angle_input.text()) == pytest.approx(shown, abs=0.01)
    dialog.apply_changes()
    np.testing.assert_allclose(positions_of(window), start, atol=0.02)
    dialog.reject()

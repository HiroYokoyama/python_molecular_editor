# -*- coding: utf-8 -*-
"""Sections 2 and 3 of tests/MANUAL_CHECKLIST.md: layout and 2D editing."""

import math

import pytest
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import QMessageBox

from gui_driver import RIGHT

pytestmark = pytest.mark.full_gui

CTRL = Qt.KeyboardModifier.ControlModifier


def _double_bond(gui):
    return next(key for key, bond in gui.data.bonds.items() if bond["order"] == 2)


# --- 2. Interface layout ---------------------------------------------------


def test_splitter_is_moved_by_dragging(gui):
    splitter = gui.window.init_manager.splitter
    before = splitter.sizes()
    handle = splitter.handle(1)
    grip = QPointF(handle.rect().center())

    gui.drag(handle, grip, grip + QPointF(60, 0))

    assert splitter.sizes()[0] > before[0] + 30


@pytest.mark.parametrize(
    "entry, shortcut, share",
    [
        ("Equal Panels (50:50)", "Ctrl+1", 50),
        ("2D Focus (70:30)", "Ctrl+2", 70),
        ("3D Focus (30:70)", "Ctrl+3", 30),
    ],
)
def test_layout_presets(gui, entry, shortcut, share):
    gui.menu("View", "Panel Layout", entry, shortcut=shortcut)

    left, right = gui.window.init_manager.splitter.sizes()
    assert 100 * left / (left + right) == pytest.approx(share, abs=4)


# --- 3. Basic drawing ------------------------------------------------------


def test_atoms_are_placed_by_button_and_by_key(gui):
    gui.tool("atom_N")
    gui.click(gui.canvas, gui.spot(-100, 0))
    gui.hover(gui.canvas, gui.spot(100, 60))
    gui.key(Qt.Key.Key_O)
    gui.click(gui.canvas, gui.spot(100, 60))

    assert gui.symbols() == ["N", "O"]


def test_dragging_joins_atoms_and_sprouts_new_ones(gui):
    gui.tool("atom_N")
    gui.click(gui.canvas, gui.spot(-80, 0))
    gui.tool("atom_O")
    gui.click(gui.canvas, gui.spot(40, 0))
    nitrogen, oxygen = gui.data.atoms
    gui.tool("bond_1_0")

    gui.drag(gui.canvas, gui.at_atom(nitrogen), gui.at_atom(oxygen))
    assert len(gui.data.atoms) == 2
    assert gui.bond(nitrogen, oxygen)["order"] == 1

    start = gui.at_atom(oxygen)
    gui.drag(gui.canvas, start, start + QPointF(90, -40))
    assert gui.symbols() == ["N", "O", "C"]
    assert gui.smiles_2d() == "CON"


def test_bond_tools_change_the_order_of_a_bond(gui):
    gui.import_smiles("CC")
    a, b = gui.data.atoms

    orders = []
    for mode in ("bond_2_0", "bond_3_0", "bond_1_0"):
        gui.tool(mode)
        gui.click(gui.canvas, gui.at_bond((a, b)))
        orders.append(gui.bond(a, b)["order"])

    assert orders == [2, 3, 1]


def test_element_is_changed_by_click_and_by_hover_key(gui):
    gui.import_smiles("CC")
    first, second = gui.data.atoms
    gui.tool("atom_N")
    gui.click_atom(first)
    gui.tool("select")
    gui.hover(gui.canvas, gui.at_atom(second))
    gui.key(Qt.Key.Key_O)

    assert gui.symbols() == ["N", "O"]


# --- 3. Properties and stereochemistry -------------------------------------


@pytest.mark.parametrize("mode, step", [("charge_plus", 1), ("charge_minus", -1)])
def test_charge_buttons_and_reset(gui, mode, step):
    gui.import_smiles("CC")
    atom = next(iter(gui.data.atoms))
    gui.tool(mode)

    gui.click_atom(atom)
    gui.click_atom(atom)
    assert gui.data.atoms[atom]["charge"] == 2 * step

    gui.click_atom(atom, RIGHT)
    assert gui.data.atoms[atom]["charge"] == 0


def test_radical_button_cycles(gui):
    gui.import_smiles("CC")
    atom = next(iter(gui.data.atoms))
    gui.tool("radical")

    seen = []
    for _ in range(3):
        gui.click_atom(atom)
        seen.append(gui.data.atoms[atom]["radical"])

    assert seen == [1, 2, 0]


@pytest.mark.parametrize("mode, stereo", [("bond_1_1", 1), ("bond_1_2", 2)])
def test_wedge_and_dash(gui, mode, stereo):
    gui.import_smiles("CC(N)O")
    _methyl, center, nitrogen, _oxygen = gui.data.atoms
    gui.tool(mode)

    gui.click(gui.canvas, gui.at_bond((center, nitrogen)))

    assert gui.bond(center, nitrogen)["stereo"] == stereo


def test_dative_bond_keeps_ammonia_and_reverses(gui):
    gui.tool("atom_N")
    gui.click(gui.canvas, gui.spot(-80, 0))
    gui.window.ui_manager.set_mode("atom_Pt")
    gui.click(gui.canvas, gui.spot(60, 0))
    nitrogen, platinum = gui.data.atoms
    gui.tool("bond_dative")

    gui.drag(gui.canvas, gui.at_atom(nitrogen), gui.at_atom(platinum))
    assert list(gui.data.bonds) == [(nitrogen, platinum)]
    assert gui.data.bonds[(nitrogen, platinum)]["dative"] is True
    gui.window.edit_actions_manager.update_implicit_hydrogens()
    gui.qtbot.waitUntil(
        lambda: gui.scene.atom_items[nitrogen].implicit_h_count == 3, timeout=10000
    )

    gui.click(gui.canvas, gui.at_bond((nitrogen, platinum)))
    assert list(gui.data.bonds) == [(platinum, nitrogen)]


def test_ez_button_cycles(gui):
    gui.import_smiles("CC=CC")
    key = _double_bond(gui)
    gui.tool("bond_2_5")

    seen = []
    for _ in range(3):
        gui.click(gui.canvas, gui.at_bond(key))
        seen.append(gui.data.bonds[key]["stereo"])

    assert seen == [3, 4, 0]


# --- 3. Editing tools ------------------------------------------------------


def _selected_atoms(gui):
    return {
        atom_id for atom_id, item in gui.scene.atom_items.items() if item.isSelected()
    }


def _select_by_rectangle(gui):
    points = [gui.at_atom(i) for i in gui.data.atoms]
    xs, ys = [p.x() for p in points], [p.y() for p in points]
    gui.drag(
        gui.canvas,
        QPointF(min(xs) - 40, min(ys) - 40),
        QPointF(max(xs) + 40, max(ys) + 40),
    )


def test_selection_by_click_ctrl_click_and_rectangle(gui):
    gui.import_smiles("CCCO")
    first, _second, third, _fourth = gui.data.atoms
    gui.tool("select")

    gui.click_atom(first)
    assert _selected_atoms(gui) == {first}
    gui.click_atom(third, modifiers=CTRL)
    assert _selected_atoms(gui) == {first, third}
    gui.click(gui.canvas, gui.spot(0, 200))
    assert _selected_atoms(gui) == set()
    _select_by_rectangle(gui)
    assert _selected_atoms(gui) == set(gui.data.atoms)


def test_copy_and_paste(gui):
    gui.import_smiles("CCCO")
    gui.tool("select")
    _select_by_rectangle(gui)

    gui.menu("Edit", "Copy", shortcut="Ctrl+C")
    gui.hover(gui.canvas, gui.spot(0, 180))
    gui.menu("Edit", "Paste", shortcut="Ctrl+V")

    assert gui.smiles_2d() == "CCCO.CCCO"


@pytest.mark.parametrize("key", [Qt.Key.Key_Delete, Qt.Key.Key_Backspace])
def test_selected_atom_is_deleted_by_key(gui, key):
    gui.import_smiles("CCCO")
    oxygen = list(gui.data.atoms)[3]
    gui.tool("select")
    gui.click_atom(oxygen)
    gui.hover(gui.canvas, gui.spot(0, -200))

    gui.key(key)

    assert gui.symbols() == ["C", "C", "C"]


def test_right_click_deletes_an_atom(gui):
    gui.import_smiles("CCCO")
    gui.tool("select")

    gui.click_atom(list(gui.data.atoms)[3], RIGHT)

    assert gui.symbols() == ["C", "C", "C"]


def test_undo_and_redo_walk_through_a_drawing(gui):
    def state():
        return (
            sorted(gui.symbols()),
            sorted((b["order"], b["stereo"]) for b in gui.data.bonds.values()),
            sorted(a.get("charge", 0) for a in gui.data.atoms.values()),
        )

    def atom(n):
        return list(gui.data.atoms)[n]

    def draw_atom():
        gui.tool("atom_C")
        gui.click(gui.canvas, gui.spot(-60, 0))

    def sprout():
        gui.tool("bond_1_0")
        gui.drag(gui.canvas, gui.at_atom(atom(0)), gui.spot(20, 30))

    def make_double():
        gui.tool("bond_2_0")
        gui.click(gui.canvas, gui.at_bond(next(iter(gui.data.bonds))))

    def make_nitrogen():
        gui.tool("atom_N")
        gui.click_atom(atom(1))

    def charge():
        gui.tool("charge_plus")
        gui.click_atom(atom(1))

    # Ctrl+Y on Windows, Ctrl+Shift+Z elsewhere
    redo_keys = QKeySequence.StandardKey.Redo
    states = [state()]
    for step in (
        draw_atom,
        sprout,
        make_double,
        make_nitrogen,
        charge,
        lambda: gui.menu("Edit", "Add Hydrogens"),
    ):
        step()
        states.append(state())
        assert states[-1] != states[-2]

    for expected in reversed(states[:-1]):
        gui.menu("Edit", "Undo", shortcut="Ctrl+Z")
        assert state() == expected
    for expected in states[1:]:
        gui.menu("Edit", "Redo", shortcut=redo_keys)
        assert state() == expected


def test_clean_up_2d_restores_equal_bond_lengths(gui):
    gui.import_smiles("O=C(O)c1ccccc1")
    gui.tool("select")
    start = gui.at_atom(next(iter(gui.data.atoms)))
    gui.drag(gui.canvas, start, start + QPointF(60, 50))

    def lengths():
        atoms = gui.data.atoms
        return [math.dist(atoms[a]["pos"], atoms[b]["pos"]) for a, b in gui.data.bonds]

    assert max(lengths()) - min(lengths()) > 5

    gui.press(gui.window, "Clean Up 2D")

    gui.qtbot.waitUntil(lambda: max(lengths()) - min(lengths()) < 2, timeout=10000)
    assert gui.smiles_2d() == "O=C(O)c1ccccc1"


def test_hydrogens_are_added_and_removed(gui):
    gui.import_smiles("CCO")

    gui.menu("Edit", "Add Hydrogens")
    assert gui.symbols().count("H") == 6
    gui.menu("Edit", "Remove Hydrogens")
    assert gui.symbols() == ["C", "C", "O"]


def test_clear_all_empties_the_canvas(gui, monkeypatch):
    gui.import_smiles("CCO")
    monkeypatch.setattr(
        QMessageBox,
        "question",
        staticmethod(lambda *a, **k: QMessageBox.StandardButton.No),
    )

    gui.menu("Edit", "Clear All", shortcut="Ctrl+Shift+C")

    assert not gui.data.atoms
    assert not gui.scene.atom_items


# --- 3. Templates ----------------------------------------------------------


def test_user_template_is_saved_and_placed_again(gui):
    gui.import_smiles("c1ccncc1")
    gui.window.init_manager.mode_actions["template_user"].trigger()
    dialog = gui.window.template_dialog
    gui.qtbot.waitExposed(dialog)
    gui.answer_text("my pyridine")
    gui.press(dialog, "Save Current 2D as Template")
    assert [t["name"] for t in dialog.user_templates] == ["my pyridine"]
    gui.window.state_manager.has_unsaved_changes = False
    gui.menu("Edit", "Clear All")
    assert not gui.data.atoms

    from moleditpy.ui.template_preview_view import TemplatePreviewView

    preview = dialog.findChild(TemplatePreviewView).viewport()
    gui.click(preview, preview.rect().center())
    gui.click(gui.canvas, gui.spot(0, 0))
    dialog.close()

    assert gui.smiles_2d() == "c1ccncc1"

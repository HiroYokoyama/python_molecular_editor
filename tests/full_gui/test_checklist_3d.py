# -*- coding: utf-8 -*-
"""Sections 4 and 5 of tests/MANUAL_CHECKLIST.md, and the 3D labels of 7."""

import numpy as np
import pytest
from PySide6.QtCore import QPointF, Qt
from PySide6.QtWidgets import QCheckBox, QTabWidget
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

pytestmark = pytest.mark.full_gui

BENZYL_ALCOHOL = "c1ccccc1CO"  # ring 0-5, CH2 6, O 7
RING = range(6)


def _distances(points):
    return np.linalg.norm(points[:, None] - points[None], axis=2)


def _assert_only_moved_as_a_whole(before, after):
    np.testing.assert_allclose(_distances(after), _distances(before), atol=1e-3)


def _pick(dialog, atoms):
    for atom in atoms:
        dialog.on_atom_picked(atom)


# --- 4. Visualization ------------------------------------------------------


def _camera(gui):
    camera = gui.plotter.camera
    return np.array(camera.position), np.array(camera.focal_point)


def test_wheel_zooms_drag_rotates_shift_drag_pans(gui):
    gui.show_3d("CCO")
    position, focus = _camera(gui)

    gui.wheel(gui.plotter, 240)
    zoomed, _ = _camera(gui)
    assert np.linalg.norm(zoomed - focus) < 0.95 * np.linalg.norm(position - focus)

    corner = QPointF(15, 60)
    gui.drag(gui.plotter, corner, corner + QPointF(120, 50))
    rotated, focus_after = _camera(gui)
    assert np.linalg.norm(rotated - zoomed) > 0.5
    np.testing.assert_allclose(focus_after, focus, atol=1e-6)

    shift = Qt.KeyboardModifier.ShiftModifier
    gui.drag(gui.plotter, corner, corner + QPointF(80, 50), modifiers=shift)
    _, panned = _camera(gui)
    assert np.linalg.norm(panned - focus) > 0.1


def test_display_styles_look_different(gui):
    gui.show_3d(BENZYL_ALCOHOL)
    menu = gui.window.init_manager.style_button.menu()
    entries = {a.text().replace("&&", "&"): a for a in menu.actions() if a.text()}

    pictures = {}
    for name in ("CPK (Space-filling)", "Wireframe", "Stick", "Ball & Stick"):
        entries[name].trigger()
        pictures[name] = gui.picture()

    names = list(pictures)
    for i, first in enumerate(names):
        for second in names[i + 1 :]:
            difference = np.abs(pictures[first] - pictures[second]).mean()
            assert difference > 0.2, f"{first} looks like {second}"


def test_aromatic_circles_are_switched_on_and_off(gui):
    gui.show_3d(BENZYL_ALCOHOL)
    kekule = gui.picture()

    def toggle(dialog):
        tabs = dialog.findChild(QTabWidget)
        titles = [tabs.tabText(i) for i in range(tabs.count())]
        tabs.setCurrentIndex(titles.index("Other"))
        tip = "Display a circle inside aromatic rings in 3D view."
        box = next(b for b in dialog.findChildren(QCheckBox) if b.toolTip() == tip)
        box.click()
        gui.press(dialog, "OK")

    gui.in_dialog(("Settings", "Settings..."), "SettingsDialog", toggle)
    assert gui.settings["display_aromatic_circles_3d"] is True
    assert np.abs(gui.picture() - kekule).mean() > 0.05

    gui.in_dialog(("Settings", "Settings..."), "SettingsDialog", toggle)
    assert gui.settings["display_aromatic_circles_3d"] is False
    assert np.abs(gui.picture() - kekule).mean() < 0.02


# --- 5. Measurement --------------------------------------------------------


def _pickable_chain(gui):
    """Four bonded atoms in a row that can all be clicked in this view."""
    visible = set(gui.pickable())
    neighbors = {
        a.GetIdx(): [n.GetIdx() for n in a.GetNeighbors()] for a in gui.mol.GetAtoms()
    }
    for b, around in neighbors.items():
        for c in around:
            for a in neighbors[b]:
                for d in neighbors[c]:
                    if len({a, b, c, d}) == 4 and {a, b, c, d} <= visible:
                        return a, b, c, d
    raise AssertionError(f"no chain of clickable atoms among {visible}")


def test_clicked_atoms_are_measured(gui, monkeypatch):
    gui.show_3d(BENZYL_ALCOHOL)
    shown = []
    editor = gui.window.edit_3d_manager
    show = editor.display_measurement_text
    monkeypatch.setattr(
        editor,
        "display_measurement_text",
        lambda lines: (shown.append(list(lines)), show(lines)),
    )
    chain = _pickable_chain(gui)
    gui.toggle_3d_select()

    for n, atom in enumerate(chain, start=1):
        gui.click(gui.plotter, gui.on_screen(atom))
        gui.qtbot.waitUntil(
            lambda n=n: len(editor.selected_atoms_for_measurement) == n, timeout=10000
        )

    assert list(editor.selected_atoms_for_measurement) == list(chain)
    values = [float(line.split(":")[1].strip(" Å°")) for line in shown[-1]]
    conformer = gui.conformer
    assert values == [
        pytest.approx(rdMolTransforms.GetBondLength(conformer, *chain[:2]), abs=1e-3),
        pytest.approx(rdMolTransforms.GetAngleDeg(conformer, *chain[:3]), abs=0.01),
        pytest.approx(rdMolTransforms.GetDihedralDeg(conformer, *chain), abs=0.01),
    ]


# --- 5. 3D editing ---------------------------------------------------------


@pytest.mark.parametrize("way", ["3D Drag button", "Alt key"])
def test_one_atom_is_dragged_and_undo_puts_it_back(gui, way):
    gui.show_3d(BENZYL_ALCOHOL)
    before = gui.positions
    atom = next(
        i for i in gui.pickable() if gui.mol.GetAtomWithIdx(i).GetSymbol() == "H"
    )
    alt = way == "Alt key"
    if not alt:
        gui.toggle_3d_drag()

    start = gui.on_screen(atom)
    gui.drag(
        gui.plotter,
        start,
        start + QPointF(40, 25),
        modifiers=Qt.KeyboardModifier.AltModifier
        if alt
        else Qt.KeyboardModifier.NoModifier,
    )

    def moved():
        return np.linalg.norm(gui.positions - before, axis=1)

    gui.qtbot.waitUntil(lambda: moved()[atom] > 0.1, timeout=10000)
    assert np.delete(moved(), atom).max() < 1e-6
    # The undo step is pushed once the release has been handled
    gui.qtbot.waitUntil(gui.action("Edit", "Undo").isEnabled, timeout=10000)
    gui.qtbot.wait(100)
    gui.menu("Edit", "Undo")
    np.testing.assert_allclose(gui.positions, before, atol=1e-3)


def test_translation_moves_the_whole_molecule(gui):
    gui.show_3d(BENZYL_ALCOHOL)
    before = gui.positions

    def translate(dialog):
        tabs = dialog.findChild(QTabWidget)
        page = next(
            i
            for i in range(tabs.count())
            if tabs.widget(i).isAncestorOf(dialog.dx_input)
        )
        tabs.setCurrentIndex(page)
        gui.press(tabs.currentWidget(), "Select All Atoms")
        gui.type_into(dialog.dx_input, "1.5")
        gui.type_into(dialog.dy_input, "-2")
        gui.press(dialog, "Apply Translation")

    gui.in_dialog(("3D Edit", "Translation..."), "TranslationDialog", translate)

    expected = np.tile([1.5, -2.0, 0.0], (len(before), 1))
    np.testing.assert_allclose(gui.positions - before, expected, atol=1e-3)


@pytest.mark.parametrize("axis, component", [("X", 0), ("Y", 1), ("Z", 2)])
def test_alignment_to_an_axis(gui, axis, component):
    gui.show_3d(BENZYL_ALCOHOL)
    before = gui.positions

    def align(dialog):
        _pick(dialog, (0, 3))
        gui.press(dialog, "Apply Alignment")

    gui.in_dialog(
        ("3D Edit", "Align to", "Axis", f"{axis}-axis"), "AlignmentDialog", align
    )

    direction = gui.positions[3] - gui.positions[0]
    assert direction[component] == pytest.approx(np.linalg.norm(direction), abs=1e-4)
    _assert_only_moved_as_a_whole(before, gui.positions)


@pytest.mark.parametrize("plane, normal", [("XY", 2), ("XZ", 1), ("YZ", 0)])
def test_alignment_to_a_plane(gui, plane, normal):
    gui.show_3d(BENZYL_ALCOHOL)
    before = gui.positions

    def align(dialog):
        _pick(dialog, RING)
        gui.press(dialog, "Apply align")

    gui.in_dialog(
        ("3D Edit", "Align to", "Plane", f"{plane}-plane"), "AlignPlaneDialog", align
    )

    assert np.ptp(gui.positions[list(RING), normal]) < 0.05
    _assert_only_moved_as_a_whole(before, gui.positions)


@pytest.mark.parametrize(
    "entry, class_name, field, atoms, value, measure",
    [
        (
            "Adjust Bond Length...",
            "BondLengthDialog",
            "distance_input",
            (5, 6),
            1.6,
            rdMolTransforms.GetBondLength,
        ),
        (
            "Adjust Angle...",
            "AngleDialog",
            "angle_input",
            (5, 6, 7),
            115,
            rdMolTransforms.GetAngleDeg,
        ),
        (
            "Adjust Dihedral Angle...",
            "DihedralDialog",
            "dihedral_input",
            (4, 5, 6, 7),
            -75,
            rdMolTransforms.GetDihedralDeg,
        ),
    ],
)
def test_geometry_is_set_to_a_typed_value(
    gui, entry, class_name, field, atoms, value, measure
):
    gui.show_3d(BENZYL_ALCOHOL)

    def adjust(dialog):
        _pick(dialog, atoms)
        gui.type_into(getattr(dialog, field), str(value))
        gui.press(dialog, "Apply")

    gui.in_dialog(("3D Edit", entry), class_name, adjust)

    assert measure(gui.conformer, *atoms) == pytest.approx(value, abs=0.01)


def test_planarize_flattens_the_picked_atoms(gui):
    gui.show_3d("C1CCCCC1")

    def thickness():
        ring = gui.positions[list(RING)]
        return np.linalg.svd(ring - ring.mean(axis=0))[1][2]

    assert thickness() > 0.1

    def planarize(dialog):
        _pick(dialog, RING)
        gui.press(dialog, "Apply planarize")

    gui.in_dialog(("3D Edit", "Planarize..."), "PlanarizeDialog", planarize)

    assert thickness() < 1e-3


def test_mirror_gives_the_other_enantiomer(gui):
    gui.show_3d("N[C@@H](C)C(=O)O")
    before = gui.positions

    def label():
        mol = Chem.MolFromMolBlock(Chem.MolToMolBlock(gui.mol), removeHs=False)
        return Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)

    assert label() == [(1, "S")]

    gui.in_dialog(
        ("3D Edit", "Mirror..."),
        "MirrorDialog",
        lambda dialog: gui.press(dialog, "Apply Mirror"),
    )

    np.testing.assert_allclose(gui.positions, before * [1, 1, -1], atol=1e-3)
    assert label() == [(1, "R")]


# --- 5. Constrained optimization -------------------------------------------


def test_constraints_are_listed_highlighted_and_kept(gui):
    gui.show_3d("CCCC")

    def optimize(dialog):
        table = dialog.constraint_table
        for atoms, value in (((0, 1), "1.65"), ((0, 1, 2), "120"), (range(4), "40")):
            _pick(dialog, atoms)
            gui.press(dialog, "Add Constraint")
            table.item(table.rowCount() - 1, 2).setText(value)
        kinds = [table.item(row, 0).text() for row in range(table.rowCount())]
        assert kinds == ["Distance", "Angle", "Dihedral"]

        table.clearSelection()
        plain = gui.picture()
        table.selectRow(2)
        assert np.abs(gui.picture() - plain).mean() > 0.005, "no highlight"

        gui.press(dialog, "Optimize")
        gui.qtbot.waitUntil(
            lambda: "optimization finished" in gui.window.statusBar().currentMessage(),
            timeout=30000,
        )

    gui.in_dialog(
        ("3D Edit", "Constrained Optimization..."),
        "ConstrainedOptimizationDialog",
        optimize,
    )

    conformer = gui.conformer
    assert rdMolTransforms.GetBondLength(conformer, 0, 1) == pytest.approx(
        1.65, abs=0.01
    )
    assert rdMolTransforms.GetAngleDeg(conformer, 0, 1, 2) == pytest.approx(120, abs=1)
    assert rdMolTransforms.GetDihedralDeg(conformer, 0, 1, 2, 3) == pytest.approx(
        40, abs=1
    )


# --- 7. Labels -------------------------------------------------------------


@pytest.mark.parametrize(
    "entry",
    [
        "Show Chiral Labels",
        "Show Index",
        "Show Coordinates (X,Y,Z)",
        "Show Element Symbol",
    ],
)
def test_3d_labels_are_switched_on_and_off(gui, entry):
    gui.show_3d("N[C@@H](C)C(=O)O")
    plain = gui.picture()
    init = gui.window.init_manager
    action = {
        "Show Chiral Labels": init.toggle_chiral_action,
        "Show Index": init.show_index_action,
        "Show Coordinates (X,Y,Z)": init.show_atom_coords_action,
        "Show Element Symbol": init.show_atom_symbol_action,
    }[entry]
    assert action.text() == entry

    action.trigger()
    assert np.abs(gui.picture() - plain).mean() > 0.01
    action.trigger()
    assert np.abs(gui.picture() - plain).mean() < 0.01

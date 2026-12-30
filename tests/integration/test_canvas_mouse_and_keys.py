"""Mouse and shortcut keys on the real 2D view: real Qt events, real scene."""

import json
import math

import pytest
from PySide6.QtCore import QEvent, QLineF, QPoint, QPointF, Qt
from PySide6.QtGui import QCursor, QMouseEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QGraphicsLineItem

from moleditpy.core.stereo_check import drawn_chirality

LEFT = Qt.MouseButton.LeftButton
RIGHT = Qt.MouseButton.RightButton
NO_MODIFIER = Qt.KeyboardModifier.NoModifier
MIDDLE = QPointF(-2000, -2000)  # of the 2D scene; test positions count from here


class Canvas:
    """The 2D view as a user sees it: positions are viewport pixels."""

    def __init__(self, window):
        self.window = window
        self.view = window.init_manager.view_2d
        self.viewport = self.view.viewport()
        self.scene = window.init_manager.scene
        window.resize(760, 560)  # inside the offscreen screen
        window.show()
        QApplication.processEvents()
        self.zoom(1.0)

    @property
    def data(self):
        return self.window.state_manager.data

    def zoom(self, scale):
        self.view.resetTransform()
        self.view.scale(scale, scale)
        self.view.centerOn(MIDDLE)
        QApplication.processEvents()

    def draw(self, symbols, bonds, positions):
        ids = [
            self.scene.create_atom(symbol, MIDDLE + QPointF(*pos))
            for symbol, pos in zip(symbols, positions)
        ]
        for first, second, order in bonds:
            self.scene.create_bond(
                self.scene.atom_items[ids[first]],
                self.scene.atom_items[ids[second]],
                bond_order=order,
                bond_stereo=0,
            )
        self.scene.update_all_items()
        self.window.edit_actions_manager.push_undo_state()
        return ids

    def at(self, target, dx=0, dy=0):
        """Viewport pixel of an atom id, a bond key or a point from the middle."""
        if isinstance(target, tuple):
            first, second = (self.scene.atom_items[i].pos() for i in target)
            target = (first + second) / 2
        elif isinstance(target, int):
            target = self.scene.atom_items[target].pos()
        else:
            target = MIDDLE + target
        point = self.view.mapFromScene(target)
        return QPoint(point.x() + dx, point.y() + dy)

    def _send(self, kind, point, button, buttons, modifier=NO_MODIFIER):
        QApplication.sendEvent(
            self.viewport,
            QMouseEvent(
                kind,
                QPointF(point),
                QPointF(self.viewport.mapToGlobal(point)),
                button,
                buttons,
                modifier,
            ),
        )

    def move(self, point, buttons=Qt.MouseButton.NoButton):
        QCursor.setPos(self.viewport.mapToGlobal(point))
        self._send(QEvent.Type.MouseMove, point, Qt.MouseButton.NoButton, buttons)

    def press(self, point, button=LEFT):
        self._send(QEvent.Type.MouseButtonPress, point, button, button)

    def release(self, point, button=LEFT):
        self._send(
            QEvent.Type.MouseButtonRelease, point, button, Qt.MouseButton.NoButton
        )

    def click(self, point, button=LEFT, slip=(0, 0)):
        end = QPoint(point.x() + slip[0], point.y() + slip[1])
        self.move(point)
        self.press(point, button)
        if end != point:
            self.move(end, button)
        self.release(end, button)

    def double_click(self, point, button=LEFT):
        self.click(point, button)
        self._send(QEvent.Type.MouseButtonDblClick, point, button, button)
        self.release(point, button)

    def drag(self, start, end):
        self.move(start)
        self.press(start)
        self.move(QPoint((start.x() + end.x()) // 2, (start.y() + end.y()) // 2), LEFT)
        self.move(end, LEFT)
        self.release(end)

    def key(self, key, point=None):
        if point is not None:
            self.move(point)
        QTest.keyClick(self.view, key)

    def mode(self, mode):
        self.window.ui_manager.set_mode_and_update_toolbar(mode)

    def symbols(self):
        return [atom["symbol"] for atom in self.data.atoms.values()]

    def orders(self):
        return {key: bond["order"] for key, bond in self.data.bonds.items()}

    def load(self, atom_id):
        """Sum of the bond orders on an atom."""
        return sum(o for key, o in self.orders().items() if atom_id in key)


@pytest.fixture
def canvas(window):
    return Canvas(window)


def ethanol(canvas):
    return canvas.draw("CCO", [(0, 1, 1), (1, 2, 1)], [(-75, 0), (0, 0), (75, 0)])


# --- click or drag -----------------------------------------------------------


@pytest.mark.parametrize("zoom", [0.35, 0.75, 2.0])
@pytest.mark.parametrize("slip", [(4, 4), (8, 0), (9, 9)])
def test_slipped_click_on_an_atom_is_a_click(canvas, zoom, slip):
    """It used to add a hidden atom; the limit counted scene units, not pixels."""
    _, _, oxygen = ethanol(canvas)
    canvas.zoom(zoom)
    canvas.mode("bond_1_0")
    canvas.click(canvas.at(oxygen), slip=slip)
    assert canvas.symbols() == ["C", "C", "O"]

    canvas.mode("atom_N")
    canvas.click(canvas.at(oxygen), slip=slip)
    assert canvas.symbols() == ["C", "C", "N"]


@pytest.mark.parametrize("zoom", [0.35, 0.75, 2.0])
def test_slipped_click_on_empty_canvas_adds_one_atom(canvas, zoom):
    canvas.zoom(zoom)
    canvas.mode("atom_C")
    canvas.click(canvas.at(QPointF(0, 0)), slip=(4, 4))
    assert canvas.symbols() == ["C"]


@pytest.mark.parametrize("mode, order", [("bond_2_0", 2), ("atom_C", 1)])
@pytest.mark.parametrize("zoom", [0.1, 0.2, 0.35, 0.75, 2.0, 6.0])
def test_drag_between_atoms_bonds_them_at_any_zoom(canvas, zoom, mode, order):
    first, second = canvas.draw("CC", [], [(-37, 0), (38, 0)])
    canvas.zoom(zoom)
    canvas.mode(mode)
    canvas.drag(canvas.at(first), canvas.at(second))
    assert canvas.orders() == {(first, second): order}
    assert len(canvas.data.atoms) == 2


@pytest.mark.parametrize("zoom", [0.35, 0.75, 2.0, 6.0])
def test_drag_onto_empty_canvas_still_draws(canvas, zoom):
    (atom,) = canvas.draw("O", [], [(0, 0)])
    canvas.zoom(zoom)
    canvas.mode("atom_C")
    canvas.drag(canvas.at(atom), canvas.at(atom, 25, 10))
    assert canvas.symbols() == ["O", "C"]
    assert len(canvas.data.bonds) == 1

    empty = canvas.at(atom, -60, -60)
    canvas.drag(empty, QPoint(empty.x() - 25, empty.y()))
    assert canvas.symbols() == ["O", "C", "C", "C"]
    assert len(canvas.data.bonds) == 2


# --- deleted atoms -----------------------------------------------------------


@pytest.mark.parametrize("mode", ["template_6", "template_benzene"])
def test_ring_click_after_deleting_the_hovered_atom(canvas, mode):
    """Without a mouse move in between, the ring was bonded to the deleted atom."""
    first, _, _ = ethanol(canvas)
    canvas.mode(mode)
    point = canvas.at(first)
    canvas.key(Qt.Key.Key_Delete, point)
    canvas.press(point)
    canvas.release(point)

    data = canvas.data
    assert first not in data.atoms
    assert len(data.bonds) == 7  # C-O and a whole ring
    assert all(i in data.atoms and j in data.atoms for i, j in data.bonds)


def test_create_bond_refuses_a_deleted_atom(canvas):
    first, second, _ = ethanol(canvas)
    scene = canvas.scene
    deleted, kept = scene.atom_items[first], scene.atom_items[second]
    scene.delete_items({deleted})
    scene.create_bond(deleted, kept)
    scene.create_bond(kept, deleted)
    assert len(canvas.data.bonds) == 1
    assert first not in canvas.data.adjacency_list


@pytest.mark.parametrize("mode", ["bond_1_0", "chain"])
def test_right_click_on_the_start_atom_ends_the_drag(canvas, mode):
    first, _, _ = ethanol(canvas)
    canvas.mode(mode)
    start = canvas.at(first)
    canvas.move(start)
    canvas.press(start)
    canvas.move(QPoint(start.x() + 2, start.y()), LEFT)
    canvas.press(start, RIGHT)
    canvas.release(start, RIGHT)
    end = QPoint(start.x(), start.y() + 150)
    canvas.move(end, LEFT)
    canvas.release(end)

    assert canvas.symbols() == ["C", "O"]
    assert len(canvas.data.bonds) == 1
    assert not [i for i in canvas.scene.items() if isinstance(i, QGraphicsLineItem)]


# --- keys --------------------------------------------------------------------


@pytest.mark.parametrize("key", [Qt.Key.Key_N, Qt.Key.Key_Delete])
def test_keys_leave_atoms_outside_the_view_alone(canvas, key):
    ids = ethanol(canvas)
    canvas.view.centerOn(MIDDLE + QPointF(1000, 1000))
    outside = canvas.at(ids[1])
    assert not canvas.viewport.rect().contains(outside)
    QCursor.setPos(canvas.viewport.mapToGlobal(outside))
    QTest.keyClick(canvas.view, key)

    assert canvas.symbols() == ["C", "C", "O"]
    if key == Qt.Key.Key_N:
        assert canvas.scene.mode == "atom_N"


def test_key_edits_the_nearest_atom_when_zoomed_out(canvas):
    ids = canvas.draw(
        "C" * 6,
        [(i, i + 1, 1) for i in range(5)],
        [(65 * i - 160, 37 * (i % 2)) for i in range(6)],
    )
    canvas.zoom(0.18)
    for atom_id in ids:
        item = canvas.scene.atom_items[atom_id]
        assert canvas.scene.find_atom_near(item.pos()) is item
        # What Qt itself hits, so what is framed and clicked
        assert (
            canvas.scene.itemAt(item.pos() + QPointF(1, 1), canvas.view.transform())
            is item
        )


def test_key_4_points_the_ring_at_the_cursor(canvas):
    (atom,) = canvas.draw("C", [], [(0, 0)])
    canvas.mode("select")
    canvas.key(Qt.Key.Key_4, canvas.at(atom, 10, 0))
    added = [
        item.pos() - MIDDLE for i, item in canvas.scene.atom_items.items() if i != atom
    ]
    assert len(added) == 5
    assert any(math.hypot(p.x() - 75, p.y()) < 1 for p in added)


@pytest.mark.parametrize("key", [Qt.Key.Key_2, Qt.Key.Key_Delete, Qt.Key.Key_W])
def test_ring_tool_does_not_hide_the_bond_from_keys(canvas, key):
    first, second, _ = ethanol(canvas)
    canvas.mode("template_6")
    canvas.key(key, canvas.at((first, second)))

    bond = canvas.data.bonds.get((first, second))
    if key == Qt.Key.Key_Delete:
        assert bond is None
    else:
        expected = (2, 0) if key == Qt.Key.Key_2 else (1, 1)
        assert (bond["order"], bond["stereo"]) == expected
    assert canvas.scene.mode == "template_6"


@pytest.mark.parametrize("key, mode", [("W", "bond_1_1"), ("D", "bond_1_2")])
def test_wedge_and_dash_keys_select_the_tool_on_an_empty_place(canvas, key, mode):
    """As the tooltips of the two buttons and the manual say."""
    canvas.mode("select")
    canvas.key(getattr(Qt.Key, f"Key_{key}"), canvas.at(QPointF(300, 300)))
    assert canvas.scene.mode == mode


# --- ring and user templates -------------------------------------------------


@pytest.mark.parametrize("angle", range(0, 360, 30))
@pytest.mark.parametrize("symbol, room", [("C", 4), ("N", 3)])
def test_benzene_on_an_atom_keeps_it_valid(canvas, angle, symbol, room):
    """The first new bond took the room the ring's second bond needs."""
    x = 65 if symbol == "C" else 1000  # propane, or methylamine with a methyl apart
    _, middle, _ = canvas.draw(
        ["C", symbol, "C"],
        [(0, 1, 1), (1, 2, 1)] if symbol == "C" else [(0, 1, 1)],
        [(-65, 37), (0, 0), (x, 37)],
    )
    canvas.mode("template_benzene")
    offset = QPointF(
        6 * math.cos(math.radians(angle)), 6 * math.sin(math.radians(angle))
    )
    canvas.click(canvas.at(offset))
    assert len(canvas.data.atoms) > 3
    assert canvas.load(middle) <= room


def test_benzene_on_a_methyl_keeps_its_double_bonds(canvas):
    first, _, _ = ethanol(canvas)
    canvas.mode("template_benzene")
    canvas.click(canvas.at(first, -8, 0))
    assert sorted(canvas.orders().values()).count(2) == 3
    assert canvas.load(first) == 4


@pytest.mark.parametrize("mode", ["template_6", "template_benzene", "template_user_CO"])
def test_right_click_with_a_template_does_nothing(canvas, mode):
    first, second, _ = ethanol(canvas)
    canvas.scene.user_template_data = CO_TEMPLATE
    canvas.mode(mode)
    points = (canvas.at(first), canvas.at((first, second)), canvas.at(first, 0, 150))
    for point in points:
        canvas.click(point, RIGHT)
    assert len(canvas.data.atoms) == 3
    assert len(canvas.data.bonds) == 2


CO_TEMPLATE = {
    "name": "CO",
    "atoms": [
        {"id": 0, "symbol": "C", "x": 0, "y": 0},
        {"id": 1, "symbol": "O", "x": 75, "y": 0},
    ],
    "bonds": [{"atom1": 0, "atom2": 1, "order": 1}],
}


def test_second_click_at_the_same_place_adds_no_copy(canvas):
    canvas.scene.user_template_data = CO_TEMPLATE
    canvas.mode("template_user_CO")
    point = canvas.at(QPointF(0, 0))
    canvas.move(point)
    for _ in range(2):
        canvas.press(point)
        canvas.release(point)
    assert canvas.symbols() == ["C", "O"]

    # A move plans the next placement
    canvas.click(QPoint(point.x(), point.y() + 100))
    assert canvas.symbols() == ["C", "O", "C", "O"]


# --- double-clicks -----------------------------------------------------------


@pytest.mark.parametrize("mode", ["charge_plus", "charge_minus", "radical"])
def test_two_quick_right_clicks_leave_the_value_cleared(canvas, mode):
    _, _, oxygen = ethanol(canvas)
    canvas.mode(mode)
    point = canvas.at(oxygen)
    canvas.click(point)
    field = "radical" if mode == "radical" else "charge"
    assert canvas.data.atoms[oxygen][field] != 0
    canvas.double_click(point, RIGHT)
    assert canvas.data.atoms[oxygen][field] == 0
    canvas.double_click(point, Qt.MouseButton.MiddleButton)
    assert canvas.data.atoms[oxygen][field] == 0
    # Two quick left clicks still count twice
    canvas.double_click(point)
    assert abs(canvas.data.atoms[oxygen][field]) == 2


def test_two_quick_right_clicks_leave_the_rs_label_cleared(canvas):
    ids = canvas.draw(
        "CCNO",
        [(0, 1, 1), (1, 2, 1), (1, 3, 1)],
        [(-65, 37), (0, 0), (65, 37), (0, -75)],
    )
    canvas.mode("rs_label")
    canvas.click(canvas.at(ids[1]))
    assert canvas.data.atoms[ids[1]].get("rs") == "R"
    canvas.double_click(canvas.at(ids[1]), RIGHT)
    assert canvas.data.atoms[ids[1]].get("rs") is None


def test_double_click_with_a_bond_tool_is_two_clicks(canvas):
    first, second, _ = ethanol(canvas)
    canvas.mode("bond_1_1")
    canvas.double_click(canvas.at((first, second)))
    # Wedge, then the same wedge reversed
    assert canvas.data.bonds[(second, first)]["stereo"] == 1
    assert not canvas.scene.selectedItems()


@pytest.mark.parametrize("mode", ["bond_1_0", "chain"])
def test_second_press_of_a_double_click_starts_a_drag(canvas, mode):
    first, _, _ = ethanol(canvas)
    canvas.mode(mode)
    point = canvas.at(first)
    before = canvas.scene.atom_items[first].pos()
    canvas.click(point)
    canvas._send(QEvent.Type.MouseButtonDblClick, point, LEFT, LEFT)
    end = QPoint(point.x(), point.y() + 80)
    canvas.move(end, LEFT)
    canvas.release(end)
    assert canvas.scene.atom_items[first].pos() == before
    assert len(canvas.data.atoms) == 4
    assert not canvas.scene.selectedItems()


@pytest.mark.parametrize("mode", ["template_6", "template_user_CO"])
def test_double_click_with_a_template_selects_nothing(canvas, mode):
    first, second, _ = ethanol(canvas)
    canvas.scene.user_template_data = CO_TEMPLATE
    canvas.mode(mode)
    canvas.double_click(canvas.at((first, second)))
    assert not canvas.scene.selectedItems()


# --- E/Z letter --------------------------------------------------------------


def test_click_on_the_ez_letter_cycles_it(canvas):
    ids = canvas.draw(
        "CCCC",
        [(0, 1, 1), (1, 2, 2), (2, 3, 1)],
        [(-100, 65), (-37, 0), (38, 0), (100, -65)],
    )
    canvas.scene.update_bond_stereo(canvas.scene.bond_items[(ids[1], ids[2])], 3)
    canvas.mode("bond_2_5")
    canvas.move(QPoint(2, 2))
    image = canvas.viewport.grab().toImage()
    middle = canvas.at((ids[1], ids[2]))
    rows = [
        y
        for y in range(middle.y() - 45, middle.y() + 46)
        for x in range(middle.x() - 15, middle.x() + 16)
        if image.pixelColor(x, y).getRgb()[:3] == (128, 128, 128)
    ]
    letter = (min(rows) + max(rows)) // 2
    assert abs(letter - middle.y()) <= 1
    canvas.click(QPoint(middle.x(), min(rows) + 1))
    assert canvas.data.bonds[(ids[1], ids[2])]["stereo"] == 4


# --- user template window ----------------------------------------------------


def _open_template_window(canvas):
    canvas.window.dialog_manager.open_template_dialog_and_activate()
    return canvas.window.template_dialog


def _pick(dialog, name):
    names = [template["name"] for template in dialog.user_templates]
    index = names.index(name)
    dialog.select_template(
        dialog.user_templates[index], dialog.template_layout.itemAt(index).widget()
    )


@pytest.fixture
def template_dir(window, monkeypatch, tmp_path):
    monkeypatch.setattr(window.init_manager, "settings_dir", str(tmp_path))
    folder = tmp_path / "user-templates"
    folder.mkdir()
    (folder / "CO.pmetmplt").write_text(json.dumps(CO_TEMPLATE), encoding="utf-8")
    yield folder
    if window.template_dialog is not None:
        window.template_dialog.close()


def test_deleted_template_can_no_longer_be_placed(canvas, template_dir):
    dialog = _open_template_window(canvas)
    _pick(dialog, "CO")
    dialog.delete_selected_template()
    assert not list(template_dir.iterdir())
    assert canvas.scene.mode == "atom_C"
    canvas.click(canvas.at(QPointF(0, 0)))
    assert canvas.symbols() == ["C"]


@pytest.mark.parametrize("mode", ["select", "atom_N", "template_6"])
def test_closing_the_template_window_keeps_the_tool_chosen_since(
    canvas, template_dir, mode
):
    dialog = _open_template_window(canvas)
    _pick(dialog, "CO")
    canvas.mode(mode)
    dialog.close()
    assert canvas.scene.mode == mode
    if mode == "atom_N":
        assert canvas.scene.current_atom_symbol == "N"

    dialog = _open_template_window(canvas)
    _pick(dialog, "CO")
    dialog.close()
    assert canvas.scene.mode == "atom_C"


def test_closing_the_template_window_unused_shows_the_tool_again(canvas, template_dir):
    """USER stayed pressed although N was still the tool."""
    canvas.window.ui_manager.set_mode_and_update_toolbar("atom_N")
    actions = canvas.window.init_manager.mode_actions
    actions["template_user"].trigger()
    canvas.window.template_dialog.close()
    assert canvas.scene.mode == "atom_N"
    assert [mode for mode, action in actions.items() if action.isChecked()] == [
        "atom_N"
    ]


def test_saving_updates_the_open_window_and_the_active_template(
    canvas, template_dir, monkeypatch
):
    dialog = _open_template_window(canvas)
    _pick(dialog, "CO")
    canvas.draw("CN", [(0, 1, 1)], [(0, 0), (75, 0)])
    for name in ("CO", "extra"):
        monkeypatch.setattr(
            "moleditpy.ui.dialog_logic.QInputDialog.getText",
            lambda *a, _name=name, **k: (_name, True),
        )
        canvas.window.dialog_manager.save_2d_as_template()

    assert [t["name"] for t in dialog.user_templates] == ["CO", "extra"]
    assert canvas.scene.mode == "template_user_CO"
    canvas.click(canvas.at(QPointF(0, 150)))
    assert canvas.symbols() == ["C", "N", "C", "N"]


def test_ez_tool_leaves_ethylene_and_benzene_alone(canvas):
    """The R/S tool refuses what is no stereocenter; this one labelled any C=C."""
    ethylene = canvas.draw("CC", [(0, 1, 2)], [(-37, -150), (38, -150)])
    ring = canvas.draw(
        "CCCCCC",
        [(i, (i + 1) % 6, 2 - i % 2) for i in range(6)],
        [
            (75 * math.cos(i * math.pi / 3), 75 * math.sin(i * math.pi / 3))
            for i in range(6)
        ],
    )
    steps = len(canvas.window.edit_actions_manager.undo_stack)
    canvas.mode("bond_2_5")
    for bond in [(ethylene[0], ethylene[1]), (ring[0], ring[1])]:
        for act in (canvas.click, lambda at: canvas.key(Qt.Key.Key_E, at)):
            act(canvas.at(bond))
            assert canvas.data.bonds[bond].get("stereo", 0) == 0
            assert canvas.scene.bond_items[bond].stereo == 0
            message = canvas.window.statusBar().currentMessage()
            assert message == f"C{bond[0]}=C{bond[1]} cannot be E or Z; no label set."
    assert len(canvas.window.edit_actions_manager.undo_stack) == steps


def test_ez_tool_takes_an_impossible_label_off(canvas):
    """Projects of older versions can have a Z on ethylene."""
    a, b = canvas.draw("CC", [(0, 1, 2)], [(-37, 0), (38, 0)])
    canvas.data.bonds[(a, b)]["stereo"] = 3
    canvas.scene.bond_items[(a, b)].set_stereo(3)
    canvas.mode("bond_2_5")
    canvas.click(canvas.at((a, b)))
    assert canvas.data.bonds[(a, b)]["stereo"] == 0
    assert canvas.scene.bond_items[(a, b)].stereo == 0


# --- Hydrogens beside a wrong atom -------------------------------------------


def test_one_atom_with_too_many_bonds_keeps_the_h_of_the_others(canvas):
    """One carbon with five bonds took the H off every label, also off water."""
    water = canvas.draw("O", [], [(150, 150)])[0]
    ids = canvas.draw(
        "CCCCCN",
        [(0, i, 1) for i in range(1, 6)],
        [(0, 0), (-60, 0), (60, 0), (0, -60), (0, 60), (50, 50)],
    )
    QApplication.processEvents()
    counts = {i: a.implicit_h_count for i, a in canvas.scene.atom_items.items()}
    assert counts == {water: 2, **dict(zip(ids, [0, 3, 3, 3, 3, 2]))}
    assert [i for i, a in canvas.scene.atom_items.items() if a.has_problem] == [ids[0]]


@pytest.mark.parametrize("size", [3, 4, 5, 6, 7, 8])
def test_key_1_twice_gives_a_ring_atom_two_methyls(canvas, size):
    """On rings below six the second carbon fell on the first and was dropped."""
    radius = 75 / (2 * math.sin(math.pi / size))
    corners = [
        (radius * math.sin(turn), -radius * math.cos(turn))
        for turn in (2 * math.pi * i / size for i in range(size))
    ]
    ring = canvas.draw(
        "C" * size, [(i, (i + 1) % size, 1) for i in range(size)], corners
    )
    for _ in range(2):
        canvas.key(Qt.Key.Key_1, canvas.at(ring[0]))
    assert len(canvas.data.atoms) == size + 2
    items = list(canvas.scene.atom_items.values())
    assert all(
        QLineF(a.pos(), b.pos()).length() > 35
        for i, a in enumerate(items)
        for b in items[:i]
    )


@pytest.mark.parametrize("edit", ["Delete", "1", "click"])
def test_edits_of_a_stereocenter_keep_its_wedge_and_letter(canvas, edit):
    """The program chooses what the drawing looks like; the hand stays."""
    symbols = ["C", "F", "Cl", "Br", "C"]
    points = [(0, 0), (0, -75), (75, 0), (-75, 0), (0, 75)]
    last = 5 if edit == "Delete" else 4
    ids = canvas.draw(
        symbols[:last], [(0, i, 1) for i in range(1, last)], points[:last]
    )
    scene, data = canvas.scene, canvas.data
    scene._set_bond_stereo_by_key((ids[0], ids[1]), 1)
    center = scene.atom_items[ids[0]]
    letter = drawn_chirality(data)[ids[0]]
    scene.set_atom_rs_label(center, letter)
    canvas.window.edit_actions_manager.push_undo_state()

    if edit == "Delete":  # the lowest rank, as the H that takes its place
        canvas.key(Qt.Key.Key_Delete, canvas.at(ids[4]))
    elif edit == "1":
        canvas.key(Qt.Key.Key_1, canvas.at(ids[0]))
    else:
        canvas.mode("atom_C")
        canvas.click(canvas.at(ids[0]))

    assert len(data.atoms) == (4 if edit == "Delete" else 5)
    assert drawn_chirality(data, use_rs_labels=False) == {ids[0]: letter}
    assert center.rs_label == letter

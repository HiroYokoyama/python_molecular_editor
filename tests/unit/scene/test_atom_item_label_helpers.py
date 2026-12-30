"""AtomItem label helpers shared by paint(), visual_rect() and the clip path."""

from types import SimpleNamespace

import pytest
from PySide6.QtCore import QPointF
from PySide6.QtGui import QColor, QImage, QPainter
from PySide6.QtWidgets import QGraphicsScene, QStyleOptionGraphicsItem

from moleditpy.ui.atom_item import AtomItem


def _atom(symbol="O", charge=0, radical=0, h=0, partner_dx=()):
    atom = AtomItem(0, symbol, QPointF(0, 0), charge=charge, radical=radical)
    atom.implicit_h_count = h
    for dx in partner_dx:
        atom.bonds.append(
            SimpleNamespace(atom1=atom, atom2=AtomItem(1, "C", QPointF(dx, 0)))
        )
    return atom


@pytest.mark.parametrize("charge, text", [(1, "+"), (-1, "-"), (2, "2+"), (-3, "3-")])
def test_charge_text(app, charge, text):
    assert _atom(charge=charge)._charge_text() == text


def test_hydrogen_part(app):
    assert _atom(h=0)._hydrogen_part() == ""
    assert _atom(h=1)._hydrogen_part() == "H"
    assert _atom(h=2)._hydrogen_part() == "H₂"
    # A bonded neutral carbon is skeletal: no label at all.
    assert _atom("C", h=3, partner_dx=[20])._hydrogen_part() == ""


def test_label_flips_away_from_bonds(app):
    assert _atom(h=1, partner_dx=[30])._label_flipped("H") is True
    assert _atom(h=1, partner_dx=[-30])._label_flipped("H") is False
    assert _atom(h=1, partner_dx=[30])._label_flipped("") is False


def test_label_flip_skips_missing_partner(app):
    atom = _atom(h=1, partner_dx=[-30])
    atom.bonds.append(SimpleNamespace(atom1=atom, atom2=None))
    assert atom._label_flipped("H") is False


def test_label_flip_skips_partner_without_position(app):
    """A partner whose pos() is None, or whose wrapper raises, is ignored."""
    atom = _atom(h=1, partner_dx=[-30])
    no_pos = SimpleNamespace(pos=lambda: None)
    atom.bonds.append(SimpleNamespace(atom1=atom, atom2=no_pos))

    def _gone():
        raise RuntimeError("wrapped C/C++ object has been deleted")

    atom.bonds.append(SimpleNamespace(atom1=atom, atom2=SimpleNamespace(pos=_gone)))
    # Only the real partner, on the left, counts: no flip.
    assert atom._label_flipped("H") is False


class _DarkScene(QGraphicsScene):
    """Scene of a user who draws in white on black."""

    settings = {"atom_use_bond_color_2d": True, "bond_color_2d": "#FFFFFF"}

    def get_setting(self, key, default=None):
        return self.settings.get(key, default)


def _paint(atom, background):
    """Paint the item 4x enlarged, atom in the middle of a 200 x 200 unit field."""
    image = QImage(800, 800, QImage.Format.Format_RGB32)
    image.fill(QColor(background))
    painter = QPainter(image)
    painter.translate(400, 400)
    painter.scale(4, 4)
    atom.paint(painter, QStyleOptionGraphicsItem())
    painter.end()
    return image


@pytest.mark.parametrize("field", ["charge", "radical"])
def test_charge_and_radical_show_on_a_dark_background(app, field):
    """They were always black, whatever the colour of the symbol."""
    scene = _DarkScene()
    plain, marked = _atom("N"), _atom("N", **{field: 1})
    scene.addItem(plain)
    scene.addItem(marked)
    assert _paint(plain, "black") != _paint(marked, "black")


@pytest.mark.parametrize("radical", [1, 2, 3, 4])
def test_one_dot_per_unpaired_electron_inside_the_bounds(app, radical):
    atom = _atom("N", radical=radical)
    image = _paint(atom, "white")
    bounds = atom.visual_rect()
    row = int(400 + 4 * (bounds.top() + 6))  # through the middle of the dots
    dark = [
        x for x in range(image.width()) if image.pixelColor(x, row) != QColor("white")
    ]
    assert dark
    dots = 1 + sum(1 for a, b in zip(dark, dark[1:]) if b > a + 1)
    assert dots == radical
    assert 400 + 4 * bounds.left() < dark[0] and dark[-1] < 400 + 4 * bounds.right()

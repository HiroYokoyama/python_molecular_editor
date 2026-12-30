"""Unit tests for ui.number_field: typing replaces the value of the field.

The focus events are sent directly: another test may have left a window that
keeps this one from becoming active.
"""

import pytest
from PySide6.QtCore import QEvent, QLocale, QPoint, QPointF, Qt
from PySide6.QtGui import QFocusEvent, QMouseEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from moleditpy.ui.edit_actions_logic import Rotate2DDialog
from moleditpy.ui.number_field import NumberField


@pytest.fixture
def field():
    _app = QApplication.instance() or QApplication([])
    widget = NumberField("0.0")
    widget.show()
    yield widget
    widget.close()


def _focus(field):
    for kind in (QEvent.Type.FocusOut, QEvent.Type.FocusIn):
        QApplication.sendEvent(field, QFocusEvent(kind))


def _click(field):
    QTest.mouseClick(field, Qt.MouseButton.LeftButton)


def test_typing_right_after_opening_replaces_the_value(field):
    _focus(field)
    QTest.keyClicks(field, "2")
    assert field.text() == "2"


def test_first_click_selects_the_second_places_the_cursor(field):
    _focus(field)
    _click(field)
    assert field.selectedText() == "0.0"
    QTest.qWait(QApplication.doubleClickInterval() + 50)
    _click(field)
    assert field.selectedText() == ""


def test_a_typed_value_stays_unselected_when_the_focus_comes_back(field):
    _focus(field)
    QTest.keyClicks(field, "1.")
    _focus(field)
    QTest.keyClicks(field, "5")
    assert field.text() == "1.5"


def test_a_click_after_the_focus_was_elsewhere_selects_again(field):
    _focus(field)
    QTest.keyClicks(field, "1.5")
    _focus(field)
    _click(field)
    QTest.keyClicks(field, "2")
    assert field.text() == "2"


def test_a_middle_click_places_the_cursor_for_the_paste(field):
    _focus(field)
    QTest.mousePress(
        field,
        Qt.MouseButton.MiddleButton,
        Qt.KeyboardModifier.NoModifier,
        QPoint(1, field.height() // 2),
    )
    assert field.selectedText() == ""
    assert field.cursorPosition() == 0


def test_the_next_number_after_enter_replaces_the_value(field):
    """The dialogs show the applied value, for example 110.00, on Enter."""
    field.returnPressed.connect(lambda: field.setText(f"{float(field.text()):.2f}"))
    _focus(field)
    QTest.keyClicks(field, "110")
    QTest.keyClick(field, Qt.Key.Key_Return)
    assert field.selectedText() == "110.00"
    _click(field)
    QTest.keyClicks(field, "95")
    assert field.text() == "95"


def test_a_value_set_in_the_field_with_the_focus_is_selected(field, monkeypatch):
    monkeypatch.setattr(field, "hasFocus", lambda: True)
    field.setText("1.50")
    assert field.selectedText() == "1.50"


def test_a_slightly_moved_first_click_selects_the_whole_value(field):
    _focus(field)
    y = field.height() // 2
    left = Qt.MouseButton.LeftButton
    start = field.cursorRect().center().x() - 6
    QTest.mousePress(field, left, Qt.KeyboardModifier.NoModifier, QPoint(start, y))
    move = QMouseEvent(
        QEvent.Type.MouseMove,
        QPointF(start + 1, y),
        field.mapToGlobal(QPointF(start + 1, y)),
        Qt.MouseButton.NoButton,
        left,
        Qt.KeyboardModifier.NoModifier,
    )
    QApplication.sendEvent(field, move)
    QTest.mouseRelease(
        field, left, Qt.KeyboardModifier.NoModifier, QPoint(start + 1, y)
    )
    assert field.selectedText() == "0.0"


def test_a_click_after_typing_places_the_cursor(field):
    _focus(field)
    QTest.keyClicks(field, "1.55")
    _click(field)
    assert field.selectedText() == ""


@pytest.mark.parametrize("typed", ["22.5", "22,5"])
@pytest.mark.parametrize("locale", ["en_US", "de_DE", "fr_FR"])
def test_rotate_2d_reads_both_decimal_signs(locale, typed):
    """The one of another country was dropped: 22.5 turned by 225 degrees."""
    _app = QApplication.instance() or QApplication([])
    dialog = Rotate2DDialog()
    dialog.angle_spin.setLocale(QLocale(locale))
    dialog.angle_spin.selectAll()
    QTest.keyClicks(dialog.angle_spin.lineEdit(), typed)
    assert dialog.angle_spin.value() == 22.5
    dialog.deleteLater()

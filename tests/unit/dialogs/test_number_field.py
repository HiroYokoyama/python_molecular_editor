"""Unit tests for ui.number_field: typing replaces the value of the field.

The focus events are sent directly: another test may have left a window that
keeps this one from becoming active.
"""

import pytest
from PySide6.QtCore import QEvent, QPoint, Qt
from PySide6.QtGui import QFocusEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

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

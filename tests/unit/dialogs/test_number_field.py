"""Unit tests for ui.number_field: typing replaces the value of the field."""

import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QVBoxLayout, QWidget

from moleditpy.ui.number_field import NumberField


@pytest.fixture
def fields():
    """Two fields in an active window; the first one has the focus."""
    _app = QApplication.instance() or QApplication([])
    window = QWidget()
    layout = QVBoxLayout(window)
    pair = [NumberField("0.0"), NumberField("0.0")]
    for field in pair:
        layout.addWidget(field)
    window.show()
    window.activateWindow()
    QTest.qWaitForWindowActive(window)
    pair[0].setFocus()
    yield pair
    window.close()


def _click(field):
    QTest.mouseClick(field, Qt.MouseButton.LeftButton)


def test_first_click_selects_the_second_places_the_cursor(fields):
    for field in fields:
        _click(field)
        assert field.selectedText() == "0.0"
        QTest.qWait(QApplication.doubleClickInterval() + 50)
        _click(field)
        assert field.selectedText() == ""


def test_a_typed_value_stays_unselected_when_the_focus_comes_back(fields):
    first, second = fields
    QTest.keyClicks(first, "1.")
    second.setFocus()
    first.setFocus()
    QTest.keyClicks(first, "5")
    assert first.text() == "1.5"


def test_a_click_after_the_focus_was_elsewhere_selects_again(fields):
    first, second = fields
    QTest.keyClicks(first, "1.5")
    _click(second)
    _click(first)
    QTest.keyClicks(first, "2")
    assert first.text() == "2"

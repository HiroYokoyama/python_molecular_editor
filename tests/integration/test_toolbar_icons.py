"""Select and the charge tools are icons on the main toolbar of the real window."""

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QToolBar


def _button(window, mode):
    action = window.init_manager.mode_actions[mode]
    (button,) = [
        found
        for bar in window.findChildren(QToolBar)
        if (found := bar.widgetForAction(action)) is not None
    ]
    return action, button


@pytest.mark.parametrize("mode", ["select", "charge_plus", "charge_minus"])
def test_button_shows_only_an_icon_and_says_its_name(window, mode):
    action, button = _button(window, mode)

    assert not action.icon().isNull()
    assert button.toolButtonStyle() == Qt.ToolButtonStyle.ToolButtonIconOnly
    # The overflow menu and screen readers still use the words.
    assert action.text() and action.toolTip()


def test_icons_differ(window):
    actions = window.init_manager.mode_actions
    images = [
        actions[mode].icon().pixmap(32).toImage()
        for mode in ("select", "charge_plus", "charge_minus")
    ]
    assert images[0] != images[1] != images[2] != images[0]


def test_button_still_selects_its_tool(window):
    for mode in ("charge_plus", "charge_minus", "select"):
        _, button = _button(window, mode)
        button.click()
        assert window.init_manager.scene.mode == mode
        assert button.isChecked()

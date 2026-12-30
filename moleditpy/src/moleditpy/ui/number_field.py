#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QFocusEvent, QMouseEvent
from PySide6.QtWidgets import QLineEdit


class NumberField(QLineEdit):
    """Field for a number, whose value is replaced by what the user types.

    The value is selected when the field gets the focus and by the first click.
    Otherwise a 3 typed into "0.0" reads 0.03. A second click places the cursor.
    """

    def __init__(self, text: str = "") -> None:
        """Create the field with *text* as its value."""
        super().__init__(text)
        self._select_on_click = True

    def focusInEvent(self, event: QFocusEvent) -> None:
        """Select a value that the user has not typed."""
        super().focusInEvent(event)
        self._select_on_click = True
        if not self.isModified():
            self.selectAll()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        """Select the value on the first click after the field got the focus.

        The middle button pastes at the clicked place on Linux, so it does not.
        """
        super().mousePressEvent(event)
        if self._select_on_click and event.button() == Qt.MouseButton.LeftButton:
            self._select_on_click = False
            self.selectAll()

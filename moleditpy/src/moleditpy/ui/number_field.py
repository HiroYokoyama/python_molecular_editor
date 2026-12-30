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

from typing import Optional

from PySide6.QtCore import Qt
from PySide6.QtGui import QFocusEvent, QMouseEvent
from PySide6.QtWidgets import QLineEdit


class NumberField(QLineEdit):
    """Field for a number, whose value is replaced by what the user types.

    The value is selected when the field gets the focus, by the first click, on
    Enter and when the program sets a new one. Otherwise a 3 typed into "0.0"
    reads 0.03. A second click, or one after typing, places the cursor.
    """

    def __init__(self, text: str = "") -> None:
        """Create the field with *text* as its value."""
        super().__init__(text)
        self._select_on_click = True
        self.textEdited.connect(self._place_cursor_on_click)
        self.returnPressed.connect(self._select_value)

    def _place_cursor_on_click(self) -> None:
        """Let the next click place the cursor."""
        self._select_on_click = False

    def _select_value(self) -> None:
        """Let the next number replace the value."""
        self._select_on_click = True
        self.selectAll()

    def setText(self, text: Optional[str]) -> None:
        """Show *text*, selected if the user is in the field."""
        super().setText(text)
        if self.hasFocus():
            self._select_value()

    def keep_typing(self, text: str, cursor: int) -> None:
        """Put back *text*, which the user has not finished, after a refresh."""
        super().setText(text)
        self.setCursorPosition(cursor)
        self.setModified(True)
        self._place_cursor_on_click()

    def focusInEvent(self, event: QFocusEvent) -> None:
        """Select a value that the user has not typed."""
        super().focusInEvent(event)
        self._select_on_click = True
        if not self.isModified():
            self.selectAll()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        """Select the value on the first click, unless a part was marked.

        On the release: Qt takes a selection made on the press for the start of
        a drag. The middle button pastes at the clicked place on Linux.
        """
        super().mouseReleaseEvent(event)
        if self._select_on_click and event.button() == Qt.MouseButton.LeftButton:
            self._select_on_click = False
            if not self.hasSelectedText():
                self.selectAll()

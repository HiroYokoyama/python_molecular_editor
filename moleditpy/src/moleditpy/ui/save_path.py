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

import os
from typing import Any

from PySide6.QtWidgets import QMessageBox, QWidget


def confirm_overwrite(host: Any, path: str) -> bool:
    """Ask before replacing *path*; True at once if there is no such file."""
    if not os.path.exists(path):
        return True
    reply = QMessageBox.question(
        host if isinstance(host, QWidget) else None,
        "Replace File?",
        f"{os.path.basename(path)} already exists.\nDo you want to replace it?",
        QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
        QMessageBox.StandardButton.No,
    )
    return bool(reply == QMessageBox.StandardButton.Yes)


def complete_save_path(host: Any, file_path: str, extension: str) -> str:
    """Return the path of a save dialog with *extension*, or "" to write nothing.

    The dialog has asked about the name it returns. Only a name completed here
    is new to it, so only then is the user asked about an existing file.
    """
    if not file_path or file_path.lower().endswith(extension):
        return file_path
    file_path += extension
    return file_path if confirm_overwrite(host, file_path) else ""


def check_writable(path: str) -> None:
    """Raise OSError if *path* is an existing file that may not be changed."""
    if os.path.exists(path):
        with open(path, "r+b"):
            pass

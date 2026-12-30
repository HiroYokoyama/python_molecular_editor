#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

import logging
from typing import Any, List, Optional, Union, TYPE_CHECKING

import numpy as np
from PySide6.QtCore import QEvent, QObject, Qt, QTimer
from PySide6.QtGui import QCloseEvent, QKeyEvent
from PySide6.QtWidgets import QDialog, QWidget
from rdkit import Chem, Geometry

from .dialog_3d_picking_mixin import Dialog3DPickingMixin
from .number_field import NumberField

if TYPE_CHECKING:
    from .main_window import MainWindow


class SelectionList(List[int]):
    """Order-preserving list that compares equal to sets/lists/tuples of same elements."""

    def __eq__(self, other: object) -> bool:
        """Compare by membership, ignoring order."""
        if isinstance(other, (set, list, tuple)):
            return set(self) == set(other)
        return super().__eq__(other)

    def add(self, item: int) -> None:
        """Append item only if not already present."""
        if item not in self:
            self.append(item)

    def update(self, items: Any) -> None:
        """Append each item that is not already present."""
        for item in items:
            self.add(item)


class BasePickingDialog(QDialog, Dialog3DPickingMixin):
    """
    Base class for any dialog requiring 3D atom picking.
    Provides standard cleanup and event handling for picking filters and labels.
    """

    def __init__(
        self,
        mol: Chem.Mol,
        main_window: "MainWindow",
        parent: Optional[QWidget] = None,
    ) -> None:
        """Initialize base atom picking dialog."""
        QDialog.__init__(self, parent)
        Dialog3DPickingMixin.__init__(self)
        self.mol = mol
        self.main_window = main_window
        self._invalidated = False
        self._geometry_refresh_timer = QTimer(self)
        self._geometry_refresh_timer.setSingleShot(True)
        self._geometry_refresh_timer.timeout.connect(self._refresh_geometry_display)
        self._molecule_modified = (
            False  # Track if any modifications were made during this session
        )

    def eventFilter(self, obj: Optional[QObject], event: Optional[QEvent]) -> bool:
        """Route picking events while keeping Qt's native class first in the MRO."""
        return Dialog3DPickingMixin.eventFilter(self, obj, event)

    def invalidate_molecule(self) -> None:
        """Close a dialog bound to a replaced molecule without recording an edit."""
        self._invalidated = True
        self._molecule_modified = False
        self.setEnabled(False)
        self.reject()

    def keyPressEvent(self, event: Optional[QKeyEvent]) -> None:
        """Standard keyboard handler: Enter/Return triggers 'Apply'."""
        if event is None:
            return
        if event.key() == Qt.Key.Key_Return or event.key() == Qt.Key.Key_Enter:
            if hasattr(self, "apply_button") and self.apply_button.isEnabled():
                # Call the apply method (must be implemented by subclass or connected)
                self.apply_button.click()
            event.accept()
        else:
            QDialog.keyPressEvent(self, event)

    def closeEvent(self, event: Optional[QCloseEvent]) -> None:
        """Cleanup on window close."""
        self._geometry_refresh_timer.stop()
        self.clear_atom_labels()
        self.disable_picking()
        if event is not None:
            super().closeEvent(event)

    def reject(self) -> None:
        """Cleanup on cancel."""
        self._geometry_refresh_timer.stop()
        self.clear_atom_labels()
        self.disable_picking()
        super().reject()

    def accept(self) -> None:
        """Cleanup on OK."""
        self._geometry_refresh_timer.stop()
        self.clear_atom_labels()
        self.disable_picking()
        super().accept()

    def _update_molecule_geometry(
        self, positions: Union[np.ndarray, dict[int, np.ndarray]]
    ) -> None:
        """
        Update the molecule's conformer and the 3D position cache, then redraw.
        :param positions: A numpy array or dictionary of all atom positions.
        """
        if self._invalidated:
            return
        field = self._field_being_typed()
        if field is not None:
            field.setModified(False)  # its number is applied now
        conf = self.mol.GetConformer()
        num_atoms = conf.GetNumAtoms()

        # 1. Update RDKit Conformer
        if isinstance(positions, dict):
            for i, p in positions.items():
                conf.SetAtomPosition(
                    i, Geometry.Point3D(float(p[0]), float(p[1]), float(p[2]))
                )
        else:
            for i in range(num_atoms):
                p = positions[i]
                conf.SetAtomPosition(
                    i, Geometry.Point3D(float(p[0]), float(p[1]), float(p[2]))
                )

        # 2. Update 3D Visualization cache
        try:
            cache = self.main_window.view_3d_manager.atom_positions_3d
            if cache is not None:
                if isinstance(positions, dict):
                    for i, p in positions.items():
                        cache[i] = p
                else:
                    cache[:] = positions[:]
        except (AttributeError, ValueError, TypeError, IndexError):
            # If for some reason the cache is incompatible, draw_molecule_3d below will rebuild it
            # Safe defensive fallback catching AttributeError, ValueError, TypeError, IndexError
            logging.debug("Suppressed non-critical error", exc_info=True)

        # 3. Redraw molecule
        self.main_window.view_3d_manager.draw_molecule_3d(self.mol)
        self._molecule_modified = True

        # 4. Refresh display (deferred to ensure stability)
        self._geometry_refresh_timer.start(200)

        # 5. Refresh chiral/cis-trans labels if applicable
        self.main_window.view_3d_manager.update_chiral_labels()

    def _field_being_typed(self) -> Optional[NumberField]:
        """The field with a number that the user typed and has not applied."""
        field = self.focusWidget()
        return field if isinstance(field, NumberField) and field.isModified() else None

    def refresh_after_move(self) -> None:
        """Show labels and values for the atoms where they are now."""
        if hasattr(self, "show_atom_labels"):
            self.show_atom_labels()
        self._refresh_geometry_display()

    def _refresh_geometry_display(self) -> None:
        """Refresh labels and rendering while this dialog still owns its molecule."""
        if self._invalidated:
            return
        is_dragging = getattr(self, "_slider_dragging", False)

        if is_dragging and hasattr(self, "show_atom_labels"):
            self.show_atom_labels()
        elif hasattr(self, "update_display"):
            field = self._field_being_typed()
            typed = (field.text(), field.cursorPosition()) if field else None
            self.update_display()
            if field is not None and typed is not None:
                field.keep_typing(*typed)

        plotter = self.main_window.view_3d_manager.plotter
        if plotter is not None:
            plotter.render()

    def _push_undo(self) -> None:
        """Centralized undo logic to push current state to the undo stack."""
        if self._invalidated:
            return
        self.main_window.edit_actions_manager.push_undo_state()
        self._molecule_modified = False
        self.main_window.edit_3d_manager.refresh_3d_edit_dialogs(moved_by=self)

    def done(self, result: int) -> None:
        """Override done to push a final undo state if the molecule was modified."""
        if self._molecule_modified:
            self._push_undo()
        super().done(result)

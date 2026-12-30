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
import time
from typing import TYPE_CHECKING, Any, Optional, Tuple, Union

import numpy as np
from PySide6.QtWidgets import QLineEdit, QSlider, QWidget
from rdkit import Chem

from .base_picking_dialog import BasePickingDialog
from ..utils.finite_float import finite_float

if TYPE_CHECKING:
    from .main_window import MainWindow


def wrap_angle(degrees: float) -> float:
    """Bring *degrees* into -180..180, leaving both ends as they are.

    180 and -180 are the same angle, but reached by opposite turns.
    """
    return degrees if abs(degrees) <= 180 else (degrees + 180) % 360 - 180


class GeometryBaseDialog(BasePickingDialog):
    """
    Base class for dialogs that adjust a single numerical value (Length, Angle, Dihedral).
    Handles synchronization between QLineEdit and QSlider and real-time 3D updates.
    """

    def __init__(
        self,
        mol: Chem.Mol,
        main_window: "MainWindow",
        parent: Optional[QWidget] = None,
    ) -> None:
        """Initialize base geometry manipulation dialog."""
        super().__init__(mol, main_window, parent)
        self._slider_dragging = False
        self._snapshot_positions = None
        # Positions this dialog last wrote, to recognise edits made elsewhere.
        self._last_written_positions: Any = None
        # When the last slider step ended, and the undo state it made
        self._last_step: Tuple[float, Any] = (0.0, None)

    def _update_molecule_geometry(
        self, positions: Union[np.ndarray, dict[int, np.ndarray]]
    ) -> None:
        """Write *positions* and remember them as this dialog's own edit."""
        super()._update_molecule_geometry(positions)
        try:
            self._last_written_positions = np.asarray(
                self.mol.GetConformer().GetPositions(), dtype=float
            ).copy()
        except (AttributeError, RuntimeError, TypeError, ValueError):
            self._last_written_positions = None

    def _drop_stale_positions(self) -> None:
        """Re-capture saved positions when the molecule was moved elsewhere.

        The dialogs build each update from saved positions (the slider
        snapshot, and for angles and dihedrals the selection baseline) so the
        rotation axis stays stable. The dialog is modeless, though: after an
        optimization, an undo or another geometry dialog moves atoms, applying
        from the old copy would silently revert every one of those moves.
        """
        try:
            current = np.asarray(self.mol.GetConformer().GetPositions(), dtype=float)
        except (AttributeError, RuntimeError, TypeError, ValueError):
            return
        if current.ndim != 2:
            return
        baseline = getattr(self, "_baseline_positions", None)
        for known in (self._last_written_positions, self._snapshot_positions, baseline):
            if (
                isinstance(known, np.ndarray)
                and known.shape == current.shape
                and np.allclose(known, current, atol=1e-6)
            ):
                return
        if self._snapshot_positions is not None:
            self._snapshot_positions = current.copy()
        if baseline is not None:
            self._baseline_positions = current.copy()
        self._last_written_positions = None

    def _rebase_on_current_positions(self) -> None:
        """Start further edits from the geometry that is on screen now.

        Every update is built from the saved positions, so after a change of
        the movement option the old ones would take back what the previous
        option had moved.
        """
        current = np.asarray(self.mol.GetConformer().GetPositions(), dtype=float)
        if self._snapshot_positions is not None:
            self._snapshot_positions = current.copy()
        if getattr(self, "_baseline_positions", None) is not None:
            self._baseline_positions = current.copy()

    def refresh_after_move(self) -> None:
        """Also start the next edit from the new geometry."""
        self._rebase_on_current_positions()
        super().refresh_after_move()

    def _sync_input_to_slider(
        self,
        val: Union[str, float],
        slider: QSlider,
        scale: float = 1.0,
        wrap: bool = False,
    ) -> None:
        """Sync a numerical value from input text to the slider."""
        try:
            # finite_float: "inf" typed live would overflow int(round(...)).
            f_val = finite_float(str(val))
            if wrap:
                f_val = wrap_angle(f_val)

            scaled = max(slider.minimum(), min(slider.maximum(), f_val * scale))
            was_blocked = slider.blockSignals(True)
            try:
                slider.setValue(int(round(scaled)))
            finally:
                slider.blockSignals(was_blocked)
        except (ValueError, TypeError):
            # Safe defensive fallback catching ValueError, TypeError
            logging.debug("Suppressed non-critical error", exc_info=True)

    def on_slider_pressed(self) -> None:
        """Prepare for a slider drag operation by saving a geometry snapshot."""
        if not self._is_selection_complete():
            return

        self._slider_dragging = True

        # Capture geometry snapshot to ensure stable axes during rotation/dragging
        self._snapshot_positions = self.mol.GetConformer().GetPositions().copy()

    def on_slider_released(self) -> None:
        """Finalize a slider drag operation."""
        self._slider_dragging = False
        if self._invalidated:
            return
        # Snapshot is usually kept until selection changes to preserve turn direction,
        # but subclasses can override this behavior if needed.
        self.main_window.view_3d_manager.draw_molecule_3d(self.mol)
        if hasattr(self.main_window.view_3d_manager, "update_chiral_labels"):
            self.main_window.view_3d_manager.update_chiral_labels()
        # The inputs are left alone during the drag; refresh them now.
        self._geometry_refresh_timer.start(200)
        if self._molecule_modified:
            self._push_undo()

    def on_slider_value_changed_click(
        self, value: int, input_box: QLineEdit, scale: float = 1.0
    ) -> None:
        """
        Handle a discrete value change (e.g., clicking on the slider rail).
        Triggers a geometric update and saves undo state.
        """
        if self._slider_dragging:
            return  # Handled by on_slider_moved

        if not self._is_selection_complete():
            return

        # Ensure snapshot exists for consistency
        if self._snapshot_positions is None:
            self._snapshot_positions = self.mol.GetConformer().GetPositions().copy()

        input_box.blockSignals(True)
        input_box.setText(f"{value / scale:.3f}")
        input_box.blockSignals(False)

        self.apply_geometry_update(float(value / scale))

        if hasattr(self.main_window.view_3d_manager, "update_chiral_labels"):
            self.main_window.view_3d_manager.update_chiral_labels()
        if self._molecule_modified:
            self._push_step()

    def _push_step(self) -> None:
        """Record a slider step: many of a held key or the wheel are one edit."""
        manager = self.main_window.edit_actions_manager
        time_of_last, state_of_last = self._last_step
        if (
            time.monotonic() - time_of_last < 0.5
            and manager.undo_stack
            and manager.undo_stack[-1] is state_of_last
        ):
            manager.undo_stack.pop()
        before = manager.undo_stack[-1] if manager.undo_stack else None
        self._push_undo()
        state = manager.undo_stack[-1] if manager.undo_stack else None
        self._last_step = (time.monotonic(), None if state is before else state)

    def on_slider_moved_realtime(
        self, value: int, input_box: QLineEdit, scale: float = 1.0
    ) -> None:
        """Update geometry in real-time as the slider is dragged."""
        if not self._is_selection_complete():
            return

        input_box.blockSignals(True)
        input_box.setText(f"{value / scale:.3f}")
        input_box.blockSignals(False)

        self.apply_geometry_update(float(value / scale))

    def _is_selection_complete(self) -> bool:
        """Must be implemented by subclass to check if enough atoms are picked."""
        raise NotImplementedError

    def apply_geometry_update(self, new_value: float) -> None:  # pylint: disable=arguments-renamed
        """Must be implemented by subclass to perform the actual RdKit/Numpy update."""
        raise NotImplementedError

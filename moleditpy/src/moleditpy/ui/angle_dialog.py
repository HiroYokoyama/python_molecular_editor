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
import logging

from typing import Any, TYPE_CHECKING, Optional, Sequence

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QRadioButton,
    QSlider,
    QVBoxLayout,
    QWidget,
)
from rdkit import Chem

from .geometry_base_dialog import GeometryBaseDialog, wrap_angle
from .number_field import NumberField
from ..core.mol_geometry import (
    adjust_bond_angle,
    calc_angle_deg,
    get_connected_group,
)
from ..utils.suppress_log import suppress_log
from ..utils.finite_float import finite_float

if TYPE_CHECKING:
    from .main_window import MainWindow


class AngleDialog(GeometryBaseDialog):
    """Dialog for interactively viewing and adjusting a bond angle."""

    def __init__(
        self,
        mol: Chem.Mol,
        main_window: "MainWindow",
        preselected_atoms: Optional[Sequence[int]] = None,
        parent: Optional[QWidget] = None,
    ) -> None:
        """Initialize bond angle adjustment dialog."""
        super().__init__(mol, main_window, parent)
        self._baseline_positions: Any = None
        self._snapshot_positions = None
        # The slider reaches the far side of atoms 1-2 as negative angles.
        # -1.0 while the structure (or the baseline) is on that side of the
        # plane the edits started from.
        self._angle_sign = 1.0
        self._baseline_sign = 1.0
        self.angle_input: Any = None
        self.angle_label: Any = None
        self.angle_slider: Any = None
        self.apply_button: Any = None
        self.both_groups_radio: Any = None
        self.clear_button: Any = None
        self.picker_connection = None
        self.rotate_atom_radio: Any = None
        self.rotate_group_radio: Any = None
        self.selection_label: Any = None
        self.atom1_idx: Optional[int] = None
        self.atom2_idx: Optional[int] = None  # vertex atom
        self.atom3_idx: Optional[int] = None

        # Set preselected atoms
        if preselected_atoms and len(preselected_atoms) >= 3:
            self.atom1_idx = preselected_atoms[0]
            self.atom2_idx = preselected_atoms[1]  # vertex
            self.atom3_idx = preselected_atoms[2]
            self._capture_baseline()

        self.init_ui()

    def init_ui(self) -> None:
        """Build the angle adjustment UI with atom picker, slider, and input field."""
        self.setWindowTitle("Adjust Angle")
        self.setModal(False)
        layout = QVBoxLayout(self)

        # Instructions
        instruction_label = QLabel(
            "Click three atoms in order: first-vertex-third. The angle around the vertex atom will be adjusted."
        )
        instruction_label.setWordWrap(True)
        layout.addWidget(instruction_label)

        # Selected atoms display
        self.selection_label = QLabel("No atoms selected")
        layout.addWidget(self.selection_label)

        # Current angle display
        self.angle_label = QLabel("")
        layout.addWidget(self.angle_label)

        # New angle input
        angle_layout = QHBoxLayout()
        angle_layout.addWidget(QLabel("New angle (degrees):"))
        self.angle_input = NumberField()
        self.angle_input.setPlaceholderText("109.5")
        self.angle_input.textChanged.connect(self.on_angle_input_changed)
        angle_layout.addWidget(self.angle_input)

        self.angle_slider = QSlider(Qt.Orientation.Horizontal)
        self.angle_slider.setMinimum(-180)
        self.angle_slider.setMaximum(180)
        self.angle_slider.setValue(109)
        self.angle_slider.setTickPosition(QSlider.TickPosition.TicksBelow)
        self.angle_slider.setTickInterval(45)
        self.angle_slider.setEnabled(False)

        # Connect to base class real-time handlers
        self.angle_slider.sliderPressed.connect(self.on_slider_pressed)
        self.angle_slider.sliderMoved.connect(
            lambda v: self.on_slider_moved_realtime(v, self.angle_input, 1.0)
        )
        self.angle_slider.sliderReleased.connect(self.on_slider_released)
        self.angle_slider.valueChanged.connect(
            lambda v: self.on_slider_value_changed_click(v, self.angle_input, 1.0)
        )

        layout.addLayout(angle_layout)
        layout.addWidget(self.angle_slider)

        # Movement options
        group_box = QWidget()
        group_layout = QVBoxLayout(group_box)
        group_layout.addWidget(QLabel("Rotation Options:"))

        self.rotate_group_radio = QRadioButton(
            "Atom 1,2: Fixed, Atom 3: Rotate connected group"
        )
        self.rotate_group_radio.setChecked(True)
        group_layout.addWidget(self.rotate_group_radio)

        self.rotate_atom_radio = QRadioButton(
            "Atom 1,2: Fixed, Atom 3: Rotate atom only"
        )
        group_layout.addWidget(self.rotate_atom_radio)

        self.both_groups_radio = QRadioButton("Vertex fixed: Both arms rotate equally")
        group_layout.addWidget(self.both_groups_radio)

        for option in (
            self.rotate_group_radio,
            self.rotate_atom_radio,
            self.both_groups_radio,
        ):
            option.toggled.connect(lambda _on: self._rebase_on_current_positions())

        layout.addWidget(group_box)

        # Buttons
        button_layout = QHBoxLayout()
        self.clear_button = QPushButton("Clear Selection")
        self.clear_button.clicked.connect(self.clear_selection)
        button_layout.addWidget(self.clear_button)

        button_layout.addStretch()

        self.apply_button = QPushButton("Apply")
        self.apply_button.clicked.connect(self.apply_changes)
        self.apply_button.setEnabled(False)
        button_layout.addWidget(self.apply_button)

        close_button = QPushButton("Close")
        close_button.clicked.connect(self.reject)
        button_layout.addWidget(close_button)

        layout.addLayout(button_layout)

        # Connect to main window's picker
        self.picker_connection = None
        self.enable_picking()

        # Update display if atoms are preselected
        if self.atom1_idx is not None:
            self.show_atom_labels()
            self.update_display()

    def _capture_baseline(self) -> None:
        """Remember the start geometry of a complete selection."""
        self._baseline_positions = self.mol.GetConformer().GetPositions().copy()
        self._angle_sign = 1.0
        self._baseline_sign = 1.0

    def _drop_stale_positions(self) -> None:
        """Keep the sign of the angle with a re-captured baseline."""
        before = self._baseline_positions
        super()._drop_stale_positions()
        if self._baseline_positions is not before:
            self._baseline_sign = self._angle_sign

    def _rebase_on_current_positions(self) -> None:
        """Keep the sign of the angle with the new baseline."""
        super()._rebase_on_current_positions()
        self._baseline_sign = self._angle_sign

    def refresh_after_move(self) -> None:
        """Count the angle from the new geometry, as if just picked."""
        if not self._slider_dragging:
            self._angle_sign = 1.0
        super().refresh_after_move()

    def on_atom_picked(self, atom_idx: int) -> None:
        """Handle atom picking event in the 3D view."""
        # Deselection logic: if already selected, remove and shift down
        if atom_idx == self.atom1_idx:
            self.atom1_idx = self.atom2_idx
            self.atom2_idx = self.atom3_idx
            self.atom3_idx = None
            self._snapshot_positions = None
        elif atom_idx == self.atom2_idx:
            self.atom2_idx = self.atom3_idx
            self.atom3_idx = None
            self._snapshot_positions = None
        elif atom_idx == self.atom3_idx:
            self.atom3_idx = None
            self._snapshot_positions = None
        else:
            # Selection logic
            if self.atom1_idx is None:
                self.atom1_idx = atom_idx
            elif self.atom2_idx is None:
                self.atom2_idx = atom_idx
            elif self.atom3_idx is None:
                self.atom3_idx = atom_idx
                # Capture the ABSOLUTE baseline for this selection session.
                # This prevents 'direction change' drift during multiple slider drags.
                self._capture_baseline()
                self._snapshot_positions = self._baseline_positions.copy()
            else:
                # Reset and start over
                self.atom1_idx = atom_idx
                self.atom2_idx = None
                self.atom3_idx = None
                self._snapshot_positions = None

        self.update_display()

    def clear_selection(self) -> None:
        """Clear the current atom selection."""
        self.atom1_idx = None
        self.atom2_idx = None  # vertex atom
        self.atom3_idx = None
        self._baseline_positions = None
        self._snapshot_positions = None
        self.clear_selection_labels()
        self.update_display()

    def show_atom_labels(self) -> None:
        """Display labels on the selected atoms."""
        selected_atoms = [self.atom1_idx, self.atom2_idx, self.atom3_idx]
        labels = ["1", "2", "3"]
        pairs = [
            (idx, labels[i]) for i, idx in enumerate(selected_atoms) if idx is not None
        ]
        self.show_atom_labels_for(pairs)

    def update_display(self) -> None:
        """Update the UI display."""
        # Clear existing labels
        self.clear_selection_labels()

        if self.atom1_idx is None:
            self.selection_label.setText("No atoms selected")
            self.angle_label.setText("")
            self.apply_button.setEnabled(False)
            self._snapshot_positions = None
            # Clear angle input when no selection
            try:
                self.angle_input.blockSignals(True)
                self.angle_input.clear()
                self.angle_input.blockSignals(False)
                self.angle_slider.blockSignals(True)
                self.angle_slider.setValue(109)
                self.angle_slider.setEnabled(False)
                self.angle_slider.blockSignals(False)
            except (AttributeError, RuntimeError, ValueError, TypeError):
                # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
                logging.debug("Suppressed non-critical error", exc_info=True)
        elif self.atom2_idx is None:
            symbol1 = self.mol.GetAtomWithIdx(self.atom1_idx).GetSymbol()
            self.selection_label.setText(
                f"First atom: {symbol1} (index {self.atom1_idx})"
            )
            self.angle_label.setText("")
            self.apply_button.setEnabled(False)
            self._snapshot_positions = None
            # Add labels
            self.add_selection_label(self.atom1_idx, "1")
            # Clear angle input while selection is incomplete
            try:
                self.angle_input.blockSignals(True)
                self.angle_input.clear()
                self.angle_input.blockSignals(False)
                self.angle_slider.blockSignals(True)
                self.angle_slider.setValue(109)
                self.angle_slider.setEnabled(False)
                self.angle_slider.blockSignals(False)
            except (AttributeError, RuntimeError, ValueError, TypeError):
                # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
                logging.debug("Suppressed non-critical error", exc_info=True)
        elif self.atom3_idx is None:
            symbol1 = self.mol.GetAtomWithIdx(self.atom1_idx).GetSymbol()
            symbol2 = self.mol.GetAtomWithIdx(self.atom2_idx).GetSymbol()
            self.selection_label.setText(
                f"Selected: {symbol1}({self.atom1_idx}) - {symbol2}({self.atom2_idx}) - ?"
            )
            self.angle_label.setText("")
            self.apply_button.setEnabled(False)
            self._snapshot_positions = None
            # Add labels
            self.add_selection_label(self.atom1_idx, "1")
            self.add_selection_label(self.atom2_idx, "2")
            # Clear angle input while selection is incomplete
            try:
                self.angle_input.blockSignals(True)
                self.angle_input.clear()
                self.angle_input.blockSignals(False)
                self.angle_slider.blockSignals(True)
                self.angle_slider.setValue(109)
                self.angle_slider.setEnabled(False)
                self.angle_slider.blockSignals(False)
            except (AttributeError, RuntimeError, ValueError, TypeError):
                # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
                logging.debug("Suppressed non-critical error", exc_info=True)
        else:
            symbol1 = self.mol.GetAtomWithIdx(self.atom1_idx).GetSymbol()
            symbol2 = self.mol.GetAtomWithIdx(self.atom2_idx).GetSymbol()
            symbol3 = self.mol.GetAtomWithIdx(self.atom3_idx).GetSymbol()
            self.selection_label.setText(
                f"Angle: {symbol1}({self.atom1_idx}) - {symbol2}({self.atom2_idx}) - {symbol3}({self.atom3_idx})"
            )

            # Calculate current angle
            current_angle = self.calculate_angle()
            self.angle_label.setText(f"Current angle: {current_angle:.2f}°")
            self.apply_button.setEnabled(True)
            # Update angle input box and slider
            try:
                # Update input box and slider only if not dragging
                if not self._slider_dragging:
                    self.angle_input.blockSignals(True)
                    # Signed like the slider: Apply reads this value back.
                    signed_angle = self._angle_sign * current_angle
                    self.angle_input.setText(f"{signed_angle:.2f}")
                    self.angle_input.blockSignals(False)

                    slider_val = int(round(signed_angle))
                    if self.angle_slider.value() != slider_val:
                        self.angle_slider.blockSignals(True)
                        self.angle_slider.setValue(slider_val)
                        self.angle_slider.blockSignals(False)
                    self.angle_slider.setEnabled(True)
                else:
                    self.angle_slider.setEnabled(True)
            except (AttributeError, RuntimeError, TypeError):
                # Safe defensive fallback catching AttributeError, RuntimeError, TypeError
                logging.debug("Suppressed non-critical error", exc_info=True)

            # Add labels
            self.add_selection_label(self.atom1_idx, "1")
            self.add_selection_label(self.atom2_idx, "2")
            self.add_selection_label(self.atom3_idx, "3")

    def calculate_angle(self) -> float:
        """Calculate the current bond angle."""
        if self.atom1_idx is None or self.atom2_idx is None or self.atom3_idx is None:
            return 0.0
        conf = self.mol.GetConformer()
        pos1 = conf.GetAtomPosition(self.atom1_idx)
        pos2 = conf.GetAtomPosition(self.atom2_idx)  # vertex
        pos3 = conf.GetAtomPosition(self.atom3_idx)
        return calc_angle_deg(pos1, pos2, pos3)

    def on_angle_input_changed(self, text: str) -> None:
        """Line edit text changed, update slider."""
        if not self.angle_input.isEnabled() or not self.apply_button.isEnabled():
            return
        self._sync_input_to_slider(text, self.angle_slider, 1.0, wrap=True)

    def apply_changes(self) -> None:
        """Apply the angle changes to the molecule."""
        if not self._is_selection_complete():
            return

        try:
            raw_angle = finite_float(self.angle_input.text())
            # Automatic Range Wrapping
            new_angle = wrap_angle(raw_angle)

            # Formally update the input to reflect wrapping
            self.angle_input.blockSignals(True)
            self.angle_input.setText(f"{new_angle:.2f}")
            self.angle_input.blockSignals(False)
            self._snapshot_positions = None
        except ValueError:
            QMessageBox.warning(self, "Invalid Input", "Please enter a valid number.")
            return

        # Apply the update
        self.apply_geometry_update(new_angle)

        # Push Undo state AFTER modification
        self._push_undo()

    def _is_selection_complete(self) -> bool:
        """Check whether required three atoms have been picked."""
        return (
            self.atom1_idx is not None
            and self.atom2_idx is not None
            and self.atom3_idx is not None
        )

    def apply_geometry_update(self, new_angle_deg: float) -> None:  # pylint: disable=arguments-renamed
        """Adjust the bond angle."""
        self._drop_stale_positions()
        conf = self.mol.GetConformer()

        # Use baseline positions (fixed for dialog session) to keep the rotation axis stable.
        if (
            hasattr(self, "_baseline_positions")
            and self._baseline_positions is not None
        ):
            positions = self._baseline_positions.copy()
        elif self._snapshot_positions is not None:
            positions = self._snapshot_positions.copy()
        else:
            positions = conf.GetPositions()

        if self.atom1_idx is None or self.atom2_idx is None or self.atom3_idx is None:
            return
        idx_a: int = self.atom1_idx
        idx_b: int = self.atom2_idx  # vertex
        idx_c: int = self.atom3_idx

        # Calculate baseline angle from the POSITIONS we are working on (important for snapshot stability)
        p_a, p_b, p_c = positions[idx_a], positions[idx_b], positions[idx_c]
        baseline_angle = calc_angle_deg(p_a, p_b, p_c)
        target_angle = self._baseline_sign * new_angle_deg

        if self.both_groups_radio.isChecked():
            # Both arms rotate equally (half angle each)
            # Use baseline_angle from snapshot to avoid drift/jumps
            half_angle = (baseline_angle + target_angle) / 2.0

            group1 = get_connected_group(self.mol, idx_a, exclude=idx_b)
            group3 = get_connected_group(self.mol, idx_c, exclude=idx_b)

            # Turn each arm half way from the start positions: a normal taken
            # after the first arm has moved can point the other way.
            arm1 = positions.copy()
            # Arms on top of each other have no normal of their own, so both
            # would turn the same way round.
            normal = np.cross(p_a - p_b, p_c - p_b)
            on_top = baseline_angle < 90 and np.linalg.norm(normal) < 1e-12
            half_angle1 = -half_angle if on_top else half_angle
            adjust_bond_angle(arm1, idx_c, idx_b, idx_a, half_angle1, group1)
            adjust_bond_angle(positions, idx_a, idx_b, idx_c, half_angle, group3)
            positions[list(group1)] = arm1[list(group1)]
        elif self.rotate_atom_radio.isChecked():
            # Move only atom C
            adjust_bond_angle(
                positions,
                idx_a,
                idx_b,
                idx_c,
                target_angle,
                {idx_c},
            )
        else:
            # Default: rotate atom C and its connected sub-structure
            atoms_to_move = get_connected_group(
                self.mol,
                idx_c,
                exclude=idx_b,
            )
            adjust_bond_angle(
                positions,
                idx_a,
                idx_b,
                idx_c,
                target_angle,
                atoms_to_move,
            )

        achieved = calc_angle_deg(positions[idx_a], positions[idx_b], positions[idx_c])

        # Write updated positions back using inherited helper
        self._update_molecule_geometry(positions)
        if abs(achieved - abs(new_angle_deg)) < 0.5:  # not refused, as in a ring
            self._angle_sign = -1.0 if new_angle_deg < 0 else 1.0

        self._warn_if_angle_not_applied(new_angle_deg, achieved)

    def _warn_if_angle_not_applied(self, requested: float, achieved: float) -> None:
        """Tell the user when the requested angle could not be reached.

        For an angle inside a ring the connected group reached from one arm
        comes back around and contains all three atoms, so they rotate
        together and the angle is unchanged. Leaving the old value silently
        looks like the edit was applied.
        """
        # A negative request is the same angle on the other side of atoms 1-2.
        if abs(achieved - abs(requested)) < 0.5:
            return
        with suppress_log(AttributeError, RuntimeError, TypeError):
            status_bar = self.main_window.statusBar()
            if status_bar is None:
                return
            status_bar.showMessage(
                f"Angle unchanged ({achieved:.2f} deg): the three atoms rotate "
                "together, which happens for an angle inside a ring.",
                5000,
            )

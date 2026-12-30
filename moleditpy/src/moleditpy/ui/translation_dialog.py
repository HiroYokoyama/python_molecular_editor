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
from typing import Any

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .base_picking_dialog import BasePickingDialog
from .number_field import NumberField
from ..utils.finite_float import finite_float

_TAB_ABSOLUTE = 0
_TAB_DELTA = 1


class TranslationDialog(BasePickingDialog):
    """Dialog for translating selected atoms either absolutely or relatively."""

    def __init__(
        self,
        mol: Any,
        main_window: Any,
        preselected_atoms: Any = None,
        parent: Any = None,
    ) -> None:
        """Initialize 3D translation dialog."""
        super().__init__(mol, main_window, parent)
        self.selected_atoms = set()

        # Predefine widgets to satisfy pylint W0201
        self.abs_selection_label: Any = None
        self.abs_x_input: Any = None
        self.abs_y_input: Any = None
        self.abs_z_input: Any = None
        self.move_mol_checkbox: Any = None
        self.abs_apply_btn: Any = None
        self.delta_selection_label: Any = None
        self.dx_input: Any = None
        self.dy_input: Any = None
        self.dz_input: Any = None
        self.apply_button: Any = None

        if preselected_atoms:
            self.selected_atoms.update(preselected_atoms)

        self._is_initializing = True
        self.init_ui()
        self._is_initializing = False

        if self.selected_atoms:
            self.tabs.blockSignals(True)
            if len(self.selected_atoms) == 1:
                self.tabs.setCurrentIndex(_TAB_ABSOLUTE)
                self._populate_abs_inputs_from_centroid()
            else:
                self.tabs.setCurrentIndex(_TAB_DELTA)
            self.tabs.blockSignals(False)
            self.update_display()
            self.show_atom_labels()

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------

    def init_ui(self) -> None:
        """Initialize and lay out all dialog widgets."""
        self.setWindowTitle("Translate Atoms")
        self.setModal(False)
        layout = QVBoxLayout(self)

        self.tabs = QTabWidget()
        self.tabs.addTab(self._build_absolute_tab(), "Absolute")
        self.tabs.addTab(self._build_delta_tab(), "Delta")
        self.tabs.currentChanged.connect(self._on_tab_changed)
        layout.addWidget(self.tabs)

        # Shared Close button row
        close_row = QHBoxLayout()
        close_row.addStretch()
        close_btn = QPushButton("Close")
        close_btn.clicked.connect(self.reject)
        close_row.addWidget(close_btn)
        layout.addLayout(close_row)

        self.enable_picking()

    def _build_absolute_tab(self) -> QWidget:
        """Build the Absolute tab widget."""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        instr = QLabel(
            "Click atoms to select them. The centroid of the selection "
            "will be translated to the target absolute coordinates (Å)."
        )
        instr.setWordWrap(True)
        layout.addWidget(instr)

        self.abs_selection_label = QLabel("No atoms selected")
        layout.addWidget(self.abs_selection_label)

        coord_row = QHBoxLayout()
        coord_row.addWidget(QLabel("X:"))
        self.abs_x_input = NumberField("0.000")
        coord_row.addWidget(self.abs_x_input)
        coord_row.addWidget(QLabel("Y:"))
        self.abs_y_input = NumberField("0.000")
        coord_row.addWidget(self.abs_y_input)
        coord_row.addWidget(QLabel("Z:"))
        self.abs_z_input = NumberField("0.000")
        coord_row.addWidget(self.abs_z_input)
        layout.addLayout(coord_row)

        self.move_mol_checkbox = QCheckBox("Move entire molecule")
        self.move_mol_checkbox.setChecked(True)
        self.move_mol_checkbox.stateChanged.connect(self._on_move_mol_toggled)
        layout.addWidget(self.move_mol_checkbox)

        btn_row = QHBoxLayout()
        abs_clear_btn = QPushButton("Clear Selection")
        abs_clear_btn.clicked.connect(self._abs_clear_selection)
        btn_row.addWidget(abs_clear_btn)

        abs_all_btn = QPushButton("Select All Atoms")
        abs_all_btn.setToolTip("Select all atoms in the molecule")
        abs_all_btn.clicked.connect(self._abs_select_all)
        btn_row.addWidget(abs_all_btn)

        origin_btn = QPushButton("Set to Origin")
        origin_btn.setToolTip("Set target coordinates to the origin")
        origin_btn.clicked.connect(self._set_origin)
        btn_row.addWidget(origin_btn)

        btn_row.addStretch()
        self.abs_apply_btn = QPushButton("Move Molecule")
        self.abs_apply_btn.clicked.connect(self.apply_absolute)
        self.abs_apply_btn.setEnabled(False)
        btn_row.addWidget(self.abs_apply_btn)
        layout.addLayout(btn_row)

        layout.addStretch()
        return widget

    def _build_delta_tab(self) -> QWidget:
        """Construct UI controls for relative delta translation tab."""
        widget = QWidget()
        layout = QVBoxLayout(widget)

        instr = QLabel(
            "Click atoms in the 3D view to select them, then specify the translation vector (Å)."
        )
        instr.setWordWrap(True)
        layout.addWidget(instr)

        self.delta_selection_label = QLabel("No atoms selected")
        layout.addWidget(self.delta_selection_label)

        vector_row = QHBoxLayout()
        vector_row.addWidget(QLabel("dX:"))
        self.dx_input = NumberField("0.0")
        vector_row.addWidget(self.dx_input)
        vector_row.addWidget(QLabel("dY:"))
        self.dy_input = NumberField("0.0")
        vector_row.addWidget(self.dy_input)
        vector_row.addWidget(QLabel("dZ:"))
        self.dz_input = NumberField("0.0")
        vector_row.addWidget(self.dz_input)
        layout.addLayout(vector_row)

        btn_row = QHBoxLayout()
        clear_btn = QPushButton("Clear Selection")
        clear_btn.clicked.connect(self.clear_selection)
        btn_row.addWidget(clear_btn)

        select_all_btn = QPushButton("Select All Atoms")
        select_all_btn.setToolTip("Select all atoms in the molecule")
        select_all_btn.clicked.connect(self.select_all_atoms)
        btn_row.addWidget(select_all_btn)

        btn_row.addStretch()
        self.apply_button = QPushButton("Apply Translation")
        self.apply_button.clicked.connect(self.apply_translation)
        self.apply_button.setEnabled(False)
        btn_row.addWidget(self.apply_button)
        layout.addLayout(btn_row)

        layout.addStretch()
        return widget

    def keyPressEvent(self, event: Any) -> None:
        """Enter applies the current tab's action.

        The base class clicks ``apply_button``, which is the Delta tab's: on
        the Absolute tab Enter then did nothing, or ran a delta translation
        left enabled from before a tab switch.
        """
        if event is not None and event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
            button = (
                self.abs_apply_btn
                if self.tabs.currentIndex() == _TAB_ABSOLUTE
                else self.apply_button
            )
            if button is not None and button.isEnabled():
                button.click()
            event.accept()
            return
        super().keyPressEvent(event)

    # ------------------------------------------------------------------
    # Tab switching
    # ------------------------------------------------------------------

    def _on_tab_changed(self, _index: int) -> None:
        """Handle tab switching event to reset active selections."""
        if hasattr(self, "_is_initializing") and self._is_initializing:
            return
        self.selected_atoms.clear()
        self.clear_atom_labels()
        self.update_display()

    # ------------------------------------------------------------------
    # Atom picking dispatch
    # ------------------------------------------------------------------

    def on_atom_picked(self, atom_idx: int) -> None:
        """Handle picked atom for translation reference coordinates."""
        if self.tabs.currentIndex() == _TAB_ABSOLUTE:
            self._abs_on_atom_picked(atom_idx)
        else:
            self._delta_on_atom_picked(atom_idx)

    def _abs_on_atom_picked(self, atom_idx: int) -> None:
        """Toggle atom in/out of the absolute-tab selection, then refresh centroid."""
        if atom_idx in self.selected_atoms:
            self.selected_atoms.discard(atom_idx)
        else:
            self.selected_atoms.add(atom_idx)
        self._populate_abs_inputs_from_centroid()
        self.update_display()
        self.show_atom_labels()

    def _delta_on_atom_picked(self, atom_idx: int) -> None:
        """Toggle the picked atom in the delta-tab selection."""
        if atom_idx in self.selected_atoms:
            self.selected_atoms.remove(atom_idx)
        else:
            self.selected_atoms.add(atom_idx)
        self.update_display()
        self.show_atom_labels()

    # ------------------------------------------------------------------
    # Absolute tab helpers
    # ------------------------------------------------------------------

    def _populate_abs_inputs_from_centroid(self) -> None:
        """Populate X/Y/Z inputs with the centroid of all currently selected atoms."""
        if not self.selected_atoms:
            return
        mol = self.main_window.view_3d_manager.current_mol
        if mol is None:
            return
        conf = mol.GetConformer()
        if conf is None:
            return
        positions = conf.GetPositions()
        centroid = np.mean([positions[i] for i in self.selected_atoms], axis=0)
        self.abs_x_input.setText(f"{centroid[0]:.4f}")
        self.abs_y_input.setText(f"{centroid[1]:.4f}")
        self.abs_z_input.setText(f"{centroid[2]:.4f}")

    def refresh_after_move(self) -> None:
        """Also replace the old position of the selection, but no typed target."""
        target = (self.abs_x_input, self.abs_y_input, self.abs_z_input)
        if not any(field.isModified() for field in target):
            self._populate_abs_inputs_from_centroid()
        super().refresh_after_move()

    def _abs_clear_selection(self) -> None:
        """Clear the absolute-tab selection and reset coordinate inputs."""
        self.selected_atoms.clear()
        self.clear_atom_labels()
        self.abs_x_input.setText("0.000")
        self.abs_y_input.setText("0.000")
        self.abs_z_input.setText("0.000")
        self.update_display()

    def _abs_select_all(self) -> None:
        """Select all atoms in the molecule for the absolute tab."""
        try:
            mol = self.main_window.view_3d_manager.current_mol
            if mol is not None:
                self.selected_atoms = set(range(mol.GetNumAtoms()))
            self._populate_abs_inputs_from_centroid()
            self.show_atom_labels()
            self.update_display()
        except (AttributeError, RuntimeError, TypeError) as exc:
            logging.warning("Failed to select all atoms: %s", exc, exc_info=True)

    def _set_origin(self) -> None:
        """Set origin point coordinates for translation transformation."""
        self.abs_x_input.setText("0.0000")
        self.abs_y_input.setText("0.0000")
        self.abs_z_input.setText("0.0000")

    def _on_move_mol_toggled(self, _state: int) -> None:
        """Update Apply button label to reflect move-molecule vs move-selected mode."""
        label = (
            "Move Molecule" if self.move_mol_checkbox.isChecked() else "Move Selected"
        )
        self.abs_apply_btn.setText(label)

    def apply_absolute(self) -> None:
        """Translate selected atoms so their centroid reaches the target coordinates."""
        # current_mol is Optional; BasePickingDialog guarantees self.mol is not,
        # so check before rebinding rather than widening the base attribute.
        current_mol = self.main_window.view_3d_manager.current_mol
        if current_mol is None:
            QMessageBox.warning(self, "Warning", "No molecule is loaded.")
            return
        self.mol = current_mol
        if not self.selected_atoms:
            QMessageBox.warning(self, "Warning", "Please select at least one atom.")
            return

        try:
            tx = finite_float(self.abs_x_input.text())
            ty = finite_float(self.abs_y_input.text())
            tz = finite_float(self.abs_z_input.text())
        except ValueError:
            QMessageBox.warning(
                self, "Warning", "Please enter valid numbers for X, Y, Z."
            )
            return

        positions = self.mol.GetConformer().GetPositions()
        centroid = np.mean([positions[i] for i in self.selected_atoms], axis=0)
        delta = np.array([tx, ty, tz]) - centroid

        if np.allclose(delta, 0):
            return

        if self.move_mol_checkbox.isChecked():
            positions += delta
        else:
            for atom_idx in self.selected_atoms:
                positions[atom_idx] += delta

        self._update_molecule_geometry(positions)
        self._push_undo()
        self._populate_abs_inputs_from_centroid()
        self.show_atom_labels()

    # ------------------------------------------------------------------
    # Delta tab methods (unchanged logic)
    # ------------------------------------------------------------------

    def clear_selection(self) -> None:
        """Clear active atom selection for the relative tab."""
        self.selected_atoms.clear()
        self.clear_atom_labels()
        self.update_display()

    def select_all_atoms(self) -> None:
        """Select all atoms in the molecule for relative translation."""
        try:
            if hasattr(self, "mol") and self.mol is not None:
                self.selected_atoms = set(range(self.mol.GetNumAtoms()))
            else:
                self.selected_atoms = (
                    set(self.main_window.state_manager.data.atoms.keys())
                    if hasattr(self.main_window.state_manager, "data")
                    else set()
                )
            self.show_atom_labels()
            self.update_display()
        except (AttributeError, RuntimeError, TypeError, KeyError) as e:
            QMessageBox.warning(self, "Warning", f"Failed to select all atoms: {e}")

    def apply_translation(self) -> None:
        """Apply relative translation vector to selected atoms."""
        # current_mol is Optional; BasePickingDialog guarantees self.mol is not,
        # so check before rebinding rather than widening the base attribute.
        current_mol = self.main_window.view_3d_manager.current_mol
        if current_mol is None:
            QMessageBox.warning(self, "Warning", "No molecule is loaded.")
            return
        self.mol = current_mol
        if not self.selected_atoms:
            QMessageBox.warning(self, "Warning", "Please select at least one atom.")
            return

        try:
            dx = finite_float(self.dx_input.text())
            dy = finite_float(self.dy_input.text())
            dz = finite_float(self.dz_input.text())
        except ValueError:
            QMessageBox.warning(
                self, "Warning", "Please enter valid numbers for dx, dy, dz."
            )
            return

        if dx == 0 and dy == 0 and dz == 0:
            return

        translation_vec = np.array([dx, dy, dz])
        positions = self.mol.GetConformer().GetPositions()
        for atom_idx in self.selected_atoms:
            positions[atom_idx] += translation_vec

        self._update_molecule_geometry(positions)
        self._push_undo()
        self.show_atom_labels()

    # ------------------------------------------------------------------
    # Shared display update
    # ------------------------------------------------------------------

    def update_display(self) -> None:
        """Update label descriptions and button enablement states."""
        tab = self.tabs.currentIndex()
        count = len(self.selected_atoms)

        if tab == _TAB_ABSOLUTE:
            if count == 0:
                self.abs_selection_label.setText("Click atoms to select them")
                self.abs_apply_btn.setEnabled(False)
            else:
                mol = self.main_window.view_3d_manager.current_mol
                if mol is not None and self.selected_atoms:
                    positions = mol.GetConformer().GetPositions()
                    centroid = np.mean(
                        [positions[i] for i in self.selected_atoms], axis=0
                    )
                    centroid_str = (
                        f"({centroid[0]:.3f}, {centroid[1]:.3f}, {centroid[2]:.3f})"
                    )
                    self.abs_selection_label.setText(
                        f"{count} atom{'s' if count != 1 else ''} selected "
                        f"— centroid: {centroid_str}"
                    )
                else:
                    self.abs_selection_label.setText(
                        f"{count} atom{'s' if count != 1 else ''} selected"
                    )
                self.abs_apply_btn.setEnabled(True)
        else:
            if count == 0:
                self.delta_selection_label.setText(
                    "Click atoms to select (minimum 1 required)"
                )
                self.apply_button.setEnabled(False)
            else:
                self.delta_selection_label.setText(
                    f"Selected {count} atom{'s' if count != 1 else ''}"
                )
                self.apply_button.setEnabled(True)

    def show_atom_labels(self) -> None:
        """Redraw selection numeric tags in the active 3D viewport."""
        if self.selected_atoms:
            sorted_atoms = sorted(self.selected_atoms)
            pairs = [(idx, str(i + 1)) for i, idx in enumerate(sorted_atoms)]
            self.show_atom_labels_for(pairs)
        else:
            self.clear_atom_labels()

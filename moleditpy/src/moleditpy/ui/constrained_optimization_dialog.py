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
from typing import Any, Optional

import numpy as np
from PySide6.QtCore import QEvent, QObject, Qt, QThread, Signal, Slot
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)
from rdkit import Chem
from rdkit.Chem import rdForceFieldHelpers, rdMolTransforms

from .calculation_worker import hold_unsupported_geometry, minimize_force_field
from .dialog_3d_picking_mixin import Dialog3DPickingMixin
from .number_field import NumberField
from ..utils.finite_float import finite_float


def _constraint_problem(const_type: str, value: float, force: float) -> str:
    """Why a constraint cannot be used, or an empty string if it can."""
    if const_type == "Distance" and value <= 0:
        return "A distance must be greater than 0."
    if const_type == "Angle" and not 0 < value <= 180:
        return "An angle must be greater than 0 and at most 180 degrees."
    if force <= 0:
        return "The force constant must be greater than 0."
    return ""


def _unreached_constraints(conf: Chem.Conformer, constraints: list[Any]) -> list[str]:
    """The constraints that *conf* misses, with the value it has instead."""
    missed = []
    for const_type, atoms, value, *_force in constraints:
        if const_type == "Distance":
            reached = rdMolTransforms.GetBondLength(conf, *atoms)
            if abs(reached - value) > 0.02:
                missed.append(f"distance {tuple(atoms)} is {reached:.3f}")
            continue
        if const_type == "Angle":
            reached = rdMolTransforms.GetAngleDeg(conf, *atoms)
        else:
            reached = rdMolTransforms.GetDihedralDeg(conf, *atoms)
        if abs((reached - value + 180) % 360 - 180) > 1:
            missed.append(f"{const_type.lower()} {tuple(atoms)} is {reached:.1f}")
    return missed


class ConstrainedOptimizationThread(QThread):
    """QThread that runs a force-field minimization with atom constraints."""

    optimization_finished = Signal()
    error_occurred = Signal(str)

    def __init__(
        self,
        ff: Any,
        max_iters: int = 20000,
        parent: Any = None,
        mol: Optional[Chem.Mol] = None,
    ) -> None:
        """Initialize constrained optimization worker thread."""
        super().__init__(parent)
        self.ff = ff
        self.max_iters = max_iters
        # Keep the private conformer backing the force field alive during minimization.
        self.mol = mol
        self.converged = False

    def run(self) -> None:
        """Execute force-field minimization and emit finished or error signal."""
        try:
            converged = minimize_force_field(
                self.ff,
                self.mol,
                self.max_iters,
                self.isInterruptionRequested,
                chunk_size=200,
            )
            if converged is None or self.isInterruptionRequested():
                return
            self.converged = converged
            self.optimization_finished.emit()
        except Exception as e:
            logging.exception("Constrained minimization failed")
            self.error_occurred.emit(str(e))


class ConstrainedOptimizationDialog(QDialog, Dialog3DPickingMixin):
    """Dialog for constrained optimization."""

    def eventFilter(self, obj: Optional[QObject], event: Optional[QEvent]) -> bool:
        """Forward picking events to the shared mixin."""
        return Dialog3DPickingMixin.eventFilter(self, obj, event)

    def __init__(self, mol: Any, main_window: Any, parent: Any = None) -> None:
        """Initialize constrained force field optimization dialog."""
        QDialog.__init__(self, parent)
        Dialog3DPickingMixin.__init__(self)
        self.mol: Chem.Mol = mol
        self.main_window = main_window
        self.selected_atoms: list[int] = []  # Using a list because order matters
        self.constraints: list[Any] = []  # (type, atoms_indices, value)
        self.constraint_labels: list[Any] = []  # 3D label actors
        self._opt_thread: Optional[ConstrainedOptimizationThread] = None
        # Closed dialogs must discard late optimization-thread results
        self._closed = False
        self._invalidated = False
        self._adding_constraint = False  # Its row fills cell by cell
        self._optimization_baseline: Optional[np.ndarray] = None
        self._optimization_method = ""
        # Names the elements UFF has no parameters for in the current run.
        self._untyped_note = ""
        self.init_ui()
        self.enable_picking()

        # Load existing constraints from MainWindow
        if self.main_window.edit_3d_manager.constraints_3d:
            self.constraint_table.blockSignals(True)  # Block signals during loading
            try:
                # Load into self.constraints as (Type, (Idx...), Value, Force) tuples
                for const_data in self.main_window.edit_3d_manager.constraints_3d:
                    # Support 3- or 4-element constraints for backward compatibility
                    if len(const_data) == 4:
                        const_type, atom_indices, value, force_const = const_data
                    else:
                        const_type, atom_indices, value = const_data
                        force_const = 1.0e5  # Default value

                    # Convert to tuple and add to internal list
                    self.constraints.append(
                        (const_type, tuple(atom_indices), value, force_const)
                    )

                    row_count = self.constraint_table.rowCount()
                    self.constraint_table.insertRow(row_count)

                    value_str = ""
                    if const_type == "Distance":
                        value_str = f"{value:.3f}"
                    else:
                        value_str = f"{value:.2f}"

                    # Column 0 (Type)
                    item_type = QTableWidgetItem(const_type)
                    item_type.setFlags(
                        Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
                    )
                    item_type.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    self.constraint_table.setItem(row_count, 0, item_type)

                    # Column 1 (Atom Indices)
                    item_indices = QTableWidgetItem(str(atom_indices))
                    item_indices.setFlags(
                        Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
                    )
                    item_indices.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    self.constraint_table.setItem(row_count, 1, item_indices)

                    # Column 2 (Value)
                    item_value = QTableWidgetItem(value_str)
                    item_value.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    self.constraint_table.setItem(row_count, 2, item_value)

                    # Column 3 (Force)
                    item_force = QTableWidgetItem(f"{force_const:.2e}")
                    item_force.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    self.constraint_table.setItem(row_count, 3, item_force)
            finally:
                self.constraint_table.blockSignals(False)

            # <<< Load current optimization settings from MainWindow as defaults >>>
        try:
            # Add fallback for None case
            current_method_str = (
                self.main_window.init_manager.optimization_method or "MMFF_RDKIT"
            )
            current_method = current_method_str.upper()

            # 1. UFF_RDKIT
            if current_method == "UFF_RDKIT":
                self.ff_combo.setCurrentText("UFF")

            # 2. MMFF94_RDKIT (MMFF94)
            elif current_method == "MMFF94_RDKIT":
                self.ff_combo.setCurrentText("MMFF94")

            # 3. MMFF_RDKIT (MMFF94s) - This is the default
            elif current_method == "MMFF_RDKIT":
                self.ff_combo.setCurrentText("MMFF94s")

            # 4. (Fallback from old config files, etc.)
            elif "UFF" in current_method:
                self.ff_combo.setCurrentText("UFF")
            elif "MMFF94S" in current_method:
                self.ff_combo.setCurrentText("MMFF94s")
            elif "MMFF94" in current_method:  # Already handled MMFF94_RDKIT above
                self.ff_combo.setCurrentText("MMFF94")

            # 5. Default
            else:
                self.ff_combo.setCurrentText("MMFF94s")

        except (AttributeError, RuntimeError, ValueError, TypeError):
            logging.warning("Could not set default force field", exc_info=True)

    def init_ui(self) -> None:
        """Build the constrained optimization dialog with constraint table and controls."""
        self.setWindowTitle("Constrained Optimization")
        self.setModal(False)
        self.resize(450, 500)
        layout = QVBoxLayout(self)

        # 1. Instructions
        instruction_label = QLabel(
            "Select 2-4 atoms to add a constraint. Select constraints in the table to remove them."
        )
        instruction_label.setWordWrap(True)
        layout.addWidget(instruction_label)

        # 2. Optimization method and Force Constant
        form_layout = QFormLayout()
        self.ff_combo = QComboBox()
        self.ff_combo.addItems(["MMFF94s", "MMFF94", "UFF"])
        form_layout.addRow("Force Field:", self.ff_combo)

        # Force Constant setting
        self.force_const_input = NumberField("1.0e5")
        self.force_const_input.setToolTip(
            "Force constant for constraints (default: 1.0e5)"
        )
        form_layout.addRow("Force Constant:", self.force_const_input)

        layout.addLayout(form_layout)

        # 3. Selected atoms
        self.selection_label = QLabel("Selected atoms: None")
        layout.addWidget(self.selection_label)

        # 4. Constraints table
        self.constraint_table = QTableWidget()
        self.constraint_table.setColumnCount(4)
        self.constraint_table.setHorizontalHeaderLabels(
            ["Type", "Atom Indices", "Value (Å or °)", "Force"]
        )
        self.constraint_table.setSelectionBehavior(
            QTableWidget.SelectionBehavior.SelectRows
        )
        # Change edit triggers (e.g., double click)
        self.constraint_table.setEditTriggers(
            QTableWidget.EditTrigger.DoubleClicked
            | QTableWidget.EditTrigger.SelectedClicked
            | QTableWidget.EditTrigger.EditKeyPressed
        )
        self.constraint_table.itemSelectionChanged.connect(self.show_constraint_labels)
        self.constraint_table.cellChanged.connect(self.on_cell_changed)

        self.constraint_table.setStyleSheet("""
            QTableWidget QLineEdit {
                background-color: white;
                color: black;
                border: none;
            }
        """)

        layout.addWidget(self.constraint_table)

        # 5. Buttons (Add / Remove)
        button_layout = QHBoxLayout()
        self.add_button = QPushButton("Add Constraint")
        self.add_button.clicked.connect(self.add_constraint)
        self.add_button.setEnabled(False)
        button_layout.addWidget(self.add_button)

        self.remove_button = QPushButton("Remove Selected")
        self.remove_button.clicked.connect(self.remove_constraint)
        self.remove_button.setEnabled(False)
        button_layout.addWidget(self.remove_button)
        layout.addLayout(button_layout)

        self.remove_all_button = QPushButton("Remove All")
        self.remove_all_button.clicked.connect(self.remove_all_constraints)
        button_layout.addWidget(self.remove_all_button)

        # 6. Main buttons (Optimize / Close)
        main_buttons = QHBoxLayout()
        main_buttons.addStretch()
        self.optimize_button = QPushButton("Optimize")
        self.optimize_button.clicked.connect(self.apply_optimization)
        main_buttons.addWidget(self.optimize_button)

        close_button = QPushButton("Close")
        close_button.clicked.connect(self.reject)
        main_buttons.addWidget(close_button)
        layout.addLayout(main_buttons)

    def on_atom_picked(self, atom_idx: int) -> None:
        """Handle atom selection event from 3D viewport."""
        if atom_idx in self.selected_atoms:
            self.selected_atoms.remove(atom_idx)
        else:
            if len(self.selected_atoms) >= 4:
                self.selected_atoms.pop(0)  # Up to 4 atoms
            self.selected_atoms.append(atom_idx)

        self.show_selection_labels()
        self.update_selection_display()

    def update_selection_display(self) -> None:
        """Update the selection label and Add Constraint button state."""
        self.show_selection_labels()
        n = len(self.selected_atoms)

        atom_str = ", ".join(map(str, self.selected_atoms))
        prefix = ""
        can_add = False

        if n == 0:
            prefix = "Selected atoms: None"
            atom_str = ""  # Set atom_str to empty
        elif n == 1:
            prefix = "Selected atoms: "
        elif n == 2:
            prefix = "Selected atoms: <b>Distance</b> "
            can_add = True
        elif n == 3:
            prefix = "Selected atoms: <b>Angle</b> "
            can_add = True
        elif n == 4:
            prefix = "Selected atoms: <b>Dihedral</b> "
            can_add = True
        else:  # n > 4
            prefix = "Selected atoms (max 4): "

        # Set label text
        if n == 0:
            self.selection_label.setText(prefix)
        else:
            self.selection_label.setText(f"{prefix}[{atom_str}]")

        # Button text is fixed
        self.add_button.setText("Add Constraint")
        # Set button enabled state
        self.add_button.setEnabled(can_add)

    def add_constraint(self) -> None:
        """Read the current atom selection, compute its geometry value, and add a row to the table."""
        n = len(self.selected_atoms)
        conf = self.mol.GetConformer()

        # Retrieve Force Constant
        try:
            force_const = finite_float(self.force_const_input.text())
            if force_const <= 0:
                raise ValueError("The force constant must be greater than 0.")
        except ValueError:
            QMessageBox.warning(
                self, "Warning", "Invalid Force Constant. Using default 1.0e5."
            )
            force_const = 1.0e5

        if n == 2:
            constraint_type = "Distance"
            value = conf.GetAtomPosition(self.selected_atoms[0]).Distance(
                conf.GetAtomPosition(self.selected_atoms[1])
            )
            value_str = f"{value:.3f}"
        elif n == 3:
            constraint_type = "Angle"
            value = rdMolTransforms.GetAngleDeg(conf, *self.selected_atoms)
            value_str = f"{value:.2f}"
        elif n == 4:
            constraint_type = "Dihedral"
            value = rdMolTransforms.GetDihedralDeg(conf, *self.selected_atoms)
            value_str = f"{value:.2f}"
        else:
            return

        atom_indices = tuple(self.selected_atoms)

        # Check for duplicate constraints (same atom indices)
        for const in self.constraints:
            if const[0] == constraint_type and const[1] == atom_indices:
                QMessageBox.warning(
                    self, "Warning", "This exact constraint already exists."
                )
                return

        self._adding_constraint = True
        self.constraints.append((constraint_type, atom_indices, value, force_const))

        # Update table
        row_count = self.constraint_table.rowCount()
        self.constraint_table.insertRow(row_count)

        # --- Column 0 (Type) ---
        item_type = QTableWidgetItem(constraint_type)
        # Set non-editable flags
        item_type.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
        item_type.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        self.constraint_table.setItem(row_count, 0, item_type)

        # --- Column 1 (Atom Indices) ---
        item_indices = QTableWidgetItem(str(atom_indices))
        # Set non-editable flags
        item_indices.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
        item_indices.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        self.constraint_table.setItem(row_count, 1, item_indices)

        # --- Column 2 (Value) ---
        item_value = QTableWidgetItem(value_str)
        item_value.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        # Editable flags (enabled by default)
        self.constraint_table.setItem(row_count, 2, item_value)

        # --- Column 3 (Force) ---
        item_force = QTableWidgetItem(f"{force_const:.2e}")
        item_force.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        # Editable
        self.constraint_table.setItem(row_count, 3, item_force)

        self._adding_constraint = False
        self._save_constraints()

        # Clear selection
        self.selected_atoms.clear()
        self.update_selection_display()

    def remove_constraint(self) -> None:
        """Delete the selected constraint rows from the table."""
        selected_rows = sorted(
            {index.row() for index in self.constraint_table.selectedIndexes()},
            reverse=True,
        )
        if not selected_rows:
            return

        self.constraint_table.blockSignals(True)

        for row in selected_rows:
            self.constraints.pop(row)
            self.constraint_table.removeRow(row)

        self.constraint_table.blockSignals(False)
        self._save_constraints()

        self.clear_constraint_labels()

    def remove_all_constraints(self) -> None:
        """Clear all constraints."""
        if not self.constraints:
            return

        # Clear internal list
        self.constraints.clear()

        # Remove all rows from the table
        self.constraint_table.blockSignals(True)
        self.constraint_table.setRowCount(0)
        self.constraint_table.blockSignals(False)
        self._save_constraints()

        # Clear 3D labels
        self.clear_constraint_labels()

        # Disable selection-based button
        self.remove_button.setEnabled(False)

    def show_constraint_labels(self) -> None:
        """Display 3D atom labels for the selected constraint rows."""
        self.clear_constraint_labels()
        selected_items = self.constraint_table.selectedItems()
        if not selected_items:
            self.remove_button.setEnabled(False)
            return

        self.remove_button.setEnabled(True)

        # Get the constraint from the selected row (first selection only)
        try:
            row = selected_items[0].row()
            constraint_type, atom_indices, _, __ = self.constraints[row]
        except (IndexError, TypeError, ValueError):
            # Unpack 3-element tuple for old format constraints
            try:
                constraint_type, atom_indices, value = self.constraints[row]
            except (IndexError, TypeError):
                return

        labels = []
        if constraint_type == "Distance":
            labels = ["A1", "A2"]
        elif constraint_type == "Angle":
            labels = ["A1", "A2 (V)", "A3"]
        elif constraint_type == "Dihedral":
            labels = ["A1", "A2", "A3", "A4"]

        positions = []
        texts = []
        positions_3d = self.main_window.view_3d_manager.atom_positions_3d
        if positions_3d is None:
            return

        for i, atom_idx in enumerate(atom_indices):
            positions.append(positions_3d[atom_idx])
            texts.append(labels[i])

        if positions:
            plotter = self.main_window.view_3d_manager.plotter
            if plotter is not None:
                # Save camera position to prevent reset
                try:
                    cam = plotter.camera_position
                except (AttributeError, RuntimeError, TypeError) as e:
                    logging.debug(f"Could not save camera position: {e}")
                    cam = None

                label_actor = plotter.add_point_labels(
                    positions,
                    texts,
                    point_size=0,
                    always_visible=True,
                    show_points=False,
                    shape="rect",
                    **self._label_kwargs("constraint"),
                )
                self.constraint_labels.append(label_actor)

                # Restore camera position
                if cam is not None:
                    try:
                        plotter.camera_position = cam
                    except (AttributeError, RuntimeError, TypeError) as e:
                        logging.debug(f"Could not restore camera position: {e}")

    def refresh_after_move(self) -> None:
        """Label the picked atoms and the selected constraint where they are now."""
        self.show_selection_labels()
        self.show_constraint_labels()

    def clear_constraint_labels(self) -> None:
        """Remove all constraint label actors from the 3D plotter."""
        for label_actor in self.constraint_labels:
            try:
                plotter = self.main_window.view_3d_manager.plotter
                if plotter is not None:
                    plotter.remove_actor(label_actor)
            except (AttributeError, RuntimeError, TypeError) as e:
                logging.debug(
                    f"Suppressed exception: {e}"
                )  # Suppress errors during constraint label removal

        self.constraint_labels = []

    def apply_optimization(self) -> None:
        """Run force-field minimization with the configured constraints."""
        if self._closed:
            return
        if self._opt_thread is not None:
            if self._opt_thread.isRunning():
                return
            self._opt_thread = None
        if not self.mol or self.mol.GetNumConformers() == 0:
            QMessageBox.warning(self, "Error", "No valid 3D molecule found.")
            return

        for const_type, _atoms, value, *force in self.constraints:
            problem = _constraint_problem(const_type, value, *(force or [1.0e5]))
            if problem:
                QMessageBox.warning(self, "Invalid Constraint", problem)
                return

        ff_name = self.ff_combo.currentText()
        optimization_mol = Chem.Mol(self.mol)
        self._optimization_baseline = self.mol.GetConformer().GetPositions().copy()

        try:
            ignore_interfrag = not self.main_window.init_manager.settings.get(
                "optimize_intermolecular_interaction_rdkit", True
            )
            props = None
            if ff_name.startswith("MMFF"):
                props = rdForceFieldHelpers.MMFFGetMoleculeProperties(
                    optimization_mol, mmffVariant=ff_name
                )
                if props is None:
                    if (
                        QMessageBox.question(
                            self,
                            "Use UFF?",
                            f"{ff_name} has no parameters for this molecule.\n\n"
                            "Would you like to use UFF instead?",
                        )
                        != QMessageBox.StandardButton.Yes
                    ):
                        return
                    self.ff_combo.setCurrentText("UFF")
                    ff_name = "UFF"

            self._untyped_note = ""
            if props is not None:
                ff = rdForceFieldHelpers.MMFFGetMoleculeForceField(
                    optimization_mol,
                    props,
                    confId=0,
                    ignoreInterfragInteractions=ignore_interfrag,
                )
                add_dist_constraint = ff.MMFFAddDistanceConstraint
                add_angle_constraint = ff.MMFFAddAngleConstraint
                add_torsion_constraint = ff.MMFFAddTorsionConstraint
            else:  # UFF
                ff = rdForceFieldHelpers.UFFGetMoleculeForceField(
                    optimization_mol,
                    confId=0,
                    ignoreInterfragInteractions=ignore_interfrag,
                )
                add_dist_constraint = ff.UFFAddDistanceConstraint
                add_angle_constraint = ff.UFFAddAngleConstraint
                add_torsion_constraint = ff.UFFAddTorsionConstraint
                self._untyped_note = hold_unsupported_geometry(
                    ff,
                    optimization_mol,
                    {
                        frozenset((atoms[0], atoms[-1])): (
                            float(value) if const_type == "Distance" else None
                        )
                        for const_type, atoms, value, *_force in self.constraints
                    },
                )

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.exception("Failed to initialize force field %s: %s", ff_name, e)
            return

        # Add constraints
        try:
            for constraint in self.constraints:
                # Support 4- or 3-element constraints for backward compatibility
                if len(constraint) == 4:
                    const_type, atoms, value, force_const = constraint
                else:
                    const_type, atoms, value = constraint
                    force_const = 1.0e5  # Default value

                if const_type == "Distance":
                    # C++ signature: (self, idx1, idx2, bool relative, minLen, maxLen, forceConst)
                    add_dist_constraint(
                        int(atoms[0]),
                        int(atoms[1]),
                        False,
                        float(value),
                        float(value),
                        float(force_const),
                    )
                elif const_type == "Angle":
                    # C++ signature: (self, idx1, idx2, idx3, bool relative, minDeg, maxDeg, forceConst)
                    add_angle_constraint(
                        int(atoms[0]),
                        int(atoms[1]),
                        int(atoms[2]),
                        False,
                        float(value),
                        float(value),
                        float(force_const),
                    )
                elif const_type == "Dihedral":
                    # C++ signature: (self, idx1, idx2, idx3, idx4, bool relative, minDeg, maxDeg, forceConst)
                    add_torsion_constraint(
                        int(atoms[0]),
                        int(atoms[1]),
                        int(atoms[2]),
                        int(atoms[3]),
                        False,
                        float(value),
                        float(value),
                        float(force_const),
                    )

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.exception("Failed to add constraints: %s", e)
            return

        # Execute optimization
        try:
            status_bar = self.main_window.statusBar()
            if status_bar is not None:
                status_bar.showMessage(f"Running constrained {ff_name} optimization...")

            self.optimize_button.setEnabled(False)

            self._opt_thread = ConstrainedOptimizationThread(
                ff, 20000, mol=optimization_mol
            )
            self._optimization_method = ff_name
            self._opt_thread.optimization_finished.connect(self._on_worker_result)
            self._opt_thread.error_occurred.connect(self._on_optimization_error)
            self._opt_thread.finished.connect(self._on_worker_finished)
            self.main_window.edit_3d_manager.register_optimization_thread(
                self._opt_thread
            )
            self._opt_thread.start()

        except Exception as e:
            logging.exception("Failed to start optimization: %s", e)
            self.optimize_button.setEnabled(True)

    @Slot()
    def _on_worker_result(self) -> None:
        """Receive a private conformer on the GUI thread while the dialog exists."""
        thread = self._opt_thread
        if thread is None or self.sender() is not thread or thread.mol is None:
            return
        self._on_optimization_finished(
            self._optimization_method, thread.mol.GetConformer(), thread.converged
        )

    @Slot()
    def _on_worker_finished(self) -> None:
        """Drop the completed worker reference before its owner deletes it."""
        if self.sender() is self._opt_thread:
            self._opt_thread = None

    def _on_optimization_error(self, err_msg: str) -> None:
        """Handle optimization thread failure callback."""
        if self._closed:
            logging.warning(
                "Constrained optimization failed after dialog close: %s", err_msg
            )
            return
        self.optimize_button.setEnabled(True)
        status_bar = self.main_window.statusBar()
        if status_bar is not None:
            status_bar.showMessage(f"Optimization failed: {err_msg}")
        QMessageBox.critical(self, "Error", f"Optimization error: {err_msg}")

    def _on_optimization_finished(
        self, ff_name: str, conf: Any, converged: bool = True
    ) -> None:
        """Handle optimization thread completion callback."""
        if self._closed:
            logging.info("Discarding constrained optimization result after close.")
            return
        self.optimize_button.setEnabled(True)
        current_mol = self.main_window.view_3d_manager.current_mol
        if current_mol is None or current_mol is not self.mol:
            logging.info("Discarding constrained optimization for a replaced molecule.")
            return
        if self._optimization_baseline is not None and not np.array_equal(
            self.mol.GetConformer().GetPositions(), self._optimization_baseline
        ):
            status_bar = self.main_window.statusBar()
            if status_bar is not None:
                status_bar.showMessage(
                    "Optimization discarded: molecule geometry changed while running."
                )
            return
        try:
            live_conf = self.mol.GetConformer()
            for i in range(self.mol.GetNumAtoms()):
                pos = conf.GetAtomPosition(i)
                live_conf.SetAtomPosition(i, (float(pos.x), float(pos.y), float(pos.z)))
            # Apply optimized coordinates to the main window's numpy array
            cache = self.main_window.view_3d_manager.atom_positions_3d
            for i in range(self.mol.GetNumAtoms()):
                pos = conf.GetAtomPosition(i)
                if cache is not None:
                    cache[i] = [
                        pos.x,
                        pos.y,
                        pos.z,
                    ]

            # Sync constraints to MainWindow before push_undo_state so the snapshot records them
            try:
                # Save as list for JSON compatibility
                json_safe_constraints = []
                for const in self.constraints:
                    # 4-element constraint
                    if len(const) == 4:
                        json_safe_constraints.append(
                            [const[0], list(const[1]), const[2], const[3]]
                        )
                    else:
                        # Add default force for old 3-element format
                        json_safe_constraints.append(
                            [const[0], list(const[1]), const[2], 1.0e5]
                        )

                # Update MainWindow only if changed
                if (
                    self.main_window.edit_3d_manager.constraints_3d
                    != json_safe_constraints
                ):
                    self.main_window.edit_3d_manager.constraints_3d = (
                        json_safe_constraints
                    )
                    self.main_window.state_manager.has_unsaved_changes = (
                        True  # Mark as unsaved changes
                    )
                    self.main_window.state_manager.update_window_title()

            except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                logging.warning("Failed to save constraints post-optimization: %s", e)

            # Record the method before the undo snapshot so undo/redo carry it.
            try:
                constrained_method_name = f"Constrained_{ff_name}"
                self.main_window.compute_manager.last_successful_optimization_method = (
                    constrained_method_name
                )
            except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                logging.warning(
                    "Failed to set last_successful_optimization_method: %s", e
                )

            # Update 3D view
            self.main_window.view_3d_manager.draw_molecule_3d(self.mol)
            self.main_window.view_3d_manager.update_chiral_labels()
            self.main_window.edit_3d_manager.refresh_3d_edit_dialogs()
            self.main_window.edit_actions_manager.push_undo_state()
            self.main_window.state_manager.has_unsaved_changes = True
            self.main_window.state_manager.update_window_title()
            status_bar = self.main_window.statusBar()
            if status_bar is not None:
                notes = _unreached_constraints(live_conf, self.constraints)
                if notes:
                    notes[0] = f"constraints not reached: {notes[0]}"
                if self._untyped_note:
                    notes.append(self._untyped_note)
                if not converged:
                    notes.append("not converged")
                suffix = f" ({'; '.join(notes)})" if notes else ""
                status_bar.showMessage(f"Constrained optimization finished{suffix}.")

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.exception("Optimization failed: %s", e)

    def invalidate_molecule(self) -> None:
        """Discard pending work and constraints when the document is replaced."""
        self._invalidated = True
        self.setEnabled(False)
        self.reject()

    def closeEvent(self, event: Any) -> None:
        """Delegate window close to reject."""
        self.reject()
        event.accept()

    def reject(self) -> None:
        """Clear labels, disable picking, and save constraints before closing."""
        self._closed = True
        if self._opt_thread is not None:
            self._opt_thread.requestInterruption()
        self.clear_constraint_labels()
        self.clear_selection_labels()
        self.disable_picking()
        if self._invalidated:
            super().reject()
            return

        self._save_constraints()
        super().reject()

    def _save_constraints(self) -> None:
        """Write the constraint list to the document as one undoable change."""
        try:
            # Save as list for JSON compatibility
            json_safe_constraints = []
            for const in self.constraints:
                # Tuple to list conversion
                if len(const) == 4:
                    json_safe_constraints.append(
                        [const[0], list(const[1]), const[2], const[3]]
                    )
                else:
                    # Add default force for old 3-element format
                    json_safe_constraints.append(
                        [const[0], list(const[1]), const[2], 1.0e5]
                    )

            # Update MainWindow only if changed
            if self.main_window.edit_3d_manager.constraints_3d != json_safe_constraints:
                self.main_window.edit_3d_manager.constraints_3d = json_safe_constraints
                self.main_window.state_manager.has_unsaved_changes = (
                    True  # Mark as unsaved changes
                )
                self.main_window.state_manager.update_window_title()
                self.main_window.edit_actions_manager.push_undo_state()

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.warning("Failed to save constraints to main window: %s", e)

    def clear_selection(self) -> None:
        """Clear selection (called from Mixin when clicking outside an atom)"""
        self.selected_atoms.clear()
        self.clear_selection_labels()
        self.update_selection_display()

    def show_selection_labels(self) -> None:
        """Display labels on selected atoms."""
        self.clear_selection_labels()

        if not hasattr(self, "selection_labels"):
            self.selection_labels = []

        if self.main_window.view_3d_manager.atom_positions_3d is None:
            return  # Do nothing if 3D coordinates are missing

        max_idx = len(self.main_window.view_3d_manager.atom_positions_3d) - 1
        positions = []
        texts = []

        for i, atom_idx in enumerate(self.selected_atoms):
            if atom_idx is not None and 0 <= atom_idx <= max_idx:
                positions.append(
                    self.main_window.view_3d_manager.atom_positions_3d[atom_idx]
                )
                texts.append(f"A{i + 1}")
            elif atom_idx is not None:
                # Log invalid index (for debugging)
                logging.warning(
                    "Invalid atom index %s in show_selection_labels",
                    atom_idx,
                )

        if positions:
            plotter = self.main_window.view_3d_manager.plotter
            if plotter is not None:
                # Save camera position to prevent reset
                try:
                    cam = plotter.camera_position
                except (AttributeError, RuntimeError, TypeError) as e:
                    logging.debug(f"Could not save camera position: {e}")
                    cam = None

                label_actor = plotter.add_point_labels(
                    positions,
                    texts,
                    point_size=0,
                    always_visible=True,
                    show_points=False,
                    shape="rect",
                    **self._label_kwargs("selection"),
                )
                # Consider case where add_point_labels returns a list
                if isinstance(label_actor, list):
                    self.selection_labels.extend(label_actor)
                else:
                    self.selection_labels.append(label_actor)

                # Restore camera position
                if cam is not None:
                    try:
                        plotter.camera_position = cam
                    except (AttributeError, RuntimeError, TypeError) as e:
                        logging.debug(f"Could not restore camera position: {e}")

    def on_cell_changed(self, row: int, column: int) -> None:
        """Update internal data when a table cell is edited."""

        # Handle only Value (col 2) and Force (col 3) columns
        if column not in [2, 3]:
            return

        item = self.constraint_table.item(row, column)
        if not item:
            return

        problem = "Please enter a valid floating-point number."
        try:
            new_value_str = item.text()
            # Non-finite input is rejected and restored like non-numeric text.
            new_value = finite_float(new_value_str)

            # Update internal constraints list
            old_constraint = self.constraints[row]
            out_of_range = _constraint_problem(
                old_constraint[0] if column == 2 else "",
                new_value,
                new_value if column == 3 else 1.0e5,
            )
            if out_of_range:
                problem = out_of_range
                raise ValueError(problem)

            # Support 3- or 4-element constraints for backward compatibility
            if len(old_constraint) == 4:
                if column == 2:  # Value column
                    self.constraints[row] = (
                        old_constraint[0],
                        old_constraint[1],
                        new_value,
                        old_constraint[3],
                    )
                elif column == 3:  # Force column
                    self.constraints[row] = (
                        old_constraint[0],
                        old_constraint[1],
                        old_constraint[2],
                        new_value,
                    )
            else:
                # Old 3-element format
                if column == 2:  # Value column
                    self.constraints[row] = (
                        old_constraint[0],
                        old_constraint[1],
                        new_value,
                        1.0e5,
                    )
                elif column == 3:  # Force column (new addition)
                    self.constraints[row] = (
                        old_constraint[0],
                        old_constraint[1],
                        old_constraint[2],
                        new_value,
                    )
            if not self._adding_constraint:
                self._save_constraints()

        except (ValueError, TypeError):
            # Case of invalid input (non-numeric or out of range)
            # Restore original value to table
            self.constraint_table.blockSignals(True)

            if column == 2:  # Value column
                old_value = self.constraints[row][2]
                if self.constraints[row][0] == "Distance":
                    item.setText(f"{old_value:.3f}")
                else:
                    item.setText(f"{old_value:.2f}")
            elif column == 3:  # Force column
                old_force = (
                    self.constraints[row][3]
                    if len(self.constraints[row]) == 4
                    else 1.0e5
                )
                item.setText(f"{old_force:.2e}")

            item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
            self.constraint_table.blockSignals(False)

            QMessageBox.warning(self, "Invalid Value", problem)
        except IndexError as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress sync errors between table and constraints list

    def keyPressEvent(self, event: Any) -> None:
        """Handle keyboard events (Delete/Backspace to remove, Enter to optimize)."""
        key = event.key()

        # Check if Delete or Backspace was pressed
        if key == Qt.Key.Key_Delete or key == Qt.Key.Key_Backspace:
            # Check if table has focus or items are selected
            if (
                self.constraint_table.hasFocus()
                or len(self.constraint_table.selectedIndexes()) > 0
            ):
                self.remove_constraint()
                event.accept()
                return

        # Check if Enter/Return was pressed (execute optimization)
        if key == Qt.Key.Key_Return or key == Qt.Key.Key_Enter:
            # Ensure table is not in editing state
            if self.constraint_table.state() != QAbstractItemView.State.EditingState:
                if self.optimize_button.isEnabled():
                    self.apply_optimization()
                event.accept()
                return

        # Default processing for other keys
        QDialog.keyPressEvent(self, event)

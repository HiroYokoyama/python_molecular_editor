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

# main_window_edit_3d.py
# Mixin class separated from main_window.py

from typing import Any, Dict, List, Optional

import numpy as np
import pyvista as pv
from PySide6.QtCore import QPointF, QThread, QTimer
from PySide6.QtGui import QColor, QFont
from PySide6.QtWidgets import QGraphicsTextItem


from ..core.mol_geometry import (
    calc_angle_deg,
    calc_distance,
    calculate_dihedral as _calculate_dihedral,
)
from ..utils.sip_isdeleted_safe import sip_isdeleted_safe
from ..utils.label_style import label_kwargs
from .atom_picking import highlight_radius
from .dialog_3d_picking_mixin import Dialog3DPickingMixin


# --- Classes ---
class Edit3DManager:
    """Independent manager for 3D editing logic, ported from MainWindowEdit3d mixin."""

    def __init__(self, host: Any) -> None:
        """Initialize 3D geometric transformation and editing manager."""
        self.host = host
        # State variables previously held by mixin
        self.measurement_mode = False
        self.selected_atoms_for_measurement: list[int] = []
        self.measurement_labels: list[Any] = []
        self.measurement_text_actor: Any = None
        self.measurement_label_items_2d: list[Any] = []
        self.selected_atoms_3d: set[int] = set()
        self.active_3d_dialogs: list[Any] = []
        self.is_3d_edit_mode = False
        self.dragged_atom_info = None
        self.constraints_3d: list[Any] = []
        self._optimization_threads: set[QThread] = set()
        self._close_after_optimization = False

    def register_optimization_thread(self, thread: QThread) -> None:
        """Own minimization workers independently of their modeless dialogs."""
        thread.setParent(self.host)
        self._optimization_threads.add(thread)
        thread.finished.connect(lambda: self._release_optimization_thread(thread))

    def _release_optimization_thread(self, thread: QThread) -> None:
        """Delete completed workers and resume a deferred application close."""
        self._optimization_threads.discard(thread)
        thread.deleteLater()
        if self._close_after_optimization and not self._optimization_threads:
            self._close_after_optimization = False
            QTimer.singleShot(0, self.host.close)

    def prepare_optimization_shutdown(self) -> bool:
        """Cancel workers and defer window destruction while minimization exits."""
        running = [
            thread for thread in self._optimization_threads if thread.isRunning()
        ]
        if not running:
            return True
        self._close_after_optimization = True
        self.close_all_3d_edit_dialogs()
        for thread in running:
            thread.requestInterruption()
        self.host.update_status_message(
            "Canceling constrained optimization before closing..."
        )
        return False

    def _label_kwargs(self, kind: str) -> Dict[str, Any]:
        """add_point_labels style arguments for one label kind, from settings."""
        settings = getattr(getattr(self.host, "init_manager", None), "settings", None)
        return label_kwargs(settings, kind)

    def toggle_measurement_mode(self, checked: bool) -> None:
        """Toggle measurement mode on/off."""
        if checked:
            # Disable 3D Drag mode when measurement mode is on
            if self.is_3d_edit_mode:
                self.host.init_manager.edit_3d_action.setChecked(False)
                self.host.ui_manager.toggle_3d_edit_mode(False)

            # Close active 3D edit dialogs
            self.close_all_3d_edit_dialogs()

        self.measurement_mode = checked

        if not checked:
            self.clear_measurement_selection()
            # Reset any stuck VTK interactor state when leaving measurement mode
            try:
                interactor_style = (
                    self.host.view_3d_manager.plotter.interactor.GetInteractorStyle()
                )
                if hasattr(interactor_style, "reset_interactor_state"):
                    interactor_style.reset_interactor_state()
            except (AttributeError, RuntimeError):
                # Safe defensive fallback catching AttributeError, RuntimeError
                logging.debug("Suppressed non-critical error", exc_info=True)

        # Update status message
        if checked:
            self.host.statusBar().showMessage(
                "Measurement mode enabled. Click atoms to measure distances/angles/dihedrals."
            )
        else:
            self.host.statusBar().showMessage("Measurement mode disabled.")

    def invalidate_molecule_dialogs(self) -> None:
        """Discard molecule-bound dialog sessions before replacing the document."""
        for dialog in self.active_3d_dialogs.copy():
            if not sip_isdeleted_safe(dialog):
                dialog.invalidate_molecule()
        self.active_3d_dialogs.clear()

    def refresh_3d_edit_dialogs(self, moved_by: Any = None) -> None:
        """Update the other open 3D edit dialogs after something moved the atoms."""
        for dialog in self.active_3d_dialogs.copy():
            if (
                dialog is not moved_by
                and isinstance(dialog, Dialog3DPickingMixin)
                and not sip_isdeleted_safe(dialog)
            ):
                dialog.refresh_after_move()

    def close_all_3d_edit_dialogs(self) -> None:
        """Close all active 3D edit dialogs."""
        dialogs_to_close = self.active_3d_dialogs.copy()
        for dialog in dialogs_to_close:
            try:
                dialog.close()
            except (AttributeError, RuntimeError):
                # Suppress non-critical 3D edit/UI sync errors during bulk dialog teardown.
                # If a dialog is already closed or its C++ object is gone, we ignore it.
                # Safe defensive fallback catching AttributeError, RuntimeError
                logging.debug("Suppressed non-critical error", exc_info=True)

        self.active_3d_dialogs.clear()

    def handle_measurement_atom_selection(self, atom_idx: int) -> None:
        """Handle atom selection for measurement."""
        # Toggle selection
        if atom_idx in self.selected_atoms_for_measurement:
            self.selected_atoms_for_measurement.remove(atom_idx)
        else:
            self.selected_atoms_for_measurement.append(atom_idx)

        # Rebuild measurement labels list based on the new order
        self.measurement_labels.clear()
        for i, idx in enumerate(self.selected_atoms_for_measurement):
            self.measurement_labels.append((idx, str(i + 1)))

        # Redraw 3D measurement labels
        self.update_measurement_labels_display()

        # Update 2D measurement labels
        self.update_2d_measurement_labels()

        # Calculate and display results
        self.calculate_and_display_measurements()

    def update_measurement_labels_display(self) -> None:
        """Draw measurement labels in 3D (atom centers)."""
        try:
            # Remove existing labels
            self.host.view_3d_manager.plotter.remove_actor("measurement_labels")
        except (AttributeError, RuntimeError):
            # Suppress if the actor is already destroyed or not found.
            # Safe defensive fallback catching AttributeError, RuntimeError
            logging.debug("Suppressed non-critical error", exc_info=True)

        if not self.measurement_labels or not self.host.view_3d_manager.current_mol:
            return

        # Prepare label positions and text
        atom_indices = [item[0] for item in self.measurement_labels]
        labels = [item[1] for item in self.measurement_labels]
        positions = []
        texts = []
        positions_3d = self.host.view_3d_manager.atom_positions_3d
        if positions_3d is None:
            return

        for i, atom_idx in enumerate(atom_indices):
            if atom_idx < len(positions_3d):
                positions.append(positions_3d[atom_idx])
                texts.append(labels[i])

        if positions and texts:
            # Use PyVista's point_labels
            self.host.view_3d_manager.plotter.add_point_labels(
                np.array(positions),
                texts,
                point_size=0,
                name="measurement_labels",
                always_visible=True,
                shape="rect",
                tolerance=0.01,
                show_points=False,
                **self._label_kwargs("measurement"),
            )

    def clear_measurement_selection(self) -> None:
        """Clear measurement selection."""
        self.selected_atoms_for_measurement.clear()

        # Remove 3D labels
        self.measurement_labels.clear()
        try:
            self.host.view_3d_manager.plotter.remove_actor("measurement_labels")
        except (AttributeError, RuntimeError):
            # Suppress if the actor is already destroyed or not found.
            # Safe defensive fallback catching AttributeError, RuntimeError
            logging.debug("Suppressed non-critical error", exc_info=True)

        # Remove 2D labels
        self.clear_2d_measurement_labels()

        # Remove result text
        if self.measurement_text_actor:
            try:
                self.host.view_3d_manager.plotter.remove_actor(
                    self.measurement_text_actor
                )
                self.measurement_text_actor = None
            except (AttributeError, RuntimeError):
                # Suppress if the actor is already destroyed or not found.
                # Safe defensive fallback catching AttributeError, RuntimeError
                logging.debug("Suppressed non-critical error", exc_info=True)

        self.host.view_3d_manager.plotter.render()

    def update_2d_measurement_labels(self) -> None:
        """Update 2D measurement labels."""
        # Remove existing 2D labels
        self.clear_2d_measurement_labels()

        # Create atom-to-AtomItem mapping
        if (
            not self.host.view_3d_manager.current_mol
            or not self.host.state_manager.data.atoms
        ):
            return

        # Map RDKit index to 2D AtomItem
        atom_idx_to_item = {}

        # Get AtomItems from scene
        for item in self.host.init_manager.scene.items():
            # Check if AtomItem
            if (
                getattr(item, "atom_id", None) is not None
                and getattr(item, "symbol", None) is not None
            ):
                # Find RDKit index from atom ID
                rdkit_idx = self.find_rdkit_atom_index(item)
                if rdkit_idx is not None:
                    atom_idx_to_item[rdkit_idx] = item

        # Add to 2D view

        for atom_idx, label_text in self.measurement_labels:
            if atom_idx in atom_idx_to_item:
                atom_item = atom_idx_to_item[atom_idx]
                self.add_2d_measurement_label(atom_item, label_text)

    def add_2d_measurement_label(self, atom_item: Any, label_text: str) -> None:
        """Add measurement label to specific AtomItem."""
        # Create label item
        label_item = QGraphicsTextItem(label_text)
        label_item.setDefaultTextColor(QColor(255, 0, 0))  # Red
        label_item.setFont(QFont("Arial", 12, QFont.Weight.Bold))

        # Set Z-value for top-most display
        label_item.setZValue(2000)  # Ensure it stays on top

        # Position near top-right of atom
        atom_pos = atom_item.pos()
        atom_rect = atom_item.visual_rect()
        label_pos = QPointF(
            atom_pos.x() + atom_rect.width() / 4 + 2,
            atom_pos.y() - atom_rect.height() / 4 - 8,
        )
        label_item.setPos(label_pos)

        # Add to scene
        self.host.init_manager.scene.addItem(label_item)
        self.measurement_label_items_2d.append(label_item)

    def clear_2d_measurement_labels(self) -> None:
        """Remove all 2D measurement labels."""
        for label_item in self.measurement_label_items_2d:
            try:
                # Avoid touching partially-deleted wrappers
                if sip_isdeleted_safe(label_item):
                    continue
                try:
                    if label_item.scene():
                        self.host.init_manager.scene.removeItem(label_item)
                except (AttributeError, RuntimeError):
                    # Scene access or removal failed; skip this item.
                    # Safe defensive fallback catching AttributeError, RuntimeError
                    logging.debug("Suppressed non-critical error", exc_info=True)
            except (AttributeError, RuntimeError):
                # If sip check itself fails, fall back to best-effort removal
                try:
                    if label_item.scene():
                        self.host.init_manager.scene.removeItem(label_item)
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    # Best-effort removal failed after sip check failed; skip.
                    continue
        self.measurement_label_items_2d.clear()

    def find_rdkit_atom_index(self, atom_item: Any) -> Optional[int]:
        """Find RDKit index from AtomItem."""
        if not self.host.view_3d_manager.current_mol or not atom_item:
            return None

        # Use mapping dictionary
        if (
            self.host.atom_id_to_rdkit_idx_map
            and atom_item.atom_id in self.host.atom_id_to_rdkit_idx_map
        ):
            return int(self.host.atom_id_to_rdkit_idx_map[atom_item.atom_id])

        # Return None if no mapping exists
        return None

    def calculate_and_display_measurements(self) -> None:
        """Calculate and display measurement values."""
        num_selected = len(self.selected_atoms_for_measurement)
        if num_selected < 2:
            if self.measurement_text_actor:
                self.display_measurement_text([])
                self.host.view_3d_manager.plotter.render()
            return

        measurement_text = []

        if num_selected >= 2:
            # Distance calculation
            atom1_idx = self.selected_atoms_for_measurement[0]
            atom2_idx = self.selected_atoms_for_measurement[1]
            distance = self.calculate_distance(atom1_idx, atom2_idx)
            measurement_text.append(f"Distance 1-2: {distance:.3f} Å")

        if num_selected >= 3:
            # Angle calculation
            atom1_idx = self.selected_atoms_for_measurement[0]
            atom2_idx = self.selected_atoms_for_measurement[1]
            atom3_idx = self.selected_atoms_for_measurement[2]
            angle = self.calculate_angle(atom1_idx, atom2_idx, atom3_idx)
            measurement_text.append(f"Angle 1-2-3: {angle:.2f}°")

        if num_selected >= 4:
            # Dihedral calculation
            atom1_idx = self.selected_atoms_for_measurement[0]
            atom2_idx = self.selected_atoms_for_measurement[1]
            atom3_idx = self.selected_atoms_for_measurement[2]
            atom4_idx = self.selected_atoms_for_measurement[3]
            dihedral = self.calculate_dihedral(
                atom1_idx, atom2_idx, atom3_idx, atom4_idx
            )
            measurement_text.append(f"Dihedral 1-2-3-4: {dihedral:.2f}°")

        # Display results on 3D view
        self.display_measurement_text(measurement_text)

    def calculate_distance(self, atom1_idx: int, atom2_idx: int) -> float:
        """Calculate distance between two atoms."""
        return float(
            calc_distance(
                self.host.view_3d_manager.atom_positions_3d[atom1_idx],
                self.host.view_3d_manager.atom_positions_3d[atom2_idx],
            )
        )

    def calculate_angle(self, atom1_idx: int, atom2_idx: int, atom3_idx: int) -> float:
        """Calculate angle (center is vertex)."""
        return float(
            calc_angle_deg(
                self.host.view_3d_manager.atom_positions_3d[atom1_idx],
                self.host.view_3d_manager.atom_positions_3d[atom2_idx],  # vertex
                self.host.view_3d_manager.atom_positions_3d[atom3_idx],
            )
        )

    def calculate_dihedral(
        self, atom1_idx: int, atom2_idx: int, atom3_idx: int, atom4_idx: int
    ) -> float:
        """Calculate dihedral angle."""
        return float(
            _calculate_dihedral(
                self.host.view_3d_manager.atom_positions_3d,
                atom1_idx,
                atom2_idx,
                atom3_idx,
                atom4_idx,
            )
        )

    def display_measurement_text(self, measurement_lines: List[str]) -> None:
        """Display results text on 3D view."""
        # Remove existing text
        if self.measurement_text_actor:
            try:
                self.host.view_3d_manager.plotter.remove_actor(
                    self.measurement_text_actor
                )
            except (AttributeError, RuntimeError, ValueError, TypeError):
                # Suppress non-critical 3D edit/UI sync errors if the plotter or actor is already destroyed
                # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
                logging.debug("Suppressed non-critical error", exc_info=True)

        if not measurement_lines:
            self.measurement_text_actor = None
            return

        # Combine text
        text = "\n".join(measurement_lines)

        # Determine text color from background
        try:
            bg_color_hex = self.host.init_manager.settings.get(
                "background_color", "#919191"
            )
            bg_qcolor = QColor(bg_color_hex)
            if bg_qcolor.isValid():
                luminance = bg_qcolor.toHsl().lightness()
                text_color = "black" if luminance > 128 else "white"
            else:
                text_color = "white"
        except (AttributeError, RuntimeError, ValueError, TypeError):
            # Fallback for determining text contrast; suppress if settings or plotter state is inconsistent.
            text_color = "white"

        # Display upper-left
        self.measurement_text_actor = self.host.view_3d_manager.plotter.add_text(
            text,
            position="upper_left",
            font_size=10,  # Smaller font
            color=text_color,  # Color matching background
            font="courier",  # Monospace font
            name="measurement_display",
        )

        self.host.view_3d_manager.plotter.render()

    def toggle_atom_selection_3d(self, atom_idx: int) -> None:
        """Toggle atom selection in 3D."""
        if atom_idx in self.selected_atoms_3d:
            self.selected_atoms_3d.remove(atom_idx)
        else:
            self.selected_atoms_3d.add(atom_idx)

        # Update feedback
        self.update_3d_selection_display()

    def clear_3d_selection(self) -> None:
        """Clear 3D selection."""
        self.selected_atoms_3d.clear()
        self.update_3d_selection_display()

    def update_3d_selection_display(self) -> None:
        """Update 3D selection highlight."""
        try:
            # Remove existing highlight
            self.host.view_3d_manager.plotter.remove_actor("selection_highlight")
        except (AttributeError, RuntimeError, ValueError, TypeError):
            # Suppress non-critical UI/rendering/measurement noise if the plotter or actor is already destroyed.
            # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
            logging.debug("Suppressed non-critical error", exc_info=True)

        if not self.selected_atoms_3d or not self.host.view_3d_manager.current_mol:
            self.host.view_3d_manager.plotter.render()
            return

        # Create index list
        selected_indices = list(self.selected_atoms_3d)

        # Get atom positions
        selected_positions = self.host.view_3d_manager.atom_positions_3d[
            selected_indices
        ]

        # Highlight with slightly larger radius
        selected_radii = np.array(
            [
                highlight_radius(
                    self.host.view_3d_manager, self.host.view_3d_manager.current_mol, i
                )
                for i in selected_indices
            ]
        )

        # Create highlight dataset
        highlight_source = pv.PolyData(selected_positions)
        highlight_source["radii"] = selected_radii

        # Yellow semi-transparent highlight
        highlight_glyphs = highlight_source.glyph(
            scale="radii",
            geom=pv.Sphere(radius=1.0, theta_resolution=16, phi_resolution=16),
            orient=False,
        )

        self.host.view_3d_manager.plotter.add_mesh(
            highlight_glyphs, color="yellow", opacity=0.3, name="selection_highlight"
        )

        self.host.view_3d_manager.plotter.render()

    def remove_dialog_from_list(self, dialog: Any) -> None:
        """Remove dialog from active list."""
        if dialog in self.active_3d_dialogs:
            self.active_3d_dialogs.remove(dialog)

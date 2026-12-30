#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

from typing import Any, List

from PySide6.QtCore import QDateTime, QPointF, QRectF, Qt, QTimer
from PySide6.QtGui import QColor, QFont, QPainter
from PySide6.QtWidgets import (
    QDialog,
    QGraphicsScene,
    QGridLayout,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QVBoxLayout,
    QWidget,
)

from .preview_molecule import (
    build_preview_items,
    ensure_preview_settings,
    preview_content_rect,
)
from .template_preview_view import TemplatePreviewView

from ..utils.constants import VERSION
from ..core.dative_bond import dative_entry, is_dative
from ..core.molecular_data import rs_entry
import json
import logging
import os
import re


def template_file_stem(name: str) -> str:
    """Turn a template name into a safe file stem inside the templates folder.

    Path separators and characters Windows forbids become ``_``, so a name
    like ``Ring/Chain`` saves instead of failing and ``../x`` cannot leave
    the folder; spaces become ``_`` as before.
    """
    stem = re.sub(r'[\\/:*?"<>|\s]', "_", name).strip(". ")
    return stem or "template"


def stored_template_name(filepath: str, default: str) -> str:
    """Name inside an existing template file; "a b" and "a_b" share one file."""
    try:
        with open(filepath, "r", encoding="utf-8") as f:
            data = json.load(f)
    except (OSError, ValueError) as e:
        logging.warning("Error loading template file %s: %s", filepath, e)
        return default
    return str(data.get("name", default)) if isinstance(data, dict) else default


class UserTemplateDialog(QDialog):
    """Dialog for managing user-defined molecular templates."""

    def __init__(self, main_window: Any, parent: Any = None) -> None:
        """Initialize custom user template selection dialog."""
        super().__init__(parent)
        self.delete_button: Any = None
        self.save_current_button: Any = None
        self.template_layout: Any = None
        self.template_widget: Any = None
        self.main_window = main_window
        self.user_templates: List[Any] = []
        self.selected_template = None
        self.init_ui()
        self.load_user_templates()

    def init_ui(self) -> None:
        """Build the user templates browser with thumbnail list and action buttons."""
        self.setWindowTitle("User Templates")
        self.setModal(False)
        self.resize(800, 600)

        # Position window to the top-right of the parent
        parent = self.parentWidget()
        if parent is not None:
            parent_geometry = parent.geometry()
            x = parent_geometry.right() - self.width() - 20
            y = parent_geometry.top() + 50
            self.move(x, y)

        layout = QVBoxLayout(self)

        # Instructions
        instruction_label = QLabel(
            "Create and manage your custom molecular templates. Click a template to use it in the editor."
        )
        instruction_label.setWordWrap(True)
        layout.addWidget(instruction_label)

        # Template grid
        self.template_widget = QWidget()
        self.template_layout = QGridLayout(self.template_widget)
        self.template_layout.setSpacing(10)

        scroll_area = QScrollArea()
        scroll_area.setWidget(self.template_widget)
        scroll_area.setWidgetResizable(True)
        scroll_area.setMinimumHeight(400)
        layout.addWidget(scroll_area)

        # Buttons
        button_layout = QHBoxLayout()

        self.save_current_button = QPushButton("Save Current 2D as Template")
        self.save_current_button.clicked.connect(self.save_current_as_template)
        button_layout.addWidget(self.save_current_button)

        button_layout.addStretch()

        self.delete_button = QPushButton("Delete Selected")
        self.delete_button.clicked.connect(self.delete_selected_template)
        self.delete_button.setEnabled(False)
        button_layout.addWidget(self.delete_button)

        close_button = QPushButton("Close")
        close_button.clicked.connect(self.close)
        button_layout.addWidget(close_button)

        layout.addLayout(button_layout)

    def closeEvent(self, event: Any) -> None:
        """Reset mode when the dialog is closed."""
        self.cleanup_template_mode()
        super().closeEvent(event)

    def reject(self) -> None:
        """Esc never reaches closeEvent, so leave template mode from here too."""
        self.cleanup_template_mode()
        super().reject()

    def cleanup_template_mode(self) -> None:
        """Exit template mode and revert to atom_C (Carbon) mode.

        A tool the user has picked in the meantime stays active.
        """
        # 1. Reset Dialog State
        self.selected_template = None
        self.delete_button.setEnabled(False)

        active_scene = getattr(self.main_window.init_manager, "scene", None)
        if active_scene is not None and not active_scene.mode.startswith(
            "template_user"
        ):
            # Only the USER button was pressed: show that tool as active again
            self.main_window.ui_manager.set_mode_and_update_toolbar(active_scene.mode)
            return

        # 2. Reset Main Window Mode (UI/Toolbar)
        target_mode = "atom_C"
        try:
            # ui_manager is the authoritative source for mode/toolbar synchronization
            if hasattr(self.main_window, "ui_manager") and self.main_window.ui_manager:
                self.main_window.ui_manager.set_mode_and_update_toolbar(target_mode)
        except (AttributeError, RuntimeError, ValueError) as e:
            logging.warning(f"Error resetting main window mode: {e}")

        # 3. Reset Scene State (The Source of Truth)
        try:
            if (
                hasattr(self.main_window.init_manager, "scene")
                and self.main_window.init_manager.scene
            ):
                scene = self.main_window.init_manager.scene

                # A. FORCE MODE
                scene.mode = target_mode
                scene.current_atom_symbol = "C"

                # B. Clear Data (guaranteed attributes on MoleculeScene)
                scene.user_template_data = None
                scene.template_context = {}

                # C. Clear/Hide Preview Item
                scene.clear_template_preview()

                if hasattr(scene, "template_preview") and scene.template_preview:
                    scene.template_preview.hide()

                # D. Reset Cursor & View
                if scene.views():
                    view = scene.views()[0]
                    view.setCursor(Qt.CursorShape.CrossCursor)
                    view.viewport().update()

                scene.update()
        except (AttributeError, RuntimeError, ValueError) as e:
            logging.warning(f"Error cleaning up scene state: {e}")

    def resizeEvent(self, event: Any) -> None:
        """Refit template previews when the dialog is resized."""
        super().resizeEvent(event)
        # Delay the refit to ensure proper widget sizing
        QTimer.singleShot(100, self.refit_all_previews)

    def refit_all_previews(self) -> None:
        """Refit all template preview widgets."""
        try:
            for i in range(self.template_layout.count()):
                item = self.template_layout.itemAt(i)
                if item and item.widget():
                    widget = item.widget()
                    # Find the TemplatePreviewView within this widget
                    for child in widget.findChildren(TemplatePreviewView):
                        if hasattr(child, "redraw_with_current_size"):
                            child.redraw_with_current_size()
                        else:
                            child.refit_view()
        except (AttributeError, RuntimeError, ValueError) as e:
            logging.warning(f"Warning: Failed to refit template previews: {e}")

    def showEvent(self, event: Any) -> None:
        """Ensure previews are properly fitted when the dialog is shown."""
        super().showEvent(event)
        # Ensure all previews are properly fitted when dialog becomes visible
        QTimer.singleShot(300, self.refit_all_previews)

    def get_template_directory(self) -> str:
        """Get or create the user templates directory path."""
        template_dir = os.path.join(
            self.main_window.init_manager.settings_dir, "user-templates"
        )
        if not os.path.exists(template_dir):
            os.makedirs(template_dir)
        return template_dir

    def load_user_templates(self) -> None:
        """Load templates from the user template directory."""
        template_dir = self.get_template_directory()
        self.user_templates.clear()

        try:
            for filename in sorted(os.listdir(template_dir)):
                if filename.endswith(".pmetmplt"):
                    filepath = os.path.join(template_dir, filename)
                    template_data = self.load_template_file(filepath)
                    if template_data:
                        template_data["filename"] = filename
                        template_data["filepath"] = filepath
                        self.user_templates.append(template_data)
        except (AttributeError, RuntimeError, ValueError) as e:
            logging.warning(f"Error loading user templates: {e}")

        self.update_template_grid()
        self._reselect_active_template()

    def _reselect_active_template(self) -> None:
        """Point the active template at its reloaded file, or leave if it is gone."""
        if not self.selected_template:
            return
        filepath = self.selected_template.get("filepath")
        for i, template in enumerate(self.user_templates):
            if template["filepath"] == filepath:
                self.select_template(template, self.template_layout.itemAt(i).widget())
                return
        self.cleanup_template_mode()

    def load_template_file(self, filepath: str) -> Any:
        """Load and parse a template JSON file; None if unreadable or not an object."""
        try:
            with open(filepath, "r", encoding="utf-8") as f:
                data = json.load(f)
        except (OSError, ValueError) as e:
            # ValueError covers JSONDecodeError and UnicodeDecodeError; letting
            # the latter through aborted loading every template after this one.
            logging.warning("Error loading template file %s: %s", filepath, e)
            return None
        if not isinstance(data, dict):
            logging.warning("Template file %s is not a JSON object", filepath)
            return None
        return data

    def save_template_file(self, filepath: str, template_data: Any) -> bool:
        """Save template data to a JSON file."""
        try:
            with open(filepath, "w", encoding="utf-8") as f:
                json.dump(template_data, f, indent=2, ensure_ascii=False)
            return True
        except OSError as e:
            logging.warning(f"Error saving template file {filepath}: {e}")
            return False

    def update_template_grid(self) -> None:
        """Clear and rebuild the template grid display."""
        # Clear existing widgets
        for i in reversed(range(self.template_layout.count())):
            self.template_layout.itemAt(i).widget().setParent(None)

        # Add template previews (left-to-right, top-to-bottom ordering)
        cols = 4
        drawable: List[Any] = []
        for template in self.user_templates:
            try:
                preview_widget = self.create_template_preview(template)
            except (AttributeError, KeyError, RuntimeError, TypeError, ValueError):
                logging.warning(
                    "Skipping damaged template %s",
                    template.get("filepath"),
                    exc_info=True,
                )
                continue
            row = len(drawable) // cols
            col = len(drawable) % cols  # Left-to-right ordering
            self.template_layout.addWidget(preview_widget, row, col)
            drawable.append(template)
        self.user_templates[:] = drawable

        # Ensure all previews are properly fitted after grid update
        QTimer.singleShot(200, self.refit_all_previews)

    def create_template_preview(self, template_data: Any) -> Any:
        """Create a widget containing a preview of the template."""
        widget = QWidget()
        widget.setFixedSize(180, 200)
        widget.setStyleSheet("""
            QWidget {
                border: 2px solid #ccc;
                border-radius: 8px;
                background-color: white;
            }
            QWidget:hover {
                border-color: #007acc;
                background-color: #f0f8ff;
            }
        """)

        layout = QVBoxLayout(widget)

        # Preview graphics - use custom view class for better resize handling
        preview_scene = QGraphicsScene(widget)
        preview_view = TemplatePreviewView(preview_scene)
        preview_view.setFixedSize(160, 140)
        preview_view.setRenderHint(QPainter.RenderHint.Antialiasing)
        preview_view.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        preview_view.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)

        # Set template data for dynamic redrawing
        preview_view.set_template_data(template_data, self)

        # Draw template structure with view size for proper scaling
        view_size = (preview_view.width(), preview_view.height())
        self.draw_template_preview(preview_scene, template_data, view_size)

        # Improved fitting approach with better error handling
        bounding_rect = preview_scene.sceneRect()
        if (
            not bounding_rect.isEmpty()
            and bounding_rect.width() > 0
            and bounding_rect.height() > 0
        ):
            content_size = max(bounding_rect.width(), bounding_rect.height())
            padding = max(6, content_size * 0.05)

            padded_rect = bounding_rect.adjusted(-padding, -padding, padding, padding)
            preview_scene.setSceneRect(padded_rect)

            # Store original scene rect for proper fitting on resize
            preview_view.original_scene_rect = padded_rect  # type: ignore[assignment]

            # Use QTimer to ensure fitInView happens after widget is fully initialized
            QTimer.singleShot(
                0, lambda: self.fit_preview_view_safely(preview_view, padded_rect)
            )
        else:
            # Default view for empty or invalid content
            default_rect = QRectF(-50, -50, 100, 100)
            preview_scene.setSceneRect(default_rect)
            preview_view.original_scene_rect = default_rect  # type: ignore[assignment]
            QTimer.singleShot(
                0, lambda: self.fit_preview_view_safely(preview_view, default_rect)
            )

        layout.addWidget(preview_view)

        # Template name
        name = template_data.get("name", "Unnamed Template")
        name_label = QLabel(name)
        name_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        name_label.setWordWrap(True)
        layout.addWidget(name_label)

        # Mouse events
        widget.mousePressEvent = lambda event: self.select_template(  # type: ignore[assignment]
            template_data, widget
        )
        widget.mouseDoubleClickEvent = lambda event: self.use_template(template_data)  # type: ignore[assignment]

        return widget

    def fit_preview_view_safely(self, view: Any, rect: QRectF) -> None:
        """Safely call fitInView for a preview."""
        try:
            if view and not rect.isEmpty():
                view.fitInView(rect, Qt.AspectRatioMode.KeepAspectRatio)
        except (AttributeError, RuntimeError, ValueError) as e:
            logging.warning(f"Warning: Failed to fit preview view: {e}")

    def _editor_scene(self) -> Any:
        """Return the editor scene, so thumbnails follow the user's 2D settings."""
        try:
            scene = self.main_window.init_manager.scene
        except (AttributeError, RuntimeError):
            return None
        # A stand-in main window would answer get_setting() with junk sizes
        return scene if isinstance(scene, QGraphicsScene) else None

    def draw_template_preview(
        self,
        scene: Any,
        template_data: Any,
        view_size: Any = None,  # pylint: disable=unused-argument
    ) -> None:
        """Draw the template into the preview scene using the editor's own items.

        ``view_size`` is kept for callers; the items are sized like the editor's
        and the view's fitInView does the scaling.
        """
        atoms = template_data.get("atoms", [])
        bonds = template_data.get("bonds", [])
        ensure_preview_settings(scene, self._editor_scene())

        if not atoms:
            text = scene.addText("No structure", QFont("Arial", 12))
            text.setDefaultTextColor(QColor("gray"))
            return

        index_of_id = {atom.get("id", i): i for i, atom in enumerate(atoms)}
        preview_atoms = [
            {
                "symbol": atom.get("symbol", "C"),
                "charge": atom.get("charge", 0),
                "radical": atom.get("radical", 0),
                "pos": QPointF(atom["x"], atom["y"]),
                **rs_entry(atom),
            }
            for atom in atoms
        ]
        preview_bonds = []
        for bond in bonds:
            atom1_idx = index_of_id.get(bond.get("atom1"))
            atom2_idx = index_of_id.get(bond.get("atom2"))
            if atom1_idx is None or atom2_idx is None:
                continue
            preview_bonds.append(
                (
                    atom1_idx,
                    atom2_idx,
                    bond.get("order", 1),
                    bond.get("stereo", 0),
                    is_dative(bond),
                )
            )

        atom_items, bond_items, _ = build_preview_items(preview_atoms, preview_bonds)
        for bond_item in bond_items:
            scene.addItem(bond_item)
        for atom_item in atom_items:
            scene.addItem(atom_item)
        # The item bounding rects carry hit padding; fit to what is drawn instead
        scene.setSceneRect(preview_content_rect(atom_items, bond_items))

    def _activate_template_mode(self, template_data: Any) -> None:
        """Switch the main window into template placement mode for the given template."""
        template_name = template_data.get("name", "user_template")
        mode_name = f"template_user_{template_name}"

        # Store template data on the scene
        if (
            hasattr(self.main_window.init_manager, "scene")
            and self.main_window.init_manager.scene is not None
        ):
            self.main_window.init_manager.scene.user_template_data = template_data

        try:
            # Goes through the toolbar so the USER button shows the active mode
            self.main_window.ui_manager.set_mode_and_update_toolbar(mode_name)
            self.main_window.statusBar().showMessage(f"Template mode: {template_name}")
        except (AttributeError, RuntimeError, ValueError) as e:
            logging.warning(f"Failed to switch main window to template mode: {e}")

    def clear_selection(self) -> None:
        """Unhighlight every template; the editor left user-template mode."""
        for i in range(self.template_layout.count()):
            item = self.template_layout.itemAt(i)
            if item and item.widget():
                item.widget().setStyleSheet("""
                    QWidget {
                        border: 2px solid #ccc;
                        border-radius: 8px;
                        background-color: white;
                    }
                    QWidget:hover {
                        border-color: #007acc;
                        background-color: #f0f8ff;
                    }
                """)
        self.selected_template = None
        if self.delete_button is not None:
            self.delete_button.setEnabled(False)

    def select_template(self, template_data: Any, widget: Any) -> None:
        """Select a template and activate template placement mode."""
        self.clear_selection()

        # Highlight selected widget
        widget.setStyleSheet("""
            QWidget {
                border: 3px solid #007acc;
                border-radius: 8px;
                background-color: white;
            }
        """)

        self.selected_template = template_data
        self.delete_button.setEnabled(True)
        self._activate_template_mode(template_data)

    def use_template(self, template_data: Any) -> None:
        """Apply the selected template to the main editor."""
        try:
            self._activate_template_mode(template_data)
            self.selected_template = template_data
        except (AttributeError, RuntimeError, ValueError) as e:
            logging.exception("Failed to apply template: %s", e)

    def save_current_as_template(self) -> None:
        """Save the current editor structure as a new user template."""
        if not self.main_window.state_manager.data.atoms:
            QMessageBox.warning(self, "Warning", "No structure to save as template.")
            return

        # Get template name
        name, ok = QInputDialog.getText(self, "Save Template", "Enter template name:")
        if not ok or not name.strip():
            return

        name = name.strip()

        try:
            # Convert current structure to template format
            template_data = self.convert_structure_to_template(name)

            # Save to file
            filename = f"{template_file_stem(name)}.pmetmplt"
            filepath = os.path.join(self.get_template_directory(), filename)

            if os.path.exists(filepath):
                stored_name = stored_template_name(filepath, name)
                reply = QMessageBox.question(
                    self,
                    "Overwrite Template",
                    f"Template '{stored_name}' already exists. Overwrite?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                )
                if reply != QMessageBox.StandardButton.Yes:
                    return

            if self.save_template_file(filepath, template_data):
                QMessageBox.information(
                    self, "Success", f"Template '{name}' saved successfully."
                )
                self.load_user_templates()  # Refresh the display
            else:
                QMessageBox.critical(self, "Error", "Failed to save template.")

        except (AttributeError, RuntimeError, ValueError) as e:
            logging.exception("Failed to save template: %s", e)

    def convert_structure_to_template(self, name: str) -> Any:
        """Convert the internal molecular data to template format."""
        atoms_data = []
        bonds_data = []

        # Convert atoms
        for atom_id, atom_info in self.main_window.state_manager.data.atoms.items():
            pos = atom_info["pos"]
            atoms_data.append(
                {
                    "id": atom_id,
                    "symbol": atom_info["symbol"],
                    "x": pos[0],
                    "y": pos[1],
                    "charge": atom_info.get("charge", 0),
                    "radical": atom_info.get("radical", 0),
                    **rs_entry(atom_info),
                }
            )

        # Convert bonds
        for (
            atom1_id,
            atom2_id,
        ), bond_info in self.main_window.state_manager.data.bonds.items():
            bonds_data.append(
                {
                    "atom1": atom1_id,
                    "atom2": atom2_id,
                    "order": bond_info["order"],
                    "stereo": bond_info.get("stereo", 0),
                    **dative_entry(bond_info),
                }
            )

        # Create template data
        template_data = {
            "format": "PME Template",
            "version": "1.0",
            "application": "MoleditPy",
            "application_version": VERSION,
            "name": name,
            "created": str(QDateTime.currentDateTime().toString()),
            "atoms": atoms_data,
            "bonds": bonds_data,
        }

        return template_data

    def delete_selected_template(self) -> None:
        """Delete the currently selected template file."""
        if not self.selected_template:
            return

        name = self.selected_template.get("name", "Unknown")
        reply = QMessageBox.question(
            self,
            "Delete Template",
            f"Are you sure you want to delete template '{name}'?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
        )

        if reply == QMessageBox.StandardButton.Yes:
            try:
                filepath = self.selected_template["filepath"]
                os.remove(filepath)
                QMessageBox.information(
                    self, "Success", f"Template '{name}' deleted successfully."
                )
                self.load_user_templates()  # Refresh the display, leave its mode
            except OSError as e:
                logging.exception("Failed to delete template: %s", e)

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


import json
import logging
import os
import sys
from typing import Any, List, Literal, Optional, cast

from PySide6.QtWidgets import QInputDialog, QMessageBox, QDialog
from PySide6.QtCore import Qt


from .about_dialog import AboutDialog
from .align_plane_dialog import AlignPlaneDialog
from .alignment_dialog import AlignmentDialog
from .analysis_window import AnalysisWindow
from .angle_dialog import AngleDialog
from .bond_length_dialog import BondLengthDialog
from .constrained_optimization_dialog import ConstrainedOptimizationDialog
from .dihedral_dialog import DihedralDialog
from .mirror_dialog import MirrorDialog
from .move_group_dialog import MoveGroupDialog
from .move_selected_atoms_dialog import MoveSelectedAtomsDialog
from .periodic_table_dialog import PeriodicTableDialog
from .planarize_dialog import PlanarizeDialog
from .settings_dialog import SettingsDialog
from .color_settings_dialog import ColorSettingsDialog
from .translation_dialog import TranslationDialog
from .user_template_dialog import (
    UserTemplateDialog,
    stored_template_name,
    template_file_stem,
)

# Import VERSION from constants
from ..utils.constants import VERSION


class DialogManager:
    """Independent manager for UI dialogs.

    Ported from MainWindowDialogManager mixin.
    """

    def __init__(self, host: Any) -> None:
        """Initialize DialogManager coordinating application dialogs."""
        self.host = host

    def _get_preselected_atoms_3d(self) -> List[int]:
        """Helper to collect preselected atoms from measurement mode.

        Specifically for 3D Select.
        """
        preselected_atoms = []
        mgr = getattr(self.host, "edit_3d_manager", None)
        if mgr and mgr.selected_atoms_for_measurement:
            preselected_atoms = list(mgr.selected_atoms_for_measurement)
        return preselected_atoms

    def show_about_dialog(self) -> None:
        """Show the custom About dialog with Easter egg functionality"""
        dialog = AboutDialog(self.host, self.host)
        dialog.exec()

    def open_periodic_table_dialog(self) -> None:
        """Open the periodic table dialog and wire up element-selection callback."""
        dialog = PeriodicTableDialog(self.host)
        dialog.element_selected.connect(
            self.host.ui_manager.set_atom_from_periodic_table
        )
        checked_action = self.host.init_manager.tool_group.checkedAction()
        if checked_action is not None and not checked_action.isChecked():
            # The group still names the button that was unchecked for an element
            checked_action = None
        if checked_action:
            self.host.init_manager.tool_group.setExclusive(False)
            checked_action.setChecked(False)
            self.host.init_manager.tool_group.setExclusive(True)
        if dialog.exec() == QDialog.DialogCode.Rejected and checked_action:
            # Closed without an element: the tool from before is still active
            checked_action.setChecked(True)

    def open_analysis_window(self) -> None:
        """Open the analysis window for the current 3D molecule, if available."""
        if self.host.view_3d_manager.current_mol:
            dialog = AnalysisWindow(
                self.host.view_3d_manager.current_mol,
                self.host,
                is_xyz_derived=self.host.is_xyz_derived,
            )
            dialog.exec()
        else:
            self.host.statusBar().showMessage(
                "Please generate a 3D structure first to show analysis."
            )

    def open_template_dialog(self) -> None:
        """Open the template dialog"""
        dialog = UserTemplateDialog(self.host, self.host)
        dialog.exec()

    def open_template_dialog_and_activate(self) -> None:
        """Open the template dialog and activate it.

        Used in the main window.
        """
        _template_dialog = getattr(self.host, "template_dialog", None)
        if _template_dialog and not _template_dialog.isHidden():
            # Bring existing dialog to front
            _template_dialog.raise_()
            _template_dialog.activateWindow()
            return

        # Create new dialog. Picking a template arms it right away, and closing
        # the dialog cleans the mode up, so there is nothing to do on finish.
        self.host.template_dialog = UserTemplateDialog(self.host, self.host)
        self.host.template_dialog.show()

    def save_2d_as_template(self) -> None:
        """Save current 2D structure as a template"""
        if not self.host.state_manager.data.atoms:
            QMessageBox.warning(
                self.host, "Warning", "No structure to save as template."
            )
            return

        # Get template name
        name, ok = QInputDialog.getText(
            self.host, "Save Template", "Enter template name:"
        )
        if not ok or not name.strip():
            return

        name = name.strip()

        try:
            # Template directory
            template_dir = os.path.join(
                self.host.init_manager.settings_dir, "user-templates"
            )
            if not os.path.exists(template_dir):
                os.makedirs(template_dir)
            # Convert current structure to template format using core method
            template_data = self.host.state_manager.data.to_template_dict(
                name, application_version=VERSION
            )

            # Save to file
            filename = f"{template_file_stem(name)}.pmetmplt"
            filepath = os.path.join(template_dir, filename)

            if os.path.exists(filepath):
                stored_name = stored_template_name(filepath, name)
                reply = QMessageBox.question(
                    self.host,
                    "Overwrite Template",
                    f"Template '{stored_name}' already exists. Overwrite?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                )
                if reply != QMessageBox.StandardButton.Yes:
                    return

            with open(filepath, "w", encoding="utf-8") as f:
                json.dump(template_data, f, indent=2, ensure_ascii=False)

            QMessageBox.information(
                self.host, "Success", f"Template '{name}' saved successfully."
            )
            template_dialog = getattr(self.host, "template_dialog", None)
            if template_dialog is not None and not template_dialog.isHidden():
                template_dialog.load_user_templates()

        except OSError as e:
            logging.warning("Failed to save template: %s", e)
            QMessageBox.critical(
                self.host, "Error", "Failed to save template: " + str(e)
            )
        except (AttributeError, RuntimeError, ValueError) as e:
            logging.exception("Failed to save template: %s", e)

    def _show_modeless_dialog(self, dialog: QDialog) -> None:
        """Show a modeless dialog on top, especially important for macOS."""
        if sys.platform == "darwin":
            dialog.setWindowFlag(Qt.WindowType.WindowStaysOnTopHint, True)
        dialog.show()
        dialog.raise_()
        dialog.activateWindow()

    def _exit_measurement_mode(self) -> None:
        """Leave 3D measurement mode so it does not compete for atom picks."""
        if self.host.edit_3d_manager.measurement_mode:
            self.host.init_manager.measurement_action.setChecked(False)
            self.host.edit_3d_manager.toggle_measurement_mode(False)

    def _open_3d_edit_dialog(
        self, dialog: QDialog, accepted_message: Optional[str] = None
    ) -> None:
        """Register and show a modeless 3D edit dialog.

        With *accepted_message*, accepting the dialog shows it in the status
        bar and pushes an undo state. The dialog leaves the active list when
        it finishes either way.
        """
        self.host.edit_3d_manager.active_3d_dialogs.append(dialog)
        self._show_modeless_dialog(dialog)
        if accepted_message is not None:
            dialog.accepted.connect(
                lambda: self.host.statusBar().showMessage(accepted_message)
            )
            dialog.accepted.connect(self.host.edit_actions_manager.push_undo_state)
        dialog.finished.connect(
            lambda: self.host.edit_3d_manager.remove_dialog_from_list(dialog)
        )

    def open_translation_dialog(self) -> None:
        """Open the translation dialog"""
        # Read the selection before leaving measurement mode clears it.
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = TranslationDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, "Translation applied.")

    def open_move_group_dialog(self) -> None:
        """Open Move Group dialog"""
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = MoveGroupDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, "Group transformation applied.")

    def open_move_selected_atoms_dialog(self) -> None:
        """Open Move Selected Atoms dialog"""
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = MoveSelectedAtomsDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, "Selected atoms transformation applied.")

    def open_align_plane_dialog(self, plane: str) -> None:
        """Open align dialog"""
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = AlignPlaneDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            cast(Literal["xy", "xz", "yz"], plane),
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, f"Atoms aligned to {plane.upper()} plane.")

    def open_planarize_dialog(self, plane: Optional[str] = None) -> None:
        """Open dialog to project selected atoms to the best-fit plane"""
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = PlanarizeDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, "Selection planarized to best-fit plane.")

    def open_alignment_dialog(self, axis: str) -> None:
        """Open alignment dialog"""
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = AlignmentDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            cast(Literal["x", "y", "z"], axis),
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, f"Atoms aligned to {axis.upper()}-axis.")

    def open_bond_length_dialog(self) -> None:
        """Open bond length adjustment dialog"""
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = BondLengthDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, "Bond length adjusted.")

    def open_angle_dialog(self) -> None:
        """Open angle adjustment dialog"""
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = AngleDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, "Angle adjusted.")

    def open_dihedral_dialog(self) -> None:
        """Open dihedral angle adjustment dialog"""
        preselected_atoms = self._get_preselected_atoms_3d()
        self._exit_measurement_mode()
        dialog = DihedralDialog(
            self.host.view_3d_manager.current_mol,
            self.host,
            preselected_atoms,
            parent=self.host,
        )
        self._open_3d_edit_dialog(dialog, "Dihedral angle adjusted.")

    def open_mirror_dialog(self) -> None:
        """Open mirror function dialog"""
        if not self.host.view_3d_manager.current_mol:
            self.host.statusBar().showMessage("No 3D molecule loaded.")
            return
        self._exit_measurement_mode()
        dialog = MirrorDialog(
            self.host.view_3d_manager.current_mol, self.host, parent=self.host
        )
        self._open_3d_edit_dialog(dialog, "Mirror applied.")

    def open_settings_dialog(self) -> None:
        """Open the application settings dialog."""
        dialog = SettingsDialog(self.host.init_manager.settings, parent=self.host)
        dialog.exec()

    def open_color_settings_dialog(self) -> None:
        """Open the CPK color settings dialog."""
        dialog = ColorSettingsDialog(self.host.init_manager.settings, parent=self.host)
        dialog.exec()

    def open_constrained_optimization_dialog(self) -> None:
        """Open constrained optimization dialog"""
        if not self.host.view_3d_manager.current_mol:
            self.host.statusBar().showMessage("No 3D molecule loaded.")
            return
        self._exit_measurement_mode()
        # Each dialog saves its own copy of the constraint list, so a second
        # one would undo the changes of the first.
        active_dialogs = self.host.edit_3d_manager.active_3d_dialogs
        for opened in active_dialogs:
            if isinstance(opened, ConstrainedOptimizationDialog):
                # Last in the list: it takes the picks again.
                active_dialogs.remove(opened)
                active_dialogs.append(opened)
                self._show_modeless_dialog(opened)
                return
        dialog = ConstrainedOptimizationDialog(
            self.host.view_3d_manager.current_mol, self.host, parent=self.host
        )
        self._open_3d_edit_dialog(dialog)

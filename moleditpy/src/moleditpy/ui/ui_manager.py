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
from typing import Any, Optional, Union

import vtk

# PySide6 Modules
from PySide6.QtCore import QEvent, Qt, QTimer, QObject
from PySide6.QtWidgets import (
    QApplication,
    QGraphicsView,
    QMainWindow,
    QMessageBox,
    QSplitter,
    QWidget,
)
from PySide6.QtGui import QDragEnterEvent, QDropEvent

from ..utils.sip_isdeleted_safe import sip_isdeleted_safe

from .custom_interactor_style import CustomInteractorStyle


# Files the editor opens itself when they are dropped on the window
_DROP_EXTENSIONS = (".pmeraw", ".pmeprj", ".mol", ".sdf", ".xyz")


# --- Classes ---
class UIManager(QObject):
    """Manages 2D editing mode, toolbar state, and host window event filtering."""

    def __init__(self, host: Any) -> None:
        """Initialize UIManager coordinating UI state and viewport events."""
        super().__init__(host if isinstance(host, QObject) else None)
        self.is_2d_editable = False
        self.host = host

    def update_status_bar(self, message: str) -> None:
        """Update status bar with worker messages."""
        self.host.statusBar().showMessage(message)

    def set_mode(self, mode_str: str) -> None:
        """Switch the scene to the given editing mode and update cursor and status bar."""
        if isinstance(mode_str, tuple):
            mode_str = (
                f"bond_{mode_str[0]}_{mode_str[1]}"
                if len(mode_str) == 2
                else str(mode_str[0])
            )

        prev_mode = getattr(self.host.init_manager.scene, "mode", None)
        self.host.set_scene_mode(mode_str)
        self.host.init_manager.view_2d.setMouseTracking(True)

        # Trigger immediate scene refresh to show/update template previews
        self.host.init_manager.scene.refresh_mode_state()
        # A shortcut key can switch modes mid-drag; drop the abandoned chain anchor.
        if prev_mode == "chain" and mode_str != "chain":
            self.host.init_manager.scene.clear_chain_preview()

        # Clear ghost when leaving template mode
        if (
            prev_mode
            and prev_mode.startswith("template")
            and not mode_str.startswith("template")
        ):
            self.host.init_manager.scene.clear_template_preview()
        elif not mode_str.startswith("template"):
            self.host.init_manager.scene.template_preview.hide()

        if not mode_str.startswith("template_user"):
            self._clear_template_dialog_selection()

        # Set cursor shape
        if mode_str == "select":
            self.host.init_manager.view_2d.setCursor(Qt.CursorShape.ArrowCursor)
        elif mode_str.startswith(("atom", "bond", "template", "chain")):
            self.host.init_manager.view_2d.setCursor(Qt.CursorShape.CrossCursor)
        elif mode_str.startswith(("charge", "radical", "rs_label")):
            self.host.init_manager.view_2d.setCursor(Qt.CursorShape.CrossCursor)
        else:
            self.host.init_manager.view_2d.setCursor(Qt.CursorShape.ArrowCursor)

        if mode_str.startswith("atom"):
            atom_symbol = mode_str.split("_")[1]
            self.host.set_scene_atom_symbol(atom_symbol)
            self.host.update_status_message(f"Mode: Draw Atom ({atom_symbol})")
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)
            self.host.init_manager.view_2d.setMouseTracking(True)
            self.host.set_scene_bond_properties(1, 0)
        elif mode_str == "bond_dative":
            self.host.set_scene_atom_symbol("C")
            self.host.set_scene_bond_properties(1, 0, dative=True)
            self.host.update_status_message(
                "Mode: Draw Dative Bond (Drag from donor to acceptor)"
            )
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)
            self.host.init_manager.view_2d.setMouseTracking(True)
        elif mode_str.startswith("bond"):
            self.host.set_scene_atom_symbol("C")
            parts = mode_str.split("_")
            order = int(parts[1])
            stereo = int(parts[2]) if len(parts) > 2 else 0
            self.host.set_scene_bond_properties(order, stereo)
            if mode_str == "bond_2_5":
                self.host.update_status_message(
                    "Mode: Toggle E/Z (Click on a double bond: Z -> E -> none)"
                )
            else:
                stereo_text = {0: "", 1: " (Wedge)", 2: " (Dash)"}.get(stereo, "")
                self.host.update_status_message(
                    f"Mode: Draw Bond (Order: {order}{stereo_text})"
                )
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)
            self.host.init_manager.view_2d.setMouseTracking(True)
        elif mode_str == "chain":
            self.host.set_scene_atom_symbol("C")
            self.host.set_scene_bond_properties(1, 0)
            self.host.update_status_message(
                "Mode: Alkyl Chain (Drag to set the chain length)"
            )
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)
            self.host.init_manager.view_2d.setMouseTracking(True)
        elif mode_str.startswith("template"):
            if mode_str.startswith("template_user"):
                # User template mode
                template_name = mode_str.replace("template_user_", "")
                self.host.statusBar().showMessage(
                    f"Mode: User Template ({template_name})"
                )
            else:
                # Built-in template mode
                self.host.statusBar().showMessage(
                    f"Mode: {mode_str.split('_')[1].capitalize()} Template"
                )
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)
        elif mode_str == "charge_plus":
            self.host.statusBar().showMessage("Mode: Increase Charge (Click on Atom)")
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)
        elif mode_str == "charge_minus":
            self.host.statusBar().showMessage("Mode: Decrease Charge (Click on Atom)")
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)
        elif mode_str == "radical":
            self.host.update_status_message("Mode: Toggle Radical (Click on Atom)")
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)
        elif mode_str == "rs_label":
            self.host.update_status_message(
                "Mode: Toggle R/S (Click on a stereocenter: R -> S -> none)"
            )
            self.host.init_manager.view_2d.setDragMode(QGraphicsView.DragMode.NoDrag)

        else:  # Select mode
            self.host.update_status_message("Mode: Select")
            self.host.init_manager.view_2d.setDragMode(
                QGraphicsView.DragMode.RubberBandDrag
            )
            self.host.set_scene_bond_properties(1, 0)

    def _clear_template_dialog_selection(self) -> None:
        """Drop the template dialog's highlight once another mode takes over."""
        dialog = getattr(self.host, "template_dialog", None)
        if dialog is None:
            return
        try:
            dialog.clear_selection()
        except (AttributeError, RuntimeError):
            logging.debug("Template dialog selection not cleared", exc_info=True)

    def set_mode_and_update_toolbar(self, mode_str: str) -> None:
        """Switch mode and synchronize the active toolbar button highlight."""
        self.set_mode(mode_str)
        for action in self.host.init_manager.mode_actions.values():
            action.setChecked(False)

        # Exact match, or the one USER button standing for every user template
        matched_key = None
        if mode_str in self.host.init_manager.mode_actions:
            matched_key = mode_str
        elif mode_str.startswith("template_user"):
            matched_key = "template_user"

        matched = self.host.init_manager.mode_actions.get(matched_key)
        if matched is not None:
            matched.setChecked(True)

    def activate_select_mode(self) -> None:
        """Switch to selection mode and check the select toolbar button."""
        self.set_mode("select")
        if "select" in self.host.init_manager.mode_actions:
            self.host.init_manager.mode_actions["select"].setChecked(True)

    def set_atom_from_periodic_table(self, symbol: str) -> None:
        """Helper to set the current mode from periodic table selection."""
        self.set_mode(f"atom_{symbol}")

    def eventFilter(self, obj: Optional[QObject], event: Optional[QEvent]) -> bool:
        """Forward focus and drag-and-drop events from the host window."""
        if event is None:
            return False
        if (
            self.host.view_3d_manager.plotter
            and obj is self.host.view_3d_manager.plotter
            and event.type() == QEvent.Type.MouseButtonPress
        ):
            self.host.init_manager.view_2d.setFocus()

        if obj is self.host:
            # Handle Drag and Drop via event filter
            if event.type() == QEvent.Type.DragEnter and isinstance(
                event, QDragEnterEvent
            ):
                self.handle_drag_enter_event(event)
                return True
            if event.type() == QEvent.Type.Drop and isinstance(event, QDropEvent):
                self.handle_drop_event(event)
                return True

            # Handle Window Close via event filter
            if event.type() == QEvent.Type.Close:
                if not self.handle_close_event(event):
                    event.ignore()
                    return True  # Stop propagation

        return super().eventFilter(obj, event) if obj is not None else False

    def handle_close_event(self, event: QEvent) -> bool:
        """
        Handle application close logic.
        Returns True if close should proceed, False if it should be cancelled.
        """
        calculations_ready = self.host.compute_manager.prepare_calculation_shutdown()
        optimizations_ready = self.host.edit_3d_manager.prepare_optimization_shutdown()
        if not calculations_ready or not optimizations_ready:
            return False
        # 1. Persist settings
        try:
            modified = self.host.init_manager.settings_dirty or (
                self.host.init_manager.settings != self.host.initial_settings
            )
            if modified:
                self.host.init_manager.save_settings()
                self.host.set_settings_dirty(False)
        except (AttributeError, RuntimeError, TypeError, ValueError, OSError):
            # Safe defensive fallback catching AttributeError, RuntimeError, TypeError, ValueError, OSError
            logging.debug("Suppressed non-critical error", exc_info=True)

        # 2. Handle unsaved changes
        if self.host.state_manager.has_unsaved_changes:
            reply = QMessageBox.question(
                self.host,
                "Unsaved Changes",
                "You have unsaved changes. Do you want to save them?",
                QMessageBox.StandardButton.Yes
                | QMessageBox.StandardButton.No
                | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Yes,
            )

            if reply == QMessageBox.StandardButton.Yes:
                self.host.io_manager.save_project()
                if self.host.state_manager.has_unsaved_changes:
                    return False
            elif reply == QMessageBox.StandardButton.Cancel:
                return False

        # 3. Gracefully close child windows and cleanup threads
        try:
            for widget in QApplication.topLevelWidgets():
                if (
                    widget is not None
                    and widget != self.host
                    and isinstance(widget, (QWidget, QMainWindow))
                ):
                    try:
                        widget.close()
                    except (RuntimeError, TypeError):
                        # Safe defensive fallback catching RuntimeError, TypeError
                        logging.debug("Suppressed non-critical error", exc_info=True)

        except (AttributeError, RuntimeError, TypeError, ValueError):
            # Safe defensive fallback catching AttributeError, RuntimeError, TypeError, ValueError
            logging.debug("Suppressed non-critical error", exc_info=True)

        # Again: a plugin window may have stored a setting while closing
        self.host.init_manager.save_settings()

        # Mark shutdown so benign teardown errors don't pop an error dialog.
        app = QApplication.instance()
        if app is not None:
            app.setProperty("moleditpy_shutting_down", True)

        return True

    def closeEvent(self, event: QEvent) -> None:
        """Deprecated: Use handle_close_event via eventFilter."""
        if self.handle_close_event(event):
            event.accept()
        else:
            event.ignore()

    def toggle_3d_edit_mode(self, checked: bool) -> None:
        """Toggle 3D Drag mode."""
        if checked:
            # Disable measurement mode when 3D Drag is on
            if self.host.edit_3d_manager.measurement_mode:
                self.host.init_manager.measurement_action.setChecked(False)
                self.host.edit_3d_manager.toggle_measurement_mode(False)

        self.host.set_3d_edit_mode(checked)
        if checked:
            self.host.update_status_message("3D Drag Mode: ON.")
        else:
            self.host.update_status_message("3D Drag Mode: OFF.")
            # Reset any stuck VTK interactor state when leaving 3D edit mode
            try:
                interactor_style = (
                    self.host.view_3d_manager.plotter.interactor.GetInteractorStyle()
                )
                if hasattr(interactor_style, "reset_interactor_state"):
                    interactor_style.reset_interactor_state()
            except (AttributeError, RuntimeError):
                # Safe defensive fallback catching AttributeError, RuntimeError
                logging.debug("Suppressed non-critical error", exc_info=True)
        self.host.init_manager.view_2d.setFocus()

    def _setup_3d_picker(self) -> None:
        """Configure atom picking callback on 3D PyVista viewport."""
        self.host.set_plotter_picker(vtk.vtkCellPicker())
        self.host.view_3d_manager.plotter.picker.SetTolerance(0.025)

        # Create CustomInteractorStyle
        style = CustomInteractorStyle(self.host)

        # Set interactor style
        self._install_interactor_style(style)
        self.host.view_3d_manager.plotter.interactor.Initialize()

        # Watchdog: if anything silently replaces the custom style (observed as
        # "rotation works but pick/select is dead"), report it and reinstall.
        self._expected_style = style
        self._style_watchdog = QTimer(self)
        self._style_watchdog.setInterval(2000)
        self._style_watchdog.timeout.connect(self._check_interactor_style)
        self._style_watchdog.start()

    def _install_interactor_style(self, style: Any) -> None:
        """Install *style* through pyvista's bookkeeping, not raw VTK.

        pyvista's RenderWindowInteractor re-asserts its own ``_style_class``
        via ``update_style()`` whenever its built-in double-click chart
        handler fires (fast clicks!). Installing through the ``iren.style``
        property keeps that bookkeeping pointing at our style so the
        re-assert is a no-op instead of an eviction.
        """
        plotter = self.host.view_3d_manager.plotter
        try:
            plotter.iren.style = style
        except AttributeError:
            plotter.interactor.SetInteractorStyle(style)

    def _check_interactor_style(self) -> None:
        """Reinstall CustomInteractorStyle if it was silently replaced."""
        try:
            interactor = self.host.view_3d_manager.plotter.interactor
            current = interactor.GetInteractorStyle()
            if current is self._expected_style:
                return
            name = type(current).__name__
            if "RubberBand" in name:  # legitimate temporary box-selection style
                return
            logging.debug(
                "3D interactor style was replaced by %s — reinstalling "
                "CustomInteractorStyle",
                name,
            )
            self._install_interactor_style(self._expected_style)
        except (AttributeError, RuntimeError):
            logging.debug("Style watchdog check failed", exc_info=True)

    @staticmethod
    def _accept_as_copy(event: Union[QDragEnterEvent, QDropEvent]) -> None:
        """Accept a file drag as a copy, or refuse it if the source cannot copy.

        Never acceptProposedAction(): Shift during a drag from Explorer proposes
        a move, and accepting one tells Explorer the file now lives here, so it
        removes the original. MoleditPy only ever reads a dropped file.
        """
        if event.possibleActions() & Qt.DropAction.CopyAction:
            event.setDropAction(Qt.DropAction.CopyAction)
            event.accept()
        else:
            event.ignore()

    def handle_drag_enter_event(self, event: QDragEnterEvent) -> None:
        """Internal handler for drag enter event (bypasses PyQt type checks in tests)."""
        mime_data = event.mimeData()
        if mime_data is None or not mime_data.hasUrls():
            event.ignore()
            return

        for url in mime_data.urls():
            if not url.isLocalFile():
                continue

            file_lower = url.toLocalFile().lower()
            # 1. Built-in extensions
            if file_lower.endswith(_DROP_EXTENSIONS):
                self._accept_as_copy(event)
                return

            # 2. Plugin drop handlers (accept if any handlers exist)
            plugin_mgr = getattr(self.host, "plugin_manager", None)
            if plugin_mgr and getattr(plugin_mgr, "drop_handlers", []):
                self._accept_as_copy(event)
                return

        event.ignore()

    def handle_drop_event(self, event: QDropEvent) -> None:
        """Internal handler for file drop event (bypasses PyQt type checks in tests)."""
        mime_data = event.mimeData()
        if mime_data is None:
            event.ignore()
            return
        urls = mime_data.urls()
        file_paths = [u.toLocalFile() for u in urls if u.isLocalFile()]
        if not any(file_paths):
            event.ignore()
            return
        # Before anything opens: a source that can only move is refused outright.
        if not event.possibleActions() & Qt.DropAction.CopyAction:
            event.ignore()
            return

        # 1. Plugin Handlers
        plugin_mgr = getattr(self.host, "plugin_manager", None)
        # The first file that a plugin or the editor can open
        for file_path in file_paths:
            for handler_def in getattr(plugin_mgr, "drop_handlers", []):
                try:
                    if handler_def["callback"](file_path):
                        self._accept_as_copy(event)
                        return
                except (Exception, SystemExit):
                    # plugins have full app access; catch everything to prevent app-wide crash
                    logging.warning("Error in plugin drop handler", exc_info=True)
            if file_path.lower().endswith(_DROP_EXTENSIONS):
                break

        # 2. Built-in Handlers
        file_lower = file_path.lower()
        if file_lower.endswith((".pmeraw", ".pmeprj")):
            self.host.io_manager.open_project_file(file_path=file_path)
            QTimer.singleShot(100, self.host.view_3d_manager.fit_to_view)
            self._accept_as_copy(event)
        elif file_lower.endswith((".mol", ".sdf")):
            # Robust check for drop target using childAt
            drag_point = event.position().toPoint()
            target_widget = self.host.childAt(drag_point)

            # Identify if the target widget is the plotter (or one of its children)
            is_on_3d = False
            if self.host.view_3d_manager.plotter:
                plotter_widget = self.host.init_manager.splitter.widget(1)
                if target_widget == plotter_widget or plotter_widget.isAncestorOf(
                    target_widget
                ):
                    is_on_3d = True

            if is_on_3d:
                self.host.io_manager.load_mol_file_for_3d_viewing(file_path=file_path)
                # Ensure 3D viewer zooms and renders the dropped molecule
                QTimer.singleShot(
                    100, lambda: self.host.view_3d_manager.plotter.view_isometric()
                )
                QTimer.singleShot(
                    150, lambda: self.host.view_3d_manager.plotter.render()
                )
            else:
                self.host.io_manager.load_mol_file(file_path=file_path)
                QTimer.singleShot(100, self.host.view_3d_manager.fit_to_view)

            self._accept_as_copy(event)
        elif file_lower.endswith(".xyz"):
            self.host.io_manager.load_xyz_for_3d_viewing(file_path=file_path)
            QTimer.singleShot(100, self.host.view_3d_manager.fit_to_view)
            self._accept_as_copy(event)
        else:
            self.host.statusBar().showMessage(f"Unsupported file type: {file_path}")
            event.ignore()

    def _enable_3d_edit_actions(self, enabled: bool = True) -> None:
        """Enable/disable 3D edit actions."""
        actions = [
            "translation_action",
            "move_group_action",
            "move_selected_atoms_action",
            "alignplane_xy_action",
            "alignplane_xz_action",
            "alignplane_yz_action",
            "align_x_action",
            "align_y_action",
            "align_z_action",
            "bond_length_action",
            "angle_action",
            "dihedral_action",
            "mirror_action",
            "planarize_action",
            "constrained_opt_action",
        ]

        # Also enable/disable menus
        menus = ["align_menu"]

        for action_name in actions:
            getattr(self.host, action_name).setEnabled(enabled)

        for menu_name in menus:
            getattr(self.host, menu_name).setEnabled(enabled)

    def _enable_3d_features(self, enabled: bool = True) -> None:
        """Enable/disable 3D features."""
        # Basic 3D features
        basic_3d_actions = ["optimize_3d_button", "export_button", "analysis_action"]

        for action_name in basic_3d_actions:
            # Check both host and init_manager for these UI components
            obj = getattr(self.host, action_name, None)
            if obj is None:
                obj = getattr(self.host.init_manager, action_name, None)

            if obj is None:
                continue

            try:
                if action_name == "optimize_3d_button":
                    # Optimization is disabled for XYZ-derived or failed-chem-check molecules
                    is_xyz = getattr(self.host, "is_xyz_derived", False)
                    chem_failed = getattr(
                        self.host, "chem_check_tried", False
                    ) and getattr(self.host, "chem_check_failed", False)

                    can_optimize = enabled and not (is_xyz or chem_failed)
                    obj.setEnabled(can_optimize)
                else:
                    obj.setEnabled(enabled)
            except (AttributeError, RuntimeError, TypeError, ValueError):
                # Suppress non-critical 3D feature state update errors if widgets are not fully initialized
                # Safe defensive fallback catching AttributeError, RuntimeError, TypeError, ValueError
                logging.debug("Suppressed non-critical error", exc_info=True)

        # Plugins may draw a structure without enabling the features above, so
        # these core 3D interactors only go off while a calculation is running.
        usable = enabled or not self.host.compute_manager.active_worker_ids
        for core_act in ["measurement_action", "edit_3d_action"]:
            obj = getattr(self.host, core_act, None)
            if obj is None:
                obj = getattr(self.host.init_manager, core_act, None)
            if obj:
                obj.setEnabled(usable)

        self._enable_3d_edit_actions(enabled)

    def enter_3d_viewer_mode(self) -> None:
        """Switch the application UI layout to 3D viewer mode (Public API)."""
        self.enter_3d_viewer_ui_mode()

    def enable_3d_features(self, enabled: bool) -> None:
        """Enable or disable 3D UI features (Public API)."""
        self._enable_3d_features(enabled)

    def enable_3d_edit_actions(self, enabled: bool) -> None:
        """Enable or disable 3D editing actions (Public API)."""
        self._enable_3d_edit_actions(enabled)

    def setup_3d_picker(self) -> None:
        """Initialize the 3D interaction picker (Public API)."""
        self._setup_3d_picker()

    def enter_3d_viewer_ui_mode(self) -> None:
        """Set UI mode to 3D viewer."""
        self.is_2d_editable = False
        self.host.init_manager.cleanup_button.setEnabled(False)
        self.host.init_manager.convert_button.setEnabled(False)
        for action in self.host.init_manager.tool_group.actions():
            action.setEnabled(False)
        if self.host.init_manager.other_atom_action:
            self.host.init_manager.other_atom_action.setEnabled(False)

        self.host.ui_manager.minimize_2d_panel()

        # Collectively enable 3D-related features
        self.enable_3d_features(True)

    def restore_ui_for_editing(self) -> None:
        """Enables all 2D editing UI elements."""
        self.is_2d_editable = True
        self.restore_2d_panel()
        self.host.init_manager.cleanup_button.setEnabled(True)
        self.host.init_manager.convert_button.setEnabled(True)

        for action in self.host.init_manager.tool_group.actions():
            action.setEnabled(True)

        if self.host.init_manager.other_atom_action:
            self.host.init_manager.other_atom_action.setEnabled(True)

        # Collectively disable 3D edit functions when returning to 2D mode
        self._enable_3d_edit_actions(False)

    def ensure_2d_editable(self) -> None:
        """Leave 3D viewer mode, keeping the 3D structure, before a 2D import."""
        if self.is_2d_editable:
            return
        self.restore_ui_for_editing()
        if self.host.view_3d_manager.current_mol is not None:
            self._enable_3d_edit_actions(True)

    def minimize_2d_panel(self) -> None:
        """Minimize (hide) 2D panel."""
        sizes = self.host.init_manager.splitter.sizes()
        # Only if not already minimized
        if sizes[0] > 0:
            total_width = sum(sizes)
            self.host.init_manager.splitter.setSizes([0, total_width])

    def restore_2d_panel(self) -> None:
        """Restore 2D panel."""
        sizes = self.host.init_manager.splitter.sizes()

        # Check sizes list before access
        if sizes and sizes[0] == 0:
            self.host.init_manager.splitter.setSizes([600, 600])

    def set_panel_layout(self, left_percent: int, right_percent: int) -> None:
        """Set panel layout ratio."""
        if left_percent + right_percent != 100:
            return

        total_width = self.host.init_manager.splitter.width()
        if total_width <= 0:
            total_width = 1200  # Default width

        left_width = int(total_width * left_percent / 100)
        right_width = int(total_width * right_percent / 100)

        self.host.init_manager.splitter.setSizes([left_width, right_width])

        # Show feedback
        self.host.statusBar().showMessage(
            f"Panel layout set to {left_percent}% : {right_percent}%", 2000
        )

    def toggle_2d_panel(self) -> None:
        """Toggle 2D panel visibility."""
        sizes = self.host.init_manager.splitter.sizes()
        if not sizes:
            return

        if sizes[0] == 0:
            # Restore if hidden
            self.host.ui_manager.restore_2d_panel()
            self.host.statusBar().showMessage("2D panel restored", 1500)
        else:
            # Minimize if shown
            self.host.ui_manager.minimize_2d_panel()
            self.host.statusBar().showMessage("2D panel minimized", 1500)

    def _get_live_splitter(self) -> Optional[QSplitter]:
        """Return splitter only when wrapper and C++ object are still alive."""
        init_manager = getattr(self.host, "init_manager", None)
        splitter = getattr(init_manager, "splitter", None)
        if not isinstance(splitter, QSplitter):
            return None

        if sip_isdeleted_safe(splitter):
            return None

        return splitter

    def on_splitter_moved(self, pos: int, index: int) -> None:
        """Feedback for splitter movement."""
        splitter = self._get_live_splitter()
        if splitter is None:
            return

        try:
            sizes = splitter.sizes()
        except (AttributeError, RuntimeError, TypeError):
            return

        if len(sizes) >= 2:
            total = sum(sizes)
            if total > 0:
                left_percent = round(sizes[0] * 100 / total)
                right_percent = round(sizes[1] * 100 / total)

                # Show ratio in tooltip
                try:
                    handle = splitter.handle(1)
                except (AttributeError, RuntimeError, TypeError):
                    return
                if handle:
                    try:
                        handle.setToolTip(f"2D: {left_percent}% | 3D: {right_percent}%")
                    except (AttributeError, RuntimeError, TypeError):
                        return

    def setup_splitter_tooltip(self) -> None:
        """Set initial splitter tooltip."""
        splitter = self._get_live_splitter()
        if splitter is None:
            return

        try:
            handle = splitter.handle(1)
        except (AttributeError, RuntimeError, TypeError):
            return

        if handle:
            try:
                handle.setToolTip(
                    "Drag to resize panels | Ctrl+1/2/3 for presets | Ctrl+H to toggle 2D panel"
                )
            except (AttributeError, RuntimeError, TypeError):
                return
            # Show initial ratio
            self.on_splitter_moved(0, 0)

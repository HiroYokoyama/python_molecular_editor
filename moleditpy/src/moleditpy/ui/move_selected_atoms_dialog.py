#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

from typing import Optional, Any
import logging
import pyvista as pv
from PySide6.QtCore import QEvent, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtWidgets import (
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
)

from .atom_picking import pick_atom_index_from_screen
from .base_picking_dialog import BasePickingDialog
from .move_dialog_mixin import MoveDialogMixin


class MoveSelectedAtomsDialog(MoveDialogMixin, BasePickingDialog):
    """Dialog to select specific atoms and perform translation/rotation on them."""

    HIGHLIGHT_ACTOR = "move_selected_atoms_highlight"
    EMPTY_SELECTION_WARNING = "Please select atoms first."
    NO_SELECTION_TEXT = "No atoms selected"
    SELECTION_PREFIX = "Selected"

    def __init__(
        self,
        mol: Any,
        main_window: Any,
        preselected_atoms: Any = None,
        parent: Any = None,
    ) -> None:
        """Initialize move selected atoms dialog."""
        super().__init__(mol, main_window, parent)
        self.selected_atoms: set[int] = set()

        if preselected_atoms:
            self.selected_atoms.update(preselected_atoms)

        self.clicked_atom_for_toggle: Optional[int] = None
        # State for group movement (used by dialog's own event filter)
        self.drag_atom_idx: Optional[int] = None
        self.potential_drag: bool = False
        self.is_dragging_group: bool = False
        self.drag_start_pos: Optional[Any] = None
        self.mouse_moved_during_drag: bool = False
        self._consume_next_left_release: bool = False
        self.highlight_actor: Optional[pv.Actor] = None
        self.original_style: Optional[Any] = None
        self._click_press_pos: Optional[Any] = None

        self.widgets: dict[str, Any] = {}

        self.init_ui()
        if self.selected_atoms:
            self.show_atom_labels()
            self.update_display()

    @property
    def group_atoms(self) -> set[int]:
        """Expose selected_atoms as group_atoms for CustomInteractorStyle compatibility."""
        return self.selected_atoms

    @group_atoms.setter
    def group_atoms(self, value: set[int]) -> None:
        """Set the selected atom group."""
        self.selected_atoms = value

    def init_ui(self) -> None:
        """Initialize UI widgets and layout."""
        self.setWindowTitle("Move Selected Atoms")
        self.setModal(False)
        self.resize(300, 400)
        layout = QVBoxLayout(self)

        # Instructions
        instruction_label = QLabel(
            "Click atoms in the 3D view to select/deselect them.\n"
            "Left-drag: Move the selected atoms\n"
            "Right-drag: Rotate the selected atoms around their center"
        )
        instruction_label.setWordWrap(True)
        layout.addWidget(instruction_label)

        # Selected atoms display
        self.selection_label = QLabel("No atoms selected")
        self.widgets["selection_label"] = self.selection_label
        layout.addWidget(self.selection_label)

        self._init_translation_ui(layout)
        self._init_rotation_ui(layout)
        self._init_buttons_ui(layout)

        # Enable picking to handle atom selection
        self.enable_picking()

    def _init_translation_ui(self, layout: QVBoxLayout) -> None:
        """Initialize translation widgets."""
        trans_group = QLabel("Translation (Å):")
        trans_group.setStyleSheet("font-weight: bold;")
        layout.addWidget(trans_group)

        trans_layout = QGridLayout()
        x_in = QLineEdit("0.0")
        y_in = QLineEdit("0.0")
        z_in = QLineEdit("0.0")
        # The field has the focus from the start: typing has to replace the 0.0
        x_in.selectAll()

        self.x_trans_input = x_in
        self.widgets["x_trans_input"] = x_in
        self.y_trans_input = y_in
        self.widgets["y_trans_input"] = y_in
        self.z_trans_input = z_in
        self.widgets["z_trans_input"] = z_in

        # Execute apply_translation on Enter key
        x_in.returnPressed.connect(self.apply_translation)
        y_in.returnPressed.connect(self.apply_translation)
        z_in.returnPressed.connect(self.apply_translation)

        trans_layout.addWidget(QLabel("X:"), 0, 0)
        trans_layout.addWidget(x_in, 0, 1)
        trans_layout.addWidget(QLabel("Y:"), 1, 0)
        trans_layout.addWidget(y_in, 1, 1)
        trans_layout.addWidget(QLabel("Z:"), 2, 0)
        trans_layout.addWidget(z_in, 2, 1)

        trans_button_layout = QHBoxLayout()
        reset_trans_button = QPushButton("Reset")
        reset_trans_button.clicked.connect(self.reset_translation_inputs)
        trans_button_layout.addWidget(reset_trans_button)

        apply_trans_button = QPushButton("Apply Translation")
        apply_trans_button.clicked.connect(self.apply_translation)
        trans_button_layout.addWidget(apply_trans_button)

        trans_layout.addLayout(trans_button_layout, 3, 0, 1, 2)
        layout.addLayout(trans_layout)

    def _init_rotation_ui(self, layout: QVBoxLayout) -> None:
        """Initialize rotation widgets."""
        rot_group = QLabel("Rotation (degrees):")
        rot_group.setStyleSheet("font-weight: bold;")
        layout.addWidget(rot_group)

        rot_layout = QGridLayout()
        x_rot = QLineEdit("0.0")
        y_rot = QLineEdit("0.0")
        z_rot = QLineEdit("0.0")

        self.x_rot_input = x_rot
        self.widgets["x_rot_input"] = x_rot
        self.y_rot_input = y_rot
        self.widgets["y_rot_input"] = y_rot
        self.z_rot_input = z_rot
        self.widgets["z_rot_input"] = z_rot

        # Execute apply_rotation on Enter key
        x_rot.returnPressed.connect(self.apply_rotation)
        y_rot.returnPressed.connect(self.apply_rotation)
        z_rot.returnPressed.connect(self.apply_rotation)

        rot_layout.addWidget(QLabel("Around X:"), 0, 0)
        rot_layout.addWidget(x_rot, 0, 1)
        rot_layout.addWidget(QLabel("Around Y:"), 1, 0)
        rot_layout.addWidget(y_rot, 1, 1)
        rot_layout.addWidget(QLabel("Around Z:"), 2, 0)
        rot_layout.addWidget(z_rot, 2, 1)

        rot_button_layout = QHBoxLayout()
        reset_rot_button = QPushButton("Reset")
        reset_rot_button.clicked.connect(self.reset_rotation_inputs)
        rot_button_layout.addWidget(reset_rot_button)

        apply_rot_button = QPushButton("Apply Rotation")
        apply_rot_button.clicked.connect(self.apply_rotation)
        rot_button_layout.addWidget(apply_rot_button)

        rot_layout.addLayout(rot_button_layout, 3, 0, 1, 2)
        layout.addLayout(rot_layout)

    def _init_buttons_ui(self, layout: QVBoxLayout) -> None:
        """Initialize bottom buttons."""
        button_layout = QHBoxLayout()

        box_select_btn = QPushButton("Box Selection: OFF")
        box_select_btn.setCheckable(True)
        box_select_btn.clicked.connect(self.toggle_box_selection)
        self.widgets["box_select_btn"] = box_select_btn
        button_layout.addWidget(box_select_btn)

        clear_btn = QPushButton("Clear Selection")
        clear_btn.clicked.connect(self.clear_selection)
        self.widgets["clear_button"] = clear_btn
        button_layout.addWidget(clear_btn)

        button_layout.addStretch()

        close_button = QPushButton("Close")
        close_button.clicked.connect(self.reject)
        button_layout.addWidget(close_button)

        layout.addLayout(button_layout)

    def eventFilter(self, obj: Any, event: Any) -> bool:
        """Mouse event handling in 3D view.

        Delegates to CustomInteractorStyle if atoms are selected.
        """
        plotter = self.main_window.view_3d_manager.plotter
        if plotter is None or self.mol is None or self._is_covered_by_newer_dialog():
            return False

        if obj != plotter.interactor:
            return super().eventFilter(obj, event)

        e_type = event.type()

        btn = self.widgets.get("box_select_btn")
        box_selection_on = btn is not None and btn.isChecked()

        if e_type == QEvent.Type.MouseButtonPress:
            self._click_press_pos = getattr(event, "pos", lambda: None)()
        elif e_type == QEvent.Type.MouseButtonRelease:
            if hasattr(self, "_click_press_pos") and self._click_press_pos is not None:
                pos = getattr(event, "pos", lambda: None)()
                if pos:
                    diff = pos - self._click_press_pos
                    if diff.manhattanLength() < 3:
                        if box_selection_on:
                            self.clear_selection()
            self._click_press_pos = None

        if box_selection_on:
            return False

        if e_type == QEvent.Type.MouseButtonDblClick:
            # Ignore double clicks and reset state
            self.is_dragging_group = False
            self.drag_start_pos = None
            self.mouse_moved_during_drag = False
            self.potential_drag = False
            self.clicked_atom_for_toggle = None
            return False

        if (
            e_type == QEvent.Type.MouseButtonPress
            and isinstance(event, QMouseEvent)
            and event.button() == Qt.MouseButton.LeftButton
        ):
            # Clean up previous state (triple-click countermeasure)
            self.is_dragging_group = False
            self.potential_drag = False
            self.clicked_atom_for_toggle = None
            # Delegate to CustomInteractorStyle if atoms are already selected
            if self.selected_atoms:
                return False

            # Mouse press handling
            try:
                interactor = plotter.interactor
                if interactor is None:
                    return False
                click_pos = interactor.GetEventPosition()

                clicked_atom_idx = pick_atom_index_from_screen(
                    self.main_window.view_3d_manager,
                    (int(click_pos[0]), int(click_pos[1])),
                    self.mol,
                )

                # Handle clicked atom
                if clicked_atom_idx is not None:
                    if self.selected_atoms and clicked_atom_idx in self.selected_atoms:
                        # Atom within existing group - prepare for drag
                        self.is_dragging_group = False
                        self.drag_start_pos = click_pos
                        self.drag_atom_idx = clicked_atom_idx
                        self.mouse_moved_during_drag = False
                        self.potential_drag = True
                        self.clicked_atom_for_toggle = clicked_atom_idx
                        return False
                    else:
                        # Atom outside group - select
                        self.on_atom_picked(clicked_atom_idx)
                        self._consume_next_left_release = True
                        return True
                else:
                    # Clicked outside atoms
                    return False

            except (AttributeError, RuntimeError, ValueError) as e:
                logging.debug(f"Error in mouse press: {e}")
                return False

        elif e_type == QEvent.Type.MouseMove and isinstance(event, QMouseEvent):
            # Mouse move handling
            if (
                getattr(self, "potential_drag", False)
                and self.drag_start_pos
                and not self.is_dragging_group
            ):
                try:
                    plotter_ref = self.main_window.view_3d_manager.plotter
                    if plotter_ref is None or plotter_ref.interactor is None:
                        return False
                    interactor = plotter_ref.interactor
                    current_pos = interactor.GetEventPosition()
                    dx = current_pos[0] - self.drag_start_pos[0]
                    dy = current_pos[1] - self.drag_start_pos[1]

                    # Start drag if threshold is exceeded
                    drag_threshold = 5  # pixels
                    if abs(dx) > drag_threshold or abs(dy) > drag_threshold:
                        self.is_dragging_group = True
                        self.potential_drag = False
                        try:
                            plotter_ptr = self.main_window.view_3d_manager.plotter
                            if plotter_ptr is not None:
                                plotter_ptr.setCursor(Qt.CursorShape.ClosedHandCursor)
                        except (
                            AttributeError,
                            RuntimeError,
                            ValueError,
                            TypeError,
                        ) as e:
                            logging.debug(f"Failed to set closed hand cursor: {e}")
                except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                    logging.debug(f"Error initiating drag on move: {e}")

                if not self.is_dragging_group:
                    return False

            if self.is_dragging_group and self.drag_start_pos:
                try:
                    plotter_ref = self.main_window.view_3d_manager.plotter
                    if plotter_ref is None or plotter_ref.interactor is None:
                        return False
                    interactor = plotter_ref.interactor
                    current_pos = interactor.GetEventPosition()
                    dx = current_pos[0] - self.drag_start_pos[0]
                    dy = current_pos[1] - self.drag_start_pos[1]
                    if abs(dx) > 5 or abs(dy) > 5:
                        self.mouse_moved_during_drag = True
                except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                    logging.debug(f"Error tracking drag movement: {e}")
                return True

            # Hover handling
            if self.selected_atoms:
                try:
                    plotter_ref = self.main_window.view_3d_manager.plotter
                    if plotter_ref is None or plotter_ref.interactor is None:
                        return False
                    interactor = plotter_ref.interactor
                    current_pos = interactor.GetEventPosition()
                    closest_atom_idx = pick_atom_index_from_screen(
                        self.main_window.view_3d_manager,
                        (int(current_pos[0]), int(current_pos[1])),
                        self.mol,
                    )

                    if closest_atom_idx in self.selected_atoms:
                        plotter_ref.setCursor(Qt.CursorShape.OpenHandCursor)
                    else:
                        plotter_ref.setCursor(Qt.CursorShape.ArrowCursor)
                except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                    logging.debug(f"Error updating hover cursor: {e}")

            return False

        elif (
            e_type == QEvent.Type.MouseButtonRelease
            and isinstance(event, QMouseEvent)
            and event.button() == Qt.MouseButton.LeftButton
        ):
            if self._consume_next_left_release:
                self._consume_next_left_release = False
                return True

            if getattr(self, "potential_drag", False) or (
                self.is_dragging_group and self.drag_start_pos
            ):
                try:
                    if not (self.is_dragging_group and self.mouse_moved_during_drag):
                        # Mouse move below threshold = simple click (toggle)
                        if self.clicked_atom_for_toggle is not None:
                            clicked_atom = self.clicked_atom_for_toggle
                            self.clicked_atom_for_toggle = None
                            self.is_dragging_group = False
                            self.drag_start_pos = None
                            self.mouse_moved_during_drag = False
                            self.potential_drag = False
                            if clicked_atom is not None:
                                self.on_atom_picked(clicked_atom)
                            try:
                                plotter_ptr = self.main_window.view_3d_manager.plotter
                                if plotter_ptr is not None:
                                    plotter_ptr.setCursor(Qt.CursorShape.ArrowCursor)
                            except (
                                AttributeError,
                                RuntimeError,
                                ValueError,
                                TypeError,
                            ) as e:
                                logging.debug(f"Failed to reset cursor to arrow: {e}")
                            return True

                except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                    logging.debug(f"Error in mouse release handling: {e}")
                finally:
                    self.is_dragging_group = False
                    self.drag_start_pos = None
                    self.mouse_moved_during_drag = False
                    self.potential_drag = False
                    try:
                        plotter_ptr = self.main_window.view_3d_manager.plotter
                        if plotter_ptr is not None:
                            plotter_ptr.setCursor(Qt.CursorShape.ArrowCursor)
                    except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                        logging.debug(f"Failed to reset cursor in release finally: {e}")

                return True

            return False

        return super().eventFilter(obj, event)

    def on_atom_picked(self, atom_idx: int) -> None:
        """Select or deselect the clicked atom."""
        if getattr(self, "is_dragging_group", False):
            return

        if atom_idx in self.selected_atoms:
            self.selected_atoms.remove(atom_idx)
        else:
            self.selected_atoms.add(atom_idx)

        self.show_atom_labels()
        self.update_display()

    def toggle_box_selection(self, checked: bool) -> None:
        """Toggle Box Selection mode using PyVista's rectangle picker."""
        plotter = self.main_window.view_3d_manager.plotter
        if plotter is None or plotter.interactor is None:
            return

        btn = self.widgets["box_select_btn"]
        if checked:
            btn.setText("Box Selection: ON")
            # Save original style if not saved
            if self.original_style is None:
                self.original_style = plotter.interactor.GetInteractorStyle()

            # Using PyVista's built-in picking which reliably draws the box correctly
            plotter.enable_rectangle_picking(  # type: ignore[call-arg]
                callback=self.on_rectangle_picked,
                show_message=False,
                start=True,
                color="red",
            )
        else:
            btn.setText("Box Selection: OFF")
            plotter.disable_picking()  # type: ignore[call-arg]
            # Restore original style via pyvista's bookkeeping so its
            # update_style() re-asserts ours instead of RubberBandPick
            if self.original_style is not None:
                try:
                    plotter.iren.style = self.original_style
                except AttributeError:
                    plotter.interactor.SetInteractorStyle(self.original_style)

    def on_rectangle_picked(self, selection: Any) -> None:
        """Handle PyVista rectangle picking callback."""
        if not hasattr(selection, "viewport"):
            return

        x0, y0, x1, y1 = selection.viewport
        x_min = min(x0, x1)
        x_max = max(x0, x1)
        y_min = min(y0, y1)
        y_max = max(y0, y1)

        # If the drag box is small, treat it as a single click to clear selection
        if abs(x_max - x_min) < 15 and abs(y_max - y_min) < 15:
            self.clear_selection()
            return

        plotter = self.main_window.view_3d_manager.plotter
        if plotter is None:
            return
        renderer = plotter.renderer

        positions = self.main_window.view_3d_manager.atom_positions_3d
        if positions is not None:
            added = False
            for atom_idx, pos in enumerate(positions):
                renderer.SetWorldPoint(float(pos[0]), float(pos[1]), float(pos[2]), 1.0)
                renderer.WorldToDisplay()
                display = renderer.GetDisplayPoint()

                if x_min <= display[0] <= x_max and y_min <= display[1] <= y_max:
                    if atom_idx not in self.selected_atoms:
                        self.selected_atoms.add(atom_idx)
                        added = True

            if added:
                self.show_atom_labels()
                self.update_display()

    def reject(self) -> None:
        """Clean up when dialog closes."""
        # Ensure we restore the interactor style if it was left in Box Selection mode
        btn = self.widgets.get("box_select_btn")
        if btn and btn.isChecked():
            btn.setChecked(False)
            self.toggle_box_selection(False)
        super().reject()

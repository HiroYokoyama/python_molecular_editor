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
from ..utils.suppress_log import suppress_log
import json
import copy
import logging
import math
from typing import Any, Dict, List, Optional, TYPE_CHECKING, TypedDict

import numpy as np

from ..core.mol_geometry import (
    hydrogen_counts_of_invalid_drawing,
    identify_valence_problems,
)
from ..core.formal_charge import infer_charge_adjustments
from .app_state import _mol_to_binary, _serialize_constraints

# RDKit imports (explicit to satisfy flake8 and used features)
from PySide6.QtCore import QByteArray, QMimeData, QPointF, QSignalBlocker, Qt, QTimer
from PySide6.QtGui import QCursor

# PySide6 Modules
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSlider,
    QVBoxLayout,
    QWidget,
)
from rdkit import Chem

from .atom_item import AtomItem
from .bond_item import BondItem
from ..utils.constants import CLIPBOARD_MIME_TYPE, UNDO_STACK_MAX_DEPTH
from ..core.dative_bond import dative_entry, is_dative
from ..core.molecular_data import RS_LABELS, MolecularData, rs_entry
from ..core.stereo_edit import drawn_handedness, renewed_labels
from ..utils.sip_isdeleted_safe import sip_isdeleted_safe


class _FragInfo(TypedDict):
    """Per-fragment geometry cached by the collision-avoidance pass.

    A plain dict collapses to a union of every value type it holds, which loses
    the fact that the bbox/position entries are arrays and makes indexing them
    untypable. Spelling the keys out keeps each one precise.
    """

    indices: List[int]
    centroid: np.ndarray
    positions_np: np.ndarray
    vdw_radii_np: np.ndarray
    max_vdw_radius: float
    bbox_min: np.ndarray
    bbox_max: np.ndarray


if TYPE_CHECKING:
    from .main_window import MainWindow


class _AngleSpinBox(QDoubleSpinBox):
    """Spin box for an angle, shown without trailing zeros.

    With "30.00" in the field every further digit would be refused, because the
    decimals are used up.
    """

    def textFromValue(self, value: float) -> str:
        """Return the value as text, "22.5" instead of "22.500"."""
        text = super().textFromValue(value)
        point = self.locale().decimalPoint()
        return text.rstrip("0").rstrip(point) if point in text else text

    def _with_decimal_point(self, text: str) -> str:
        """Return *text* with "," and "." as the decimal sign of the locale.

        Qt would drop the other one as a thousands separator: 22.5 became 225.
        """
        point = self.locale().decimalPoint()
        return text.replace(",", point).replace(".", point)

    def validate(self, text: str, pos: int) -> Any:
        """Accept both decimal signs."""
        return super().validate(self._with_decimal_point(text), pos)

    def valueFromText(self, text: str) -> float:
        """Read both decimal signs."""
        return super().valueFromText(self._with_decimal_point(text))


class Rotate2DDialog(QDialog):
    """Simple dialog with a slider and spinbox for choosing a 2D rotation angle."""

    def __init__(
        self, parent: Optional[QWidget] = None, initial_angle: float = 0
    ) -> None:
        """Initialize 2D structure rotation dialog."""
        super().__init__(parent)
        self.setWindowTitle("Rotate 2D")
        self.setFixedWidth(300)

        layout = QVBoxLayout(self)

        # Angle input
        input_layout = QHBoxLayout()
        input_layout.addWidget(QLabel("Angle (degrees):"))
        # Wider than a full turn, so that a digit typed next to the old value is
        # accepted and can be corrected instead of being refused
        self.angle_spin = _AngleSpinBox()
        self.angle_spin.setDecimals(3)
        self.angle_spin.setRange(-999999, 999999)
        self.angle_spin.setValue(initial_angle)
        self.angle_spin.selectAll()
        input_layout.addWidget(self.angle_spin)
        layout.addLayout(input_layout)

        # Slider
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setRange(-360, 360)
        self.slider.setValue(int(initial_angle))
        self.slider.setTickPosition(QSlider.TickPosition.TicksBelow)
        self.slider.setTickInterval(15)
        layout.addWidget(self.slider)

        # Sync slider and spinbox
        self.angle_spin.valueChanged.connect(self._show_on_slider)
        self.slider.valueChanged.connect(self.angle_spin.setValue)

        # Buttons
        btn_layout = QHBoxLayout()
        ok_btn = QPushButton("Rotate")
        ok_btn.clicked.connect(self.accept)
        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(self.reject)
        btn_layout.addWidget(ok_btn)
        btn_layout.addWidget(cancel_btn)
        layout.addLayout(btn_layout)

    def _show_on_slider(self, angle: float) -> None:
        """Move the slider without writing its rounded value back to the field."""
        with QSignalBlocker(self.slider):
            self.slider.setValue(round(angle))

    def get_angle(self) -> float:
        """Return the current rotation angle value from the spin box."""
        return self.angle_spin.value()


# --- Class Definition ---
class EditActionsManager:
    """Independent manager for molecular editing actions, ported from MainWindowEditActions mixin."""

    def __init__(self, host: MainWindow) -> None:
        """Initialize EditActionsManager for clipboard and editing tools."""
        self.dragged_atom_info = None
        self.host = host
        # State variables previously held by mixin
        self.last_rotation_angle: float = 0
        self.undo_stack: List[Dict[str, Any]] = []
        self.redo_stack: List[Dict[str, Any]] = []

    def reset_history(self) -> None:
        """Clear undo/redo stacks and push current state as the initial entry."""
        self.undo_stack.clear()
        self.redo_stack.clear()
        self.push_undo_state()

    def _constraints_for_comparison(self) -> List[Any]:
        """Current 3D constraints in the serialized form stored in snapshots."""
        constraints = getattr(
            getattr(self.host, "edit_3d_manager", None), "constraints_3d", None
        )
        if not isinstance(constraints, list):
            return []
        return _serialize_constraints(constraints)

    def push_undo_state(self) -> None:
        """Saves current molecular state to undo stack for history tracking."""
        if getattr(self.host, "is_restoring_state", False):
            return

        self._renew_stale_labels()

        current_state_for_comparison = {
            "atoms": {
                k: (
                    v["symbol"],
                    v["pos"].x() if hasattr(v["pos"], "x") else v["pos"][0],
                    v["pos"].y() if hasattr(v["pos"], "y") else v["pos"][1],
                    v.get("charge", 0),
                    v.get("radical", 0),
                    v.get("rs"),
                )
                for k, v in self.host.state_manager.data.atoms.items()
            },
            "bonds": {
                k: (v["order"], v.get("stereo", 0), is_dative(v))
                for k, v in self.host.state_manager.data.bonds.items()
            },
            "_next_atom_id": self.host.state_manager.data.next_atom_id,
            "mol_3d": _mol_to_binary(self.host.view_3d_manager.current_mol)
            if self.host.view_3d_manager.current_mol
            else None,
            "mol_3d_atom_ids": [
                (
                    a.GetIntProp("_original_atom_id")
                    if a and a.HasProp("_original_atom_id")
                    else None
                )
                for a in self.host.view_3d_manager.current_mol.GetAtoms()
            ]
            if self.host.view_3d_manager.current_mol
            else None,
            "constraints_3d": self._constraints_for_comparison(),
            # Saved with the project, so a change to it alone is a change.
            "last_successful_optimization_method": getattr(
                self.host.compute_manager, "last_successful_optimization_method", None
            ),
        }

        is_xyz_derived = bool(getattr(self.host, "is_xyz_derived", False))
        last_state_for_comparison = None
        if self.undo_stack:
            last_state = self.undo_stack[-1]
            last_atoms = last_state.get("atoms", {})
            last_bonds = last_state.get("bonds", {})
            last_state_for_comparison = {
                "atoms": {
                    k: (
                        v["symbol"],
                        v["pos"].x() if hasattr(v["pos"], "x") else v["pos"][0],
                        v["pos"].y() if hasattr(v["pos"], "y") else v["pos"][1],
                        v.get("charge", 0),
                        v.get("radical", 0),
                        v.get("rs"),
                    )
                    for k, v in last_atoms.items()
                },
                "bonds": {
                    k: (v["order"], v.get("stereo", 0), is_dative(v))
                    for k, v in last_bonds.items()
                },
                "_next_atom_id": last_state.get("_next_atom_id"),
                "mol_3d": last_state.get("mol_3d", None),
                "mol_3d_atom_ids": last_state.get("mol_3d_atom_ids", None),
                "constraints_3d": last_state.get("constraints_3d") or [],
                "last_successful_optimization_method": last_state.get(
                    "last_successful_optimization_method"
                ),
            }

        if (
            not last_state_for_comparison
            or current_state_for_comparison != last_state_for_comparison
        ):
            # Deepcopy state via pickling or explicit get_current_state call
            state = copy.deepcopy(self.host.state_manager.get_current_state())
            self.undo_stack.append(state)
            # Drop oldest entries beyond the cap
            if len(self.undo_stack) > UNDO_STACK_MAX_DEPTH:
                del self.undo_stack[: len(self.undo_stack) - UNDO_STACK_MAX_DEPTH]

            self.redo_stack.clear()
            # Record changes after initialization
            if getattr(self.host, "initialization_complete", False):
                self.host.set_has_unsaved_changes(True)
                self.host.state_manager.update_window_title()
        else:
            # A plugin may set the flag only after its structure was recorded.
            self.undo_stack[-1]["is_xyz_derived"] = is_xyz_derived

        self.update_implicit_hydrogens()
        self.host.state_manager.update_realtime_info()
        self.update_undo_redo_actions()

    def _renew_stale_labels(self) -> None:
        """Renew the R/S and E/Z labels that the edit since the last undo state
        made stale, so that the change is part of the same undo step."""
        data = self.host.state_manager.data
        labels = renewed_labels(
            ((state["atoms"], state["bonds"]) for state in reversed(self.undo_stack)),
            data.atoms,
            data.bonds,
        )
        if labels:
            self.host.init_manager.scene.apply_renewed_labels(labels)

    def _halt_running_calculation(self) -> None:
        """Stop a calculation whose result would replace the restored state."""
        if self.host.compute_manager.active_worker_ids:
            self.host.compute_manager.halt_conversion(restore=False)

    def undo(self) -> None:
        """Revert to the previous molecular state."""
        if len(self.undo_stack) > 1:
            self._halt_running_calculation()
            self.redo_stack.append(self.undo_stack.pop())
            state = self.undo_stack[-1]
            self.host.is_restoring_state = True
            try:
                self.host.state_manager.set_state_from_data(state)
            finally:
                self.host.is_restoring_state = False

            self.host.set_has_unsaved_changes(True)
            self.host.state_manager.update_window_title()

            # Re-evaluate menu states based on 3D structure after Undo
            if (
                self.host.view_3d_manager.current_mol
                and self.host.view_3d_manager.current_mol.GetNumAtoms() > 0
            ):
                self.host.ui_manager.enable_3d_edit_actions(True)
            else:
                self.host.ui_manager.enable_3d_edit_actions(False)

        self.update_undo_redo_actions()
        self.host.state_manager.update_realtime_info()
        if self.host.init_manager.view_2d:
            self.host.init_manager.view_2d.setFocus()

    def redo(self) -> None:
        """Restore the previously undone molecular state."""
        if self.redo_stack:
            self._halt_running_calculation()
            state = self.redo_stack.pop()
            self.undo_stack.append(state)
            self.host.is_restoring_state = True
            try:
                self.host.state_manager.set_state_from_data(state)
            finally:
                self.host.is_restoring_state = False

            self.host.set_has_unsaved_changes(True)
            self.host.state_manager.update_window_title()

            # Re-evaluate menu states based on 3D structure after Redo
            if (
                self.host.view_3d_manager.current_mol
                and self.host.view_3d_manager.current_mol.GetNumAtoms() > 0
            ):
                self.host.ui_manager.enable_3d_edit_actions(True)
            else:
                self.host.ui_manager.enable_3d_edit_actions(False)

        self.update_undo_redo_actions()
        self.host.state_manager.update_realtime_info()
        if self.host.init_manager.view_2d:
            self.host.init_manager.view_2d.setFocus()

    def update_undo_redo_actions(self) -> None:
        """Enable or disable Undo/Redo UI actions based on stack counts."""
        if self.host.init_manager.undo_action:
            self.host.init_manager.undo_action.setEnabled(len(self.undo_stack) > 1)
        if self.host.init_manager.redo_action:
            self.host.init_manager.redo_action.setEnabled(len(self.redo_stack) > 0)

    def copy_selection(self) -> bool:
        """Copy selected atoms and bonds to clipboard; False if nothing was copied."""
        try:
            selected_atoms = [
                item
                for item in self.host.init_manager.scene.selectedItems()
                if isinstance(item, AtomItem)
            ]
            if not selected_atoms:
                return False

            # Create set of selected atom IDs
            selected_atom_ids = {atom.atom_id for atom in selected_atoms}
            # Calculate geometric center of selected atoms
            center = QPointF(
                sum(atom.pos().x() for atom in selected_atoms) / len(selected_atoms),
                sum(atom.pos().y() for atom in selected_atoms) / len(selected_atoms),
            )

            # Store atom data with relative positions and map IDs to new indices
            atom_id_to_idx_map = {}
            fragment_atoms: List[Dict[str, Any]] = []
            for i, atom in enumerate(selected_atoms):
                atom_id_to_idx_map[atom.atom_id] = i
                fragment_atoms.append(
                    {
                        "symbol": atom.symbol,
                        "rel_pos": atom.pos() - center,
                        "charge": atom.charge,
                        "radical": atom.radical,
                        **rs_entry(
                            self.host.state_manager.data.atoms.get(atom.atom_id, {})
                        ),
                    }
                )

            # Store bonds between selected atoms
            fragment_bonds = []
            for (id1, id2), bond_data in self.host.state_manager.data.bonds.items():
                if id1 in selected_atom_ids and id2 in selected_atom_ids:
                    fragment_bonds.append(
                        {
                            "idx1": atom_id_to_idx_map[id1],
                            "idx2": atom_id_to_idx_map[id2],
                            "order": bond_data["order"],
                            "stereo": bond_data.get(
                                "stereo", 0
                            ),  # Also save E/Z stereochemistry info
                            **dative_entry(bond_data),
                        }
                    )

            # Without the rest of the molecule a label may stand for the other
            # configuration.
            data = self.host.state_manager.data
            copied_bonds = {
                key: bond
                for key, bond in data.bonds.items()
                if key[0] in selected_atom_ids and key[1] in selected_atom_ids
            }
            renewed = renewed_labels(
                [(data.atoms, data.bonds)],
                {i: data.atoms[i] for i in atom_id_to_idx_map if i in data.atoms},
                copied_bonds,
            )
            for i, atom in enumerate(selected_atoms):
                if atom.atom_id in renewed:
                    fragment_atoms[i]["rs"] = renewed[atom.atom_id]
            for key, fragment_bond in zip(copied_bonds, fragment_bonds):
                if frozenset(key) in renewed:
                    letter = renewed[frozenset(key)]
                    fragment_bond["stereo"] = {"Z": 3, "E": 4}.get(letter or "", 0)

            # Serialize data to a JSON byte array.
            # Each atom's rel_pos (QPointF) is stored as a plain [x, y] list so
            # that the clipboard payload contains only safe, human-readable data.
            data_to_json = {
                "atoms": [
                    {
                        "symbol": a["symbol"],
                        "rel_pos": [a["rel_pos"].x(), a["rel_pos"].y()],
                        "charge": a["charge"],
                        "radical": a["radical"],
                        **rs_entry(a),
                    }
                    for a in fragment_atoms
                ],
                "bonds": fragment_bonds,
            }
            byte_array = QByteArray()
            byte_array.append(json.dumps(data_to_json).encode("utf-8"))

            # Set clipboard with custom MIME type
            mime_data = QMimeData()
            mime_data.setData(CLIPBOARD_MIME_TYPE, byte_array)
            cb = QApplication.clipboard()
            if cb is not None:
                cb.setMimeData(mime_data)
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                f"Copied {len(fragment_atoms)} atoms and {len(fragment_bonds)} bonds."
            )
            return True

        except (AttributeError, RuntimeError, ValueError, TypeError):
            logging.exception("Error during copy operation")
            self.host.statusBar().showMessage("Error during copy operation.")  # type: ignore[union-attr]
            return False

    def cut_selection(self) -> None:
        """Cut selected items (copy then delete)"""
        try:
            selected_items = self.host.init_manager.scene.selectedItems()
            if not selected_items:
                return

            # A bond alone is not copied, and must not be lost then.
            if not self.copy_selection():
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    "Nothing cut: select at least one atom.", 2000
                )
                return

            if self.host.init_manager.scene.delete_items(set(selected_items)):
                self.host.edit_actions_manager.push_undo_state()
                self.host.statusBar().showMessage("Cut selection.", 2000)  # type: ignore[union-attr]

        except (AttributeError, RuntimeError, ValueError, TypeError):
            logging.exception("Error during cut operation")
            self.host.statusBar().showMessage("Error during cut operation.")  # type: ignore[union-attr]

    def paste_from_clipboard(self) -> None:
        """Paste molecular fragment from clipboard"""
        if not self.host.ui_manager.is_2d_editable:
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                "Cannot paste in 3D viewer mode.", 2000
            )
            return
        try:
            clipboard = QApplication.clipboard()
            if clipboard is None:
                return
            mime_data = clipboard.mimeData()
            if mime_data is None or not mime_data.hasFormat(CLIPBOARD_MIME_TYPE):
                return

            byte_array = mime_data.data(CLIPBOARD_MIME_TYPE)
            try:
                fragment_data = json.loads(bytes(byte_array.data()).decode("utf-8"))
            except (json.JSONDecodeError, UnicodeDecodeError):
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    "Error: Invalid clipboard data format"
                )
                return

            if not isinstance(fragment_data, dict):
                raise TypeError("Clipboard fragment must be an object")
            atoms_data = fragment_data["atoms"]
            bonds_data = fragment_data["bonds"]
            if not isinstance(atoms_data, list) or not isinstance(bonds_data, list):
                raise TypeError("Clipboard atoms and bonds must be lists")

            validated_atoms: List[Dict[str, Any]] = []
            for atom_data in atoms_data:
                if not isinstance(atom_data, dict):
                    raise TypeError("Clipboard atom must be an object")
                symbol = atom_data["symbol"]
                rel_pos = atom_data["rel_pos"]
                charge = atom_data.get("charge", 0)
                radical = atom_data.get("radical", 0)
                if not isinstance(symbol, str) or not symbol:
                    raise ValueError("Clipboard atom symbol must be a string")
                if not isinstance(rel_pos, list) or len(rel_pos) != 2:
                    raise ValueError("Clipboard atom position must have two values")
                rel_x, rel_y = float(rel_pos[0]), float(rel_pos[1])
                if not math.isfinite(rel_x) or not math.isfinite(rel_y):
                    raise ValueError("Clipboard atom position must be finite")
                if (
                    not isinstance(charge, int)
                    or isinstance(charge, bool)
                    or not isinstance(radical, int)
                    or isinstance(radical, bool)
                    or radical < 0
                ):
                    raise TypeError(
                        "Clipboard atom charge and radical must be integers"
                    )
                if atom_data.get("rs") not in (None, *RS_LABELS):
                    raise ValueError("Clipboard atom R/S label must be R or S")
                validated_atoms.append(
                    {
                        "symbol": symbol,
                        "rel_pos": (rel_x, rel_y),
                        "charge": charge,
                        "radical": radical,
                        **rs_entry(atom_data),
                    }
                )

            validated_bonds: List[Dict[str, Any]] = []
            atom_count = len(validated_atoms)
            for bond_data in bonds_data:
                if not isinstance(bond_data, dict):
                    raise TypeError("Clipboard bond must be an object")
                idx1 = bond_data["idx1"]
                idx2 = bond_data["idx2"]
                order = bond_data.get("order", 1)
                stereo = bond_data.get("stereo", 0)
                if (
                    not isinstance(idx1, int)
                    or isinstance(idx1, bool)
                    or not isinstance(idx2, int)
                    or isinstance(idx2, bool)
                    or idx1 == idx2
                    or not 0 <= idx1 < atom_count
                    or not 0 <= idx2 < atom_count
                ):
                    raise IndexError("Clipboard bond contains invalid atom indexes")
                if (
                    not isinstance(order, (int, float))
                    or isinstance(order, bool)
                    or not math.isfinite(order)
                    or order not in (1, 1.5, 2, 3)
                    or not isinstance(stereo, int)
                    or isinstance(stereo, bool)
                    or stereo not in (0, 1, 2, 3, 4)
                    or not isinstance(bond_data.get("dative", False), bool)
                ):
                    raise ValueError("Clipboard bond properties are invalid")
                validated_bonds.append(
                    {
                        "idx1": idx1,
                        "idx2": idx2,
                        "order": order,
                        "stereo": stereo,
                        **dative_entry(bond_data),
                    }
                )

            paste_center_pos = self.host.init_manager.view_2d.mapToScene(
                self.host.init_manager.view_2d.mapFromGlobal(QCursor.pos())
            )
            self.host.init_manager.scene.clearSelection()

            new_atoms = []
            for atom_data in validated_atoms:
                # rel_pos was serialized as [x, y]; reconstruct as QPointF offset.
                rp = atom_data["rel_pos"]
                pos = paste_center_pos + QPointF(float(rp[0]), float(rp[1]))
                new_id = self.host.init_manager.scene.create_atom(
                    atom_data["symbol"],
                    pos,
                    charge=atom_data.get("charge", 0),
                    radical=atom_data.get("radical", 0),
                )
                new_item = self.host.init_manager.scene.atom_items[new_id]
                if atom_data.get("rs"):
                    self.host.init_manager.scene.set_atom_rs_label(
                        new_item, atom_data["rs"]
                    )
                new_atoms.append(new_item)
                new_item.setSelected(True)

            for bond_data in validated_bonds:
                atom1 = new_atoms[bond_data["idx1"]]
                atom2 = new_atoms[bond_data["idx2"]]
                self.host.init_manager.scene.create_bond(
                    atom1,
                    atom2,
                    bond_order=bond_data.get("order", 1),
                    bond_stereo=bond_data.get(
                        "stereo", 0
                    ),  # Restore E/Z stereochemistry information as well
                    bond_dative=is_dative(bond_data),
                )

            self.host.edit_actions_manager.push_undo_state()
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                f"Pasted {len(validated_atoms)} atoms and {len(validated_bonds)} bonds.",
                2000,
            )

        except (
            AttributeError,
            RuntimeError,
            ValueError,
            TypeError,
            KeyError,
            IndexError,
            OverflowError,
        ):
            # KeyError/IndexError: well-formed JSON missing "atoms"/"bonds" or
            # with a bond index outside the fragment.
            logging.exception("Error during paste operation")
            self.host.statusBar().showMessage("Error during paste operation.")  # type: ignore[union-attr]
        self.host.ui_manager.activate_select_mode()
        self.host.init_manager.scene.update_all_items()

    def remove_hydrogen_atoms(self) -> None:
        """Delete hydrogen atoms and their bonds in 2D view"""
        try:
            # Collect hydrogen atom items robustly (store atom_id -> item)
            hydrogen_map = {}

            # Iterate over a snapshot of atoms to avoid "dictionary changed size"
            for atom_id, atom_data in list(self.host.state_manager.data.atoms.items()):
                try:
                    if atom_data.get("symbol") != "H":
                        continue
                    item = self.host.init_manager.scene.atom_items.get(atom_id)
                    # Only collect live AtomItem wrappers
                    if item is None:
                        continue
                    if sip_isdeleted_safe(item):
                        continue
                    if not isinstance(item, AtomItem):
                        continue
                    # Prefer storing by original atom id to detect actual removals later
                    hydrogen_map[atom_id] = item
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    # Ignore problematic entries and continue scanning
                    continue

            if not hydrogen_map:
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    "No hydrogen atoms found to remove.", 2000
                )
                return

            # To avoid blocking the UI or causing large, monolithic deletions that may
            # trigger internal re-entrancy issues, delete in batches and process UI events
            items = list(hydrogen_map.values())
            total = len(items)
            batch_size = 200  # tuned conservative batch size
            deleted_any = False

            for start in range(0, total, batch_size):
                end = min(start + batch_size, total)
                batch = set()
                # Filter out items that are already deleted or invalid just before deletion
                for it in items[start:end]:
                    try:
                        if it is None:
                            continue
                        if sip_isdeleted_safe(it):
                            continue
                        if not isinstance(it, AtomItem):
                            continue
                        batch.add(it)
                    except (AttributeError, RuntimeError, ValueError, TypeError):
                        continue

                if not batch:
                    # Nothing valid to delete in this batch
                    continue

                try:
                    # scene.delete_items is expected to handle bond cleanup; call it per-batch
                    success = False
                    try:
                        success = bool(self.host.init_manager.scene.delete_items(batch))
                    except (AttributeError, RuntimeError, ValueError, TypeError):
                        # If scene.delete_items raises for a batch, attempt a safe per-item fallback
                        success = False

                    if not success:
                        # Fallback: try deleting items one-by-one to isolate problematic items
                        for it in list(batch):
                            try:
                                # Use scene.delete_items for single-item as well
                                ok = bool(
                                    self.host.init_manager.scene.delete_items({it})
                                )
                                if ok:
                                    deleted_any = True
                            except (
                                AttributeError,
                                RuntimeError,
                                ValueError,
                                TypeError,
                            ):
                                # If single deletion also fails, skip that item
                                continue
                    else:
                        deleted_any = True

                except (AttributeError, RuntimeError, ValueError, TypeError):
                    # Continue with next batch on unexpected errors
                    continue

            # Determine how many hydrogens actually were removed by re-scanning data
            remaining_h = 0
            try:
                for _, atom_data in list(self.host.state_manager.data.atoms.items()):
                    try:
                        if atom_data.get("symbol") == "H":
                            remaining_h += 1
                    except (AttributeError, RuntimeError, ValueError, TypeError):
                        continue
            except (AttributeError, RuntimeError, ValueError, TypeError):
                remaining_h = 0

            removed_count = max(0, len(hydrogen_map) - remaining_h)

            if removed_count > 0:
                # Only push a single undo state once for the whole operation
                self.host.edit_actions_manager.push_undo_state()
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    f"Removed {removed_count} hydrogen atoms.", 2000
                )
            else:
                # If nothing removed but we attempted, show an informative message
                if deleted_any:
                    # Deleted something but couldn't determine count reliably
                    self.host.statusBar().showMessage(  # type: ignore[union-attr]
                        "Removed hydrogen atoms (count unknown).", 2000
                    )
                else:
                    self.host.statusBar().showMessage(  # type: ignore[union-attr]
                        "Failed to remove hydrogen atoms or none found."
                    )

        except (AttributeError, RuntimeError, ValueError, TypeError):
            logging.exception("Error during hydrogen removal")
            with suppress_log(AttributeError, RuntimeError, TypeError):
                # Suppress transient errors during UI status reporting.
                self.host.statusBar().showMessage("Error removing hydrogen atoms.")  # type: ignore[union-attr]

    def adjust_formal_charges(self) -> None:
        """Repair unambiguous invalid formal charges as one undoable edit."""
        data = self.host.state_manager.data
        if not data.atoms:
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                "No molecule available to adjust charges.", 2000
            )
            return

        changes = infer_charge_adjustments(data)
        if not changes:
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                "No unambiguous charge corrections found. Existing charges preserved.",
                4000,
            )
            return

        scene = self.host.init_manager.scene
        for atom_id, charge in changes.items():
            item = scene.atom_items.get(atom_id)
            if item is not None:
                item.prepareGeometryChange()
                item.charge = charge
                item.update_style()
            data.atoms[atom_id]["charge"] = charge
        scene.update_all_items()
        self.push_undo_state()
        self.host.statusBar().showMessage(  # type: ignore[union-attr]
            f"Adjusted formal charges on {len(changes)} atoms. "
            "Ambiguous cases left unchanged.",
            4000,
        )

    def fuse_selected_atoms(self) -> None:
        """Fuse the two selected atoms into one as one undoable edit."""
        if not self.host.ui_manager.is_2d_editable:
            return
        scene = self.host.init_manager.scene
        selected_atoms = [
            item for item in scene.selectedItems() if isinstance(item, AtomItem)
        ]
        if len(selected_atoms) != 2:
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                "Select exactly two atoms to fuse.", 2000
            )
            return
        if scene.fuse_atoms(selected_atoms[0], selected_atoms[1]):
            scene.clearSelection()
            self.push_undo_state()

    def add_hydrogen_atoms(self) -> None:
        """Compute and add explicit hydrogens in 2D view using RDKit."""

        try:
            mol = self.host.state_manager.data.to_rdkit_mol(use_2d_stereo=False)
            if not mol or mol.GetNumAtoms() == 0:
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    "No molecule available to compute hydrogens.", 2000
                )
                return

            handedness = drawn_handedness(self.host.state_manager.data)
            added_count = 0
            added_items = []

            # Check implicit hydrogens for all RDKit atoms
            for idx in range(mol.GetNumAtoms()):
                rd_atom = mol.GetAtomWithIdx(idx)
                try:
                    orig_id = rd_atom.GetIntProp("_original_atom_id")
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    # Skip if original editor ID is missing or entry is already stale.
                    continue

                if orig_id not in self.host.state_manager.data.atoms:
                    continue

                # Hydrogens still needing an atom of their own. GetTotalNumHs()
                # excludes H already drawn as atoms but includes the
                # property-explicit H that sanitization assigns to an aromatic
                # N-H; subtracting GetNumExplicitHs() here would cancel exactly
                # that term and leave luminol's two N-H without hydrogens.
                try:
                    implicit_h = int(rd_atom.GetTotalNumHs())
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    implicit_h = 0
                if implicit_h < 0:
                    implicit_h = 0

                if implicit_h <= 0:
                    continue

                parent_item = self.host.init_manager.scene.atom_items.get(orig_id)
                if parent_item is None:
                    continue
                parent_pos = parent_item.pos()

                # Determine angles based on neighbors to avoid collisions
                neighbor_angles = []
                try:
                    for (a1, a2), _ in self.host.state_manager.data.bonds.items():
                        # Collect neighboring atom angles
                        try:
                            if (
                                a1 == orig_id
                                and a2 in self.host.state_manager.data.atoms
                            ):
                                neigh_item = (
                                    self.host.init_manager.scene.atom_items.get(a2)
                                )
                                if neigh_item is None or sip_isdeleted_safe(neigh_item):
                                    continue
                                vec = neigh_item.pos() - parent_pos
                                neighbor_angles.append(math.atan2(vec.y(), vec.x()))
                            elif (
                                a2 == orig_id
                                and a1 in self.host.state_manager.data.atoms
                            ):
                                neigh_item = (
                                    self.host.init_manager.scene.atom_items.get(a1)
                                )
                                if neigh_item is None or sip_isdeleted_safe(neigh_item):
                                    continue
                                vec = neigh_item.pos() - parent_pos
                                neighbor_angles.append(math.atan2(vec.y(), vec.x()))
                        except (AttributeError, RuntimeError, ValueError, TypeError):
                            continue
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    neighbor_angles = []

                # Set bond length in pixels
                bond_length = 75

                # Helper: determine bond_stereo for hydrogen
                def _choose_stereo(i: int) -> int:
                    """Determine stereo wedge or dash representation for bond."""
                    # 0: plain, 1: wedge, 2: dash, 3: plain, 4+: all plain
                    if i == 0:
                        return 0
                    if i == 1:
                        return 1
                    if i == 2:
                        return 2
                    return 0  # 4th+ hydrogens are all plain

                # Improve placement: find largest gap in existing angles
                target_angles = []
                try:
                    if not neighbor_angles:
                        # No existing bonds: space evenly around circle
                        for h_idx in range(implicit_h):
                            angle = (2.0 * math.pi * h_idx) / implicit_h
                            target_angles.append(angle)
                    else:
                        # Normalize and sort
                        angs = [
                            ((a + 2.0 * math.pi) if a < 0 else a)
                            for a in neighbor_angles
                        ]
                        angs = sorted(angs)
                        # Calculate gaps (including wrap-around)
                        gaps = []  # list of (gap_size, start_angle, end_angle)
                        for i in range(len(angs)):
                            ang_a = angs[i]
                            ang_b = angs[(i + 1) % len(angs)]
                            if i == len(angs) - 1:
                                # wrap-around gap
                                gap = (ang_b + 2.0 * math.pi) - ang_a
                                start = ang_a
                                end = ang_b + 2.0 * math.pi
                            else:
                                gap = ang_b - ang_a
                                start = ang_a
                                end = ang_b
                            gaps.append((gap, start, end))

                        # Select largest gap and space hydrogens evenly
                        gaps.sort(key=lambda x: x[0], reverse=True)
                        max_gap, gstart, _ = gaps[0]
                        for i in range(implicit_h):
                            seg = max_gap / (implicit_h + 1)
                            angle = gstart + (i + 1) * seg
                            # Normalize back to 0..2pi
                            angle = angle % (2.0 * math.pi)
                            target_angles.append(angle)
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    # Fallback: simple even spacing
                    for h_idx in range(implicit_h):
                        angle = (2.0 * math.pi * h_idx) / implicit_h
                        target_angles.append(angle)

                # Add atom/bond at calculated position
                for h_idx, angle in enumerate(target_angles):
                    dx = bond_length * math.cos(angle)
                    dy = bond_length * math.sin(angle)
                    pos = QPointF(parent_pos.x() + dx, parent_pos.y() + dy)

                    # Create new hydrogen atom
                    try:
                        new_id = self.host.init_manager.scene.create_atom("H", pos)
                        new_item = self.host.init_manager.scene.atom_items[new_id]
                        # Set bond_stereo (plain, wedge, dash)
                        stereo = _choose_stereo(h_idx)
                        self.host.init_manager.scene.create_bond(
                            parent_item, new_item, bond_order=1, bond_stereo=stereo
                        )
                        added_items.append(new_item)
                        added_count += 1
                    except (AttributeError, RuntimeError, ValueError) as e:
                        logging.warning("Failed to add H for atom %s: %s", orig_id, e)

            if added_count > 0:
                # A new C-H bond opposite a wedge would invert the center
                self.host.init_manager.scene.restore_handedness(handedness)
                self.host.init_manager.scene.update_all_items()
                self.host.edit_actions_manager.push_undo_state()
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    f"Added {added_count} hydrogen atoms.", 2000
                )
                with suppress_log(AttributeError, RuntimeError, TypeError):
                    # Suppress selection errors if the scene is being cleared or items are invalid.
                    self.host.init_manager.scene.clearSelection()
                    for it in added_items:
                        it.setSelected(True)
            else:
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    "No implicit hydrogens found to add.", 2000
                )

        except (AttributeError, RuntimeError, ValueError, TypeError):
            logging.exception("Error during hydrogen addition")
            self.host.statusBar().showMessage("Error adding hydrogen atoms.")  # type: ignore[union-attr]

    def update_edit_menu_actions(self) -> None:
        """Update edit menu based on selection and clipboard"""
        try:
            has_selection = len(self.host.init_manager.scene.selectedItems()) > 0
            self.host.init_manager.cut_action.setEnabled(has_selection)  # type: ignore[union-attr]
            self.host.init_manager.copy_action.setEnabled(has_selection)  # type: ignore[union-attr]

            clipboard = QApplication.clipboard()
            if clipboard is not None:
                mime_data = clipboard.mimeData()
                self.host.init_manager.paste_action.setEnabled(
                    mime_data is not None and mime_data.hasFormat(CLIPBOARD_MIME_TYPE)
                )
            else:
                self.host.init_manager.paste_action.setEnabled(False)
        except RuntimeError:
            # Suppress non-critical error
            # Safe defensive fallback catching RuntimeError
            logging.debug("Suppressed non-critical error", exc_info=True)

    def open_rotate_2d_dialog(self) -> None:
        """Open 2D rotation dialog"""
        # Initialize last_rotation_angle if not present
        if not hasattr(self, "last_rotation_angle"):
            self.last_rotation_angle = 0

        dialog = Rotate2DDialog(self.host, initial_angle=self.last_rotation_angle)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            angle = dialog.get_angle()
            self.last_rotation_angle = angle  # Remember for next time
            self.rotate_molecule_2d(angle)

    def rotate_molecule_2d(self, angle_degrees: float) -> None:
        """Rotate 2D molecule (selection or entire)"""
        try:
            # Determine target atoms
            selected_items = self.host.init_manager.scene.selectedItems()
            target_atoms = [
                item for item in selected_items if isinstance(item, AtomItem)
            ]

            # If no selection, rotate everything
            if not target_atoms:
                target_atoms = [
                    item
                    for item in self.host.init_manager.scene.atom_items.values()
                    if not sip_isdeleted_safe(item)
                ]

            if not target_atoms:
                self.host.statusBar().showMessage("No atoms to rotate.")  # type: ignore[union-attr]
                return

            # Calculate Center
            xs = [atom.pos().x() for atom in target_atoms]
            ys = [atom.pos().y() for atom in target_atoms]
            if not xs:
                return

            center_x = sum(xs) / len(xs)
            center_y = sum(ys) / len(ys)

            # Map for core rotation
            points_map = {
                atom.atom_id: (atom.pos().x(), atom.pos().y()) for atom in target_atoms
            }

            from moleditpy.core.mol_geometry import rotate_2d_points

            new_positions = rotate_2d_points(
                points_map, center_x, center_y, angle_degrees
            )

            for atom in target_atoms:
                if atom.atom_id in new_positions:
                    nx, ny = new_positions[atom.atom_id]
                    new_pos = QPointF(nx, ny)
                    atom.setPos(new_pos)
                    self.host.state_manager.data.set_atom_pos(atom.atom_id, new_pos)

            # Update bonds
            self.host.init_manager.scene.update_connected_bonds(target_atoms)
            self.host.init_manager.scene.update_all_items()

            self.host.edit_actions_manager.push_undo_state()
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                f"Rotated {len(target_atoms)} atoms by {angle_degrees:.10g} degrees."
            )

        except (AttributeError, RuntimeError, ValueError, TypeError):
            logging.exception("Error rotating molecule")
            self.host.statusBar().showMessage("Error rotating molecule.")  # type: ignore[union-attr]

    def select_all(self) -> None:
        """Select all atoms and bonds in the 2D scene."""
        for item in self.host.init_manager.scene.items():
            if isinstance(item, (AtomItem, BondItem)):
                item.setSelected(True)

    def clear_all(
        self, skip_check: bool = False, *, skip_plugin: Optional[str] = None
    ) -> bool:
        """Clear the entire document, resetting both 2D and 3D state.

        *skip_plugin* names a plugin whose document reset handlers are not
        called: the one starting the new document (PluginContext.new_document).
        """
        # Check for unsaved changes
        if not skip_check and self.host.state_manager:
            if not self.host.state_manager.check_unsaved_changes():
                # Cancel if requested
                return False

        # Invalidate outstanding results before replacing the document.
        self.host.compute_manager.halt_conversion(restore=False)
        self.host.ui_manager.restore_ui_for_editing()

        # Reset 3D mode
        if self.host.edit_3d_manager.measurement_mode:
            self.host.init_manager.measurement_action.setChecked(False)
            self.host.edit_3d_manager.toggle_measurement_mode(False)

        if self.host.edit_3d_manager.is_3d_edit_mode:
            self.host.init_manager.edit_3d_action.setChecked(False)
            self.host.ui_manager.toggle_3d_edit_mode(False)

        # Clear 3D selection
        self.host.edit_3d_manager.clear_3d_selection()

        self.dragged_atom_info = None

        # Clear 2D editor (no undo push)
        self.clear_2d_editor(push_to_undo=False)

        # Clear 3D model
        self.host.clear_3d_view()
        self.host.set_constraints_3d([])

        # Entries of plugins that are not loaded belong to the old document
        self.host.state_manager.reset_plugin_data()

        # Disable 3D features
        self.host.ui_manager.enable_3d_features(False)

        # Reset undo/redo stack
        self.host.state_manager.reset_undo_stack()

        # Reset file state
        self.host.set_has_unsaved_changes(False)
        self.host.set_current_file_path(None)
        self.host.state_manager.update_window_title()

        # Reset 2D zoom to the launch default (75%), not the bare identity
        # transform -- resetTransform() left the view at 100%, so Clear All
        # came back zoomed in compared to a freshly started session.
        if self.host.init_manager.view_2d:
            self.host.view_3d_manager.reset_zoom()

        # Update scene and view
        self.host.init_manager.scene.update()
        if self.host.init_manager.view_2d:
            self.host.init_manager.view_2d.viewport().update()

        # Disable 3D features
        self.host.ui_manager.enable_3d_features(False)

        # Redraw 3D plotter
        self.host.view_3d_manager.plotter.render()  # type: ignore[union-attr]

        # Update menu text and state
        self.host.view_3d_manager.update_atom_id_menu_text()
        self.host.view_3d_manager.update_atom_id_menu_state()

        # Call plugin document reset handlers
        if self.host.plugin_manager:
            if skip_plugin is None:
                self.host.plugin_manager.invoke_document_reset_handlers()
            else:
                self.host.plugin_manager.invoke_document_reset_handlers(
                    skip_plugin=skip_plugin
                )

        self.host.update_status_message("Cleared all data.")
        return True

    def clear_2d_editor(self, push_to_undo: bool = True) -> None:
        """Reset the 2D molecule data and clear the scene, optionally pushing undo."""
        # Clear 2D editor (no undo push)
        self.host.set_molecule_data(MolecularData())
        self.host.init_manager.scene.clear()
        self.host.init_manager.scene.reinitialize_items()
        self.host.is_xyz_derived = False
        # self.host.view_3d_manager.current_mol is now cleared via self.host.view_3d_manager.current_mol = None if needed,
        # but usually it's handled in clear_all.

        # Also clear measurement labels
        self.host.edit_3d_manager.clear_2d_measurement_labels()

        # Clear 3D data and disable 3D-related menus
        self.host.clear_3d_view()
        # Disable 3D features
        self.host.ui_manager.enable_3d_features(False)

        if push_to_undo:
            self.host.edit_actions_manager.push_undo_state()

    def _compute_h_counts(self, mol: Optional[Chem.Mol]) -> Dict[int, int]:
        """Build a mapping of original_id -> hydrogen count without touching Qt items."""
        h_count_map = {}
        if mol is None:
            # Invalid/unsanitizable structure: reset all counts to 0
            for atom_id in list(self.host.state_manager.data.atoms.keys()):
                h_count_map[atom_id] = 0
            return h_count_map

        for atom in mol.GetAtoms():
            try:
                if not atom.HasProp("_original_atom_id"):
                    continue
                original_id = atom.GetIntProp("_original_atom_id")

                # GetTotalNumHs() counts implicit plus property-explicit H but
                # not H drawn as its own atom, which is exactly what the label
                # should show. Sanitization files an aromatic N-H (luminol,
                # pyrrole) under the property, where GetNumImplicitHs() alone
                # reports 0 and the H silently vanishes from the label.
                try:
                    h_count = int(atom.GetTotalNumHs())
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    try:
                        h_count = int(atom.GetNumImplicitHs())
                    except (AttributeError, RuntimeError, ValueError, TypeError):
                        h_count = 0

                h_count_map[int(original_id)] = h_count
            except (AttributeError, RuntimeError, ValueError, TypeError):
                # Skip problematic RDKit atoms
                continue
        return h_count_map

    def _detect_chemistry_problems(self, mol: Optional[Chem.Mol]) -> Dict[int, bool]:
        """Compute a per-atom problem map (original_id -> bool)."""
        problem_map = {}
        try:
            if mol is not None:
                try:
                    problems = Chem.DetectChemistryProblems(mol)
                except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                    logging.warning(f"RDKit DetectChemistryProblems failed: {e}")
                    problems = None

                if problems:
                    for prob in problems:
                        try:
                            atom_idx = prob.GetAtomIdx()
                            rd_atom = mol.GetAtomWithIdx(atom_idx)
                            if rd_atom and rd_atom.HasProp("_original_atom_id"):
                                orig = int(rd_atom.GetIntProp("_original_atom_id"))
                                problem_map[orig] = True
                        except (AttributeError, RuntimeError, ValueError, TypeError):
                            continue
            else:
                # Fallback: use the pure-logic valence heuristic from mol_geometry
                for atom_id in identify_valence_problems(
                    self.host.state_manager.data.atoms,
                    self.host.state_manager.data.bonds,
                ):
                    problem_map[atom_id] = True
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.warning(f"Error during chemistry problem detection: {e}")

        return problem_map

    def _apply_ui_h_counts(
        self, h_count_map: Dict[int, int], problem_map: Dict[int, bool], my_token: int
    ) -> None:
        """Apply the computed H counts and problem flags to UI items on the main thread."""
        # If the global counter changed since this closure was
        # created, bail out  Ethe update is stale.
        try:
            if my_token != getattr(self.host, "ih_update_counter", None):
                return
        except (AttributeError, RuntimeError, ValueError, TypeError):
            return

        atoms_snapshot = dict(self.host.state_manager.data.atoms)
        is_deleted_func = sip_isdeleted_safe

        items_to_update = []
        for atom_id, _atom_data in atoms_snapshot.items():
            try:
                item = self.host.init_manager.scene.atom_items.get(atom_id)
                if not item:
                    continue

                # Suppress potential errors if the item is already destroyed by SIP during iteration
                with suppress_log(AttributeError, RuntimeError, TypeError):
                    if is_deleted_func is not None and is_deleted_func(item):
                        continue

                # Check if the item is no longer in a scene: skip updating it to avoid
                # touching partially-deleted objects during scene teardown.
                sc = item.scene()
                if sc is None:
                    continue

                # Desired new count (default to 0 if not computed)
                new_count = h_count_map.get(atom_id, 0)

                current = getattr(item, "implicit_h_count", None)
                current_prob = getattr(item, "has_problem", False)
                desired_prob = problem_map.get(atom_id, False)

                # If neither the implicit-H count nor the problem flag
                # changed, skip this item.
                if current == new_count and current_prob == desired_prob:
                    continue

                # Only prepare a geometry change if the implicit H count
                # changes (this may affect the item's bounding rect).
                need_geometry = current != new_count
                if need_geometry:
                    item.prepareGeometryChange()
                item.implicit_h_count = new_count
                item.has_problem = bool(desired_prob)
                # Ensure the item is updated in the scene so paint() runs
                # when either geometry or problem-flag changed.
                items_to_update.append(item)

            except (AttributeError, RuntimeError, ValueError, TypeError):
                continue

        # Trigger updates once for unique items; wrap in try/except to avoid crashes
        seen = set()
        for it in items_to_update:
            try:
                if it is None:
                    continue
                oid = id(it)
                if oid in seen:
                    continue
                seen.add(oid)
                if hasattr(it, "update"):
                    with suppress_log(AttributeError, RuntimeError, TypeError):
                        # Suppress transient errors during item update.
                        it.update()
                else:
                    logging.warning("REPORT ERROR: Missing attribute 'update' on it")
            except (AttributeError, RuntimeError, ValueError, TypeError):
                # Ignore any unexpected errors when touching the item
                continue

    def update_implicit_hydrogens(self) -> None:
        """Update implicit hydrogen counts on AtomItems."""
        # Quick guards: nothing to do if no atoms or no QApplication
        if not self.host.state_manager.data.atoms:
            return

        try:
            try:
                self.host.ih_update_counter += 1
            except (AttributeError, RuntimeError, ValueError, TypeError):
                self.host.ih_update_counter = (
                    getattr(self.host, "ih_update_counter", 0) or 1
                )
            my_token = self.host.ih_update_counter

            mol = None
            try:
                mol = self.host.state_manager.data.to_rdkit_mol(use_rs_labels=False)
            except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                logging.debug(f"to_rdkit_mol failed during H-update: {e}")
                mol = None

            h_count_map = self._compute_h_counts(mol)
            if mol is None:
                # One atom with too many bonds must not take the H off the others
                h_count_map.update(
                    hydrogen_counts_of_invalid_drawing(
                        self.host.state_manager.data.atoms,
                        self.host.state_manager.data.bonds,
                    )
                )
            problem_map = self._detect_chemistry_problems(mol)

            def _ui_closure() -> None:
                """Execute UI update closure callback."""
                self._apply_ui_h_counts(h_count_map, problem_map, my_token)

            try:
                QTimer.singleShot(0, _ui_closure)
            except (RuntimeError, TypeError):
                # Fallback if QTimer fails (e.g. during app shutdown)
                with suppress_log(AttributeError, RuntimeError, TypeError):
                    _ui_closure()
        except (AttributeError, RuntimeError, TypeError, ValueError) as e:
            logging.exception(f"Unexpected error in update_implicit_hydrogens: {e}")

    def clean_up_2d_structure(self) -> None:
        """Run RDKit 2D coordinate cleanup and re-layout."""
        self.host.statusBar().showMessage("Optimizing 2D structure...")  # type: ignore[union-attr]

        # Clear existing problem flags
        self.host.init_manager.scene.clear_all_problem_flags()

        # Case: no atoms in 2D editor
        if not self.host.state_manager.data.atoms:
            self.host.statusBar().showMessage("Error: No atoms to optimize.")  # type: ignore[union-attr]
            return

        mol = self.host.state_manager.data.to_rdkit_mol()
        if mol is None or mol.GetNumAtoms() == 0:
            # If RDKit conversion fails, check for chemistry problems
            self.host.compute_manager.check_chemistry_problems_fallback()
            return

        try:
            from moleditpy.core.mol_geometry import optimize_2d_coords

            scene = self.host.init_manager.scene
            handedness = drawn_handedness(self.host.state_manager.data)
            prefer_coordgen = bool(scene.get_setting("prefer_coordgen_2d", False))
            canonical_orientation = bool(
                scene.get_setting("cleanup_canonical_orientation_2d", True)
            )
            use_ring_templates = bool(
                scene.get_setting("cleanup_use_ring_templates_2d", False)
            )
            straighten_bonds = bool(
                scene.get_setting("cleanup_straighten_bonds_2d", False)
            )
            avoid_clashes = bool(scene.get_setting("cleanup_avoid_clashes_2d", False))
            new_positions = optimize_2d_coords(
                mol,
                prefer_coordgen,
                canonical_orientation,
                use_ring_templates,
                straighten_bonds,
                avoid_clashes,
            )

            if not new_positions:
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    "Optimization failed to generate coordinates."
                )
                return

            # Centering logic: identify 2D view center and RDKit molecule centroid
            view_center = self.host.init_manager.view_2d.mapToScene(
                self.host.init_manager.view_2d.viewport().rect().center()
            )

            coords = list(new_positions.values())
            rdkit_cx = sum(p[0] for p in coords) / len(coords)
            rdkit_cy = sum(p[1] for p in coords) / len(coords)

            SCALE = 50.0  # 1.0 A = 50 pixels (matches 0.02 A/pixel constant)

            # Apply new coordinates with centering and scaling
            for atom_id, (nx, ny) in new_positions.items():
                if atom_id in self.host.state_manager.data.atoms:
                    # Centered scaling: (coord - rdkit_center) * scale + scene_view_center
                    sx = ((nx - rdkit_cx) * SCALE) + view_center.x()
                    sy = (-(ny - rdkit_cy) * SCALE) + view_center.y()
                    new_pos = QPointF(sx, sy)

                    item = self.host.init_manager.scene.atom_items.get(atom_id)
                    if item:
                        item.setPos(new_pos)
                    # Cache back to model
                    self.host.state_manager.data.set_atom_pos(atom_id, new_pos)

            # Update all bond positions
            for bond_item in self.host.init_manager.scene.bond_items.values():
                if not bond_item:
                    continue
                if sip_isdeleted_safe(bond_item):
                    continue
                if bond_item.scene():
                    # Suppress potential errors if the item is already destroyed during coordinate adjustment
                    with suppress_log(AttributeError, RuntimeError, TypeError):
                        bond_item.update_position()

            # The wedges belong to the old layout; redraw them for the new one
            scene.restore_handedness(handedness)

            # Run overlap resolution
            self.resolve_overlapping_groups()
            scene.restore_handedness(handedness)

            # Update measurement labels
            self.host.edit_3d_manager.update_2d_measurement_labels()

            # Request scene update and ring re-analysis
            self.host.init_manager.scene.update_all_items()

            self.host.statusBar().showMessage("2D structure optimization successful.")  # type: ignore[union-attr]
            self.host.edit_actions_manager.push_undo_state()

        except (AttributeError, RuntimeError, ValueError) as e:
            self.host.statusBar().showMessage(f"Error during 2D optimization: {e}")  # type: ignore[union-attr]
        finally:
            self.host.init_manager.view_2d.setFocus()

    def redraw_molecule_3d(self) -> None:
        """Manually trigger redraw of the 3D molecule."""
        if self.host.view_3d_manager.current_mol:
            self.host.view_3d_manager.draw_molecule_3d(
                self.host.view_3d_manager.current_mol
            )
            self.host.statusBar().showMessage("Redraw complete.", 2000)  # type: ignore[union-attr]
        else:
            self.host.statusBar().showMessage("No 3D molecule to redraw.")  # type: ignore[union-attr]

    def resolve_overlapping_groups(self) -> None:
        """Detect and resolve overlapping atom groups."""

        # --- Parameters ---
        # Distance threshold for overlap
        OVERLAP_THRESHOLD = 0.5
        # Translation distance (bottom-left)
        MOVE_DISTANCE = 20

        # Safely retrieve item from self.host.state_manager.data.atoms.values()
        all_atom_items = list(self.host.init_manager.scene.atom_items.values())

        if len(all_atom_items) < 2:
            return  # Step 1-3: Handled by core logic
        positions_map = {
            aid: data["pos"] for aid, data in self.host.state_manager.data.atoms.items()
        }

        from moleditpy.core.mol_geometry import resolve_2d_overlaps

        def has_bond_check(id1: int, id2: int) -> bool:
            """Check if bond already exists between atom pair."""
            item1 = self.host.init_manager.scene.atom_items.get(id1)
            item2 = self.host.init_manager.scene.atom_items.get(id2)
            return (
                self.host.init_manager.scene.find_bond_between(item1, item2) is not None
            )

        move_operations = resolve_2d_overlaps(
            set(self.host.state_manager.data.atoms.keys()),
            positions_map,
            self.host.state_manager.data.adjacency_list,
            overlap_threshold=OVERLAP_THRESHOLD,
            move_distance=MOVE_DISTANCE,
            has_bond_check_func=has_bond_check,
        )

        if not move_operations:
            self.host.statusBar().showMessage("No overlapping atoms found.", 2000)  # type: ignore[union-attr]
            return

        # Step 4: Execute translations
        for group_ids, (vx, vy) in move_operations:
            vector = QPointF(vx, vy)
            for atom_id in group_ids:
                item = self.host.init_manager.scene.atom_items.get(atom_id)
                if item is None:
                    continue
                new_pos = item.pos() + vector
                item.setPos(new_pos)
                self.host.state_manager.data.set_atom_pos(atom_id, new_pos)

        # Step 5: Update display and state
        for item in self.host.init_manager.scene.bond_items.values():
            if not item:
                continue
            try:
                if sip_isdeleted_safe(item):
                    continue
                if item.scene():
                    with suppress_log(AttributeError, RuntimeError, TypeError):
                        item.update_position()
            except (AttributeError, RuntimeError, TypeError) as e:
                logging.debug(f"Bond position update suppressed: {e}")

        # Update labels after resolution
        self.host.edit_3d_manager.update_2d_measurement_labels()

        self.host.init_manager.scene.update()
        self.host.edit_actions_manager.push_undo_state()
        self.host.statusBar().showMessage("Resolved overlapping groups.", 2000)  # type: ignore[union-attr]

    def adjust_molecule_positions_to_avoid_collisions(
        self, mol: Chem.Mol, frags: List[List[int]]
    ) -> None:
        """Adjust molecule positions to avoid collisions (BBox optimized)."""
        if len(frags) <= 1:
            return

        conf = mol.GetConformer()
        pt = Chem.GetPeriodicTable()

        # 1. Precompute fragment info (indices, VDW radii)
        frag_info: List[_FragInfo] = []
        for frag_indices in frags:
            positions = []
            vdw_radii = []
            for idx in frag_indices:
                pos = conf.GetAtomPosition(idx)
                positions.append(np.array([pos.x, pos.y, pos.z]))

                atom = mol.GetAtomWithIdx(idx)
                # GetRvdw() returns the Van der Waals radius
                try:
                    vdw_radii.append(pt.GetRvdw(atom.GetAtomicNum()))
                except RuntimeError:
                    vdw_radii.append(1.5)

            positions_np = np.array(positions)
            vdw_radii_np = np.array(vdw_radii)

            # Max VDW for box margin
            max_vdw = float(np.max(vdw_radii_np)) if len(vdw_radii_np) > 0 else 0.0

            frag_info.append(
                {
                    "indices": frag_indices,
                    "centroid": np.mean(positions_np, axis=0),
                    "positions_np": positions_np,  # Keep as Numpy array
                    "vdw_radii_np": vdw_radii_np,  # Keep as Numpy array
                    "max_vdw_radius": max_vdw,
                    "bbox_min": np.zeros(3),  # To be calculated later
                    "bbox_max": np.zeros(3),  # To be calculated later
                }
            )

        # 2. Collision parameters
        collision_scale = 1.2  # 120% VDW
        max_iterations = 100
        moved = True
        iteration = 0

        while moved and iteration < max_iterations:
            moved = False
            iteration += 1

            # 3. Update BBoxes per iteration
            for i in range(len(frag_info)):
                # Recalculate box
                current_positions = []
                for idx in frag_info[i]["indices"]:
                    pos = conf.GetAtomPosition(idx)
                    current_positions.append([pos.x, pos.y, pos.z])

                positions_np = np.array(current_positions)
                frag_info[i]["positions_np"] = positions_np  # Update position info

                # Margin based on VDW and scale
                margin = frag_info[i]["max_vdw_radius"] * collision_scale

                frag_info[i]["bbox_min"] = np.min(positions_np, axis=0) - margin
                frag_info[i]["bbox_max"] = np.max(positions_np, axis=0) + margin

            # 4. Collision detection loop
            for i in range(len(frag_info)):
                for j in range(i + 1, len(frag_info)):
                    frag_i = frag_info[i]
                    frag_j = frag_info[j]

                    # AABB intersection check
                    # Check all axes
                    overlap_x = (
                        frag_i["bbox_min"][0] <= frag_j["bbox_max"][0]
                        and frag_i["bbox_max"][0] >= frag_j["bbox_min"][0]
                    )
                    overlap_y = (
                        frag_i["bbox_min"][1] <= frag_j["bbox_max"][1]
                        and frag_i["bbox_max"][1] >= frag_j["bbox_min"][1]
                    )
                    overlap_z = (
                        frag_i["bbox_min"][2] <= frag_j["bbox_max"][2]
                        and frag_i["bbox_max"][2] >= frag_j["bbox_min"][2]
                    )

                    if not (overlap_x and overlap_y and overlap_z):
                        # Skip if BBoxes don't overlap
                        continue

                    # Heavy per-atom check if BBoxes overlap
                    total_push_vector = np.zeros(3)
                    collision_count = 0

                    # Use precomputed Numpy arrays
                    positions_i = frag_i["positions_np"]
                    positions_j = frag_j["positions_np"]
                    vdw_i_all = frag_i["vdw_radii_np"]
                    vdw_j_all = frag_j["vdw_radii_np"]

                    for k, _ in enumerate(frag_i["indices"]):
                        pos_i = positions_i[k]
                        vdw_i = vdw_i_all[k]

                        for idx, _ in enumerate(frag_j["indices"]):
                            pos_j = positions_j[idx]
                            vdw_j = vdw_j_all[idx]

                            distance_vec = pos_i - pos_j
                            distance_sq = np.dot(
                                distance_vec, distance_vec
                            )  # Avoid square root for speed

                            min_distance = (vdw_i + vdw_j) * collision_scale
                            min_distance_sq = min_distance * min_distance

                            if distance_sq < min_distance_sq and distance_sq > 0.0001:
                                distance = np.sqrt(distance_sq)
                                push_direction = distance_vec / distance
                                push_magnitude = (
                                    min_distance - distance
                                ) / 2  # Split push
                                total_push_vector += push_direction * push_magnitude
                                collision_count += 1

                    if collision_count > 0:
                        # Apply average push vector
                        avg_push_vector = total_push_vector / collision_count

                        # Update conformer coordinates
                        for idx in frag_i["indices"]:
                            pos = np.array(conf.GetAtomPosition(idx))
                            new_pos = pos + avg_push_vector
                            conf.SetAtomPosition(idx, new_pos.tolist())

                        for idx in frag_j["indices"]:
                            pos = np.array(conf.GetAtomPosition(idx))
                            new_pos = pos - avg_push_vector
                            conf.SetAtomPosition(idx, new_pos.tolist())

                        moved = True

    def apply_chem_check_and_set_flags(
        self,
        mol: Optional[Chem.Mol],
        source_desc: Optional[str] = None,
        force_skip: bool = False,
    ) -> None:
        """Central helper to apply chemical sanitization (or skip it) and set
        chem_check_tried / chem_check_failed flags consistently.

        When sanitization fails, a warning is shown and the Optimize 3D button
        is disabled. If the user setting 'skip_chemistry_checks' is True, no
        sanitization is attempted and both flags remain False.
        """
        self.host.chem_check_tried = False
        self.host.chem_check_failed = False

        if force_skip or self.host.init_manager.settings.get(
            "skip_chemistry_checks", False
        ):
            # User asked to skip chemistry checks entirely
            return

        try:
            Chem.SanitizeMol(mol)
            self.host.chem_check_tried = True
            self.host.chem_check_failed = False
        except (AttributeError, RuntimeError, ValueError, TypeError):
            self.host.chem_check_tried = True
            self.host.chem_check_failed = True
            desc = f" ({source_desc})" if source_desc else ""
            # Suppress potential status bar or button state errors if the window is being closed or destroyed
            with suppress_log(AttributeError, RuntimeError, TypeError):
                self.host.statusBar().showMessage(  # type: ignore[union-attr]
                    f"Molecule sanitization failed{desc}; file may be malformed."
                )
            # Disable 3D optimization UI to prevent running on invalid molecules
            with suppress_log(AttributeError, RuntimeError, TypeError):
                self.host.init_manager.optimize_3d_button.setEnabled(False)  # type: ignore[union-attr]

    def _clear_xyz_flags(self, mol: Optional[Any] = None) -> None:
        """Clear XYZ-derived markers from a molecule (or current_mol) and
        reset UI flags accordingly.

        This is a best-effort cleanup to remove properties like
        _xyz_skip_checks and _xyz_atom_data that may have been attached when
        an XYZ file was previously loaded. After clearing molecule-level
        markers, the UI flag self.host.is_xyz_derived is set to False and the
        Optimize 3D button is re-evaluated (enabled unless chem_check_failed
        is True).
        """
        target = mol if mol is not None else self.host.view_3d_manager.current_mol
        if target is not None:
            # Remove RDKit property _xyz_skip_checks
            with suppress_log(AttributeError, RuntimeError, TypeError):
                # Suppress error if HasProp or ClearProp is unavailable.
                if hasattr(target, "HasProp") and target.HasProp("_xyz_skip_checks"):
                    with suppress_log(AttributeError, RuntimeError, TypeError):
                        target.ClearProp("_xyz_skip_checks")
            # Remove attribute-style markers
            target.__dict__.pop("_xyz_skip_checks", None)
            target.__dict__.pop("xyz_atom_data", None)

        with suppress_log(AttributeError, RuntimeError, TypeError):
            self.host.view_3d_manager.reset_zoom()

        self.host.is_xyz_derived = False

        # Enable Optimize 3D unless sanitization failed
        with suppress_log(AttributeError, RuntimeError, TypeError):
            # Suppress error if optimize_3d_button is partially destroyed.
            self.host.init_manager.optimize_3d_button.setEnabled(  # type: ignore[union-attr]
                not getattr(self.host, "chem_check_failed", False)
            )

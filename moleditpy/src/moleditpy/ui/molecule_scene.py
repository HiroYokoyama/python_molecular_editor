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
import copy
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Tuple, Union

from PySide6.QtCore import QEvent, QLineF, Qt, QPointF
from PySide6.QtGui import QPen
from PySide6.QtWidgets import (
    QApplication,
    QGraphicsItem,
    QGraphicsLineItem,
    QGraphicsScene,
    QGraphicsSceneMouseEvent,
)

from ..core.dative_bond import dative_entry, is_dative, points_to_acceptor
from ..core.molecular_data import rs_entry

if TYPE_CHECKING:
    from ..core.molecular_data import MolecularData
    from .main_window import MainWindow

from .atom_item import AtomItem
from .bond_item import BondItem
from .template_preview_item import TemplatePreviewItem


from ..utils.sip_isdeleted_safe import sip_isdeleted_safe

from .molecular_scene_handler import (
    KeyboardMixin,
    SceneQueryMixin,
    TemplateMixin,
    next_rs_label,
)
from .chain_mixin import ChainMixin


class MoleculeScene(
    ChainMixin, TemplateMixin, KeyboardMixin, SceneQueryMixin, QGraphicsScene
):
    """Central QGraphicsScene that owns all 2D atom and bond items."""

    def __init__(self, data: MolecularData, window: MainWindow) -> None:
        """Initialize 2D molecule drawing canvas scene."""
        super().__init__()
        self.data, self.window = data, window
        self.atom_items: Dict[int, AtomItem] = {}
        self.bond_items: Dict[Tuple[int, int], BondItem] = {}
        self._deleted_items = []
        self.initial_positions_in_event = {}
        self.template_context = {}
        self.template_preview: Any = None
        self.template_preview_points = []
        self.was_selected_on_press = False
        self.mode: str = "select"
        self.current_atom_symbol: str = "C"
        self.bond_order: int = 1
        self.bond_stereo: int = 0
        self.bond_dative: bool = False
        self.start_atom: Optional[AtomItem] = None  # type: ignore[assignment]
        self.temp_line: Optional[QGraphicsLineItem] = None  # type: ignore[assignment]
        self.start_pos: Optional[QPointF] = None  # type: ignore[assignment]
        self.press_pos: Optional[QPointF] = None
        self.mouse_moved_since_press: bool = False
        self.data_changed_in_event: bool = False
        self.hovered_item: Optional[QGraphicsItem] = None
        # ... (rest of __init__)

        self.key_to_symbol_map = {
            Qt.Key.Key_C: "C",
            Qt.Key.Key_N: "N",
            Qt.Key.Key_O: "O",
            Qt.Key.Key_S: "S",
            Qt.Key.Key_F: "F",
            Qt.Key.Key_B: "B",
            Qt.Key.Key_I: "I",
            Qt.Key.Key_H: "H",
            Qt.Key.Key_P: "P",
        }
        self.key_to_symbol_map_shift = {
            Qt.Key.Key_C: "Cl",
            Qt.Key.Key_B: "Br",
            Qt.Key.Key_S: "Si",
        }

        self.key_to_bond_mode_map = {
            Qt.Key.Key_1: (1, 0),
            Qt.Key.Key_2: (2, 0),
            Qt.Key.Key_3: (3, 0),
            Qt.Key.Key_4: (1, 1),  # Wedge
            Qt.Key.Key_5: (1, 2),  # Dash
        }

        self.reinitialize_items()

    def get_setting(self, key: str, default: Any = None) -> Any:
        """Safe gateway to access MainWindow settings without deep traversal from items."""
        if self.window and self.window.init_manager:
            settings = self.window.init_manager.settings
            return settings.get(key, default)
        return default

    def update_connected_bonds(self, atoms: List[AtomItem]) -> None:
        """Update the positions of all bonds connected to the specified atom list."""
        bonds_to_update = set()
        for atom in atoms:
            if hasattr(
                atom, "bonds"
            ):  # guard: non-AtomItem QGraphicsItems may be passed
                bonds_to_update.update(atom.bonds)

        for bond in bonds_to_update:
            if not sip_isdeleted_safe(bond):
                try:
                    bond.update_position()
                except (RuntimeError, ValueError, TypeError) as e:
                    logging.debug(f"Failed to update bond position for {bond}: {e}")

    def update_ring_info_2d(self) -> None:
        """Update is_in_ring and ring_center for all BondItems based on 2D topology."""
        if not self.data.atoms or not self.data.bonds:
            return

        # 1. Generate RDKit molecule for topology analysis
        mol = self.data.to_rdkit_mol(use_2d_stereo=False, use_rs_labels=False)
        if not mol:
            # Fallback: reset all ring info if molecule generation fails
            for bond_item in self.bond_items.values():
                if bond_item:
                    bond_item.is_in_ring = False
                    bond_item.ring_center = None
            return

        # 2. Extract ring information
        ring_info = mol.GetRingInfo()
        atom_rings = ring_info.AtomRings()
        bond_rings = ring_info.BondRings()

        # 3. Create mapping from RDKit atom index to editor atom item
        rdkit_idx_to_item = {}
        for atom in mol.GetAtoms():
            if atom.HasProp("_original_atom_id"):
                orig_id = atom.GetIntProp("_original_atom_id")
                if orig_id in self.atom_items:
                    rdkit_idx_to_item[atom.GetIdx()] = self.atom_items[orig_id]

        # 4. Map RDKit bond index to editor bond item
        rdkit_bond_idx_to_item = {}
        for bidx, rdkit_bond in enumerate(mol.GetBonds()):
            a1_idx = rdkit_bond.GetBeginAtomIdx()
            a2_idx = rdkit_bond.GetEndAtomIdx()
            if a1_idx in rdkit_idx_to_item and a2_idx in rdkit_idx_to_item:
                # Find corresponding editor bond item
                item1 = rdkit_idx_to_item[a1_idx]
                item2 = rdkit_idx_to_item[a2_idx]
                id1, id2 = item1.atom_id, item2.atom_id
                key = (id1, id2) if (id1, id2) in self.bond_items else (id2, id1)
                if key in self.bond_items:
                    rdkit_bond_idx_to_item[bidx] = self.bond_items[key]

        # 5. Initialize/Reset all bond items and track best ring size
        bond_to_best_size: Dict[
            int, int
        ] = {}  # bond_item_id -> smallest_ring_size_found
        for bond_item in self.bond_items.values():
            if bond_item:
                bond_item.is_in_ring = False
                bond_item.ring_center = None

        # 6. Apply ring information
        for a_ring, b_ring in zip(atom_rings, bond_rings):
            ring_size = len(a_ring)
            # Calculate ring center (geometric mean of atom positions)
            positions = []
            for aidx in a_ring:
                item = rdkit_idx_to_item.get(aidx)
                if item and hasattr(item, "pos"):
                    pos = item.pos()
                    if pos is not None:
                        positions.append(pos)

            if not positions:
                continue

            center_x = sum(p.x() for p in positions) / len(positions)
            center_y = sum(p.y() for p in positions) / len(positions)
            ring_center = (center_x, center_y)

            # Update all bonds in this ring
            for bidx in b_ring:
                ring_bond = rdkit_bond_idx_to_item.get(bidx)
                if ring_bond:
                    ring_bond.is_in_ring = True
                    item_id = id(ring_bond)
                    if (
                        item_id not in bond_to_best_size
                        or ring_size < bond_to_best_size[item_id]
                    ):
                        ring_bond.ring_center = ring_center
                        bond_to_best_size[item_id] = ring_size

    def update_all_items(self) -> None:
        """Force redraw of all items."""
        self.update_ring_info_2d()

        for item in self.items():
            if isinstance(item, (AtomItem, BondItem)):
                item.update()
        if self.views():
            self.views()[0].viewport().update()

    def restore_atoms_and_bonds(
        self, raw_atoms: Dict[int, Any], raw_bonds: Dict[Tuple[int, int], Any]
    ) -> None:
        """Restore scene items from undo/redo state (dict-of-dicts format)."""
        self.data.adjacency_list = {atom_id: [] for atom_id in raw_atoms}
        for atom_id, data in raw_atoms.items():
            raw_pos = tuple(data["pos"])
            pos_q = QPointF(raw_pos[0], raw_pos[1])
            charge = data.get("charge", 0)
            radical = data.get("radical", 0)
            atom_item = AtomItem(
                atom_id, data["symbol"], pos_q, charge=charge, radical=radical
            )
            self.data.atoms[atom_id] = {
                "symbol": data["symbol"],
                "pos": raw_pos,
                "charge": charge,
                "radical": radical,
                **rs_entry(data),
            }
            atom_item.rs_label = self.data.atoms[atom_id].get("rs")
            self.atom_items[atom_id] = atom_item
            self.addItem(atom_item)

        for key_tuple, data in raw_bonds.items():
            id1, id2 = key_tuple
            if id1 in self.data.atoms and id2 in self.data.atoms:
                atom1_item = self.atom_items[id1]
                atom2_item = self.atom_items[id2]
                bond_item = BondItem(
                    atom1_item,
                    atom2_item,
                    data.get("order", 1),
                    data.get("stereo", 0),
                    is_dative(data),
                )
                self.data.bonds[key_tuple] = {
                    "order": data.get("order", 1),
                    "stereo": data.get("stereo", 0),
                    **dative_entry(data),
                }
                self.data.adjacency_list[id1].append(id2)
                self.data.adjacency_list[id2].append(id1)
                self.bond_items[key_tuple] = bond_item
                atom1_item.bonds.append(bond_item)
                atom2_item.bonds.append(bond_item)
                self.addItem(bond_item)

        for atom_item in self.atom_items.values():
            atom_item.update_style()
        self.update_all_items()

    def restore_atoms_and_bonds_from_json(
        self, atoms_2d: List[Dict[str, Any]], bonds_2d: List[Dict[str, Any]]
    ) -> None:
        """Restore scene items from PMEPRJ JSON (list-of-dicts format)."""
        self.data.adjacency_list = {atom["id"]: [] for atom in atoms_2d}
        for atom_data in atoms_2d:
            atom_id = atom_data["id"]
            symbol = atom_data["symbol"]
            raw_pos = (float(atom_data["x"]), float(atom_data["y"]))
            pos_q = QPointF(raw_pos[0], raw_pos[1])
            charge = atom_data.get("charge", 0)
            radical = atom_data.get("radical", 0)
            atom_item = AtomItem(atom_id, symbol, pos_q, charge=charge, radical=radical)
            self.data.atoms[atom_id] = {
                "symbol": symbol,
                "pos": raw_pos,
                "charge": charge,
                "radical": radical,
                **rs_entry(atom_data),
            }
            atom_item.rs_label = self.data.atoms[atom_id].get("rs")
            self.atom_items[atom_id] = atom_item
            self.addItem(atom_item)

        for bond_data in bonds_2d:
            atom1_id = bond_data["atom1"]
            atom2_id = bond_data["atom2"]
            if atom1_id in self.data.atoms and atom2_id in self.data.atoms:
                atom1_item = self.atom_items[atom1_id]
                atom2_item = self.atom_items[atom2_id]
                bond_order = bond_data["order"]
                stereo = bond_data.get("stereo", 0)
                bond_item = BondItem(
                    atom1_item,
                    atom2_item,
                    bond_order,
                    stereo=stereo,
                    dative=is_dative(bond_data),
                )
                atom1_item.bonds.append(bond_item)
                atom2_item.bonds.append(bond_item)
                self.data.bonds[(atom1_id, atom2_id)] = {
                    "order": bond_order,
                    "stereo": stereo,
                    **dative_entry(bond_data),
                }
                self.data.adjacency_list[atom1_id].append(atom2_id)
                self.data.adjacency_list[atom2_id].append(atom1_id)
                self.bond_items[(atom1_id, atom2_id)] = bond_item
                self.addItem(bond_item)

        for atom_item in self.atom_items.values():
            atom_item.update_style()
        self.update_all_items()

    def add_molecule_fragment(
        self,
        points: List[Union[QPointF, Tuple[float, float]]],
        bonds_info: List[Tuple[int, int, int]],
        existing_items: Optional[List[AtomItem]] = None,
        symbol: str = "C",
    ) -> List[Optional[AtomItem]]:
        """Insert a template, restoring model and scene if a Qt/model write fails."""
        atoms = copy.deepcopy(self.data.atoms)
        bonds = copy.deepcopy(self.data.bonds)
        next_atom_id = self.data.next_atom_id
        selected_ids = {i for i, item in self.atom_items.items() if item.isSelected()}
        try:
            return TemplateMixin.add_molecule_fragment(
                self, points, bonds_info, existing_items, symbol
            )
        except (RuntimeError, ValueError, TypeError, KeyError, IndexError):
            logging.exception("Template insertion failed; restoring the previous scene")
            self.clear()
            self.data.atoms.clear()
            self.data.bonds.clear()
            self.data.next_atom_id = next_atom_id
            self.reinitialize_items()
            self.restore_atoms_and_bonds(atoms, bonds)
            for atom_id in selected_ids:
                self.atom_items[atom_id].setSelected(True)
            raise

    def clear(self) -> None:
        """Release item and interaction references before Qt deletes the scene."""
        self.atom_items.clear()
        self.bond_items.clear()
        self._deleted_items.clear()
        self.initial_positions_in_event.clear()
        self.template_context.clear()
        self.template_preview = None
        self.template_preview_points = []
        self.start_atom = None
        self.temp_line = None
        self.hovered_item = None
        self.start_pos = None
        self.press_pos = None
        self.chain_start_atom = None
        self.chain_end_atom = None
        self.chain_anchor = None
        self.chain_points = []
        self.chain_active = False
        self.data_changed_in_event = False
        self.mouse_moved_since_press = False
        self.was_selected_on_press = False
        super().clear()

    def reinitialize_items(self) -> None:
        """Reset transient scene state including template preview and deleted-item list."""
        self.template_preview = TemplatePreviewItem()
        self.addItem(self.template_preview)
        self.template_preview.hide()
        self.template_preview_points: List[QPointF] = []
        self.template_context: Dict[str, Any] = {}
        self._deleted_items: List[QGraphicsItem] = []

        # reinitialize_items runs on every clear; connect the purge only once.
        if getattr(self, "_purge_connected", False):
            return
        app = QApplication.instance()
        if app is not None and hasattr(app, "aboutToQuit"):
            try:
                app.aboutToQuit.connect(self.purge_deleted_items)
                self._purge_connected = True
            except (RuntimeError, ValueError, TypeError) as e:
                # Non-fatal during setup; app instance may be invalid or signal already connected
                logging.debug(f"Could not connect aboutToQuit in MoleculeScene: {e}")

    def clear_all_problem_flags(self) -> bool:
        """Reset the has_problem flag for all AtomItems and redraw them."""
        needs_update = False
        for item in self.atom_items.values():
            if item and hasattr(item, "has_problem") and item.has_problem:
                item.has_problem = False
                item.update()
                needs_update = True
        return needs_update

    def mousePressEvent(self, event: QGraphicsSceneMouseEvent) -> None:  # type: ignore[override]
        """Handle mouse press to begin atom/bond creation or selection."""
        self.press_pos = event.scenePos()
        self.was_selected_on_press = False
        if self.mode == "select" and event.button() == Qt.MouseButton.LeftButton:
            item = self.itemAt(self.press_pos, self.views()[0].transform())
            if isinstance(item, AtomItem) and item.isSelected():
                self.was_selected_on_press = True
        self.mouse_moved_since_press = False
        self.data_changed_in_event = False

        # Record initial positions by safely checking for deleted objects
        self.initial_positions_in_event: Dict[AtomItem, QPointF] = {}
        for item in self.items():
            if isinstance(item, AtomItem) and not sip_isdeleted_safe(item):
                try:
                    self.initial_positions_in_event[item] = item.pos()
                except (RuntimeError, AttributeError):
                    # Skip if the object is inaccessible
                    continue

        if not self.window.ui_manager.is_2d_editable:
            return

        if event.button() == Qt.MouseButton.RightButton:
            item = self.itemAt(event.scenePos(), self.views()[0].transform())
            if not isinstance(item, (AtomItem, BondItem)):
                self.press_pos = None
                return  # Do nothing if something other than the target is clicked
            data_changed = False
            # If the user has a rectangular multi-selection and the clicked item
            # is part of that selection, delete all selected items (atoms/bonds).
            try:
                # Use getattr safely for selectedItems if scene state is transitioning
                raw_selected: List[QGraphicsItem] = getattr(
                    self, "selectedItems", lambda: []
                )()
                selected_items = [
                    it
                    for it in raw_selected
                    if isinstance(it, (AtomItem, BondItem))
                    and not sip_isdeleted_safe(it)
                ]
            except (AttributeError, RuntimeError, TypeError, ValueError) as e:
                # Fallback to empty selection if the scene state is inconsistent during event processing
                logging.debug(
                    f"Failed to retrieve selected items in mousePressEvent: {e}"
                )
                selected_items = []

            if (
                len(selected_items) > 1
                and item in selected_items
                and not self.mode.startswith(
                    ("template", "charge", "radical", "rs_label")
                )
            ):
                # Delete the entire rectangular selection
                data_changed = self.delete_items(set(selected_items))
                if data_changed:
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()
                self.press_pos = None
                event.accept()
                return
            # --- E/Z mode specific processing ---
            if self.mode == "bond_2_5":
                if isinstance(item, BondItem):
                    try:
                        # Clear E/Z label (revert to normal)
                        if hasattr(item, "stereo") and item.stereo in [3, 4]:
                            item.set_stereo(0)
                            # Also update the data model (E/Z bonds are
                            # unordered, so accept either key direction)
                            ids = (item.atom1.atom_id, item.atom2.atom_id)
                            for bond_key in (ids, ids[::-1]):
                                if bond_key in self.data.bonds:
                                    self.data.bonds[bond_key]["stereo"] = 0
                                    break
                            self.window.edit_actions_manager.push_undo_state()
                            data_changed = False  # Already added to undo stack, so skip redundant pushes later
                    except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                        logging.warning(
                            f"Error in E/Z stereo toggle (mousePressEvent): {e}",
                            exc_info=True,
                        )
                        sb = self.window.statusBar()
                        if sb:
                            sb.showMessage(f"Error clearing E/Z label: {e}", 5000)
                        self.update_all_items()  # Redraw even on error to maintain consistency
                # AtomItem does nothing
            # --- Normal processing ---
            elif isinstance(item, AtomItem):
                # Set radical to 0 if in radical mode
                if self.mode == "radical" and item.radical != 0:
                    item.prepareGeometryChange()
                    item.radical = 0
                    self.data.atoms[item.atom_id]["radical"] = 0
                    item.update_style()
                    data_changed = True
                # Clear the R/S label if in R/S mode
                elif self.mode == "rs_label" and item.rs_label is not None:
                    data_changed = self.apply_rs_label(item, None)
                # Set charge to 0 if in charge mode
                elif self.mode in ["charge_plus", "charge_minus"] and item.charge != 0:
                    item.prepareGeometryChange()
                    item.charge = 0
                    self.data.atoms[item.atom_id]["charge"] = 0
                    item.update_style()
                    data_changed = True
                # Delete atom in modes other than those above (excluding template, charge, radical)
                elif not self.mode.startswith(
                    ("template", "charge", "radical", "rs_label")
                ):
                    data_changed = self.delete_items({item})
            elif isinstance(item, BondItem):
                # Delete bond in modes other than template, charge, radical
                if not self.mode.startswith(
                    ("template", "charge", "radical", "rs_label")
                ):
                    data_changed = self.delete_items({item})

            if data_changed:
                self.update_all_items()
                self.window.edit_actions_manager.push_undo_state()
            self.press_pos = None
            event.accept()
            return  # Complete right-click processing and prevent proceeding to left-click logic

        if self.mode == "chain":
            self.clearSelection()
            snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
            self.begin_chain(
                self.press_pos, self.find_atom_near(self.press_pos, tol=snap_dist)
            )
            event.accept()
            return

        if self.mode.startswith("template"):
            self.clearSelection()  # In template mode, no selection is made; only the click position is recorded.
            return

        # Prevent selection processing when in Z,E mode
        if self.mode in ["bond_2_5"]:
            self.clearSelection()
            event.accept()
            return

        if getattr(self, "mode", "") != "select":
            self.clearSelection()
            event.accept()

        item = None
        if self.mode.startswith("bond") and self.press_pos:
            snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
            item = self.find_atom_near(self.press_pos, tol=snap_dist)
            if item is None:
                candidate = self.itemAt(self.press_pos, self.views()[0].transform())
                if not isinstance(candidate, AtomItem):
                    item = candidate
        else:
            item = self.itemAt(self.press_pos, self.views()[0].transform())
            if self.mode.startswith("atom") and isinstance(item, AtomItem):
                # Zoomed far out, the topmost atom need not be the nearest
                snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
                item = self.find_atom_near(self.press_pos, tol=snap_dist) or item

        if isinstance(item, AtomItem):
            self.start_atom = item
            if self.mode != "select":
                self.clearSelection()
                self.temp_line = QGraphicsLineItem(
                    QLineF(self.start_atom.pos(), self.press_pos)
                )
                self.temp_line.setPen(QPen(Qt.GlobalColor.red, 2, Qt.PenStyle.DotLine))
                self.addItem(self.temp_line)
            else:
                super().mousePressEvent(event)
        elif item is None and (
            self.mode.startswith("atom") or self.mode.startswith("bond")
        ):
            self.start_pos = self.press_pos
            self.temp_line = QGraphicsLineItem(QLineF(self.start_pos, self.press_pos))
            self.temp_line.setPen(QPen(Qt.GlobalColor.red, 2, Qt.PenStyle.DotLine))
            self.addItem(self.temp_line)
        else:
            super().mousePressEvent(event)

    def mouseMoveEvent(self, event: QGraphicsSceneMouseEvent) -> None:  # type: ignore[override]
        """Update the bond preview line or template ghost during mouse drag."""
        if not self.window.ui_manager.is_2d_editable:
            return

        if self.mode.startswith("template"):
            self.update_template_preview(event.scenePos())

        if self.mode == "chain" and self.chain_active:
            self.update_chain_preview(event.scenePos())
            return

        if not self.mouse_moved_since_press and self.press_pos:
            if (
                event.scenePos() - self.press_pos
            ).manhattanLength() > QApplication.startDragDistance():
                self.mouse_moved_since_press = True

        if self.temp_line and not self.mode.startswith("template"):
            start_point = self.start_atom.pos() if self.start_atom else self.start_pos
            if not start_point:
                super().mouseMoveEvent(event)
                return

            current_pos = event.scenePos()
            end_point = current_pos

            target_atom = None
            if current_pos:
                snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
                target_atom = self.find_atom_near(current_pos, tol=snap_dist)

            is_valid_snap_target = target_atom is not None and (
                self.start_atom is None or target_atom is not self.start_atom
            )

            if is_valid_snap_target:
                end_point = target_atom.pos()  # type: ignore[union-attr]

            self.temp_line.setLine(QLineF(start_point, end_point))
        else:
            # Even in template mode, hover events are propagated here
            super().mouseMoveEvent(event)

    def _is_deleted_atom(self, atom: Optional[AtomItem]) -> bool:
        """Whether *atom* was removed from the molecule while still referenced."""
        return atom is not None and atom.atom_id not in self.data.atoms

    def _is_click_distance(self, start: Optional[QPointF], end: QPointF) -> bool:
        """Whether press and release are close enough on screen to be a click.

        startDragDistance() is in pixels, so the zoom has to be taken out.
        """
        if start is None:
            return False
        scale = self.views()[0].transform().m11() if self.views() else 1.0
        moved = (end - start).manhattanLength() * scale
        return moved < QApplication.startDragDistance()

    def _is_click_on_start_atom(self, end_pos: QPointF, is_click: bool) -> bool:
        """Refine *is_click* for a press that began on an atom.

        Released on the same atom it is a click however far the mouse slipped;
        released on another atom it is a drag even where, zoomed far out, the
        two are only a few pixels apart.
        """
        snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
        end_atom = self.find_atom_near(end_pos, tol=snap_dist)
        if end_atom is self.start_atom:
            return True
        if is_click and end_atom is not None and self.press_pos is not None:
            to_atom = QLineF(end_pos, end_atom.pos()).length()
            return to_atom >= QLineF(end_pos, self.press_pos).length()
        return is_click

    def mouseReleaseEvent(self, event: QGraphicsSceneMouseEvent) -> None:  # type: ignore[override]
        """Finalize atom/bond creation or selection on mouse release."""
        if not self.window.ui_manager.is_2d_editable:
            return

        if (
            self.temp_line is not None or self.chain_active
        ) and event.button() == Qt.MouseButton.RightButton:
            return  # The left button is still down: its drag goes on

        # A right-click during the drag may have deleted the atom it began on
        if self._is_deleted_atom(self.start_atom):
            self.start_atom = None
        if self._is_deleted_atom(self.chain_start_atom):
            self.chain_active = False

        end_pos = event.scenePos()
        is_click = self._is_click_distance(self.press_pos, end_pos)
        if self.start_atom is not None and self.mode != "select":
            is_click = self._is_click_on_start_atom(end_pos, is_click)

        if self.temp_line:
            if not sip_isdeleted_safe(self.temp_line):
                try:
                    scene_func = getattr(self.temp_line, "scene", None)
                    if scene_func:
                        sc = scene_func()
                        if sc and hasattr(self, "removeItem"):
                            self.removeItem(self.temp_line)
                except (RuntimeError, ValueError, TypeError, AttributeError) as e:
                    logging.debug(f"Error removing temp_line in mouseReleaseEvent: {e}")

            self.temp_line = None

        if self.mode == "chain":
            committed = False
            if self.chain_active:
                committed = self.commit_chain(end_pos)
            self.clear_chain_preview()
            self.start_atom = None
            self.start_pos = None
            self.press_pos = None
            if committed:
                self.data_changed_in_event = True
                self.update_all_items()
                self.window.edit_actions_manager.push_undo_state()
            return

        if self.mode.startswith("template") and is_click:
            if self.template_context and self.template_context.get("points"):
                context = self.template_context
                # Check if this is a user template
                if self.mode.startswith("template_user"):
                    self.add_user_template_fragment(context)
                else:
                    self.add_molecule_fragment(
                        context["points"],
                        context["bonds_info"],
                        existing_items=context.get("items", []),
                    )
                self.data_changed_in_event = True
                # Used up: the next mouse move plans the next placement
                self.template_context = {}
                # Complete event processing here to prevent selection of underlying items
                self.start_atom = None
                self.press_pos = None
                self.update_all_items()
                self.window.edit_actions_manager.push_undo_state()
                return

        released_item = self.itemAt(end_pos, self.views()[0].transform())

        # 1. Handle special modes (delete/radical/charge)
        if (self.mode == "delete") and is_click and released_item is not None:
            # Safe deletion via unified handler
            if self.delete_items({released_item}):
                self.window.edit_actions_manager.push_undo_state()
            self.press_pos = None
            return

        elif (
            (self.mode == "radical")
            and is_click
            and isinstance(released_item, AtomItem)
        ):
            atom = released_item
            atom.prepareGeometryChange()
            # Toggle radical state (0 -> 1 -> 2 -> 0)
            atom.radical = (atom.radical + 1) % 3
            if atom.atom_id in self.data.atoms:
                self.data.atoms[atom.atom_id]["radical"] = atom.radical
            atom.update_style()
            self.data_changed_in_event = True
            self.start_atom = None
            self.start_pos = None
            self.press_pos = None
            self.window.edit_actions_manager.push_undo_state()
            return
        elif (
            self.mode == "rs_label" and is_click and isinstance(released_item, AtomItem)
        ):
            changed = self.apply_rs_label(
                released_item, next_rs_label(released_item.rs_label)
            )
            self.start_atom = None
            self.start_pos = None
            self.press_pos = None
            if changed:
                self.update_all_items()
                self.window.edit_actions_manager.push_undo_state()
            return
        elif (
            (self.mode == "charge_plus" or self.mode == "charge_minus")
            and is_click
            and isinstance(released_item, AtomItem)
        ):
            atom = released_item
            atom.prepareGeometryChange()
            delta = 1 if self.mode == "charge_plus" else -1
            atom.charge += delta
            if atom.atom_id in self.data.atoms:
                self.data.atoms[atom.atom_id]["charge"] = atom.charge
            atom.update_style()
            self.data_changed_in_event = True
            self.start_atom = None
            self.start_pos = None
            self.press_pos = None
            self.window.edit_actions_manager.push_undo_state()
            return

        elif (
            self.mode.startswith("bond")
            and is_click
            and isinstance(released_item, BondItem)
        ):
            b = released_item
            if self.mode == "bond_2_5":
                try:
                    if b.order == 2:
                        current_stereo = b.stereo
                        if current_stereo not in [3, 4]:
                            new_stereo = 3  # None -> Z
                        elif current_stereo == 3:
                            new_stereo = 4  # Z -> E
                        else:  # current_stereo == 4
                            new_stereo = 0  # E -> None

                        self.update_bond_stereo(b, new_stereo)
                        self.update_all_items()  # Force redraw
                        self.window.edit_actions_manager.push_undo_state()  # Push to undo stack here
                except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                    logging.warning(
                        f"Error in E/Z stereo toggle (mouseReleaseEvent): {e}",
                        exc_info=True,
                    )
                    sb = self.window.statusBar()
                    if sb:
                        sb.showMessage(f"Error changing E/Z stereochemistry: {e}", 5000)
                    self.update_all_items()  # Redraw even on error to maintain consistency
                return  # Do not proceed further
            elif (
                (self.bond_stereo != 0 or self.bond_dative)
                and b.order == self.bond_order
                and b.stereo == self.bond_stereo
                and b.dative == self.bond_dative
            ):
                # Invert bond direction
                old_id1, old_id2 = b.atom1.atom_id, b.atom2.atom_id
                # 1. Remove old bond from data
                self.data.remove_bond(old_id1, old_id2)
                # 2. Add bond in reverse direction
                new_key, _ = self.data.add_bond(
                    old_id2,
                    old_id1,
                    self.bond_order,
                    self.bond_stereo,
                    self.bond_dative,
                )
                # 3. Swap atom references and link to new data in BondItem
                b.atom1, b.atom2 = b.atom2, b.atom1
                self.rekey_bond_item(b, new_key)
                # 4. Update visual state
                b.update_position()
            else:
                if self.bond_dative and not points_to_acceptor(
                    b.atom1.symbol, b.atom2.symbol
                ):
                    b.atom1, b.atom2 = b.atom2, b.atom1
                    b.update_position()
                # Remove existing bond once
                self.data.remove_bond(b.atom1.atom_id, b.atom2.atom_id)
                # Recreate bond in the direction recorded by BondItem (b.atom1 -> b.atom2)
                # This ensures the corrected add_bond is called and saved with proper directionality.
                new_key, _ = self.data.add_bond(
                    b.atom1.atom_id,
                    b.atom2.atom_id,
                    self.bond_order,
                    self.bond_stereo,
                    self.bond_dative,
                )
                # Update BondItem visual state and data reference
                b.prepareGeometryChange()
                b.order = self.bond_order
                b.stereo = self.bond_stereo
                b.dative = self.bond_dative
                self.rekey_bond_item(b, new_key)
                b.update()
            self.clearSelection()
            self.data_changed_in_event = True
        # 3. Create new atom/bond (Allowed in atom_* and all bond_* modes)
        elif self.start_atom and (
            self.mode.startswith("atom") or self.mode.startswith("bond")
        ):
            end_item = None
            if end_pos:
                snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
                end_item = self.find_atom_near(end_pos, tol=snap_dist)
            if end_item is None:
                candidate = self.itemAt(end_pos, self.views()[0].transform())
                if not isinstance(candidate, AtomItem):
                    end_item = candidate
            # Determine bond style to use
            # In atom modes, set bond_order/stereo to None so create_bond uses defaults (1, 0)
            # In bond_* modes, use current settings (self.bond_order/stereo)
            order_to_use = self.bond_order if self.mode.startswith("bond") else None
            stereo_to_use = self.bond_stereo if self.mode.startswith("bond") else None
            dative_to_use = self.bond_dative and self.mode.startswith("bond")
            if is_click:
                # Short click on a carbon in carbon mode grows a chain like key 1
                if (
                    self.mode == "atom_C"
                    and self.start_atom.symbol == "C"
                    and self.current_atom_symbol == "C"
                ):
                    self.grow_carbon_from_atom(self.start_atom, 1)
                    self.data_changed_in_event = True
                # Short click: Update existing atom symbol (atom mode only)
                elif (
                    self.mode.startswith("atom")
                    and self.start_atom.symbol != self.current_atom_symbol
                ):
                    self.start_atom.symbol = self.current_atom_symbol
                    self.data.atoms[self.start_atom.atom_id]["symbol"] = (
                        self.current_atom_symbol
                    )
                    self.start_atom.update_style()
                    self.data_changed_in_event = True
            else:
                # Drag: new bond or bond to existing atom
                if isinstance(end_item, AtomItem) and self.start_atom != end_item:
                    self.create_bond(
                        self.start_atom,
                        end_item,
                        bond_order=order_to_use,
                        bond_stereo=stereo_to_use,
                        bond_dative=dative_to_use,
                    )
                else:
                    new_id = self.create_atom(self.current_atom_symbol, end_pos)
                    new_item = self.atom_items[new_id]
                    self.create_bond(
                        self.start_atom,
                        new_item,
                        bond_order=order_to_use,
                        bond_stereo=stereo_to_use,
                        bond_dative=dative_to_use,
                    )
                self.data_changed_in_event = True
        # 4. Create new from empty area (allowed in atom_* and all bond_* modes)
        elif self.start_pos and (
            self.mode.startswith("atom") or self.mode.startswith("bond")
        ):
            # Determine bond type to use
            order_to_use = self.bond_order if self.mode.startswith("bond") else None
            stereo_to_use = self.bond_stereo if self.mode.startswith("bond") else None
            dative_to_use = self.bond_dative and self.mode.startswith("bond")
            if self._is_click_distance(self.start_pos, end_pos):
                self.create_atom(self.current_atom_symbol, end_pos)
                self.data_changed_in_event = True
            else:
                end_item = None
                if end_pos:
                    snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
                    end_item = self.find_atom_near(end_pos, tol=snap_dist)
                if end_item is None:
                    candidate = self.itemAt(end_pos, self.views()[0].transform())
                    if not isinstance(candidate, AtomItem):
                        end_item = candidate
                if isinstance(end_item, AtomItem):
                    start_id = self.create_atom(
                        self.current_atom_symbol, self.start_pos
                    )
                    start_item = self.atom_items[start_id]
                    self.create_bond(
                        start_item,
                        end_item,
                        bond_order=order_to_use,
                        bond_stereo=stereo_to_use,
                        bond_dative=dative_to_use,
                    )
                else:
                    start_id = self.create_atom(
                        self.current_atom_symbol, self.start_pos
                    )
                    end_id = self.create_atom(self.current_atom_symbol, end_pos)
                    self.create_bond(
                        self.atom_items[start_id],
                        self.atom_items[end_id],
                        bond_order=order_to_use,
                        bond_stereo=stereo_to_use,
                        bond_dative=dative_to_use,
                    )
                self.data_changed_in_event = True
        # 5. Other processing (Select mode, etc.)
        else:
            super().mouseReleaseEvent(event)
            if (
                self.mode == "select"
                and is_click
                and getattr(self, "was_selected_on_press", False)
            ):
                released_item = self.itemAt(end_pos, self.views()[0].transform())
                if isinstance(released_item, AtomItem):
                    released_item.setSelected(False)

        # Safely check for moved objects
        moved_atoms = []
        initial_positions = getattr(self, "initial_positions_in_event", {})
        for item, old_pos in initial_positions.items():
            try:
                # Check if object is valid, in scene, and position changed
                if item.scene() and item.pos() != old_pos:
                    moved_atoms.append(item)
            except RuntimeError:
                # Skip if object is deleted
                continue
        if moved_atoms:
            self.data_changed_in_event = True
            bonds_to_update = set()
            for atom in moved_atoms:
                try:
                    self.data.set_atom_pos(atom.atom_id, atom.pos())
                    bonds_to_update.update(atom.bonds)
                except RuntimeError:
                    # Skip if object is deleted
                    continue
            for bond in bonds_to_update:
                bond.update_position()
            # Update measurement label positions after atom move
            self.window.edit_3d_manager.update_2d_measurement_labels()
            if self.views():
                self.views()[0].viewport().update()

        if self.data_changed_in_event:
            self.update_all_items()
            self.window.edit_actions_manager.push_undo_state()

        self.start_atom = None
        self.start_pos = None
        self.press_pos = None
        self.temp_line = None
        # Clear template context but NOT the template data itself to allow multiple placements
        self.template_context = {}

    def mouseDoubleClickEvent(self, event: QGraphicsSceneMouseEvent) -> None:  # type: ignore[override]
        """Handle double click events."""
        item = self.itemAt(event.scenePos(), self.views()[0].transform())
        is_draw_click = (
            event.button() == Qt.MouseButton.LeftButton
            and not event.modifiers() & Qt.KeyboardModifier.ShiftModifier
        )

        if (
            self.mode in ["charge_plus", "charge_minus", "radical", "rs_label"]
            and event.button() == Qt.MouseButton.RightButton
        ):
            # Clears the value like the first right-click did
            self.mousePressEvent(event)
            return
        if self.mode == "rs_label" and is_draw_click and isinstance(item, AtomItem):
            # The second click of a double-click advances the cycle once more.
            if self.apply_rs_label(item, next_rs_label(item.rs_label)):
                self.update_all_items()
                self.window.edit_actions_manager.push_undo_state()
            event.accept()
            return
        if (
            self.mode in ["charge_plus", "charge_minus", "radical"]
            and is_draw_click
            and isinstance(item, AtomItem)
        ):
            if self.mode == "radical":
                item.prepareGeometryChange()
                item.radical = (item.radical + 1) % 3
                self.data.atoms[item.atom_id]["radical"] = item.radical
                item.update_style()
            else:
                item.prepareGeometryChange()
                delta = 1 if self.mode == "charge_plus" else -1
                item.charge += delta
                self.data.atoms[item.atom_id]["charge"] = item.charge
                item.update_style()

            self.update_all_items()
            self.window.edit_actions_manager.push_undo_state()

            event.accept()
            return

        # Select-mode: double-click should select the clicked atom/bond and
        # only the atoms/bonds connected to it (the connected component).
        if self.mode == "select" and isinstance(item, (AtomItem, BondItem)):
            try:
                start_atoms = set()
                if isinstance(item, AtomItem):
                    start_atoms.add(item)
                else:
                    # BondItem: start from both ends if available
                    a1 = getattr(item, "atom1", None)
                    a2 = getattr(item, "atom2", None)
                    if a1 is not None:
                        start_atoms.add(a1)
                    if a2 is not None:
                        start_atoms.add(a2)

                # BFS/DFS over atoms via bond references (defensive checks)
                atoms_to_visit = list(start_atoms)
                connected_atoms = set()
                connected_bonds = set()

                while atoms_to_visit:
                    a = atoms_to_visit.pop()
                    if a is None or sip_isdeleted_safe(a):
                        continue
                    if a in connected_atoms:
                        continue
                    connected_atoms.add(a)
                    # iterate bonds attached to atom
                    atom_bonds = getattr(a, "bonds", [])
                    if atom_bonds:
                        for b in atom_bonds:
                            if b is None or sip_isdeleted_safe(b):
                                continue
                            connected_bonds.add(b)
                            # find the other atom at the bond
                            other = None
                            try:
                                b_atom1 = getattr(b, "atom1", None)
                                b_atom2 = getattr(b, "atom2", None)
                                if b_atom1 is a:
                                    other = b_atom2
                                else:
                                    other = b_atom1
                            except (
                                AttributeError,
                                RuntimeError,
                                ValueError,
                                TypeError,
                            ):
                                other = None
                            if (
                                other is not None
                                and not sip_isdeleted_safe(other)
                                and other not in connected_atoms
                            ):
                                atoms_to_visit.append(other)

                # Apply selection: clear previous and select only these
                self.clearSelection()

                for a in connected_atoms:
                    if not sip_isdeleted_safe(a) and hasattr(a, "setSelected"):
                        try:
                            a.setSelected(True)
                        except (
                            RuntimeError,
                            ValueError,
                            TypeError,
                            AttributeError,
                        ) as e:
                            logging.debug(f"Failed to select atom {a}: {e}")

                for b in connected_bonds:
                    if not sip_isdeleted_safe(b) and hasattr(b, "setSelected"):
                        try:
                            b.setSelected(True)
                        except (
                            RuntimeError,
                            ValueError,
                            TypeError,
                            AttributeError,
                        ) as e:
                            logging.debug(f"Failed to select bond {b}: {e}")
                event.accept()
                return
            except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                # On any unexpected error, fall back to default handling
                logging.warning(f"Error in connected component selection: {e}")

        elif self.mode in ["bond_2_5"]:
            event.accept()
            return
        elif is_draw_click and self.mode.startswith(
            ("atom", "bond", "template", "chain")
        ):
            # Count the second click of a double-click as another single click;
            # right (delete) and middle/Shift (pan) double-clicks are left alone
            self.mousePressEvent(event)
            return

        super().mouseDoubleClickEvent(event)

    def purge_deleted_items(self) -> None:
        """Purge and release any held deleted-wrapper references during shutdown."""
        if not getattr(self, "_deleted_items", None):
            return

        for obj in list(self._deleted_items):
            if not sip_isdeleted_safe(obj):
                try:
                    obj.hide()
                    if hasattr(obj, "bonds") and obj.bonds is not None:
                        obj.bonds.clear()
                except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                    logging.debug(f"Error purging item {obj} in MoleculeScene: {e}")

        try:
            self._deleted_items.clear()
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(f"Error clearing _deleted_items list: {e}")
            self._deleted_items = []

    def leaveEvent(self, event: QEvent) -> None:
        """Hide the template preview when the cursor leaves the scene."""
        self.template_preview.hide()

    def refresh_mode_state(self) -> None:
        """Immediately update scene state and previews based on the current mouse position."""
        import PySide6.QtGui

        global_pos = PySide6.QtGui.QCursor.pos()

        # Find the active view for this scene
        for view in self.views():
            if view.isVisible():
                # Map global cursor position to scene coordinates (via viewport)
                local_pos = view.viewport().mapFromGlobal(global_pos)
                scene_pos = view.mapToScene(local_pos)

                # If the mouse is within the viewport, trigger the preview update
                if view.viewport().rect().contains(local_pos):
                    if hasattr(
                        self, "update_template_preview"
                    ) and self.mode.startswith("template"):
                        self.update_template_preview(scene_pos)
                    return

    def set_hovered_item(self, item: Optional[QGraphicsItem]) -> None:
        """Record currently hovered item"""
        self.hovered_item = item

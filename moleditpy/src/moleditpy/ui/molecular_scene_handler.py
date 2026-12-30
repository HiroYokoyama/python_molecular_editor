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
import math
import logging
from typing import Any, Dict, List, Optional, Tuple, Union

from PySide6.QtCore import Qt, QPointF, QLineF, QRectF
from PySide6.QtGui import QCursor
from PySide6.QtWidgets import QGraphicsItem, QGraphicsLineItem, QApplication
from rdkit import Chem

from .atom_item import AtomItem
from .bond_item import BondItem
from .template_preview_item import TemplatePreviewItem

from ..utils.sip_isdeleted_safe import sip_isdeleted_safe

from ..core.dative_bond import is_dative, points_to_acceptor
from ..core.mol_geometry import is_problematic_valence
from ..core.molecular_data import RS_LABELS, MolecularData
from ..core.stereo_check import align_wedges_to_label, can_be_ez, drawn_chirality
from ..core.stereo_edit import (
    kept_stereo,
    renewed_labels,
    snapshot,
    wedges_for_handedness,
)
from ..utils.constants import DEFAULT_BOND_LENGTH, SUM_TOLERANCE, VALID_ELEMENT_SYMBOLS


class TemplateMixin:
    """
    Mixin class that handles all template and fragment insertion logic for MoleculeScene.
    Because this is a Mixin, `self` refers directly to the MoleculeScene instance.
    """

    # Provided by the composed MoleculeScene at runtime
    atom_items: Any
    create_atom: Any
    create_bond: Any
    data: Any
    find_atom_near: Any
    find_bond_between: Any
    get_setting: Any
    items: Any
    mode: Any
    removeItem: Any
    views: Any
    set_atom_rs_label: Any
    apply_renewed_labels: Any

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        """Initialize template placement mixin."""
        self.template_context: Dict[str, Any] = {}
        self.template_preview: Any = None
        self.template_preview_points: List[Any] = []
        super().__init__(*args, **kwargs)

    def clear_template_preview(self) -> None:
        """Remove all ghost lines for template preview."""
        for item in list(self.items()):
            if isinstance(item, QGraphicsLineItem) and getattr(
                item, "_is_template_preview", False
            ):
                if sip_isdeleted_safe(item):
                    continue
                sc = getattr(item, "scene", lambda: None)()
                if sc is None:
                    continue
                try:
                    self.removeItem(item)
                except (RuntimeError, ValueError, TypeError) as e:
                    # Best-effort: ignore removal errors during teardown if underlying C++ object is already gone
                    logging.debug(f"Could not remove template preview item: {e}")
        self.template_context = {}
        self.template_preview.hide()

    def _calculate_6ring_rotation(
        self,
        num_points: int,
        bonds_info: List[Tuple[int, int, int]],
        atom_items: List[Optional[AtomItem]],
    ) -> int:
        """
        Calculate the best rotation for a 6-ring template (like benzene)
        to match existing bond orders and ensure chemical safety.
        """
        existing_orders = {}
        for k, (i_idx, j_idx, _) in enumerate(bonds_info):
            if i_idx < len(atom_items) and j_idx < len(atom_items):
                a, b = atom_items[i_idx], atom_items[j_idx]
                if a and b:
                    eb = self.find_bond_between(a, b)
                    if eb:
                        existing_orders[k] = getattr(eb, "order", 1)

        if not existing_orders:
            return 0

        orig_orders = [o for (_, _, o) in bonds_info]
        best_rot = 0
        max_score = -999

        # Case A: Fused (>= 2 edges)
        if len(existing_orders) >= 2:
            for rot in range(num_points):
                match_double_count = 0
                match_bonus = 0
                mismatch_penalty = 0
                safe_connection_score = 0

                # Identify template-side indices corresponding to fusing k
                used_template_indices = {
                    (k + rot) % num_points for k in existing_orders
                }

                for t_idx in used_template_indices:
                    # Neighbor indices in the template
                    adj_l = (t_idx - 1) % num_points
                    adj_r = (t_idx + 1) % num_points

                    # Connection safety: Unused template neighbors that are single bonds
                    if adj_l not in used_template_indices and orig_orders[adj_l] == 1:
                        safe_connection_score += 5000
                    if adj_r not in used_template_indices and orig_orders[adj_r] == 1:
                        safe_connection_score += 5000

                for k, exist_order in existing_orders.items():
                    template_ord = orig_orders[(k + rot) % num_points]
                    if template_ord == exist_order:
                        match_bonus += 100
                        if exist_order == 2:
                            match_double_count += 1
                    else:
                        mismatch_penalty += 50

                current_score = (
                    safe_connection_score
                    + (match_double_count * 1000)
                    + match_bonus
                    - mismatch_penalty
                )
                if current_score > max_score:
                    max_score = current_score
                    best_rot = rot

        # Case B: 1-edge fuse
        elif len(existing_orders) == 1:
            k_fuse = next(iter(existing_orders.keys()))
            exist_order = existing_orders[k_fuse]
            for rot in range(num_points):
                current_score = 0
                template_ord = orig_orders[(k_fuse + rot) % num_points]

                # Leg order matching (prefer alternating or double-double for conjugation)
                if (
                    (exist_order == 1 and template_ord == 2)
                    or (exist_order == 2 and template_ord == 1)
                    or (exist_order == 2 and template_ord == 2)
                ):
                    current_score += 100

                # Check adjacent template edges for alternating arrangement
                m_adj1 = (k_fuse - 1 + rot) % num_points
                m_adj2 = (k_fuse + 1 + rot) % num_points
                if exist_order == 1:
                    if orig_orders[m_adj1] == 2:
                        current_score += 50
                    if orig_orders[m_adj2] == 2:
                        current_score += 50
                elif exist_order == 2:
                    if orig_orders[m_adj1] == 1:
                        current_score += 50
                    if orig_orders[m_adj2] == 1:
                        current_score += 50

                if current_score > max_score:
                    max_score = current_score
                    best_rot = rot

        return best_rot

    def _should_overwrite_benzene_bond(self, exist_b: BondItem) -> bool:
        """
        Enforce policy for benzene template insertion.
        Overwrite existing single bonds only if they can participate in the template's aromatic system
        without violating valence (no other double bonds on the atoms).
        """
        if exist_b.order != 1 or exist_b.dative:
            return False

        atom1, atom2 = exist_b.atom1, exist_b.atom2

        # Atoms at both ends must not have other double bonds
        atom1_has_other_double = any(
            b.order == 2 for b in atom1.bonds if b is not exist_b
        )
        atom2_has_other_double = any(
            b.order == 2 for b in atom2.bonds if b is not exist_b
        )

        return not atom1_has_other_double and not atom2_has_other_double

    @staticmethod
    def _bond_load(atom: Optional[AtomItem]) -> float:
        """Total bond order already attached to *atom*."""
        if atom is None:
            return 0.0
        return sum(b.order for b in atom.bonds if not b.dative)

    def _plan_template_bonds(
        self,
        bonds: List[Tuple[int, int, int]],
        vertex_atoms: List[Optional[AtomItem]],
    ) -> Tuple[List[Tuple[int, int, int]], List[Tuple[int, int]]]:
        """Decide the order every template bond ends up with once placed.

        Two things constrain the template's own alternation:

        * a bond that already exists is kept, unless the benzene policy allows
          re-ordering it *and* both atoms have room for the extra order;
        * a Kekule ring always carries a double next to its fused bond, so
          fusing onto a single bond whose atoms each already hold a double --
          every peripheral single bond of naphthalene -- would hand one of them
          a fifth bond. Those bonds are lowered instead, which leaves the new
          carbons as methylene: a real molecule rather than a hypervalent one.

        Existing bonds are settled first so that an allowed upgrade is in the
        atom's load before the new bonds hanging off it are fitted, and loads
        are carried across the ring so several new bonds on one atom count
        together.

        Returns the planned orders and the vertex pairs the editor already
        draws unchanged -- the ghost skips those, since painting a second copy
        over a real double bond reads as a triple.
        """
        is_benzene_template = len(bonds) == 6 and any(o == 2 for _, _, o in bonds)
        loads = {i: self._bond_load(atom) for i, atom in enumerate(vertex_atoms)}

        def vertex(index: int) -> Optional[AtomItem]:
            """Return the corresponding AtomItem from vertex_atoms if within range."""
            return vertex_atoms[index] if index < len(vertex_atoms) else None

        def fits(index: int, extra: float) -> bool:
            """Check if adding extra bond order to vertex atom complies with valence limits."""
            atom = vertex(index)
            if atom is None or extra <= 0:
                return True
            return not is_problematic_valence(
                getattr(atom, "symbol", "C"),
                loads.get(index, 0.0) + extra,
                int(getattr(atom, "charge", 0) or 0),
            )

        planned: Dict[int, int] = {}
        unchanged: List[Tuple[int, int]] = []

        # Every new bond needs at least a single, so an upgrade has to leave
        # room for the ones still to come as well as for itself
        incoming: Dict[int, int] = {}
        for i, j, _order in bonds:
            atom_i, atom_j = vertex(i), vertex(j)
            if atom_i and atom_j and self.find_bond_between(atom_i, atom_j):
                continue
            incoming[i] = incoming.get(i, 0) + 1
            incoming[j] = incoming.get(j, 0) + 1

        # Pass 1 -- bonds that are already drawn
        for position, (i, j, order) in enumerate(bonds):
            atom_i, atom_j = vertex(i), vertex(j)
            exist_b = (
                self.find_bond_between(atom_i, atom_j) if atom_i and atom_j else None
            )
            if exist_b is None:
                continue
            current = int(getattr(exist_b, "order", order))
            extra = order - current
            if (
                is_benzene_template
                and self._should_overwrite_benzene_bond(exist_b)
                and fits(i, extra + incoming.get(i, 0))
                and fits(j, extra + incoming.get(j, 0))
            ):
                loads[i] = loads.get(i, 0.0) + extra
                loads[j] = loads.get(j, 0.0) + extra
                planned[position] = order
            else:
                planned[position] = current
                unchanged.append((i, j))

        # Pass 2 -- bonds the placement will create
        for position, (i, j, order) in enumerate(bonds):
            if position in planned:
                continue
            # Keep a single's worth of room for the new bonds still to come
            incoming[i] -= 1
            incoming[j] -= 1
            while order > 1 and not (
                fits(i, order + incoming[i]) and fits(j, order + incoming[j])
            ):
                order -= 1
            loads[i] = loads.get(i, 0.0) + order
            loads[j] = loads.get(j, 0.0) + order
            planned[position] = order

        return (
            [(i, j, planned[position]) for position, (i, j, _) in enumerate(bonds)],
            unchanged,
        )

    def add_molecule_fragment(
        self,
        points: List[Union[QPointF, Tuple[float, float]]],
        bonds_info: List[Tuple[int, int, int]],
        existing_items: Optional[List[AtomItem]] = None,
        symbol: str = "C",
    ) -> List[Optional[AtomItem]]:
        """Add a molecular fragment (e.g., benzene template) to the scene.

        - Enforce policy of not changing existing bond orders.
        - Benzene template rotation is decided based on fused bond orders
          so that exactly two new double bonds are created.
        """

        num_points = len(points)
        atom_items: List[Optional[AtomItem]] = [None] * num_points

        def coords(p: Any) -> Any:
            """Extract coordinates from atom item or position."""
            if hasattr(p, "x") and hasattr(p, "y"):
                return (p.x(), p.y())
            try:
                return (p[0], p[1])
            except (AttributeError, RuntimeError, ValueError, TypeError) as exc:
                raise ValueError("point has no x/y") from exc

        def dist_pts(a: Any, b: Any) -> Any:
            """Compute Euclidean distance between two 2D points."""
            ax, ay = coords(a)
            bx, by = coords(b)
            return math.hypot(ax - bx, ay - by)

        # --- 1) Map already clicked existing_items to template vertices ---
        alt_pressed = bool(
            QApplication.keyboardModifiers() & Qt.KeyboardModifier.AltModifier
        )
        existing_items = existing_items or []
        used_indices = set()
        ref_lengths = [
            dist_pts(points[i], points[j])
            for i, j, _ in bonds_info
            if i < num_points and j < num_points
        ]
        avg_len = (sum(ref_lengths) / len(ref_lengths)) if ref_lengths else 20.0
        click_map_threshold = max(0.5 * avg_len, 8.0)

        for ex_item in existing_items:
            try:
                ex_pos = ex_item.pos()
                best_idx, best_d = -1, float("inf")
                for i, p in enumerate(points):
                    if i in used_indices:
                        continue
                    d = dist_pts(p, ex_pos)
                    if best_d is None or d < best_d:
                        best_d, best_idx = d, i
                if best_idx != -1 and best_d <= max(click_map_threshold, 1.5 * avg_len):
                    atom_items[best_idx] = ex_item
                    used_indices.add(best_idx)
            except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                logging.debug(
                    f"Suppressed exception: {e}"
                )  # Suppress point distance mapping errors during fragment addition

        # --- 2) Enumerate existing atoms in the scene from self.data.atoms and map them ---
        mapped_atoms = {it for it in atom_items if it is not None}
        if (
            hasattr(self, "data")
            and hasattr(self.data, "atoms")
            and self.data.atoms is not None
            and self.get_setting("template_fusing_enabled_2d", True)
            and not alt_pressed
        ):
            map_threshold = self.get_setting("template_fusing_distance_2d", 5.0)
            for i, p in enumerate(points):
                if atom_items[i] is not None:
                    continue

                nearby = None
                best_d = float("inf")

                for a_item in self.atom_items.values():
                    if a_item in mapped_atoms:
                        continue
                    try:
                        d = dist_pts(p, a_item.pos())
                    except (AttributeError, RuntimeError, ValueError, TypeError):
                        continue
                    if d < best_d:
                        best_d, nearby = d, a_item

                if nearby and best_d <= map_threshold:
                    atom_items[i] = nearby
                    mapped_atoms.add(nearby)

        # --- 3) Create missing vertices ---
        for i, p in enumerate(points):
            if atom_items[i] is None:
                atom_id = self.create_atom(symbol, p)
                atom_items[i] = self.atom_items[atom_id]

        # --- 4) Determine bond array for the template (benzene rotation alignment processing) ---
        template_bonds_to_use = list(bonds_info)
        is_6ring = num_points == 6 and len(bonds_info) == 6
        template_has_double = any(o == 2 for (_, _, o) in bonds_info)

        if is_6ring and template_has_double:
            best_rot = self._calculate_6ring_rotation(
                num_points, bonds_info, atom_items
            )

            # Reflect final rotation
            orig_orders = [o for (_, _, o) in bonds_info]
            new_tb = []
            for m in range(num_points):
                i_idx, j_idx, _ = bonds_info[m]
                new_order = orig_orders[(m + best_rot) % num_points]
                new_tb.append((i_idx, j_idx, new_order))
            template_bonds_to_use = new_tb

        # Atoms exist but carry no template bonds yet, so their loads are the
        # ones the fusion has to fit into.
        template_bonds_to_use, _unchanged = self._plan_template_bonds(
            list(template_bonds_to_use), atom_items
        )

        # --- 5) Bond Creation/Update ---
        for id1_idx, id2_idx, order in template_bonds_to_use:
            if id1_idx < len(atom_items) and id2_idx < len(atom_items):
                a_item, b_item = atom_items[id1_idx], atom_items[id2_idx]
                if not a_item or not b_item or a_item is b_item:
                    continue

                id1, id2 = a_item.atom_id, b_item.atom_id
                if id1 > id2:
                    id1, id2 = id2, id1

                exist_b = self.find_bond_between(a_item, b_item)

                if exist_b:
                    # _plan_template_bonds already applied the keep-or-overwrite
                    # policy, so an unchanged order means keep this bond
                    if order == exist_b.order:
                        continue
                    key = (id1, id2) if (id1, id2) in self.data.bonds else (id2, id1)
                    self.data.bonds[key].update(order=order, stereo=0)
                    exist_b.order = order
                    exist_b.stereo = 0
                    exist_b.update()
                else:
                    # Create new bond
                    self.create_bond(a_item, b_item, bond_order=order, bond_stereo=0)

        # --- 6) Redraw ---
        for at in atom_items:
            try:
                if at:
                    at.update_style()
            except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                logging.debug(
                    f"Suppressed exception: {e}"
                )  # Suppress style update errors during fragment addition

        return atom_items

    def update_template_preview(
        self, pos: QPointF, alt_pressed: Optional[bool] = None
    ) -> None:
        """Update the ghost template overlay at the given scene position."""
        mode_parts = self.mode.split("_")

        # Check if this is a user template
        if len(mode_parts) >= 3 and mode_parts[1] == "user":
            self.update_user_template_preview(pos, alt_pressed=alt_pressed)
            return

        is_aromatic = False
        if mode_parts[1] == "benzene":
            n = 6
            is_aromatic = True
        else:
            try:
                n = int(mode_parts[1])
            except ValueError:
                return

        if alt_pressed is None:
            alt_pressed = bool(
                QApplication.keyboardModifiers() & Qt.KeyboardModifier.AltModifier
            )
        item = None
        if pos:
            snap_dist = self.get_setting("template_snapping_distance_2d", 14.0)
            item = self.find_atom_near(pos, tol=snap_dist)
        if item is None:
            items_under = self.items(pos)  # top-most first
            for it in items_under:
                if isinstance(it, (AtomItem, BondItem)):
                    item = it
                    break

        points, bonds_info = [], []
        bond_len = DEFAULT_BOND_LENGTH
        self.template_context = {}

        if isinstance(item, AtomItem):
            p0 = item.pos()
            continuous_angle = math.atan2(pos.y() - p0.y(), pos.x() - p0.x())
            snap_angle_rad = math.radians(15)
            snapped_angle = round(continuous_angle / snap_angle_rad) * snap_angle_rad
            p1 = p0 + QPointF(
                bond_len * math.cos(snapped_angle),
                bond_len * math.sin(snapped_angle),
            )
            points = self._calculate_polygon_from_edge(p0, p1, n)
            self.template_context["items"] = [item]

        elif isinstance(item, BondItem):
            # Snap to bond
            p0, p1 = item.atom1.pos(), item.atom2.pos()
            points = self._calculate_polygon_from_edge(
                p0, p1, n, cursor_pos=pos, use_existing_length=True
            )
            self.template_context["items"] = [item.atom1, item.atom2]

        else:
            angle_step = 2 * math.pi / n
            start_angle = -math.pi / 2 if n % 2 != 0 else -math.pi / 2 - angle_step / 2
            circumradius = bond_len / (2 * math.sin(math.pi / n))
            points = [
                pos
                + QPointF(
                    circumradius * math.cos(start_angle + i * angle_step),
                    circumradius * math.sin(start_angle + i * angle_step),
                )
                for i in range(n)
            ]

        if points:
            if is_aromatic:
                bonds_info = [
                    (i, (i + 1) % n, 2 if i % 2 == 0 else 1) for i in range(n)
                ]
            else:
                bonds_info = [(i, (i + 1) % n, 1) for i in range(n)]

            self.template_context["points"] = points
            self.template_context["bonds_info"] = bonds_info

            # Snap individual preview vertices to nearby atoms to reflect template fusing visually
            vertex_atoms: List[Optional[AtomItem]] = [None] * len(points)
            if self.get_setting("template_fusing_enabled_2d", True) and not alt_pressed:
                fuse_dist = self.get_setting("template_fusing_distance_2d", 5.0)
                mapped_atoms = set(self.template_context.get("items", []))
                used_indices = set()
                click_map_threshold = max(0.5 * bond_len, 8.0)

                # Map already clicked existing items first
                for ex_item in self.template_context.get("items", []):
                    try:
                        ex_pos = ex_item.pos()
                        best_idx, best_d = -1, float("inf")
                        for i, p in enumerate(points):
                            if i in used_indices:
                                continue
                            d = math.hypot(p.x() - ex_pos.x(), p.y() - ex_pos.y())
                            if d < best_d:
                                best_d, best_idx = d, i
                        if best_idx != -1 and best_d <= click_map_threshold:
                            points[best_idx] = ex_pos
                            used_indices.add(best_idx)
                            vertex_atoms[best_idx] = ex_item
                    except (AttributeError, TypeError, IndexError):
                        # Safe defensive fallback catching AttributeError, TypeError, IndexError
                        logging.debug("Suppressed non-critical error", exc_info=True)

                # Map unmapped points to other unmapped nearby atoms in the scene
                if (
                    hasattr(self, "data")
                    and hasattr(self.data, "atoms")
                    and self.data.atoms is not None
                ):
                    for i, p in enumerate(points):
                        if i in used_indices:
                            continue
                        nearby = None
                        best_d = float("inf")
                        for a_item in self.atom_items.values():
                            if a_item in mapped_atoms:
                                continue
                            try:
                                d = math.hypot(
                                    p.x() - a_item.pos().x(), p.y() - a_item.pos().y()
                                )
                            except (AttributeError, RuntimeError, TypeError):
                                continue
                            if d < best_d:
                                best_d, nearby = d, a_item
                        if nearby and best_d <= fuse_dist:
                            points[i] = nearby.pos()
                            mapped_atoms.add(nearby)
                            vertex_atoms[i] = nearby

            # add_molecule_fragment rotates a fused aromatic ring to match the
            # bonds already there; the preview shows the same alternation. It
            # rotates the placement copy itself, so template_context keeps the
            # unrotated orders.
            preview_bonds = bonds_info
            if is_aromatic and n == 6:
                rotation = self._calculate_6ring_rotation(n, bonds_info, vertex_atoms)
                orders = [order for (_, _, order) in bonds_info]
                preview_bonds = [
                    (i, j, orders[(m + rotation) % n])
                    for m, (i, j, _) in enumerate(bonds_info)
                ]

            preview_bonds, editor_drawn = self._plan_template_bonds(
                preview_bonds, vertex_atoms
            )
            self.template_preview.set_geometry(
                points, is_aromatic, preview_bonds, editor_drawn
            )

            self.template_preview.show()
            if self.views():
                self.views()[0].viewport().update()
        else:
            self.template_preview.hide()
            if self.views():
                self.views()[0].viewport().update()

    def _calculate_polygon_from_edge(
        self,
        p0: QPointF,
        p1: QPointF,
        n: int,
        cursor_pos: Optional[QPointF] = None,
        use_existing_length: bool = False,
    ) -> List[QPointF]:
        """Compute regular polygon vertices extending from a reference bond edge."""
        if n < 3:
            return []
        v_edge = p1 - p0
        edge_length = math.sqrt(v_edge.x() ** 2 + v_edge.y() ** 2)
        if edge_length == 0:
            return []

        target_length = edge_length if use_existing_length else DEFAULT_BOND_LENGTH

        scale = target_length / edge_length
        v_edge = QPointF(v_edge.x() * scale, v_edge.y() * scale)

        if not use_existing_length:
            p1 = p0 + v_edge

        points = [p0, p1]

        interior_angle = (n - 2) * math.pi / n
        rotation_angle = math.pi - interior_angle

        if cursor_pos:
            # Note: v_edge is normalized, direction is same
            v_cursor = cursor_pos - p0
            cross_product_z = (p1 - p0).x() * v_cursor.y() - (
                p1 - p0
            ).y() * v_cursor.x()
            if cross_product_z < 0:
                rotation_angle = -rotation_angle

        cos_a, sin_a = math.cos(rotation_angle), math.sin(rotation_angle)

        current_p, current_v = p1, v_edge
        for _ in range(n - 2):
            new_vx = current_v.x() * cos_a - current_v.y() * sin_a
            new_vy = current_v.x() * sin_a + current_v.y() * cos_a
            current_v = QPointF(new_vx, new_vy)
            current_p = current_p + current_v
            points.append(current_p)
        return points

    def _apply_template_atom_to_existing(
        self, atom_item: Any, atom_data: Dict[str, Any]
    ) -> None:
        """Overwrite an existing atom with a user template atom's element/charge/radical."""
        symbol = atom_data.get("symbol", "C")
        # A hand-written template may carry nulls here
        charge = int(atom_data.get("charge") or 0)
        radical = int(atom_data.get("radical") or 0)

        if (
            atom_item.symbol == symbol
            and atom_item.charge == charge
            and atom_item.radical == radical
            and atom_item.rs_label == atom_data.get("rs")
        ):
            return

        try:
            atom_item.prepareGeometryChange()
            atom_item.symbol = symbol
            atom_item.charge = charge
            atom_item.radical = radical
            self.set_atom_rs_label(atom_item, atom_data.get("rs"))

            record = self.data.atoms.get(atom_item.atom_id)
            if record is not None:
                record["symbol"] = symbol
                record["charge"] = charge
                record["radical"] = radical

            # A bonded carbon is drawn as a bare vertex; the new element needs a label
            atom_item.update_style()
            for bond in atom_item.bonds:
                bond.update()
                other = bond.atom1 if bond.atom2 is atom_item else bond.atom2
                if other is not None:
                    other.update_style()
        except (AttributeError, RuntimeError, KeyError, TypeError) as e:
            logging.warning(f"Error applying template atom to existing atom: {e}")

    def add_user_template_fragment(self, context: Dict[str, Any]) -> None:
        """Place user template fragment"""
        points = context.get("points", [])
        bonds_info = context.get("bonds_info", [])
        atoms_data = context.get("atoms_data", [])
        attachment_atom = context.get("attachment_atom")

        if not points or not atoms_data:
            return

        # The template's own bonds, to read its labels without what it joins
        own_bonds: Dict[Tuple[int, int], Dict[str, Any]] = {}

        # Create atoms
        atom_id_map = {}  # template id -> scene atom id

        for i, (pos, atom_data) in enumerate(zip(points, atoms_data)):
            # Reuse the clicked atom for the template's first atom, overwriting its element
            if i == 0 and attachment_atom:
                atom_id_map[atom_data["id"]] = attachment_atom.atom_id
                self._apply_template_atom_to_existing(attachment_atom, atom_data)
                continue

            symbol = atom_data.get("symbol", "C")
            charge = atom_data.get("charge", 0)
            radical = atom_data.get("radical", 0)

            atom_id = self.create_atom(symbol, pos, charge, radical)
            self.set_atom_rs_label(self.atom_items[atom_id], atom_data.get("rs"))
            atom_id_map[atom_data["id"]] = atom_id

        # Create bonds (bonds_info is always id-based)
        # Create index-to-id conversion table first
        index_to_id = [atom_data.get("id", i) for i, atom_data in enumerate(atoms_data)]
        for bond_info in bonds_info:
            if isinstance(bond_info, (list, tuple)) and len(bond_info) >= 2:
                # Convert 1st/2nd elements of bonds_info to id if they are indices
                atom1_idx = bond_info[0]
                atom2_idx = bond_info[1]
                order = bond_info[2] if len(bond_info) > 2 else 1
                stereo = bond_info[3] if len(bond_info) > 3 else 0
                dative = bool(bond_info[4]) if len(bond_info) > 4 else False

                # Index-to-id conversion (leave as-is if already id)
                if isinstance(atom1_idx, int) and atom1_idx < len(index_to_id):
                    template_atom1_id = index_to_id[atom1_idx]
                else:
                    template_atom1_id = atom1_idx
                if isinstance(atom2_idx, int) and atom2_idx < len(index_to_id):
                    template_atom2_id = index_to_id[atom2_idx]
                else:
                    template_atom2_id = atom2_idx

                atom1_id = atom_id_map.get(template_atom1_id)
                atom2_id = atom_id_map.get(template_atom2_id)

                if atom1_id is not None and atom2_id is not None:
                    own_bonds[(atom1_id, atom2_id)] = {
                        "order": order,
                        "stereo": stereo,
                        "dative": dative,
                    }
                    # Skip if bond already exists
                    existing_bond = None
                    if (atom1_id, atom2_id) in self.data.bonds:
                        existing_bond = (atom1_id, atom2_id)
                    elif (atom2_id, atom1_id) in self.data.bonds:
                        existing_bond = (atom2_id, atom1_id)

                    if not existing_bond:
                        # Use the centralized create_bond method
                        atom1_item = self.atom_items.get(atom1_id)
                        atom2_item = self.atom_items.get(atom2_id)
                        if atom1_item and atom2_item:
                            self.create_bond(
                                atom1_item,
                                atom2_item,
                                bond_order=order,
                                bond_stereo=stereo,
                                bond_dative=dative,
                            )

        own_atoms = {i: self.data.atoms[i] for i in atom_id_map.values()}
        self.apply_renewed_labels(
            renewed_labels([(own_atoms, own_bonds)], self.data.atoms, self.data.bonds)
        )

        # Update atom visuals
        for atom_id in atom_id_map.values():
            item = self.atom_items.get(atom_id)
            if item:
                item.update_style()

    def update_user_template_preview(
        self, pos: QPointF, alt_pressed: Optional[bool] = None
    ) -> None:
        """Update user template preview"""
        # Robust preview: avoid self.data.atoms for preview-only atoms
        if not hasattr(self, "user_template_data") or not self.user_template_data:
            return

        template_data = self.user_template_data
        atoms = template_data.get("atoms", [])
        bonds = template_data.get("bonds", [])

        if not atoms:
            return

        # Find attachment point (first atom or clicked item)
        attachment_atom = None
        if pos:
            snap_dist = self.get_setting("template_snapping_distance_2d", 14.0)
            attachment_atom = self.find_atom_near(pos, tol=snap_dist)
        if attachment_atom is None:
            items_under = self.items(pos)
            for item in items_under:
                if isinstance(item, AtomItem):
                    attachment_atom = item
                    break

        # Calculate template positions
        points = []
        # Find template bounds for centering
        center_x = 0.0
        center_y = 0.0
        if atoms:
            min_x = min(atom["x"] for atom in atoms)
            max_x = max(atom["x"] for atom in atoms)
            min_y = min(atom["y"] for atom in atoms)
            max_y = max(atom["y"] for atom in atoms)
            center_x = (min_x + max_x) / 2
            center_y = (min_y + max_y) / 2
        # Position template
        if attachment_atom:
            # Attach to existing atom
            attach_pos = attachment_atom.pos()
            offset_x = attach_pos.x() - atoms[0]["x"]
            offset_y = attach_pos.y() - atoms[0]["y"]
        else:
            # Center at cursor position
            offset_x = pos.x() - center_x
            offset_y = pos.y() - center_y
        # Calculate atom positions
        for atom in atoms:
            new_pos = QPointF(atom["x"] + offset_x, atom["y"] + offset_y)
            points.append(new_pos)
        # Create atom ID to index mapping (for preview only)
        atom_id_to_index = {}
        for i, atom in enumerate(atoms):
            atom_id = atom.get("id", i)
            atom_id_to_index[atom_id] = i
        # Generate bonds_info from template bonds
        bonds_info = []
        for bond in bonds:
            atom1_idx = atom_id_to_index.get(bond["atom1"])
            atom2_idx = atom_id_to_index.get(bond["atom2"])
            if atom1_idx is not None and atom2_idx is not None:
                order = bond.get("order", 1)
                stereo = bond.get("stereo", 0)
                bonds_info.append(
                    (atom1_idx, atom2_idx, order, stereo, is_dative(bond))
                )
        # Preview: draw lines from points and bonds_info
        # Save placement context
        self.template_context = {
            "points": points,
            "bonds_info": bonds_info,
            "atoms_data": atoms,
            "attachment_atom": attachment_atom,
        }
        # Clear legacy preview items
        for item in list(self.items()):
            if isinstance(item, QGraphicsLineItem) and getattr(
                item, "_is_template_preview", False
            ):
                self.removeItem(item)

        # Draw preview using TemplatePreviewItem
        self.template_preview.set_user_template_geometry(points, bonds_info, atoms)
        self.template_preview.show()
        if self.views():
            self.views()[0].viewport().update()


class KeyboardMixin:
    """
    Mixin class that handles all keyboard events for MoleculeScene.
    Because this is a Mixin, `self` refers directly to the MoleculeScene instance.
    """

    # Provided by the composed MoleculeScene at runtime
    _calculate_polygon_from_edge: Any
    add_molecule_fragment: Any
    apply_rs_label: Any
    atom_items: Any
    clear: Any
    create_atom: Any
    create_bond: Any
    data: Any
    delete_items: Any
    find_atom_near: Any
    get_setting: Any
    hovered_item: Any
    items: Any
    keep_stereo: Any
    key_to_bond_mode_map: Any
    key_to_symbol_map: Any
    key_to_symbol_map_shift: Any
    mode: Any
    reinitialize_items: Any
    rekey_bond_item: Any
    update_all_items: Any
    update_bond_stereo: Any
    views: Any
    window: Any
    itemAt: Any
    selectedItems: Any
    clearSelection: Any
    removeItem: Any

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        """Initialize keyboard shortcut handling mixin."""
        self.initial_positions_in_event: Dict[Any, QPointF] = {}
        self.placement_direction_clockwise = True
        self.start_atom = None
        self.start_pos = None
        self.temp_line = None
        super().__init__(*args, **kwargs)

    temp_line: Optional[QGraphicsLineItem]

    def grow_carbon_from_atom(self, start_atom: Any, target_order: int = 1) -> None:
        """Bond a new carbon (or a nearby atom) to start_atom, as the 1/2/3 keys do."""
        before = snapshot(self.data)
        new_pos_offset = self._calculate_new_atom_position(
            start_atom, DEFAULT_BOND_LENGTH, target_order
        )
        target_pos = start_atom.pos() + new_pos_offset

        snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
        near_atom = self.find_atom_near(target_pos, tol=snap_dist)

        if near_atom and near_atom is not start_atom:
            self.create_bond(
                start_atom, near_atom, bond_order=target_order, bond_stereo=0
            )
        else:
            new_atom_id = self.create_atom("C", target_pos)
            self.create_bond(
                start_atom,
                self.atom_items[new_atom_id],
                bond_order=target_order,
                bond_stereo=0,
            )
        # A bond the program places opposite a wedge would invert the center
        self.keep_stereo(before)

        if target_order != 3:
            self.placement_direction_clockwise = not getattr(
                self, "placement_direction_clockwise", True
            )

    def _calculate_new_atom_position(
        self, start_atom: Any, bond_length: Any, target_order: int = 1
    ) -> Any:
        """
        Calculate the position for a new atom based on the surroundings of start_atom.
        Returns the offset QPointF.
        """
        start_pos = start_atom.pos()
        bond_len = bond_length
        new_pos_offset = QPointF(0, -bond_len)  # Default offset (up)

        # Get non-H neighbors
        neighbor_positions = []
        for bond in start_atom.bonds:
            other_atom = bond.atom1 if bond.atom2 is start_atom else bond.atom2
            if hasattr(other_atom, "symbol") and other_atom.symbol != "H":  # Ignore H
                neighbor_positions.append(other_atom.pos())

        num_non_H_neighbors = len(neighbor_positions)

        if num_non_H_neighbors == 0:
            # Zero bonds: default direction (up)
            new_pos_offset = QPointF(0, -bond_len)

        elif num_non_H_neighbors == 1:
            # One bond: ~120/60 degree angle. Use the bond to the heavy
            # neighbor: bonds[0] may be an explicit H, which is ignored above.
            bond = next(
                b
                for b in start_atom.bonds
                if getattr(b.atom1 if b.atom2 is start_atom else b.atom2, "symbol", "")
                != "H"
            )
            other_atom = bond.atom1 if bond.atom2 is start_atom else bond.atom2
            existing_bond_vector = start_pos - other_atom.pos()

            # Rotate 60° clockwise/anticlockwise from existing bond (or 0°/180° straight continuation for alkyne)
            is_clockwise = getattr(self, "placement_direction_clockwise", True)
            angle_deg = 60 if is_clockwise else -60
            if target_order == 3 or getattr(bond, "order", 1) == 3:
                angle_deg = 0
            angle_rad = math.radians(angle_deg)
            cos_a, sin_a = math.cos(angle_rad), math.sin(angle_rad)
            vx, vy = existing_bond_vector.x(), existing_bond_vector.y()
            new_vx, new_vy = vx * cos_a - vy * sin_a, vx * sin_a + vy * cos_a
            rotated_vector = QPointF(new_vx, new_vy)
            line = QLineF(QPointF(0, 0), rotated_vector)
            line.setLength(bond_len)
            new_pos_offset = line.p2()

        elif num_non_H_neighbors == 3:
            bond_vectors_sum = QPointF(0, 0)
            for pos in neighbor_positions:
                # Vector from start_pos to neighbor_pos
                vec = pos - start_pos
                # Convert to unit vector
                line_to_other = QLineF(QPointF(0, 0), vec)
                if line_to_other.length() > 0:
                    line_to_other.setLength(1.0)
                    bond_vectors_sum += line_to_other.p2()

            # SUM_TOLERANCE is now a module-level constant
            if bond_vectors_sum.manhattanLength() > SUM_TOLERANCE:
                new_direction_line = QLineF(QPointF(0, 0), -bond_vectors_sum)
                new_direction_line.setLength(bond_len)
                new_pos_offset = new_direction_line.p2()
            else:
                new_pos_offset = QPointF(bond_len * 0.7071, -bond_len * 0.7071)
            angles = sorted(
                math.atan2(pos.y() - start_pos.y(), pos.x() - start_pos.x())
                for pos in neighbor_positions
            )
            new_angle = math.atan2(new_pos_offset.y(), new_pos_offset.x())
            if any(math.cos(new_angle - angle) > 0.87 for angle in angles):
                # On top of a neighbor (within 30 degrees), as beside the methyl
                # on a cyclopentane: go into the widest gap instead
                gap, begin = max(
                    (after - angle, angle)
                    for angle, after in zip(
                        angles, angles[1:] + [angles[0] + 2 * math.pi]
                    )
                )
                new_angle = begin + gap / 2
                new_pos_offset = QPointF(
                    bond_len * math.cos(new_angle), bond_len * math.sin(new_angle)
                )

        else:  # 2, 4+ bonds: skeleton continuation or over-bonding
            bond_vectors_sum = QPointF(0, 0)
            for bond in start_atom.bonds:
                other_atom = bond.atom1 if bond.atom2 is start_atom else bond.atom2
                line_to_other = QLineF(start_pos, other_atom.pos())
                if line_to_other.length() > 0:
                    line_to_other.setLength(1.0)
                    bond_vectors_sum += line_to_other.p2() - line_to_other.p1()

            if bond_vectors_sum.manhattanLength() > 0.01:
                new_direction_line = QLineF(QPointF(0, 0), -bond_vectors_sum)
                new_direction_line.setLength(bond_len)
                new_pos_offset = new_direction_line.p2()
            else:
                # Default (up) if sum is zero
                new_pos_offset = QPointF(0, -bond_len)

        return new_pos_offset

    def keyPressEvent(self, event: Any) -> None:
        """Handle keyboard events, delegating to the active view."""
        if not self.views():
            try:
                from PySide6.QtWidgets import QGraphicsScene

                QGraphicsScene.keyPressEvent(self, event)  # type: ignore[arg-type]
            except (ImportError, AttributeError, TypeError, RuntimeError):
                logging.warning("Error delegating keyPressEvent", exc_info=True)
            return

        view = self.views()[0]
        # mapToScene expects viewport coordinates. Mapping to the view widget directly
        # includes the widget's frame margins, introducing a cursor offset that gets
        # magnified when zooming.
        viewport_pos = view.viewport().mapFromGlobal(QCursor.pos())
        cursor_pos = view.mapToScene(viewport_pos)
        transform = view.transform()
        key = event.key()
        modifiers = event.modifiers()

        item_at_cursor = None
        if key == Qt.Key.Key_4:
            snap_dist = self.get_setting("template_snapping_distance_2d", 14.0)
            item_at_cursor = self.find_atom_near(cursor_pos, tol=snap_dist)
        else:
            snap_dist = self.get_setting("bond_snapping_distance_2d", 14.0)
            item_at_cursor = self.find_atom_near(cursor_pos, tol=snap_dist)
        if item_at_cursor is None:
            item_at_cursor = self.itemAt(cursor_pos, transform)
            if isinstance(item_at_cursor, TemplatePreviewItem):
                # The ring tool's ghost lies over the bond it is about to fuse
                item_at_cursor = next(
                    (it for it in self.items(cursor_pos) if isinstance(it, BondItem)),
                    None,
                )
        if not view.viewport().rect().contains(viewport_pos):
            # Over the 3D view or a toolbar: what is there in the drawing is hidden
            item_at_cursor = None

        if not self.window.ui_manager.is_2d_editable:
            return

        try:
            if key == Qt.Key.Key_4:
                # Case 1: Cursor over atom/bond (one-shot placement)
                if isinstance(item_at_cursor, (AtomItem, BondItem)):
                    # Set benzene template parameters
                    n = 6
                    points, bonds_info, existing_items = [], [], []

                    # Calculate placement like update_template_preview
                    if isinstance(item_at_cursor, AtomItem):
                        p0 = item_at_cursor.pos()
                        bond_len = DEFAULT_BOND_LENGTH

                        # Check if this is a terminal atom (exactly 1 neighbor)
                        neighbor_positions = []
                        if hasattr(item_at_cursor, "bonds") and item_at_cursor.bonds:
                            for b in item_at_cursor.bonds:
                                if not sip_isdeleted_safe(b):
                                    other = (
                                        b.atom1
                                        if b.atom2 is item_at_cursor
                                        else b.atom2
                                    )
                                    if (
                                        other
                                        and not sip_isdeleted_safe(other)
                                        and hasattr(other, "pos")
                                    ):
                                        try:
                                            neighbor_positions.append(other.pos())
                                        except RuntimeError:
                                            continue

                        if len(neighbor_positions) == 1:
                            v_to_neighbor = neighbor_positions[0] - p0
                            angle_to_neighbor = math.atan2(
                                v_to_neighbor.y(), v_to_neighbor.x()
                            )
                            angle_plus = angle_to_neighbor + math.radians(120)
                            angle_minus = angle_to_neighbor - math.radians(120)
                            angle_cursor = math.atan2(
                                cursor_pos.y() - p0.y(), cursor_pos.x() - p0.x()
                            )
                            diff_plus = abs(
                                math.atan2(
                                    math.sin(angle_cursor - angle_plus),
                                    math.cos(angle_cursor - angle_plus),
                                )
                            )
                            diff_minus = abs(
                                math.atan2(
                                    math.sin(angle_cursor - angle_minus),
                                    math.cos(angle_cursor - angle_minus),
                                )
                            )
                            best_angle = (
                                angle_plus if diff_plus < diff_minus else angle_minus
                            )
                            p1 = p0 + QPointF(
                                bond_len * math.cos(best_angle),
                                bond_len * math.sin(best_angle),
                            )
                            bend_dir = p0 - v_to_neighbor
                            points = self._calculate_polygon_from_edge(
                                p0, p1, n, cursor_pos=bend_dir
                            )
                        else:
                            direction = QLineF(p0, cursor_pos).unitVector()
                            p1 = (
                                p0 + QPointF(direction.dx(), direction.dy()) * bond_len
                                if direction.length() > 0
                                else p0 + QPointF(bond_len, 0)
                            )
                            points = self._calculate_polygon_from_edge(
                                p0, p1, n, cursor_pos=cursor_pos
                            )
                        existing_items = [item_at_cursor]

                    elif isinstance(item_at_cursor, BondItem):
                        p0, p1 = item_at_cursor.atom1.pos(), item_at_cursor.atom2.pos()
                        points = self._calculate_polygon_from_edge(
                            p0, p1, n, cursor_pos=cursor_pos, use_existing_length=True
                        )
                        existing_items = [item_at_cursor.atom1, item_at_cursor.atom2]

                    if points:
                        bonds_info = [
                            (i, (i + 1) % n, 2 if i % 2 == 0 else 1) for i in range(n)
                        ]

                        # Add fragment at calculated position
                        self.add_molecule_fragment(
                            points, bonds_info, existing_items=existing_items
                        )
                        self.update_all_items()
                        self.window.edit_actions_manager.push_undo_state()

                # Case 2: Cursor over empty space (mode switch)
                else:
                    self.window.ui_manager.set_mode_and_update_toolbar(
                        "template_benzene"
                    )

                event.accept()
                return

            # --- 0a. Change radical (.) ---
            if key == Qt.Key.Key_Period:
                target_atoms = []
                selected = self.selectedItems()
                if selected:
                    target_atoms = [
                        item for item in selected if isinstance(item, AtomItem)
                    ]
                elif isinstance(item_at_cursor, AtomItem):
                    target_atoms = [item_at_cursor]

                if target_atoms:
                    for atom in target_atoms:
                        # Toggle radical state (0 -> 1 -> 2 -> 0)
                        atom.prepareGeometryChange()
                        atom.radical = (atom.radical + 1) % 3
                        self.data.atoms[atom.atom_id]["radical"] = atom.radical
                        atom.update_style()
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()
                    event.accept()
                    return

            # --- 0b. Change charge (+/-) ---
            if key == Qt.Key.Key_Plus or key == Qt.Key.Key_Minus:
                target_atoms = []
                selected = self.selectedItems()
                if selected:
                    target_atoms = [
                        item for item in selected if isinstance(item, AtomItem)
                    ]
                elif isinstance(item_at_cursor, AtomItem):
                    target_atoms = [item_at_cursor]

                if target_atoms:
                    delta = 1 if key == Qt.Key.Key_Plus else -1
                    for atom in target_atoms:
                        atom.prepareGeometryChange()
                        atom.charge += delta
                        self.data.atoms[atom.atom_id]["charge"] = atom.charge
                        atom.update_style()
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()
                    event.accept()
                    return

            # --- 0c. R/S label (R cycles the hovered atom: R -> S -> none) ---
            if (
                key == Qt.Key.Key_R
                and modifiers == Qt.KeyboardModifier.NoModifier
                and isinstance(item_at_cursor, AtomItem)
            ):
                if self.apply_rs_label(
                    item_at_cursor, next_rs_label(item_at_cursor.rs_label)
                ):
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()
                event.accept()
                return

            # --- 1. Atom operations (change symbol) ---
            if isinstance(item_at_cursor, AtomItem):
                new_symbol = None
                if (
                    modifiers == Qt.KeyboardModifier.NoModifier
                    and key in self.key_to_symbol_map
                ):
                    new_symbol = self.key_to_symbol_map[key]
                elif (
                    modifiers == Qt.KeyboardModifier.ShiftModifier
                    and key in self.key_to_symbol_map_shift
                ):
                    new_symbol = self.key_to_symbol_map_shift[key]

                if new_symbol and item_at_cursor.symbol != new_symbol:
                    try:
                        item_at_cursor.prepareGeometryChange()

                        item_at_cursor.symbol = new_symbol
                        self.data.atoms[item_at_cursor.atom_id]["symbol"] = new_symbol
                        item_at_cursor.update_style()

                        atoms_to_update = {item_at_cursor}
                        for bond in item_at_cursor.bonds:
                            bond.update()
                            other_atom = (
                                bond.atom1
                                if bond.atom2 is item_at_cursor
                                else bond.atom2
                            )
                            atoms_to_update.add(other_atom)

                        for atom in atoms_to_update:
                            atom.update_style()

                        self.update_all_items()
                        self.window.edit_actions_manager.push_undo_state()
                        event.accept()
                        return
                    except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                        logging.warning(
                            f"Error changing atom symbol via key {key}: {e}",
                            exc_info=True,
                        )

            # --- 2. Bond operations (change order/stereo) ---
            target_bonds = []
            if isinstance(item_at_cursor, BondItem):
                target_bonds = [item_at_cursor]
            else:
                target_bonds = [
                    it for it in self.selectedItems() if isinstance(it, BondItem)
                ]

            if target_bonds:
                any_bond_changed = False
                for bond in target_bonds:
                    # 1. Identify current bond key in data model
                    id1, id2 = bond.atom1.atom_id, bond.atom2.atom_id
                    current_key = None
                    if (id1, id2) in self.data.bonds:
                        current_key = (id1, id2)
                    elif (id2, id1) in self.data.bonds:
                        current_key = (id2, id1)

                    if not current_key:
                        continue

                    # 2. Save previous state
                    old_type = (bond.order, bond.stereo, bond.dative)
                    reversed_arrow = False

                    # 3. Update BondItem properties based on key
                    if key == Qt.Key.Key_W:
                        if bond.stereo == 1:
                            # Flip mutates the model without changing order/stereo, so set the undo flag here
                            bond_data = self.data.bonds.pop(current_key)
                            new_key = (current_key[1], current_key[0])
                            self.data.bonds[new_key] = bond_data
                            self.rekey_bond_item(bond, new_key)
                            bond.atom1, bond.atom2 = bond.atom2, bond.atom1
                            bond.update_position()
                            any_bond_changed = True
                        else:
                            bond.order = 1
                            bond.stereo = 1
                            bond.dative = False

                    elif key == Qt.Key.Key_D:
                        if bond.stereo == 2:
                            bond_data = self.data.bonds.pop(current_key)
                            new_key = (current_key[1], current_key[0])
                            self.data.bonds[new_key] = bond_data
                            self.rekey_bond_item(bond, new_key)
                            bond.atom1, bond.atom2 = bond.atom2, bond.atom1
                            bond.update_position()
                            any_bond_changed = True
                        else:
                            bond.order = 1
                            bond.stereo = 2
                            bond.dative = False

                    elif (
                        key == Qt.Key.Key_A
                        and modifiers == Qt.KeyboardModifier.NoModifier
                    ):
                        # A second press reverses the arrow, as W and D do.
                        if bond.dative or not points_to_acceptor(
                            bond.atom1.symbol, bond.atom2.symbol
                        ):
                            bond.atom1, bond.atom2 = bond.atom2, bond.atom1
                            bond.update_position()
                            reversed_arrow = True
                        bond.order = 1
                        bond.stereo = 0
                        bond.dative = True

                    elif key == Qt.Key.Key_1 and (
                        bond.order != 1 or bond.stereo != 0 or bond.dative
                    ):
                        bond.order = 1
                        bond.stereo = 0
                        bond.dative = False
                    elif key == Qt.Key.Key_2 and (bond.order != 2 or bond.stereo != 0):
                        bond.order = 2
                        bond.stereo = 0
                        bond.dative = False
                    elif key == Qt.Key.Key_3 and bond.order != 3:
                        bond.order = 3
                        bond.stereo = 0
                        bond.dative = False

                    # 4. Update data model if changed
                    if reversed_arrow or old_type != (
                        bond.order,
                        bond.stereo,
                        bond.dative,
                    ):
                        any_bond_changed = True

                        # 5. Remove data with old key
                        bond_data = self.data.bonds.pop(current_key)
                        bond_data["order"] = bond.order
                        bond_data["stereo"] = bond.stereo
                        bond_data.pop("dative", None)
                        if bond.dative:
                            bond_data["dative"] = True

                        # 6. Determine new key and re-register
                        new_key_id1, new_key_id2 = (
                            bond.atom1.atom_id,
                            bond.atom2.atom_id,
                        )
                        if bond.stereo == 0 and not bond.dative:
                            if new_key_id1 > new_key_id2:
                                new_key_id1, new_key_id2 = new_key_id2, new_key_id1

                        new_key = (new_key_id1, new_key_id2)
                        self.data.bonds[new_key] = bond_data
                        self.rekey_bond_item(bond, new_key)

                        bond.update()

                if any_bond_changed:
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()

                if key in [
                    Qt.Key.Key_1,
                    Qt.Key.Key_2,
                    Qt.Key.Key_3,
                    Qt.Key.Key_W,
                    Qt.Key.Key_D,
                    Qt.Key.Key_A,
                ]:
                    event.accept()
                    return

            if isinstance(self.hovered_item, BondItem) and self.hovered_item.order == 2:
                if event.key() == Qt.Key.Key_Z:
                    self.update_bond_stereo(self.hovered_item, 3)  # Z-isomer
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()
                    event.accept()
                    return
                elif event.key() == Qt.Key.Key_E:
                    self.update_bond_stereo(self.hovered_item, 4)  # E-isomer
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()
                    event.accept()
                    return

            # --- 3. Atom operations (add atom) ---
            if key in [Qt.Key.Key_1, Qt.Key.Key_2, Qt.Key.Key_3]:
                target_order = 1
                if key == Qt.Key.Key_2:
                    target_order = 2
                elif key == Qt.Key.Key_3:
                    target_order = 3

                start_atom = None
                if isinstance(item_at_cursor, AtomItem):
                    start_atom = item_at_cursor
                else:
                    selected_atoms = [
                        item
                        for item in self.selectedItems()
                        if isinstance(item, AtomItem)
                    ]
                    if len(selected_atoms) == 1:
                        start_atom = selected_atoms[0]

                if start_atom:
                    self.grow_carbon_from_atom(start_atom, target_order)
                    self.clearSelection()
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()
                    event.accept()
                    return

            # --- 4. Global operations (delete, mode switch) ---
            if key == Qt.Key.Key_Delete or key == Qt.Key.Key_Backspace:
                if self.temp_line:
                    try:
                        if not sip_isdeleted_safe(self.temp_line):
                            try:
                                if (
                                    getattr(self.temp_line, "scene", None)
                                    and self.temp_line.scene()
                                ):
                                    self.removeItem(self.temp_line)
                            except (
                                AttributeError,
                                RuntimeError,
                                ValueError,
                                TypeError,
                            ) as e:
                                logging.debug(
                                    f"Suppressed exception: {e}"
                                )  # Suppress bond visual state sync errors
                    except (AttributeError, RuntimeError, ValueError, TypeError):
                        try:
                            self.removeItem(self.temp_line)
                        except (
                            AttributeError,
                            RuntimeError,
                            ValueError,
                            TypeError,
                        ) as e:
                            logging.debug(
                                f"Suppressed exception: {e}"
                            )  # Suppress atom visual state sync errors

                    self.temp_line = None
                    self.start_atom = None
                    self.start_pos = None
                    self.initial_positions_in_event = {}
                    event.accept()
                    return

                items_to_process = set(self.selectedItems())
                # Include item under cursor in deletion
                if item_at_cursor and isinstance(item_at_cursor, (AtomItem, BondItem)):
                    items_to_process.add(item_at_cursor)

                if self.delete_items(items_to_process):
                    self.update_all_items()
                    self.window.edit_actions_manager.push_undo_state()
                    self.window.statusBar().showMessage("Deleted selected items.")

                # Clear scene if no atoms left
                if not self.data.atoms:
                    # 1. Remove all graphics items
                    self.clear()

                    # 2. Re-initialize required items
                    self.reinitialize_items()

                    # 3. Reset temporary states
                    self.temp_line = None
                    self.start_atom = None
                    self.start_pos = None
                    self.initial_positions_in_event = {}

                    # Event handled
                    event.accept()
                    return

                # Force redraw
                if self.views():
                    self.views()[0].viewport().update()
                    event.accept()
                    return

            if key == Qt.Key.Key_Space:
                if self.mode != "select":
                    self.window.ui_manager.activate_select_mode()
                else:
                    self.window.edit_actions_manager.select_all()
                event.accept()
                return

            # Global drawing mode switch
            mode_to_set = None

            # 1. Switch to atom mode
            symbol_for_mode_change = None
            if (
                modifiers == Qt.KeyboardModifier.NoModifier
                and key in self.key_to_symbol_map
            ):
                symbol_for_mode_change = self.key_to_symbol_map[key]
            elif (
                modifiers == Qt.KeyboardModifier.ShiftModifier
                and key in self.key_to_symbol_map_shift
            ):
                symbol_for_mode_change = self.key_to_symbol_map_shift[key]

            if symbol_for_mode_change:
                mode_to_set = f"atom_{symbol_for_mode_change}"

            # 2. Switch to bond mode
            elif (
                modifiers == Qt.KeyboardModifier.NoModifier
                and key in self.key_to_bond_mode_map
            ):
                bond_data = self.key_to_bond_mode_map[key]
                mode_to_set = f"bond_{bond_data[0]}_{bond_data[1]}"

            elif modifiers == Qt.KeyboardModifier.NoModifier and key == Qt.Key.Key_A:
                mode_to_set = "bond_dative"

            # Execute mode change
            if mode_to_set is not None:
                self.window.ui_manager.set_mode_and_update_toolbar(mode_to_set)
                event.accept()
                return

            # Correctly delegate to the base class (QGraphicsScene) directly
            # to avoid MRO issues in complex Mixin inheritance structures.
            from PySide6.QtWidgets import QGraphicsScene

            QGraphicsScene.keyPressEvent(self, event)  # type: ignore[arg-type]

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.warning(
                f"Unexpected error in MoleculeScene.keyPressEvent: {e}", exc_info=True
            )
            event.ignore()


class SceneQueryMixin:
    """
    Mixin class for spatial queries and basic item lifecycle.
    """

    # Provided by the composed MoleculeScene at runtime
    atom_items: Any
    bond_items: Any
    bond_order: Any
    bond_stereo: Any
    data: Any
    items: Any
    mode: Any
    refresh_mode_state: Any
    update_all_items: Any
    window: Any
    views: Any
    addItem: Any
    removeItem: Any

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        """Initialize scene spatial query mixin."""
        self._deleted_items: List[Any] = []
        self._ih_update_counter = 0
        self.data_changed_in_event = False
        super().__init__(*args, **kwargs)

    def create_atom(
        self, symbol: Any, pos: Any, charge: int = 0, radical: int = 0
    ) -> Any:
        """Add an atom to the data model and create its scene item."""
        atom_id = self.data.add_atom(symbol, pos, charge=charge, radical=radical)
        atom_item = AtomItem(atom_id, symbol, pos, charge=charge, radical=radical)
        self.atom_items[atom_id] = atom_item
        self.addItem(atom_item)
        return atom_id

    def create_bond(
        self,
        start_atom: Any,
        end_atom: Any,
        bond_order: Optional[Any] = None,
        bond_stereo: Optional[Any] = None,
        bond_dative: bool = False,
    ) -> Any:
        """Add a bond between two atom items in both data model and scene.

        *bond_dative* makes a plain single bond a dative one, drawn as an
        arrow from *start_atom* (donor) to *end_atom* (acceptor).
        """
        if start_atom is None or end_atom is None:
            logging.warning("Error: Cannot create bond with None atoms")
            return
        if (
            start_atom.atom_id not in self.data.atoms
            or end_atom.atom_id not in self.data.atoms
        ):
            logging.warning("Error: Cannot create bond to a deleted atom")
            return

        try:
            exist_b = self.find_bond_between(start_atom, end_atom)
            if exist_b:
                return

            # Use the order specified in the argument if provided, otherwise use current defaults
            order_to_use = self.bond_order if bond_order is None else bond_order
            stereo_to_use = self.bond_stereo if bond_stereo is None else bond_stereo
            dative_to_use = is_dative(
                {
                    "order": order_to_use,
                    "stereo": stereo_to_use,
                    "dative": bond_dative,
                }
            )

            key, status = self.data.add_bond(
                start_atom.atom_id,
                end_atom.atom_id,
                order_to_use,
                stereo_to_use,
                dative_to_use,
            )
            if status == "created":
                bond_item = BondItem(
                    start_atom,
                    end_atom,
                    order_to_use,
                    stereo_to_use,
                    dative_to_use,
                )
                self.bond_items[key] = bond_item
                start_atom.bonds.append(bond_item)
                end_atom.bonds.append(bond_item)
                self.addItem(bond_item)

            start_atom.update_style()
            end_atom.update_style()

        except (AttributeError, RuntimeError, ValueError) as e:
            logging.warning(f"Error creating bond: {e}", exc_info=True)
            self.update_all_items()

    def delete_items(self, items_to_delete: Any, keep_stereo: bool = True) -> bool:
        """Safely delete specified items (atoms/bonds) in order.

        A hydrogen takes the place of a deleted substituent; *keep_stereo*
        redraws the wedges and R/S labels for that.
        """
        if not items_to_delete:
            return False

        # 1. Sanitize input: only keep live QGraphicsItem wrappers
        sanitized = set()
        for it in items_to_delete:
            if it is not None and not sip_isdeleted_safe(it):
                if isinstance(it, (AtomItem, BondItem, QGraphicsItem)):
                    sanitized.add(it)
        items_to_delete = sanitized

        try:
            atoms_to_delete = {it for it in items_to_delete if isinstance(it, AtomItem)}
            bonds_to_delete = {it for it in items_to_delete if isinstance(it, BondItem)}

            # Include bonds attached to atoms being deleted
            for atom in list(atoms_to_delete):
                if hasattr(atom, "bonds") and atom.bonds:
                    for b in list(atom.bonds):
                        bonds_to_delete.add(b)

            before = snapshot(self.data) if keep_stereo else None

            # Remove from scene-level item caches
            for bond in list(bonds_to_delete):
                a1 = getattr(bond, "atom1", None)
                a2 = getattr(bond, "atom2", None)
                if a1 and a2:
                    self.bond_items.pop((a1.atom_id, a2.atom_id), None)
                    self.bond_items.pop((a2.atom_id, a1.atom_id), None)
            for atom in list(atoms_to_delete):
                if hasattr(atom, "atom_id"):
                    self.atom_items.pop(atom.atom_id, None)

            # Determine surviving atoms whose bond lists need pruning
            atoms_to_update = set()
            for bond in list(bonds_to_delete):
                a1 = getattr(bond, "atom1", None)
                a2 = getattr(bond, "atom2", None)
                if a1 and a1 not in atoms_to_delete:
                    atoms_to_update.add(a1)
                if a2 and a2 not in atoms_to_delete:
                    atoms_to_update.add(a2)

            # 2. Update surviving atoms' bond lists
            for atom in list(atoms_to_update):
                if sip_isdeleted_safe(atom):
                    continue
                if hasattr(atom, "bonds") and atom.bonds:
                    try:
                        # Filter out bonds being deleted and SIP-stale wrappers
                        atom.bonds[:] = [
                            b
                            for b in atom.bonds
                            if not sip_isdeleted_safe(b) and b not in bonds_to_delete
                        ]
                    except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                        logging.debug(
                            f"Suppressed exception: {e}"
                        )  # Suppress SIP-stale bond removal errors

                atom.update_style()

            # 3. Remove from data model
            for bond in list(bonds_to_delete):
                a1 = getattr(bond, "atom1", None)
                a2 = getattr(bond, "atom2", None)
                if a1 and a2 and hasattr(self, "data"):
                    try:
                        # Try both directions
                        if not self.data.remove_bond(a1.atom_id, a2.atom_id):
                            self.data.remove_bond(a2.atom_id, a1.atom_id)
                    except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                        logging.debug(
                            f"Suppressed exception: {e}"
                        )  # Suppress bond model data removal errors

            for atom in list(atoms_to_delete):
                if hasattr(atom, "atom_id") and hasattr(self, "data"):
                    try:
                        self.data.remove_atom(atom.atom_id)
                    except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                        logging.debug(
                            f"Suppressed exception: {e}"
                        )  # Suppress data model/graphic removal errors

            try:
                self._ih_update_counter = getattr(self, "_ih_update_counter", 0) + 1
            except (AttributeError, RuntimeError, ValueError, TypeError):
                # Suppress non-critical internal update counter increment errors.
                # This counter is only used for UI throttling and is non-critical for data integrity.
                # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
                logging.debug("Suppressed non-critical error", exc_info=True)
            # 4. Remove graphic items from the scene
            current_scene_items = set(self.items())

            # Helper to safely remove and hide items
            def safe_remove_and_hide(item_set: Any) -> None:
                """Safely remove item from scene and hide it."""
                for item in list(item_set):
                    if sip_isdeleted_safe(item):
                        continue
                    if item in current_scene_items:
                        try:
                            self.removeItem(item)
                        except (RuntimeError, ValueError, TypeError) as e:
                            logging.debug(
                                f"Suppressed exception: {e}"
                            )  # Suppress graphic removal errors (stale pointers)

                    try:
                        item.hide()
                        if (
                            not hasattr(self, "_deleted_items")
                            or self._deleted_items is None
                        ):
                            self._deleted_items = []
                        self._deleted_items.append(item)
                    except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                        logging.debug(
                            f"Suppressed exception: {e}"
                        )  # Suppress data model/graphic removal errors

            safe_remove_and_hide(bonds_to_delete)
            safe_remove_and_hide(atoms_to_delete)

            for atom in list(atoms_to_update):
                atom.update_style()

            if before is not None:
                self.keep_stereo(before)
            self.update_all_items()
            if self.mode.startswith("template"):
                # The planned placement may hold a deleted atom
                self.refresh_mode_state()
            return True

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.warning(f"Error during delete_items operation: {e}", exc_info=True)
            self.update_all_items()
            return False

    def find_atom_near(self, pos: Any, tol: float = 14.0) -> Any:
        """Return the nearest AtomItem within tolerance distance of pos, or None.

        ``tol`` is in screen pixels, divided by the view scale to match shape().
        """
        if pos is None:
            return None
        # Convert screen-pixel tolerance to scene units (zoom-aware).
        if self.views():
            scale = self.views()[0].transform().m11()
            if scale > 0:
                tol = tol / scale
        # Create a small search rectangle around the position
        search_rect = QRectF(pos.x() - tol, pos.y() - tol, 2 * tol, 2 * tol)
        nearby_items = self.items(search_rect)

        nearest, nearest_distance = None, tol
        for it in nearby_items:
            if isinstance(it, AtomItem):
                # Check the precise distance only for candidate items
                distance = QLineF(it.pos(), pos).length()
                if distance < nearest_distance or (nearest is None and distance <= tol):
                    nearest, nearest_distance = it, distance
        return nearest

    def fuse_atoms(self, first: Any, second: Any) -> bool:
        """Fuse two atoms into one and return True.

        The pair becomes a single atom: the atom with the larger
        atomic number survives — a carbon is removed in favour of a
        heteroatom heavier than carbon, a hydrogen in favour of
        anything heavier — and
        for equal atomic numbers the atom drawn first survives. The
        removed atom's bonds are re-attached to the survivor, keeping
        their order, stereo, dative mark and direction; a bond that would duplicate
        an existing one or join the survivor to itself is dropped with
        the removed atom.
        """
        if (
            first is None
            or second is None
            or first is second
            or sip_isdeleted_safe(first)
            or sip_isdeleted_safe(second)
        ):
            return False

        def atomic_number(item: Any) -> int:
            if item.symbol in VALID_ELEMENT_SYMBOLS:
                return int(Chem.GetPeriodicTable().GetAtomicNumber(item.symbol))
            return 0

        z_first, z_second = atomic_number(first), atomic_number(second)
        if z_first != z_second:
            survivor, removed = (
                (first, second) if z_first > z_second else (second, first)
            )
        elif first.atom_id < second.atom_id:
            survivor, removed = first, second
        else:
            survivor, removed = second, first
        before = snapshot(self.data)
        for bond in list(removed.bonds):
            if bond.atom1 is removed:
                other, removed_first = bond.atom2, True
            else:
                other, removed_first = bond.atom1, False
            if other is survivor or sip_isdeleted_safe(other):
                continue
            if removed_first:
                self.create_bond(
                    survivor,
                    other,
                    bond_order=bond.order,
                    bond_stereo=bond.stereo,
                    bond_dative=bond.dative,
                )
            else:
                self.create_bond(
                    other,
                    survivor,
                    bond_order=bond.order,
                    bond_stereo=bond.stereo,
                    bond_dative=bond.dative,
                )
        self.delete_items({removed}, keep_stereo=False)
        self.keep_stereo(before)
        self.update_all_items()
        return True

    def rekey_bond_item(self, bond_item: Any, new_key: Tuple[int, int]) -> None:
        """File *bond_item* under *new_key* only, as data.bonds now does.

        A bond re-created in the other direction or with a different stereo
        gets a new data key; leaving the old key in bond_items made lookups
        through it index data.bonds with a key that no longer exists.
        """
        for key in [k for k, item in self.bond_items.items() if item is bond_item]:
            del self.bond_items[key]
        self.bond_items[new_key] = bond_item

    def find_bond_between(self, atom1: Any, atom2: Any) -> Any:
        """Return the BondItem connecting two atoms, or None if none exists."""
        for b in atom1.bonds:
            if (b.atom1 is atom1 and b.atom2 is atom2) or (
                b.atom1 is atom2 and b.atom2 is atom1
            ):
                return b
        return None

    def update_bond_stereo(self, bond_item: Any, new_stereo: Any) -> None:
        """Update bond stereochemistry"""
        if bond_item is None:
            return

        try:
            if bond_item.order != 2 or bond_item.stereo == new_stereo:
                return

            a1 = getattr(bond_item, "atom1", None)
            a2 = getattr(bond_item, "atom2", None)
            if (
                not a1
                or not a2
                or not hasattr(a1, "atom_id")
                or not hasattr(a2, "atom_id")
            ):
                return

            id1, id2 = a1.atom_id, a2.atom_id
            key_to_update = (id1, id2)

            if key_to_update not in self.data.bonds:
                key_to_update = (id2, id1)
                if key_to_update not in self.data.bonds:
                    self.window.statusBar().showMessage(
                        f"Warning: Bond {id1}-{id2} not found in model.", 3000
                    )
                    return

            if new_stereo in (3, 4) and not can_be_ez(self.data, id1, id2):
                self.window.statusBar().showMessage(
                    f"{a1.symbol}{id1}={a2.symbol}{id2} cannot be E or Z; no label set.",
                    3000,
                )
                if bond_item.stereo not in (3, 4):
                    return
                new_stereo = 0  # Such a label, from an older project, goes

            # Update data model and visual representation
            self.data.bonds[key_to_update]["stereo"] = new_stereo
            bond_item.set_stereo(new_stereo)
            self.data_changed_in_event = True

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.warning(
                f"Error updating bond stereo for bond {bond_item}: {e}", exc_info=True
            )
            self.window.statusBar().showMessage(f"Error: {e}", 5000)
            self.update_all_items()

    def set_atom_rs_label(self, atom_item: Any, label: Optional[str]) -> None:
        """Store R/S *label* (None clears it) on the atom's data and item."""
        record = self.data.atoms.get(atom_item.atom_id)
        if record is None:
            return
        if label in RS_LABELS:
            record["rs"] = label
        else:
            record.pop("rs", None)
            label = None
        atom_item.prepareGeometryChange()
        atom_item.rs_label = label
        atom_item.update()

    def apply_rs_label(self, atom_item: Any, label: Optional[str]) -> bool:
        """Give *atom_item* R/S *label* (None clears it); True if anything changed.

        A label overrides the wedges at its center. Where the center already
        has wedges or hashes, they are redrawn to agree with the label; a
        center without them keeps its plain bonds. An atom that cannot be R/S
        (not a stereocenter) is left alone with a status-bar note.
        """
        if atom_item is None or atom_item.atom_id not in self.data.atoms:
            return False
        if getattr(atom_item, "rs_label", None) == label:
            return False
        atom_id = atom_item.atom_id
        if label is None:
            self.set_atom_rs_label(atom_item, None)
            return True
        record = self.data.atoms[atom_id]
        previous = record.get("rs")
        record["rs"] = label
        try:
            reachable = drawn_chirality(self.data).get(atom_id) == label
        finally:
            if previous is None:
                record.pop("rs", None)
            else:
                record["rs"] = previous
        if not reachable:
            self.window.statusBar().showMessage(
                f"{atom_item.symbol}{atom_id} is not a stereocenter; no R/S label set.",
                4000,
            )
            return False
        bond_changes = align_wedges_to_label(self.data, atom_id, label)
        self.set_atom_rs_label(atom_item, label)
        for key, stereo in bond_changes.items():
            self._set_bond_stereo_by_key(key, stereo)
        return True

    def _set_bond_stereo_by_key(self, key: Tuple[int, int], stereo: int) -> None:
        """Set a bond's stereo in data and scene, keeping plain-bond keys sorted."""
        bond_data = self.data.bonds.get(key)
        bond_item = self.bond_items.get(key)
        if bond_data is None:
            return
        bond_data["stereo"] = stereo
        new_key = key
        if stereo == 0 and key[0] > key[1]:
            new_key = (key[1], key[0])
            self.data.bonds[new_key] = self.data.bonds.pop(key)
        if bond_item is None:
            return
        if new_key != key:
            self.rekey_bond_item(bond_item, new_key)
        # A plain bond's item may run against its sorted key, a wedge's may not
        if new_key != key or stereo in (1, 2):
            if bond_item.atom1.atom_id != new_key[0]:
                bond_item.atom1, bond_item.atom2 = bond_item.atom2, bond_item.atom1
                bond_item.update_position()
        bond_item.set_stereo(stereo)

    def apply_renewed_labels(self, labels: Dict[Any, Optional[str]]) -> None:
        """Store the R/S and E/Z letters found by renewed_labels()."""
        for target, letter in labels.items():
            if isinstance(target, int):
                self.set_atom_rs_label(self.atom_items[target], letter)
                continue
            id1, id2 = target
            key = (id1, id2) if (id1, id2) in self.data.bonds else (id2, id1)
            self._set_bond_stereo_by_key(key, {"Z": 3, "E": 4}.get(letter or "", 0))

    def restore_handedness(self, wanted: Dict[int, bool]) -> None:
        """Redraw wedges and hashes so that every center reads as *wanted*.

        *wanted* is drawn_handedness() from before a new layout, or before
        hydrogens were added.
        """
        self._apply_wedges(wedges_for_handedness(self.data, wanted))

    def keep_stereo(self, before: MolecularData) -> None:
        """Keep the configuration of the centers that got or lost a substituent.

        *before* is a snapshot() from before the program added or removed atoms
        or bonds.
        """
        wedges, letters = kept_stereo(before, self.data)
        self._apply_wedges(wedges)
        self.apply_renewed_labels(letters)

    def _apply_wedges(self, changes: Dict[Tuple[int, int], int]) -> None:
        """Set {(narrow end, wide end): stereo}, turning bonds where needed."""
        for (begin, end), stereo in changes.items():
            if (begin, end) not in self.data.bonds:
                self.data.bonds[(begin, end)] = self.data.bonds.pop((end, begin))
                bond_item = self.bond_items.get((end, begin))
                if bond_item is not None:
                    self.rekey_bond_item(bond_item, (begin, end))
            self._set_bond_stereo_by_key((begin, end), stereo)


def next_rs_label(current: Optional[str]) -> Optional[str]:
    """The R/S tool's click cycle: none -> R -> S -> none."""
    return {None: "R", "R": "S"}.get(current)

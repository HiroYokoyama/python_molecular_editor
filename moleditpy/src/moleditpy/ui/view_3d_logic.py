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
from ..utils.suppress_log import suppress_log
from typing import TYPE_CHECKING, Any, Dict, List, Mapping, Optional, Tuple

if TYPE_CHECKING:
    from .custom_qt_interactor import CustomQtInteractor
    from .main_window import MainWindow

import numpy as np
import vtk

# RDKit imports (explicit to satisfy flake8 and used features)
from rdkit import Chem

# PySide6 Modules
import pyvista as pv
from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QTransform
from PySide6.QtWidgets import QGraphicsView


from ..utils.constants import CPK_COLORS_PV, VDW_DISPLAY_RADII, pt
from ..utils.label_style import label_kwargs
from ..core.stereo_check import actual_ez, stereocenter_labels
from .template_preview_item import TemplatePreviewItem


# Fixed on purpose (not a setting): marks a stereocenter or double bond the
# stereo check found wrong, against the normal chiral / E/Z label color.
WRONG_CHIRAL_COLOR = "#FF0000"


def _apply_overrides(
    store: Dict[int, str], colors: Mapping[int, Optional[str]]
) -> None:
    """Write plugin color overrides into *store*; a None color removes one."""
    for index, color in colors.items():
        if color is None:
            store.pop(index, None)
        else:
            store[index] = color


class View3DManager:
    """Independent manager for 3D rendering logic, ported from MainWindowView3d mixin."""

    def __init__(self, host: MainWindow) -> None:
        """Initialize View3DManager responsible for 3D molecular rendering."""
        self._plugin_bond_color_overrides: Dict[int, Any] = {}
        self._plugin_color_overrides: Dict[int, Any] = {}
        self.host = host
        # State variables previously held by mixin
        self._drawing_3d: bool = False
        self._in_after_draw: bool = False
        self._3d_color_map: Dict[str, Any] = {}
        self.current_3d_style: str = "ball_and_stick"
        self.atom_positions_3d: Optional[np.ndarray] = None
        self.glyph_source: Optional[pv.PolyData] = None
        self.atom_actor: Optional[pv.Actor] = None
        self.axes_actor: Optional[vtk.vtkProp] = None
        self.axes_widget: Optional[vtk.vtkOrientationMarkerWidget] = None
        self.atom_info_display_mode: Optional[str] = None
        self.atom_index_base: int = 0  # 0 = 0-based, 1 = 1-based
        self.show_chiral_labels: bool = False
        # RDKit atom index -> R/S the 3D structure actually has, for centers
        # the chirality check found wrong; drawn in WRONG_CHIRAL_COLOR.
        self.chirality_mismatches: Dict[int, str] = {}
        # Same for labelled double bonds: RDKit bond index -> actual E/Z.
        self.ez_mismatches: Dict[int, str] = {}
        # What the 2D drawing asks for there: once an edit in 3D has reached
        # it, the center or bond is no longer marked.
        self.chirality_drawn: Dict[int, str] = {}
        self.ez_drawn: Dict[int, str] = {}
        self.current_atom_info_labels: Optional[List[pv.Actor]] = None
        self.atom_label_legend_names: List[str] = []
        self._camera_initialized: bool = False
        self.atom_actor_original_opacity: float = 1.0
        self.current_mol: Optional[Chem.Mol] = None
        self._plotter_val: Optional[Any] = None  # Initialized in main_window_init.py

    @property
    def plotter(self) -> Optional[CustomQtInteractor]:
        """Return the PyVista/VTK interactor for 3D rendering.

        In production this is the :class:`CustomQtInteractor` set by
        ``MainInitManager``.  In unit tests the manager under test is
        created independently, so the property falls back to
        ``self.plotter`` if the owning host carries a
        different (mock) ``view_3d_manager`` instance.
        """
        val: Optional[CustomQtInteractor] = getattr(self, "_plotter_val", None)
        if val is not None:
            return val
        return None

    @plotter.setter
    def plotter(self, val: Optional[CustomQtInteractor]) -> None:
        """Set the active PyVista Qt interactor plotter instance."""
        self._plotter_val = val  # type: ignore[assignment]

    def cleanup(self) -> None:
        """Cleanup resources used by the 3D manager."""
        if self.plotter:
            with suppress_log(RuntimeError, OSError):
                self.plotter.clear()
                self.plotter.close()
        self.current_mol = None

    def set_3d_style(self, style_name: str) -> None:
        """Set 3D display style and update view"""
        style_button = self.host.init_manager.style_button
        if style_button is not None and style_button.menu() is not None:
            for action in style_button.menu().actions():
                if action.isCheckable():
                    action.setChecked(
                        action.property("moleditpy_3d_style") == style_name
                    )
        current_stored_style = getattr(self, "current_3d_style", None)
        if current_stored_style == style_name:
            return

        # Reset measurement and 3D edit modes on style change
        if self.host.edit_3d_manager.measurement_mode:
            self.host.init_manager.measurement_action.setChecked(False)
            self.host.edit_3d_manager.toggle_measurement_mode(
                False
            )  # Disable measurement mode

        if self.host.edit_3d_manager.is_3d_edit_mode:
            self.host.init_manager.edit_3d_action.setChecked(False)
            self.host.ui_manager.toggle_3d_edit_mode(False)  # Disable 3D edit mode

        # Clear 3D selection
        self.host.edit_3d_manager.clear_3d_selection()

        self.current_3d_style = style_name
        self.host.statusBar().showMessage(f"3D style set to: {style_name}")  # type: ignore[union-attr]

        # Redraw if molecule is displayed
        if self.current_mol:
            self.draw_molecule_3d(self.current_mol)

    def draw_molecule_3d(self, mol: Chem.Mol) -> None:
        """Draw in the selected style, then call the after-draw handlers."""
        if not self._draw_custom_3d_style(mol):
            self.draw_standard_3d_style(mol)
        self.notify_after_draw(mol)

    def notify_after_draw(self, mol: Optional[Chem.Mol]) -> None:
        """Tell the plugins that *mol* was drawn, or with None that the view was cleared.

        Skipped inside another draw, which reports its own end, and inside a
        handler, so that one that draws the molecule again cannot loop.
        """
        invoke = getattr(
            getattr(self.host, "plugin_manager", None),
            "invoke_after_draw_handlers",
            None,
        )
        if (
            invoke is None
            or getattr(self, "_drawing_3d", False)
            or getattr(self, "_in_after_draw", False)
        ):
            return
        self._in_after_draw = True
        try:
            invoke(mol)
        finally:
            self._in_after_draw = False

    def _draw_custom_3d_style(self, mol: Chem.Mol) -> bool:
        """Draw with the selected plugin style; False if there is none or it failed."""
        mw = self.host

        plugin_manager = getattr(mw, "plugin_manager", None)
        if plugin_manager is not None and hasattr(plugin_manager, "custom_3d_styles"):
            if self.current_3d_style in plugin_manager.custom_3d_styles:
                handler = mw.plugin_manager.custom_3d_styles[self.current_3d_style][
                    "callback"
                ]
                try:
                    handler(mw, mol)
                    return True
                except (Exception, SystemExit):
                    # plugins have full app access; catch everything to keep 3D view functional
                    logging.warning(
                        "Error in custom 3D style '%s'",
                        self.current_3d_style,
                        exc_info=True,
                    )
        return False

    def draw_standard_3d_style(
        self, mol: Chem.Mol, style_override: Optional[str] = None
    ) -> None:
        """Draw 3D molecule and clear axis actor reference (re-controlled by apply_3d_settings)"""

        # Re-entrancy guard: prevent overlapping draws that cause ghost
        # bonds when slider events are processed mid-render.
        if getattr(self, "_drawing_3d", False):
            return
        self._drawing_3d = True

        try:
            self._draw_standard_3d_style_body(mol, style_override)
            # Ensure background and axes are reapplied after plotter.clear()
            self.apply_3d_settings(redraw=False)
        finally:
            self._drawing_3d = False

    def _prepare_3d_kekule_mol(self, mol: Chem.Mol) -> Chem.Mol:
        """Optionally kekulize aromatic systems for 3D visualization."""
        if self.host.init_manager.settings.get("display_kekule_3d", False):
            try:
                mol_to_draw = Chem.Mol(mol)
                Chem.Kekulize(mol_to_draw, clearAromaticFlags=True)
                return mol_to_draw
            except (AttributeError, RuntimeError, TypeError, ValueError) as e:
                # Kekulize failed; keep original and warn user
                with suppress_log(AttributeError, RuntimeError, TypeError):
                    self.host.statusBar().showMessage(f"Kekulize failed: {e}")  # type: ignore[union-attr]
        return mol

    def _draw_standard_3d_style_body(
        self, mol: Chem.Mol, style_override: Optional[str] = None
    ) -> None:
        """Render atoms, bonds, and scene annotations in current 3D style."""
        current_style = style_override if style_override else self.current_3d_style
        if current_style not in ("ball_and_stick", "cpk", "wireframe", "stick"):
            # A plugin style that failed or is gone
            current_style = "ball_and_stick"

        # Clear measurement selection (molecule changed)
        self.host.edit_3d_manager.clear_measurement_selection()

        # Initialize 3D color map
        self._3d_color_map.clear()

        # 1. Camera state and clear
        camera_state = self.plotter.camera_position  # type: ignore[union-attr]

        # Force removal to prevent ghost actor residues
        old_axes_actor = getattr(self, "axes_actor", None)
        if old_axes_actor is not None:
            with suppress_log(AttributeError, RuntimeError, TypeError):
                self.plotter.remove_actor(old_axes_actor)  # type: ignore[union-attr]
            self.axes_actor = None

        self.plotter.clear()  # type: ignore[union-attr]

        # 2. Background color setting
        self.plotter.set_background(  # type: ignore[union-attr]
            self.host.get_settings().get("background_color", "#919191")
        )

        # 3. End with background and axes if mol is None or empty
        if mol is None or mol.GetNumAtoms() == 0:
            self.atom_actor = None
            if self.current_mol is not None:
                # The structure is gone, and with it what its method described.
                self.host.set_last_successful_optimization_method(None)
            self.current_mol = None
            self.plotter.render()  # type: ignore[union-attr]
            return

        # 4. Lighting setting
        is_lighting_enabled = self.host.get_settings().get("lighting_enabled", True)

        if is_lighting_enabled:
            light = pv.Light(
                position=(1, 1, 2),
                light_type="cameralight",
                intensity=self.host.init_manager.settings.get("light_intensity", 1.2),
            )
            self.plotter.add_light(light)  # type: ignore[union-attr]

        # 5. Molecule drawing logic
        # Mutually exclusive: Kekulé display or Aromatic Circle display (Kekulé takes priority)
        display_kekule = self.host.init_manager.settings.get("display_kekule_3d", False)
        display_aromatic = self.host.init_manager.settings.get(
            "display_aromatic_circles_3d", False
        )
        if display_kekule and display_aromatic:
            logging.debug(
                "view_3d_logic: display_kekule_3d and display_aromatic_circles_3d are both enabled. Kekulé takes priority."
            )
            display_aromatic = False

        # Optionally kekulize aromatic systems for 3D visualization.
        mol_to_draw = mol
        if display_kekule:
            try:
                mol_to_draw = Chem.Mol(mol)
                Chem.Kekulize(mol_to_draw, clearAromaticFlags=True)
            except (AttributeError, RuntimeError, TypeError, ValueError) as e:
                # Kekulize failed; keep original and warn user
                with suppress_log(AttributeError, RuntimeError, TypeError):
                    self.host.statusBar().showMessage(f"Kekulize failed: {e}")  # type: ignore[union-attr]
                mol_to_draw = mol

        # Use the original molecule's conformer (positions) to ensure coordinates
        # are preserved even when we create a kekulized copy for bond types.
        conf = mol.GetConformer()

        # Use the kekulized molecule's atom ordering for color/size decisions
        self.atom_positions_3d = np.array(
            [list(conf.GetAtomPosition(i)) for i in range(mol_to_draw.GetNumAtoms())]
        )

        # Use the possibly-kekulized molecule for symbol/bond types
        sym = [a.GetSymbol() for a in mol_to_draw.GetAtoms()]
        col = np.array([CPK_COLORS_PV.get(s, [0.5, 0.5, 0.5]) for s in sym])

        # Apply plugin color overrides
        if self._plugin_color_overrides:
            for atom_idx, hex_color in self._plugin_color_overrides.items():
                if 0 <= atom_idx < len(col):
                    try:
                        c = QColor(hex_color)
                        col[atom_idx] = [c.redF(), c.greenF(), c.blueF()]
                    except (
                        AttributeError,
                        RuntimeError,
                        TypeError,
                        ValueError,
                        KeyError,
                    ):  # [COLOR] QColor parse may fail on invalid hex; skip atom color override silently.
                        logging.debug("Suppressed non-critical error", exc_info=True)

        # Define common mesh properties
        mesh_props = {
            "smooth_shading": True,
            "specular": self.host.init_manager.settings.get("specular", 0.2),
            "specular_power": self.host.init_manager.settings.get("specular_power", 20),
            "lighting": is_lighting_enabled,
        }

        self._add_3d_atom_glyphs(
            mol_to_draw, conf, sym, col, current_style, is_lighting_enabled, mesh_props
        )
        self._add_3d_bond_cylinders(mol_to_draw, conf, col, current_style, mesh_props)
        self._add_3d_aromatic_rings(mol_to_draw, current_style, mesh_props)
        self._add_3d_labels(mol, mol_to_draw)
        self.plotter.camera_position = camera_state  # type: ignore[union-attr]

        # Update projection mode and force render
        proj_mode = self.host.get_settings().get("projection_mode", "Perspective")
        if hasattr(self.plotter, "renderer") and hasattr(
            self.plotter.renderer,  # type: ignore[union-attr]
            "GetActiveCamera",
        ):
            vcam = self.plotter.renderer.GetActiveCamera()  # type: ignore[union-attr]
            if vcam:
                vcam.SetParallelProjection(proj_mode == "Orthographic")
                try:
                    # Force a render so the change is visible immediately
                    self.plotter.render()  # type: ignore[union-attr]
                except (AttributeError, RuntimeError, TypeError) as e:
                    logging.warning(f"Render failed: {e}")

        # Re-display if AtomID or other atom info is shown
        if self.atom_info_display_mode is not None:
            self.show_all_atom_info()

        # Update menu text and state depending on molecule type
        self.update_atom_id_menu_text()
        self.update_atom_id_menu_state()

    def _add_3d_atom_glyphs(
        self,
        mol_to_draw: Chem.Mol,
        conf: Chem.Conformer,
        sym: List[str],
        col: np.ndarray,
        current_style: str,
        is_lighting_enabled: bool,
        mesh_props: Dict[str, Any],
    ) -> None:
        """Render atom spheres with element colors and radii."""
        # Set atom radii based on style
        if current_style == "cpk":
            atom_scale = self.host.init_manager.settings.get("cpk_atom_scale", 1.0)
            resolution = self.host.init_manager.settings.get("cpk_resolution", 32)

            # Safe VDW lookup to handle custom elements like 'Bq'
            def get_safe_rvdw(s: str) -> float:
                """Return safe van der Waals radius for element symbol with fallback."""
                try:
                    r = pt.GetRvdw(pt.GetAtomicNumber(s))
                    return r if r > 0.1 else 1.5
                except (AttributeError, RuntimeError, TypeError, ValueError):
                    return 1.5

            rad = np.array([get_safe_rvdw(s) * atom_scale for s in sym])
        elif current_style == "wireframe":
            # Atoms not drawn in wireframe mode
            resolution = self.host.init_manager.settings.get("wireframe_resolution", 6)
            rad = np.array([0.01 for s in sym])  # Minimal value (not used)
        elif current_style == "stick":
            atom_radius = self.host.init_manager.settings.get(
                "stick_bond_radius", 0.15
            )  # Use bond radius for atoms
            resolution = self.host.init_manager.settings.get("stick_resolution", 16)
            rad = np.array([atom_radius for s in sym])
        else:  # ball_and_stick
            atom_scale = self.host.init_manager.settings.get(
                "ball_stick_atom_scale", 1.0
            )
            resolution = self.host.init_manager.settings.get(
                "ball_stick_resolution", 16
            )
            rad = np.array([VDW_DISPLAY_RADII.get(s, 0.4) * atom_scale for s in sym])

        self.glyph_source = pv.PolyData(self.atom_positions_3d)
        self.glyph_source["colors"] = col
        self.glyph_source["radii"] = rad

        # Do not draw atoms in wireframe mode
        if current_style != "wireframe":
            # Split terminal multiple bond atoms in Stick mode
            if current_style == "stick":
                # Detect terminal atoms with multiple bonds
                split_atoms = []  # (atom_idx, bond_order, offset_vecs)
                skip_atoms = set()  # Indices of atoms to skip

                for i in range(mol_to_draw.GetNumAtoms()):
                    atom = mol_to_draw.GetAtomWithIdx(i)
                    if atom.GetDegree() == 1:  # Terminal atom
                        bonds = atom.GetBonds()
                        if len(bonds) == 1:
                            bond = bonds[0]
                            bond_type = bond.GetBondType()

                            if bond_type in [
                                Chem.BondType.DOUBLE,
                                Chem.BondType.TRIPLE,
                            ]:
                                # Found terminal atom with multiple bond
                                # Get adjacent atom
                                other_idx = (
                                    bond.GetBeginAtomIdx()
                                    if bond.GetEndAtomIdx() == i
                                    else bond.GetEndAtomIdx()
                                )

                                # Calculate bond vector
                                pos_i = np.array(conf.GetAtomPosition(i))
                                pos_other = np.array(conf.GetAtomPosition(other_idx))
                                bond_vec = pos_i - pos_other
                                bond_length = np.linalg.norm(bond_vec)

                                if bond_length > 0:
                                    bond_unit = bond_vec / bond_length

                                    # Use same offset direction as bond drawing for double bonds
                                    if bond_type == Chem.BondType.DOUBLE:
                                        offset_dir1 = (
                                            self._calculate_double_bond_offset(
                                                mol_to_draw, bond, conf
                                            )
                                        )
                                    else:
                                        # Use same logic as bond drawing for triple bonds
                                        v_arb = np.array([0, 0, 1])
                                        if np.allclose(
                                            np.abs(np.dot(bond_unit, v_arb)), 1.0
                                        ):
                                            v_arb = np.array([0, 1, 0])
                                        offset_dir1 = np.cross(bond_unit, v_arb)
                                        offset_dir1 /= np.linalg.norm(offset_dir1)

                                    # Get offset and radius for multiple bonds (matching bond drawing)
                                    try:
                                        cyl_radius = (
                                            self.host.init_manager.settings.get(
                                                "stick_bond_radius", 0.15
                                            )
                                        )
                                        if bond_type == Chem.BondType.DOUBLE:
                                            radius_factor = (
                                                self.host.init_manager.settings.get(
                                                    "stick_double_bond_radius_factor",
                                                    0.60,
                                                )
                                            )
                                            offset_factor = (
                                                self.host.init_manager.settings.get(
                                                    "stick_double_bond_offset_factor",
                                                    1.5,
                                                )
                                            )
                                            # Double bond: use s_double / 2
                                            offset_distance = (
                                                cyl_radius * offset_factor / 2
                                            )
                                        else:  # TRIPLE
                                            radius_factor = (
                                                self.host.init_manager.settings.get(
                                                    "stick_triple_bond_radius_factor",
                                                    0.40,
                                                )
                                            )
                                            offset_factor = (
                                                self.host.init_manager.settings.get(
                                                    "stick_triple_bond_offset_factor",
                                                    1.0,
                                                )
                                            )
                                            # Triple bond: use s_triple without division
                                            offset_distance = cyl_radius * offset_factor

                                        # Same calculation as bond drawing
                                        sphere_radius = cyl_radius * radius_factor
                                    except (
                                        AttributeError,
                                        RuntimeError,
                                        TypeError,
                                        ValueError,
                                    ):
                                        sphere_radius = 0.09  # Default values
                                        offset_distance = 0.15  # Default values

                                    if bond_type == Chem.BondType.DOUBLE:
                                        # Double bond: split into 2
                                        offset_vecs = [
                                            offset_dir1 * offset_distance,
                                            -offset_dir1 * offset_distance,
                                        ]
                                        split_atoms.append(
                                            (i, 2, offset_vecs, sphere_radius)
                                        )
                                    else:  # TRIPLE
                                        # Triple bond: split into 3 (center + two sides)
                                        # Same arrangement as bond drawing
                                        offset_vecs = [
                                            np.array([0, 0, 0]),  # Center
                                            offset_dir1 * offset_distance,  # +side
                                            -offset_dir1 * offset_distance,  # -side
                                        ]
                                        split_atoms.append(
                                            (i, 3, offset_vecs, sphere_radius)
                                        )

                                    skip_atoms.add(i)

                # Create new positions if atoms are split
                if split_atoms:
                    new_positions = []
                    new_colors = []
                    new_radii = []

                    # Add normal atoms (excluding skip list)
                    if self.atom_positions_3d is None:
                        logging.warning(
                            "atom_positions_3d is None in _add_3d_atom_glyphs"
                        )
                        return
                    for i in range(len(self.atom_positions_3d)):
                        if i not in skip_atoms:
                            new_positions.append(self.atom_positions_3d[i])
                            new_colors.append(col[i])
                            new_radii.append(rad[i])

                    # Add split atoms
                    # Use calculated sphere_radius (with radius_factor applied)
                    for atom_idx, _bond_order, offset_vecs, s_radius in split_atoms:
                        pos = self.atom_positions_3d[atom_idx]
                        # Get radius from bond (calculated above)
                        for offset_vec in offset_vecs:
                            new_positions.append(pos + offset_vec)
                            new_colors.append(col[atom_idx])
                            new_radii.append(s_radius)

                    # Create PolyData at new positions
                    glyph_source = pv.PolyData(np.array(new_positions))
                    glyph_source["colors"] = np.array(new_colors)
                    glyph_source["radii"] = np.array(new_radii)
                else:
                    glyph_source = self.glyph_source
            else:
                glyph_source = self.glyph_source

            glyphs = glyph_source.glyph(
                scale="radii",
                geom=pv.Sphere(
                    radius=1.0, theta_resolution=resolution, phi_resolution=resolution
                ),
                orient=False,
            )

            if is_lighting_enabled:
                self.atom_actor = self.plotter.add_mesh(  # type: ignore[union-attr]
                    glyphs, scalars="colors", rgb=True, **mesh_props
                )
            else:
                self.atom_actor = self.plotter.add_mesh(  # type: ignore[union-attr]
                    glyphs,
                    scalars="colors",
                    rgb=True,
                    style="surface",
                    show_edges=True,
                    edge_color="grey",
                    **mesh_props,
                )
                self.atom_actor.GetProperty().SetEdgeOpacity(0.3)

            # Record atom color info
            for i, atom_color in enumerate(col):
                atom_rgb = [int(c * 255) for c in atom_color]
                self._3d_color_map[f"atom_{i}"] = atom_rgb

    def _add_3d_bond_cylinders(
        self,
        mol_to_draw: Any,
        conf: Any,
        col: Any,
        current_style: str,
        mesh_props: Dict[str, Any],
    ) -> None:
        """Render bond cylinders between connected atoms."""
        # Draw bonds (ball_and_stick, wireframe, stick)
        if current_style in ["ball_and_stick", "wireframe", "stick"]:
            # Set bond radius and resolution based on style
            if current_style == "wireframe":
                cyl_radius = self.host.init_manager.settings.get(
                    "wireframe_bond_radius", 0.02
                )
                bond_resolution = self.host.init_manager.settings.get(
                    "wireframe_resolution", 6
                )
            elif current_style == "stick":
                cyl_radius = self.host.init_manager.settings.get(
                    "stick_bond_radius", 0.15
                )
                bond_resolution = self.host.init_manager.settings.get(
                    "stick_resolution", 16
                )
            else:  # ball_and_stick
                cyl_radius = self.host.init_manager.settings.get(
                    "ball_stick_bond_radius", 0.1
                )
                bond_resolution = self.host.init_manager.settings.get(
                    "ball_stick_resolution", 16
                )

            # Common color for Ball and Stick
            bs_bond_rgb = [127, 127, 127]
            if current_style == "ball_and_stick":
                try:
                    bs_hex = self.host.init_manager.settings.get(
                        "ball_stick_bond_color", "#7F7F7F"
                    )
                    q = QColor(bs_hex)
                    bs_bond_rgb = [q.red(), q.green(), q.blue()]
                except (AttributeError, RuntimeError, TypeError, ValueError) as e:
                    logging.warning(f"Failed to load bond color from settings: {e}")

            # Lists for batch processing
            all_points = []
            all_lines = []
            all_radii = []
            all_colors = []  # Cell data (one per line segment)

            current_point_idx = 0
            bond_counter = 0

            for bond in mol_to_draw.GetBonds():
                begin_atom_idx = bond.GetBeginAtomIdx()
                end_atom_idx = bond.GetEndAtomIdx()
                sp = np.array(conf.GetAtomPosition(begin_atom_idx))
                ep = np.array(conf.GetAtomPosition(end_atom_idx))
                bt = bond.GetBondType()
                d = ep - sp
                h = np.linalg.norm(d)
                if h == 0:
                    continue

                # Bond colors
                begin_color = col[begin_atom_idx]
                end_color = col[end_atom_idx]
                begin_color_rgb = [int(c * 255) for c in begin_color]
                end_color_rgb = [int(c * 255) for c in end_color]

                # Check for plugin override
                bond_idx = bond.GetIdx()
                # Override handling: if set, force both ends and uniform color to this value
                if bond_idx in self._plugin_bond_color_overrides:
                    try:
                        # Expecting hex string
                        hex_c = self._plugin_bond_color_overrides[bond_idx]
                        c_obj = QColor(hex_c)
                        ov_rgb = [c_obj.red(), c_obj.green(), c_obj.blue()]
                        begin_color_rgb = ov_rgb
                        end_color_rgb = ov_rgb
                    except (
                        AttributeError,
                        RuntimeError,
                        TypeError,
                        ValueError,
                        KeyError,
                    ):  # [COLOR] QColor parse may fail on invalid hex; skip bond color override silently.
                        logging.debug("Suppressed non-critical error", exc_info=True)

                # Determine effective uniform color for this bond
                local_bs_bond_rgb = (
                    begin_color_rgb
                    if bond_idx in self._plugin_bond_color_overrides
                    else bs_bond_rgb
                )

                # Helper to add segments
                def add_segment(p1: Any, p2: Any, radius: Any, color_rgb: Any) -> None:
                    """Add colored cylinder segment to bond mesh."""
                    nonlocal current_point_idx
                    all_points.append(p1)
                    all_points.append(p2)
                    all_lines.append([2, current_point_idx, current_point_idx + 1])
                    all_radii.append(radius)
                    all_radii.append(radius)
                    all_colors.append(color_rgb)
                    current_point_idx += 2

                # Get CPK bond color setting once for all bond types
                use_cpk_bond = self.host.init_manager.settings.get(
                    "ball_stick_use_cpk_bond_color", False
                )
                # If overwritten, treat as if we want to show that color (effectively behave like CPK_Split but with same color, or Uniform).
                # To be robust, if overwritten, we can force "use_cpk_bond" logic but with our same colors?
                # Actually, if overridden, we probably want the whole bond to be that color.

                is_overridden = bond_idx in self._plugin_bond_color_overrides

                # Every bond type other than double or triple (single, aromatic,
                # dative, zero, ...) is drawn as one cylinder, so coordination
                # bonds read from MOL/SDF files are not silently dropped.
                if bt not in (
                    Chem.rdchem.BondType.DOUBLE,
                    Chem.rdchem.BondType.TRIPLE,
                ):
                    if (
                        current_style == "ball_and_stick"
                        and not use_cpk_bond
                        and not is_overridden
                    ):
                        # Single segment (Uniform color)
                        add_segment(sp, ep, cyl_radius, local_bs_bond_rgb)
                        self._3d_color_map[f"bond_{bond_counter}"] = local_bs_bond_rgb
                    else:
                        # Split segments (CPK split colors OR Overridden uniform)
                        # If overridden, begin/end are same, so this produces a uniform looking bond split in middle
                        mid_point = (sp + ep) / 2
                        add_segment(sp, mid_point, cyl_radius, begin_color_rgb)
                        add_segment(mid_point, ep, cyl_radius, end_color_rgb)
                        self._3d_color_map[f"bond_{bond_counter}_start"] = (
                            begin_color_rgb
                        )
                        self._3d_color_map[f"bond_{bond_counter}_end"] = end_color_rgb

                else:
                    # Calculate multiple bond parameters
                    v1 = d / h
                    # Apply radius factor per model
                    if current_style == "ball_and_stick":
                        double_radius_factor = self.host.init_manager.settings.get(
                            "ball_stick_double_bond_radius_factor", 0.8
                        )
                        triple_radius_factor = self.host.init_manager.settings.get(
                            "ball_stick_triple_bond_radius_factor", 0.75
                        )
                    elif current_style == "wireframe":
                        double_radius_factor = self.host.init_manager.settings.get(
                            "wireframe_double_bond_radius_factor", 0.8
                        )
                        triple_radius_factor = self.host.init_manager.settings.get(
                            "wireframe_triple_bond_radius_factor", 0.75
                        )
                    elif current_style == "stick":
                        double_radius_factor = self.host.init_manager.settings.get(
                            "stick_double_bond_radius_factor", 0.60
                        )
                        triple_radius_factor = self.host.init_manager.settings.get(
                            "stick_triple_bond_radius_factor", 0.40
                        )
                    else:
                        double_radius_factor = 1.0
                        triple_radius_factor = 0.75

                    # Get offset factor from settings (per model)
                    if current_style == "ball_and_stick":
                        double_offset_factor = self.host.init_manager.settings.get(
                            "ball_stick_double_bond_offset_factor", 2.0
                        )
                        triple_offset_factor = self.host.init_manager.settings.get(
                            "ball_stick_triple_bond_offset_factor", 2.0
                        )
                    elif current_style == "wireframe":
                        double_offset_factor = self.host.init_manager.settings.get(
                            "wireframe_double_bond_offset_factor", 3.0
                        )
                        triple_offset_factor = self.host.init_manager.settings.get(
                            "wireframe_triple_bond_offset_factor", 3.0
                        )
                    elif current_style == "stick":
                        double_offset_factor = self.host.init_manager.settings.get(
                            "stick_double_bond_offset_factor", 1.5
                        )
                        triple_offset_factor = self.host.init_manager.settings.get(
                            "stick_triple_bond_offset_factor", 1.0
                        )
                    else:
                        double_offset_factor = 2.0
                        triple_offset_factor = 2.0

                    if bt == Chem.rdchem.BondType.DOUBLE:
                        r = cyl_radius * double_radius_factor
                        off_dir = self._calculate_double_bond_offset(
                            mol_to_draw, bond, conf
                        )
                        s_double = cyl_radius * double_offset_factor

                        p1_start = sp + off_dir * (s_double / 2)
                        p1_end = ep + off_dir * (s_double / 2)
                        p2_start = sp - off_dir * (s_double / 2)
                        p2_end = ep - off_dir * (s_double / 2)

                        if (
                            current_style == "ball_and_stick"
                            and not use_cpk_bond
                            and not is_overridden
                        ):
                            add_segment(p1_start, p1_end, r, local_bs_bond_rgb)
                            add_segment(p2_start, p2_end, r, local_bs_bond_rgb)
                            self._3d_color_map[f"bond_{bond_counter}_1"] = (
                                local_bs_bond_rgb
                            )
                            self._3d_color_map[f"bond_{bond_counter}_2"] = (
                                local_bs_bond_rgb
                            )
                        else:
                            mid1 = (p1_start + p1_end) / 2
                            mid2 = (p2_start + p2_end) / 2
                            add_segment(p1_start, mid1, r, begin_color_rgb)
                            add_segment(mid1, p1_end, r, end_color_rgb)
                            add_segment(p2_start, mid2, r, begin_color_rgb)
                            add_segment(mid2, p2_end, r, end_color_rgb)
                            self._3d_color_map[f"bond_{bond_counter}_1_start"] = (
                                begin_color_rgb
                            )
                            self._3d_color_map[f"bond_{bond_counter}_1_end"] = (
                                end_color_rgb
                            )
                            self._3d_color_map[f"bond_{bond_counter}_2_start"] = (
                                begin_color_rgb
                            )
                            self._3d_color_map[f"bond_{bond_counter}_2_end"] = (
                                end_color_rgb
                            )

                    elif bt == Chem.rdchem.BondType.TRIPLE:
                        r = cyl_radius * triple_radius_factor
                        v_arb = np.array([0, 0, 1])
                        if np.allclose(np.abs(np.dot(v1, v_arb)), 1.0):
                            v_arb = np.array([0, 1, 0])
                        off_dir = np.cross(v1, v_arb)
                        off_dir /= np.linalg.norm(off_dir)
                        s_triple = cyl_radius * triple_offset_factor

                        # Center
                        if (
                            current_style == "ball_and_stick"
                            and not use_cpk_bond
                            and not is_overridden
                        ):
                            add_segment(sp, ep, r, local_bs_bond_rgb)
                            self._3d_color_map[f"bond_{bond_counter}_1"] = (
                                local_bs_bond_rgb
                            )
                        else:
                            mid = (sp + ep) / 2
                            add_segment(sp, mid, r, begin_color_rgb)
                            add_segment(mid, ep, r, end_color_rgb)
                            self._3d_color_map[f"bond_{bond_counter}_1_start"] = (
                                begin_color_rgb
                            )
                            self._3d_color_map[f"bond_{bond_counter}_1_end"] = (
                                end_color_rgb
                            )

                        # Sides
                        for sign in [1, -1]:
                            offset = off_dir * s_triple * sign
                            p_start = sp + offset
                            p_end = ep + offset

                            if (
                                current_style == "ball_and_stick"
                                and not use_cpk_bond
                                and not is_overridden
                            ):
                                add_segment(p_start, p_end, r, local_bs_bond_rgb)
                                suffix = "_2" if sign == 1 else "_3"
                                self._3d_color_map[f"bond_{bond_counter}{suffix}"] = (
                                    local_bs_bond_rgb
                                )
                            else:
                                mid = (p_start + p_end) / 2
                                add_segment(p_start, mid, r, begin_color_rgb)
                                add_segment(mid, p_end, r, end_color_rgb)
                                suffix = "_2" if sign == 1 else "_3"
                                self._3d_color_map[
                                    f"bond_{bond_counter}{suffix}_start"
                                ] = begin_color_rgb
                                self._3d_color_map[
                                    f"bond_{bond_counter}{suffix}_end"
                                ] = end_color_rgb

                bond_counter += 1

            # Generate and draw geometry
            if all_points:
                # Create PolyData
                bond_pd = pv.PolyData(np.array(all_points), lines=np.hstack(all_lines))

                # Add data
                bond_pd.point_data["radii"] = np.array(all_radii)
                bond_pd.cell_data["colors"] = np.array(all_colors, dtype=np.uint8)

                # Tube filter
                # n_sides corresponds to theta_resolution in Cylinder
                tube = bond_pd.tube(
                    scalars="radii",
                    absolute=True,
                    radius_factor=1.0,
                    n_sides=bond_resolution,
                    capping=True,
                )

                # Add to plotter
                self.plotter.add_mesh(tube, scalars="colors", rgb=True, **mesh_props)  # type: ignore[union-attr]

    def _add_3d_aromatic_rings(
        self, mol_to_draw: Any, current_style: str, mesh_props: Dict[str, Any]
    ) -> None:
        """Render aromatic ring circle toroids in 3D viewport."""
        # Aromatic ring circles display
        display_aromatic = self.host.init_manager.settings.get(
            "display_aromatic_circles_3d", False
        )
        # Check if Kekulé is enabled (safety check, should be already handled in draw_molecule_3d)
        if self.host.init_manager.settings.get("display_kekule_3d", False):
            display_aromatic = False

        if display_aromatic:
            try:
                ring_info = mol_to_draw.GetRingInfo()
                aromatic_rings = []

                # Find aromatic rings
                for ring, ring_bonds in zip(
                    ring_info.AtomRings(), ring_info.BondRings()
                ):
                    # By its bonds: a ring between aromatic rings, as in
                    # biphenylene, has only aromatic atoms too.
                    is_aromatic = all(
                        mol_to_draw.GetBondWithIdx(idx).GetIsAromatic()
                        for idx in ring_bonds
                    )
                    if is_aromatic:
                        aromatic_rings.append(ring)

                # Draw circles for aromatic rings
                for ring in aromatic_rings:
                    # Get atom positions
                    if self.atom_positions_3d is None:
                        logging.warning(
                            "atom_positions_3d is None in _update_atom_glyphs_internal"
                        )
                        continue
                    ring_positions = [self.atom_positions_3d[idx] for idx in ring]
                    ring_positions_np = np.array(ring_positions)

                    # Calculate ring center
                    center = np.mean(ring_positions_np, axis=0)

                    # Calculate ring normal using PCA or cross product
                    # Use first 3 atoms to get two vectors
                    if len(ring) >= 3:
                        v1 = ring_positions_np[1] - ring_positions_np[0]
                        v2 = ring_positions_np[2] - ring_positions_np[0]
                        normal = np.cross(v1, v2)
                        normal_length = np.linalg.norm(normal)
                        if normal_length > 0:
                            normal = normal / normal_length
                        else:
                            normal = np.array([0, 0, 1])
                    else:
                        normal = np.array([0, 0, 1])

                    # Calculate ring radius (average distance from center)
                    distances = [
                        np.linalg.norm(pos - center) for pos in ring_positions_np
                    ]
                    ring_radius = np.mean(distances) * 0.55  # Slightly smaller

                    # Get bond radius from current style settings for torus thickness
                    if current_style == "stick":
                        bond_radius = self.host.init_manager.settings.get(
                            "stick_bond_radius", 0.15
                        )
                    elif current_style == "ball_and_stick":
                        bond_radius = self.host.init_manager.settings.get(
                            "ball_stick_bond_radius", 0.1
                        )
                    elif current_style == "wireframe":
                        bond_radius = self.host.init_manager.settings.get(
                            "wireframe_bond_radius", 0.02
                        )
                    else:
                        bond_radius = 0.1  # Default
                    # Apply user-defined thickness factor (default 0.6)
                    thickness_factor = self.host.init_manager.settings.get(
                        "aromatic_torus_thickness_factor", 0.6
                    )
                    tube_radius = bond_radius * thickness_factor
                    theta = np.linspace(0, 2.2 * np.pi, 64)
                    circle_x = ring_radius * np.cos(theta)
                    circle_y = ring_radius * np.sin(theta)
                    circle_z = np.zeros_like(theta)
                    circle_points = np.c_[circle_x, circle_y, circle_z]

                    # Create line from points
                    circle_line = pv.Spline(circle_points, n_points=64).tube(
                        radius=tube_radius, n_sides=16
                    )

                    # Rotate torus to align with ring plane
                    # Default torus is in XY plane (normal = [0, 0, 1])
                    default_normal = np.array([0, 0, 1])

                    # Calculate rotation axis and angle
                    if not np.allclose(normal, default_normal) and not np.allclose(
                        normal, -default_normal
                    ):
                        axis = np.cross(default_normal, normal)
                        axis_length = np.linalg.norm(axis)
                        if axis_length > 0:
                            axis = axis / axis_length
                            angle = np.arccos(
                                np.clip(np.dot(default_normal, normal), -1.0, 1.0)
                            )
                            angle_deg = np.degrees(angle)

                            # Rotate torus
                            circle_line = circle_line.rotate_vector(
                                axis, angle_deg, point=[0, 0, 0]
                            )

                    # Translate to ring center
                    circle_line = circle_line.translate(center)

                    # Get torus color from bond color settings
                    # Calculate most common atom type in ring for CPK color
                    from collections import Counter

                    atom_symbols = [
                        mol_to_draw.GetAtomWithIdx(idx).GetSymbol() for idx in ring
                    ]
                    most_common_symbol = (
                        Counter(atom_symbols).most_common(1)[0][0]
                        if atom_symbols
                        else None
                    )

                    if current_style == "ball_and_stick":
                        # Check if using CPK bond colors
                        use_cpk = self.host.init_manager.settings.get(
                            "ball_stick_use_cpk_bond_color", False
                        )
                        if use_cpk:
                            # Use CPK color of most common atom type in ring
                            if most_common_symbol:
                                cpk_color = CPK_COLORS_PV.get(
                                    most_common_symbol, [0.5, 0.5, 0.5]
                                )
                                torus_color = cpk_color
                            else:
                                torus_color = [0.5, 0.5, 0.5]
                        else:
                            # Use Ball & Stick bond color setting
                            bond_hex = self.host.init_manager.settings.get(
                                "ball_stick_bond_color", "#7F7F7F"
                            )
                            q = QColor(bond_hex)
                            torus_color = [
                                q.red() / 255.0,
                                q.green() / 255.0,
                                q.blue() / 255.0,
                            ]
                    else:
                        # For Wireframe and Stick, use CPK color of most common atom
                        if most_common_symbol:
                            cpk_color = CPK_COLORS_PV.get(
                                most_common_symbol, [0.5, 0.5, 0.5]
                            )
                            torus_color = cpk_color
                        else:
                            torus_color = [0.5, 0.5, 0.5]

                    self.plotter.add_mesh(circle_line, color=torus_color, **mesh_props)  # type: ignore[union-attr]

            except (AttributeError, RuntimeError, TypeError, ValueError) as e:
                logging.warning(f"Error rendering aromatic circles: {e}")

    def _label_kwargs(self, kind: str) -> Dict[str, Any]:
        """add_point_labels style arguments for one label kind, from settings."""
        settings = getattr(getattr(self.host, "init_manager", None), "settings", None)
        return label_kwargs(settings, kind)

    def _add_3d_labels(self, mol: Any, mol_to_draw: Any) -> None:
        """Render chiral and E/Z stereochemistry labels in the 3D scene."""
        if getattr(self, "show_chiral_labels", False):
            try:
                # Calculate chiral centers from 3D coordinates
                chiral_centers = stereocenter_labels(mol)
                wrong = getattr(self, "chirality_mismatches", {}) or {}
                drawn = getattr(self, "chirality_drawn", {}) or {}
                for name in ("chiral_labels", "chiral_labels_wrong"):
                    try:
                        self.plotter.remove_actor(name)  # type: ignore[arg-type, union-attr]
                    except (AttributeError, RuntimeError, TypeError) as e:
                        logging.debug("Suppressed exception: %s", e)
                if chiral_centers and self.atom_positions_3d is not None:
                    groups: Dict[bool, Tuple[List[Any], List[str]]] = {
                        False: ([], []),
                        True: ([], []),
                    }
                    for idx, lbl in chiral_centers:
                        is_wrong = idx in wrong and lbl != drawn.get(idx)
                        pts, labels = groups[is_wrong]
                        pts.append(self.atom_positions_3d[idx].copy())
                        labels.append(lbl)
                    for is_wrong, (pts, labels) in groups.items():
                        if not pts:
                            continue
                        style = self._label_kwargs("chiral")
                        if is_wrong:
                            style["text_color"] = WRONG_CHIRAL_COLOR
                        self.plotter.add_point_labels(  # type: ignore[union-attr]
                            np.array(pts),
                            labels,
                            point_size=0,
                            name="chiral_labels_wrong" if is_wrong else "chiral_labels",
                            always_visible=True,
                            shape="rect",
                            tolerance=0.01,
                            show_points=False,
                            **style,
                        )
                elif chiral_centers:
                    logging.warning("atom_positions_3d is None in _add_3d_labels")
            except (AttributeError, RuntimeError, TypeError, ValueError) as e:
                self.host.statusBar().showMessage(f"3D chiral label drawing error: {e}")  # type: ignore[union-attr]

        # Also display E/Z labels
        if getattr(self, "show_chiral_labels", False):
            try:
                # If we drew a kekulized molecule use it for E/Z detection so
                # E/Z labels reflect Kekulé rendering; pass mol_to_draw as the
                # molecule to scan for bond stereochemistry.
                self.show_ez_labels_3d(mol)
            except (AttributeError, RuntimeError, TypeError, ValueError) as e:
                self.host.statusBar().showMessage(f"3D E/Z label drawing error: {e}")  # type: ignore[union-attr]

    def _calculate_double_bond_offset(
        self, mol: Any, bond: Any, conf: Any
    ) -> np.ndarray:
        """
        Calculate double bond offset direction.
        Consider other bonds of connected atoms to keep it planar.
        """
        begin_atom = mol.GetAtomWithIdx(bond.GetBeginAtomIdx())
        end_atom = mol.GetAtomWithIdx(bond.GetEndAtomIdx())

        begin_pos = np.array(conf.GetAtomPosition(bond.GetBeginAtomIdx()))
        end_pos = np.array(conf.GetAtomPosition(bond.GetEndAtomIdx()))

        bond_vec = end_pos - begin_pos
        bond_length = np.linalg.norm(bond_vec)
        if bond_length == 0:
            # Fallback: Z-axis reference
            return np.array([0, 0, 1])  # type: ignore[no-any-return]

        bond_unit = bond_vec / bond_length

        # Check neighbors of both terminal atoms
        begin_neighbors = []
        end_neighbors = []

        for neighbor in begin_atom.GetNeighbors():
            if neighbor.GetIdx() != bond.GetEndAtomIdx():
                neighbor_pos = np.array(conf.GetAtomPosition(neighbor.GetIdx()))
                begin_neighbors.append(neighbor_pos)

        for neighbor in end_atom.GetNeighbors():
            if neighbor.GetIdx() != bond.GetBeginAtomIdx():
                neighbor_pos = np.array(conf.GetAtomPosition(neighbor.GetIdx()))
                end_neighbors.append(neighbor_pos)

        # Calculate plane normal vector
        normal_candidates = []

        # Estimate plane from start atom's neighbors
        if len(begin_neighbors) >= 1:
            for neighbor_pos in begin_neighbors:
                vec_to_neighbor = neighbor_pos - begin_pos
                if np.linalg.norm(vec_to_neighbor) > 1e-6:
                    # Normal to the plane is the cross product of bond_vec and neighbor_vec
                    normal = np.cross(bond_vec, vec_to_neighbor)
                    norm_length = np.linalg.norm(normal)
                    if norm_length > 1e-6:
                        normal_candidates.append(normal / norm_length)

        # Estimate plane from neighbors of the end atom
        if len(end_neighbors) >= 1:
            for neighbor_pos in end_neighbors:
                vec_to_neighbor = neighbor_pos - end_pos
                if np.linalg.norm(vec_to_neighbor) > 1e-6:
                    # Cross product of bond_vec and neighbor_vec is the plane normal
                    normal = np.cross(bond_vec, vec_to_neighbor)
                    norm_length = np.linalg.norm(normal)
                    if norm_length > 1e-6:
                        normal_candidates.append(normal / norm_length)

        # If multiple normal vectors exist, take the average
        if normal_candidates:
            # Adjust so the dot product with the first vector is positive for consistent direction
            reference_normal = normal_candidates[0]
            aligned_normals = []

            for normal in normal_candidates:
                if np.dot(normal, reference_normal) < 0:
                    normal = -normal
                aligned_normals.append(normal)

            avg_normal = np.mean(aligned_normals, axis=0)
            norm_length = np.linalg.norm(avg_normal)
            if norm_length > 1e-6:
                avg_normal /= norm_length

                # Set offset direction perpendicular to normal and bond vectors
                offset_dir = np.cross(bond_unit, avg_normal)
                offset_length = np.linalg.norm(offset_dir)
                if offset_length > 1e-6:
                    return offset_dir / offset_length  # type: ignore[no-any-return]

        # Fallback: Arbitrary direction perpendicular to the bond vector
        v_arb = np.array([0, 0, 1])
        if np.allclose(np.abs(np.dot(bond_unit, v_arb)), 1.0):
            v_arb = np.array([0, 1, 0])

        off_dir = np.cross(bond_unit, v_arb)
        off_dir /= np.linalg.norm(off_dir)
        return off_dir  # type: ignore[no-any-return]

    def show_ez_labels_3d(self, mol: Chem.Mol) -> None:
        """Display E/Z labels in 3D view (using RDKit stereochemistry determination)"""
        if not mol:
            return

        # Remove existing E/Z labels
        for actor_name in ("ez_labels", "ez_labels_wrong"):
            if (
                hasattr(self.plotter, "renderer")
                and actor_name in self.plotter.renderer.actors  # type: ignore[union-attr]
            ):
                try:
                    self.plotter.remove_actor(actor_name)  # type: ignore[arg-type, union-attr]
                except (AttributeError, RuntimeError, TypeError) as e:
                    logging.warning("Failed to remove EZ labels: %s", e)

        pts: List[Any] = []
        labels: List[str] = []
        wrong_pts: List[Any] = []
        wrong_labels: List[str] = []
        wrong = getattr(self, "ez_mismatches", {}) or {}
        drawn = getattr(self, "ez_drawn", {}) or {}

        # Check if 3D coordinates exist
        if mol.GetNumConformers() == 0:
            return

        conf = mol.GetConformer()

        # E/Z read from the 3D coordinates with the CIP labeller the stereo
        # check uses, so every label shows the real 3D configuration (a bond
        # that differs from the 2D label is shown in red, never as "?").
        try:
            ez_3d = actual_ez(mol)
        except (RuntimeError, ValueError):
            logging.warning("E/Z perception from 3D failed", exc_info=True)
            ez_3d = {}

        for bond in mol.GetBonds():
            idx = bond.GetIdx()
            label = ez_3d.get(idx)
            if label is None and idx not in wrong:
                continue
            p1 = conf.GetAtomPosition(bond.GetBeginAtomIdx())
            p2 = conf.GetAtomPosition(bond.GetEndAtomIdx())
            center_pos = (
                np.array([p1.x, p1.y, p1.z]) + np.array([p2.x, p2.y, p2.z])
            ) / 2
            if idx in wrong and (label is None or label != drawn.get(idx)):
                # The actual 3D label; "?" only if E/Z was lost entirely.
                wrong_pts.append(center_pos)
                wrong_labels.append(label or "?")
            elif label is not None:
                pts.append(center_pos)
                labels.append(label)

        if wrong_pts:
            style = self._label_kwargs("ez")
            style["text_color"] = WRONG_CHIRAL_COLOR
            self.plotter.add_point_labels(  # type: ignore[union-attr]
                np.array(wrong_pts),
                wrong_labels,
                point_size=0,
                name="ez_labels_wrong",
                always_visible=True,
                shape="rect",
                tolerance=0.01,
                show_points=False,
                **style,
            )

        if pts and labels:
            self.plotter.add_point_labels(  # type: ignore[union-attr]
                np.array(pts),
                labels,
                point_size=0,
                name="ez_labels",
                always_visible=True,
                shape="rect",
                tolerance=0.01,
                show_points=False,
                **self._label_kwargs("ez"),
            )

    def toggle_chiral_labels_display(self, checked: bool) -> None:
        """Toggle chiral label display based on View menu action"""
        self.show_chiral_labels = checked

        if self.current_mol:
            self.draw_molecule_3d(self.current_mol)

        if checked:
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                "Chiral labels: will be (re)computed after Convert 2D to 3D."
            )
        else:
            self.host.statusBar().showMessage("Chiral labels disabled.")  # type: ignore[union-attr]

    def update_chiral_labels(self) -> None:
        """Calculate chiral centers and set/clear R/S labels on 2D AtomItems.
        Prefer 3D (self.current_mol) if available; otherwise use RDKit mol from 2D.
        """
        # First clear labels from all items
        for item in self.host.init_manager.scene.atom_items.values():
            if item:
                item.chiral_label = None

        if not self.show_chiral_labels:
            self.host.init_manager.scene.update()
            return

        # Use 3D RDKit Mol with conformer
        mol_for_chirality = None
        if getattr(self, "current_mol", None) is not None:
            mol_for_chirality = self.current_mol
        else:
            return

        if mol_for_chirality is None or mol_for_chirality.GetNumAtoms() == 0:
            self.host.init_manager.scene.update()
            return

        try:
            # --- IMPORTANT: if 3D conformer exists, use it to assign chiral tags ---
            if mol_for_chirality.GetNumConformers() > 0:
                # Set chiral tags from 3D coordinates using confId=0
                try:
                    Chem.AssignAtomChiralTagsFromStructure(mol_for_chirality, confId=0)
                except (AttributeError, RuntimeError, TypeError, ValueError) as e:
                    logging.warning(f"AssignAtomChiralTagsFromStructure failed: {e}")

            # Drop the tags of atoms that are no stereocenters
            Chem.AssignStereochemistry(mol_for_chirality, cleanIt=True, force=True)

            # Get chiral centers (list of (idx, 'R'/'S'/'?'))
            chiral_centers = stereocenter_labels(mol_for_chirality)

            # Mapping from RDKit atom index to editor atom_id
            rdkit_idx_to_my_id = {}
            for atom in mol_for_chirality.GetAtoms():
                if atom.HasProp("_original_atom_id"):
                    rdkit_idx_to_my_id[atom.GetIdx()] = atom.GetIntProp(
                        "_original_atom_id"
                    )

            # Set found chiral centers to corresponding AtomItems
            for idx, label in chiral_centers:
                if idx in rdkit_idx_to_my_id:
                    atom_id = rdkit_idx_to_my_id[idx]
                    item = self.host.init_manager.scene.atom_items.get(atom_id)
                    if item:
                        item.chiral_label = label

        except (AttributeError, RuntimeError, TypeError, ValueError) as e:
            self.host.statusBar().showMessage(f"Update chiral labels error: {e}")  # type: ignore[union-attr]

        # Finally redraw 2D scene
        self.host.init_manager.scene.update()

    def toggle_atom_info_display(self, mode: str) -> None:
        """Toggle atom info display mode"""
        # Clear current display
        self.clear_all_atom_info_labels()

        # Index-type modes that make the Index Base submenu meaningful
        _index_modes = {"rdkit_index", "xyz_index"}

        # Turn OFF if the same mode is selected
        if self.atom_info_display_mode == mode:
            self.atom_info_display_mode = None
            # Uncheck all actions
            for attr in (
                "show_index_action",
                "show_original_id_action",
                "show_xyz_index_action",
                "show_atom_coords_action",
                "show_atom_symbol_action",
            ):
                action = getattr(self.host.init_manager, attr, None)
                if action is not None:
                    action.setChecked(False)
            # Disable Index Base submenu
            base_menu = getattr(self.host.init_manager, "atom_index_base_menu", None)
            if base_menu is not None:
                base_menu.setEnabled(False)
            self.host.statusBar().showMessage("Atom info display disabled.")  # type: ignore[union-attr]
        else:
            # Set new mode
            self.atom_info_display_mode = mode
            # Update check states for each action
            action_mode_map = {
                "show_index_action": "rdkit_index",
                "show_original_id_action": "original_id",
                "show_xyz_index_action": "xyz_index",
                "show_atom_coords_action": "coords",
                "show_atom_symbol_action": "symbol",
            }
            for attr, m in action_mode_map.items():
                action = getattr(self.host.init_manager, attr, None)
                if action is not None:
                    action.setChecked(mode == m)

            # Enable Index Base submenu only for index-type modes
            base_menu = getattr(self.host.init_manager, "atom_index_base_menu", None)
            if base_menu is not None:
                base_menu.setEnabled(mode in _index_modes)

            mode_names = {
                "rdkit_index": "Index",
                "original_id": "Original ID",
                "xyz_index": "XYZ Index",
                "coords": "Coordinates",
                "symbol": "Element Symbol",
            }
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                f"Displaying: {mode_names.get(mode, mode)}"
            )

            # Display info for all atoms
            self.show_all_atom_info()
            self.plotter.render()  # type: ignore[union-attr]

    def set_atom_index_base(self, base: int) -> None:
        """Switch between 0-based and 1-based index display and refresh labels."""
        self.atom_index_base = base
        # Sync checkmarks
        base0 = getattr(self.host.init_manager, "atom_index_base_0_action", None)
        base1 = getattr(self.host.init_manager, "atom_index_base_1_action", None)
        if base0 is not None:
            base0.setChecked(base == 0)
        if base1 is not None:
            base1.setChecked(base == 1)
        # Refresh labels if an index mode is active
        if self.atom_info_display_mode in {"rdkit_index", "original_id", "xyz_index"}:
            self.clear_all_atom_info_labels()
            self.show_all_atom_info()
            self.plotter.render()  # type: ignore[union-attr]

    def is_xyz_derived_molecule(self) -> bool:
        """Determine if the current molecule is derived from an XYZ file"""
        if not self.current_mol:
            return False
        if not self.current_mol or self.current_mol.GetNumAtoms() == 0:
            return False

        try:
            # Check if the first atom has xyz_unique_id property
            return bool(self.current_mol.GetAtomWithIdx(0).HasProp("xyz_unique_id"))
        except (AttributeError, RuntimeError, TypeError, ValueError):
            # Suppress non-critical property access noise
            return False

    def has_original_atom_ids(self) -> bool:
        """Determine if the current molecule has Original Atom IDs"""
        if not self.current_mol or self.current_mol.GetNumAtoms() == 0:
            return False
        try:
            # Check if any atom has _original_atom_id property
            for atom_idx in range(self.current_mol.GetNumAtoms()):
                atom = self.current_mol.GetAtomWithIdx(atom_idx)
                if atom.HasProp("_original_atom_id"):
                    return True
        except (AttributeError, RuntimeError, TypeError, ValueError) as e:
            logging.warning(f"Failed to check original atom IDs: {e}")
        return False

    def update_atom_id_menu_text(self) -> None:
        """Update Atom ID menu enabled/disabled state based on molecule type.
        Text is now fixed; only availability (enabled/disabled) changes."""
        self.update_atom_id_menu_state()

    def update_atom_id_menu_state(self) -> None:
        """Enable or disable Original ID / XYZ Index menu items based on availability."""
        has_original_ids = self.has_original_atom_ids()
        has_xyz_ids = self.is_xyz_derived_molecule()

        original_id_action = getattr(
            self.host.init_manager, "show_original_id_action", None
        )
        xyz_index_action = getattr(
            self.host.init_manager, "show_xyz_index_action", None
        )

        if original_id_action is not None:
            original_id_action.setEnabled(has_original_ids)

        if xyz_index_action is not None:
            xyz_index_action.setEnabled(has_xyz_ids)

        # If the currently active mode is no longer valid, clear it
        if self.atom_info_display_mode == "original_id" and not has_original_ids:
            self.atom_info_display_mode = None
            if original_id_action is not None:
                original_id_action.setChecked(False)
            self.clear_all_atom_info_labels()

        if self.atom_info_display_mode == "xyz_index" and not has_xyz_ids:
            self.atom_info_display_mode = None
            if xyz_index_action is not None:
                xyz_index_action.setChecked(False)
            self.clear_all_atom_info_labels()

    def show_all_atom_info(self) -> None:
        """Display info for all atoms"""
        if self.atom_info_display_mode is None or self.atom_positions_3d is None:
            return

        # Clear existing labels
        self.clear_all_atom_info_labels()

        # Group by type to create lists for label display
        rdkit_positions = []
        rdkit_texts = []
        id_positions = []
        id_texts = []
        xyz_positions = []
        xyz_texts = []
        other_positions = []
        other_texts = []

        for atom_idx, pos in enumerate(self.atom_positions_3d):
            # default: skip if no display mode
            if self.atom_info_display_mode is None:
                continue

            base = self.atom_index_base  # 0 or 1

            if self.atom_info_display_mode == "rdkit_index":
                # Always show RDKit 0-based atom index (+ base offset for display)
                rdkit_positions.append(pos)
                rdkit_texts.append(str(atom_idx + base))

            elif self.atom_info_display_mode == "original_id":
                # Show only _original_atom_id labels in original-ID mode.
                try:
                    if self.current_mol:
                        atom = self.current_mol.GetAtomWithIdx(atom_idx)
                        if atom.HasProp("_original_atom_id"):
                            original_id = atom.GetIntProp("_original_atom_id")
                            id_positions.append(pos)
                            id_texts.append(str(original_id))
                except (AttributeError, RuntimeError, TypeError, ValueError):
                    continue

            elif self.atom_info_display_mode == "xyz_index":
                # Show xyz_unique_id property if present, else fall back to RDKit index
                try:
                    if self.current_mol:
                        atom = self.current_mol.GetAtomWithIdx(atom_idx)
                        if atom.HasProp("xyz_unique_id"):
                            unique_id = atom.GetIntProp("xyz_unique_id")
                            xyz_positions.append(pos)
                            xyz_texts.append(str(unique_id + base))
                        else:
                            rdkit_positions.append(pos)
                            rdkit_texts.append(str(atom_idx + base))
                    else:
                        rdkit_positions.append(pos)
                        rdkit_texts.append(str(atom_idx + base))
                except (AttributeError, RuntimeError, TypeError, ValueError):
                    rdkit_positions.append(pos)
                    rdkit_texts.append(str(atom_idx + base))

            elif self.atom_info_display_mode == "coords":
                other_positions.append(pos)
                other_texts.append(f"({pos[0]:.2f},{pos[1]:.2f},{pos[2]:.2f})")

            elif self.atom_info_display_mode == "symbol":
                if self.current_mol:
                    symbol = self.current_mol.GetAtomWithIdx(atom_idx).GetSymbol()
                    other_positions.append(pos)
                    other_texts.append(symbol)
                else:
                    other_positions.append(pos)
                    other_texts.append("?")

            else:
                continue

        # Coordinates and element symbols share one label group (only one
        # display mode is active at a time) but are styled separately.
        other_kind = "coords" if self.atom_info_display_mode == "coords" else "symbol"
        # The legend names each group in its label color.
        rdkit_color = self._label_kwargs("index")["text_color"]
        id_color = self._label_kwargs("original_id")["text_color"]
        xyz_color = self._label_kwargs("xyz_index")["text_color"]

        # Add labels for each group and keep references in a list
        self.current_atom_info_labels = []
        try:
            if rdkit_positions:
                a = self.plotter.add_point_labels(  # type: ignore[union-attr]
                    np.array(rdkit_positions),
                    rdkit_texts,
                    point_size=12,
                    always_visible=True,
                    shape="rect",
                    tolerance=0.01,
                    show_points=False,
                    name="atom_labels_rdkit",
                    **self._label_kwargs("index"),
                )
                self.current_atom_info_labels.append(a)

            if id_positions:
                a = self.plotter.add_point_labels(  # type: ignore[union-attr]
                    np.array(id_positions),
                    id_texts,
                    point_size=12,
                    always_visible=True,
                    shape="rect",
                    tolerance=0.01,
                    show_points=False,
                    name="atom_labels_id",
                    **self._label_kwargs("original_id"),
                )
                self.current_atom_info_labels.append(a)

            if xyz_positions:
                a = self.plotter.add_point_labels(  # type: ignore[union-attr]
                    np.array(xyz_positions),
                    xyz_texts,
                    point_size=12,
                    always_visible=True,
                    shape="rect",
                    tolerance=0.01,
                    show_points=False,
                    name="atom_labels_xyz",
                    **self._label_kwargs("xyz_index"),
                )
                self.current_atom_info_labels.append(a)

            if other_positions:
                a = self.plotter.add_point_labels(  # type: ignore[union-attr]
                    np.array(other_positions),
                    other_texts,
                    point_size=12,
                    always_visible=True,
                    shape="rect",
                    tolerance=0.01,
                    show_points=False,
                    name="atom_labels_other",
                    **self._label_kwargs(other_kind),
                )
                self.current_atom_info_labels.append(a)
        except (AttributeError, RuntimeError, TypeError, ValueError) as e:
            logging.warning(f"Error adding atom info labels: {e}")

        # Display legend in the top-right (remove existing legends)
        try:
            if self.atom_label_legend_names:
                for nm in self.atom_label_legend_names:
                    try:
                        self.plotter.remove_actor(nm)  # type: ignore[arg-type, union-attr]
                    except (AttributeError, RuntimeError, TypeError) as e:
                        logging.debug(
                            f"Suppressed exception: {e}"
                        )  # Suppress non-critical 3D rendering/actor update errors
            self.atom_label_legend_names = []

            legend_entries = []
            if rdkit_positions:
                legend_entries.append(("RDKit", rdkit_color, "legend_rdkit"))
            if id_positions:
                legend_entries.append(("ID", id_color, "legend_id"))
            if xyz_positions:
                legend_entries.append(("XYZ", xyz_color, "legend_xyz"))

            # Add legend labels at bottom-left (no background, bold only)
            # Increase spacing to avoid overlapping when short labels like 'RDKit' and 'ID' appear
            spacing = 30
            for i, (label_text, label_color, label_name) in enumerate(legend_entries):
                # Incremental y-coordinate from bottom-left
                # Add a small horizontal offset for very short adjacent labels so they don't visually collide
                y = 0.0 + i * spacing
                x_offset = 0.0
                # If both RDKit and ID are present, nudge the second entry slightly to the right to avoid overlap
                try:
                    if label_text == "ID" and any(
                        e[0] == "RDKit" for e in legend_entries
                    ):
                        x_offset = 0.06
                except (AttributeError, RuntimeError, TypeError):
                    x_offset = 0.0
                try:
                    actor = self.plotter.add_text(  # type: ignore[union-attr]
                        label_text,
                        position=(0.0 + x_offset, y),
                        font_size=12,
                        color=label_color,
                        name=label_name,
                        font="arial",
                    )
                    self.atom_label_legend_names.append(label_name)
                    # Set bold only (no background)
                    try:
                        if hasattr(actor, "GetTextProperty"):
                            tp = actor.GetTextProperty()
                            try:
                                tp.SetBold(True)
                            except (AttributeError, RuntimeError, TypeError) as e:
                                logging.debug(f"Failed to set bold font: {e}")
                    except (AttributeError, RuntimeError, TypeError) as e:
                        logging.debug(
                            f"Suppressed exception: {e}"
                        )  # Suppress non-critical 3D rendering/actor update errors
                except (AttributeError, RuntimeError, TypeError):
                    continue

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress legend addition errors

    def clear_all_atom_info_labels(self) -> None:
        """Clear all atom info labels"""
        # Remove label actors (may be a single actor, a list, or None)
        try:
            if self.current_atom_info_labels:
                if isinstance(self.current_atom_info_labels, (list, tuple)):
                    for a in list(self.current_atom_info_labels):
                        try:
                            self.plotter.remove_actor(a)  # type: ignore[union-attr]
                        except (AttributeError, RuntimeError, TypeError) as e:
                            logging.debug(f"Failed to remove actor: {e}")
                else:
                    try:
                        self.plotter.remove_actor(self.current_atom_info_labels)
                    except (AttributeError, RuntimeError, TypeError) as e:
                        logging.debug(
                            f"Suppressed exception: {e}"
                        )  # Suppress non-critical 3D rendering/actor update errors
        except (AttributeError, RuntimeError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress non-critical 3D state update errors
        finally:
            self.current_atom_info_labels = None

        # Remove legend text actors if present
        try:
            if self.atom_label_legend_names:
                for nm in list(self.atom_label_legend_names):
                    try:
                        self.plotter.remove_actor(nm)  # type: ignore[arg-type, union-attr]
                    except (AttributeError, RuntimeError, TypeError) as e:
                        logging.debug(
                            f"Suppressed exception: {e}"
                        )  # Suppress non-critical 3D rendering/actor update errors
        except (AttributeError, RuntimeError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress non-critical 3D state update errors
        finally:
            self.atom_label_legend_names = []

    def setup_3d_hover(self) -> None:
        """Configure 3D view display (changed to persistent)"""
        if self.atom_info_display_mode is not None:
            self.show_all_atom_info()

    def zoom_in(self) -> None:
        """Zoom in by 20%"""
        self.host.init_manager.view_2d.scale(1.2, 1.2)

    def zoom_out(self) -> None:
        """Zoom out by 20%"""
        self.host.init_manager.view_2d.scale(1 / 1.2, 1 / 1.2)

    def reset_zoom(self) -> None:
        """Reset zoom to default (75%)"""
        transform = QTransform()
        transform.scale(0.75, 0.75)
        self.host.init_manager.view_2d.setTransform(transform)

    def fit_to_view(self) -> None:
        """Fit all items in the scene into the view"""
        try:
            old_ta = self.host.init_manager.view_2d.transformationAnchor()
            old_ra = self.host.init_manager.view_2d.resizeAnchor()
            items = self.host.init_manager.scene.items()
        except (AttributeError, RuntimeError, TypeError) as e:
            # Deferred calls (QTimer.singleShot after a load) can land after
            # the window is torn down; a deleted view cannot be fitted or reset.
            logging.debug("fit_to_view skipped, 2D view unavailable: %s", e)
            return
        if not items:
            self.reset_zoom()
            return

        # Calculate total bounding rect of visible items
        visible_items_rect = QRectF()
        for item in items:
            if item.isVisible() and not isinstance(item, TemplatePreviewItem):
                if visible_items_rect.isEmpty():
                    visible_items_rect = item.sceneBoundingRect()
                else:
                    visible_items_rect = visible_items_rect.united(
                        item.sceneBoundingRect()
                    )

        if visible_items_rect.isEmpty():
            self.reset_zoom()
            return

        # Add some padding
        padding_factor = 1.10  # 10% margin
        cx = visible_items_rect.center().x()
        cy = visible_items_rect.center().y()
        w = visible_items_rect.width() * padding_factor
        h = visible_items_rect.height() * padding_factor
        padded = QRectF(cx - w / 2.0, cy - h / 2.0, w, h)

        # Temporarily set anchor to center before calling fitInView
        try:
            self.host.init_manager.view_2d.setTransformationAnchor(
                QGraphicsView.ViewportAnchor.AnchorViewCenter
            )
            self.host.init_manager.view_2d.setResizeAnchor(
                QGraphicsView.ViewportAnchor.AnchorViewCenter
            )
            self.host.init_manager.view_2d.fitInView(
                padded, Qt.AspectRatioMode.KeepAspectRatio
            )
        finally:
            # Restore original anchor
            try:
                if old_ta is not None:
                    self.host.init_manager.view_2d.setTransformationAnchor(old_ta)
                if old_ra is not None:
                    self.host.init_manager.view_2d.setResizeAnchor(old_ra)
            except (AttributeError, RuntimeError, TypeError) as e:
                logging.debug(
                    f"Suppressed exception: {e}"
                )  # Suppress non-critical 3D view/actor cleanup errors

    def apply_3d_settings(self, redraw: bool = True) -> None:
        """Apply 3D view visual settings"""
        # Projection mode
        proj_mode = self.host.init_manager.settings.get(
            "projection_mode", "Perspective"
        )
        if hasattr(self.plotter, "renderer") and hasattr(
            self.plotter.renderer,  # type: ignore[union-attr]
            "GetActiveCamera",
        ):
            cam = self.plotter.renderer.GetActiveCamera()  # type: ignore[union-attr]
            if cam:
                if proj_mode == "Orthographic":
                    cam.SetParallelProjection(True)
        if not hasattr(self, "plotter"):
            return

        # Enable renderer layers (for text overlay)
        # --- Background Color ---
        self.plotter.set_background(  # type: ignore[union-attr]
            self.host.init_manager.settings.get("background_color", "#919191")
        )

        # --- Renderer Layers ---
        renderer = self.plotter.renderer  # type: ignore[union-attr]
        if renderer and hasattr(renderer, "SetNumberOfLayers"):
            try:
                renderer.SetNumberOfLayers(2)  # Layer 0: 3D, Layer 1: 2D Overlay
            except (AttributeError, RuntimeError, TypeError) as e:
                logging.debug(
                    f"Suppressed exception: {e}"
                )  # May not be supported depending on PyVista version

        # --- 3D Axis Widget Settings ---
        show_axes = self.host.init_manager.settings.get("show_3d_axes", True)

        try:
            # First, remove existing axes widget if it exists
            if self.axes_widget:
                try:
                    self.axes_widget.SetEnabled(False)
                    self.axes_widget = None
                except (AttributeError, RuntimeError):
                    # Safe defensive fallback catching AttributeError, RuntimeError
                    logging.debug("Suppressed non-critical error", exc_info=True)

            if show_axes:
                # Calculate contrast color from background for labels
                bg_color_hex = self.host.init_manager.settings.get(
                    "background_color", "#919191"
                )
                bg_qcolor = QColor(bg_color_hex)
                label_rgb = (0, 0, 0)  # Default to black
                if bg_qcolor.isValid():
                    lum = (
                        0.299 * bg_qcolor.red()
                        + 0.587 * bg_qcolor.green()
                        + 0.114 * bg_qcolor.blue()
                    )
                    if lum < 128:
                        label_rgb = (1, 1, 1)  # White for dark backgrounds

                # Create custom vtkAxesActor for label control
                axes = vtk.vtkAxesActor()
                # Set label text properties (normalize RGB to 0-1)
                for axis_cap in [
                    axes.GetXAxisCaptionActor2D(),
                    axes.GetYAxisCaptionActor2D(),
                    axes.GetZAxisCaptionActor2D(),
                ]:
                    if axis_cap and hasattr(axis_cap, "GetTextProperty"):
                        tp = axis_cap.GetTextProperty()
                        tp.SetColor(label_rgb)
                        tp.SetFontFamilyToArial()
                        tp.BoldOn()
                        tp.ItalicOff()
                        tp.ShadowOff()

                # plotter.interactor is the Qt widget, which VTK rejects;
                # iren.interactor is the underlying vtkRenderWindowInteractor.
                # Publish the widget only once fully set up, so a failure here
                # never leaves an interactor-less widget for the next call to
                # SetEnabled(False) on.
                axes_widget = vtk.vtkOrientationMarkerWidget()
                axes_widget.SetOrientationMarker(axes)
                axes_widget.SetInteractor(self.plotter.iren.interactor)  # type: ignore[union-attr]
                axes_widget.SetViewport(0.0, 0.0, 0.2, 0.2)
                axes_widget.SetEnabled(True)
                axes_widget.InteractiveOff()
                self.axes_widget = axes_widget
            else:
                self.plotter.hide_axes()  # type: ignore[call-arg, union-attr]

            # Re-render to show axes
            self.plotter.render()  # type: ignore[union-attr]
        # VTK has no vtkException, so the old `vtk.vtkException if hasattr(...)
        # else Exception` entry always resolved to Exception and the three named
        # types above it were decorative. Kept broad on purpose -- toggling axes
        # goes through VTK/Qt, which can surface almost anything -- but stated
        # plainly instead of hidden behind a probe that never matched.
        except Exception as e:
            logging.debug(f"Failed to toggle 3D axes: {e}")

            # Explicitly render to show change
            self.plotter.render()  # type: ignore[union-attr]

        if redraw and self.current_mol is not None:
            self.draw_molecule_3d(self.current_mol)

        # Do not reset camera on settings change (reset only once)
        if not getattr(self, "_camera_initialized", False):
            try:
                self.plotter.reset_camera()  # type: ignore[call-arg, union-attr]
            except (AttributeError, RuntimeError, TypeError) as e:
                logging.debug(
                    f"Suppressed exception: {e}"
                )  # Suppress non-critical 3D view/actor cleanup errors

            self._camera_initialized = True

        # Force plotter update
        try:
            self.plotter.render()  # type: ignore[union-attr]
            self.plotter.update()  # type: ignore[union-attr]
        except (AttributeError, RuntimeError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress non-critical 3D state update errors

    def update_bond_color_override(
        self, bond_idx: int, hex_color: Optional[str]
    ) -> None:
        """Plugin API helper to override bond color."""
        self.update_bond_color_overrides({bond_idx: hex_color})

    def update_bond_color_overrides(self, colors: Mapping[int, Optional[str]]) -> None:
        """Plugin API helper: apply many bond color overrides, redraw once.

        A ``None`` color removes that bond's override.
        """
        _apply_overrides(self._plugin_bond_color_overrides, colors)
        if self.current_mol:
            self.draw_molecule_3d(self.current_mol)

    def update_atom_color_override(
        self, atom_index: int, color_hex: Optional[str]
    ) -> None:
        """Plugin helper to update specific atom color override."""
        self.update_atom_color_overrides({atom_index: color_hex})

    def update_atom_color_overrides(self, colors: Mapping[int, Optional[str]]) -> None:
        """Plugin API helper: apply many atom color overrides, redraw once.

        A ``None`` color removes that atom's override.
        """
        _apply_overrides(self._plugin_color_overrides, colors)
        if self.current_mol:
            self.draw_molecule_3d(self.current_mol)

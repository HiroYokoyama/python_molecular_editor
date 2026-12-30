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
import math
import os
from typing import Any, Dict, List, Optional

import numpy as np

# PySide6 Modules
import pyvista as pv
from PySide6.QtCore import QRectF, QSize, Qt
from PySide6.QtGui import QBrush, QImage, QPainter
from PySide6.QtSvg import QSvgGenerator
from PySide6.QtWidgets import QFileDialog, QMessageBox


from .atom_item import AtomItem
from .bond_item import BondItem
from .move_dialog_mixin import MoveDialogMixin
from .move_selected_atoms_dialog import MoveSelectedAtomsDialog
from .save_path import check_writable, complete_save_path, confirm_overwrite

# Spheres that mark a selection; an aid on the screen, not part of the model.
_HIGHLIGHT_ACTORS = (
    "selection_highlight",
    MoveDialogMixin.HIGHLIGHT_ACTOR,
    MoveSelectedAtomsDialog.HIGHLIGHT_ACTOR,
)


def _belongs_to_model(actor_name: str, actor: Any) -> bool:
    """Return False for selection highlights and hidden actors."""
    if actor_name in _HIGHLIGHT_ACTORS:
        return False
    visibility = getattr(actor, "GetVisibility", None)
    return visibility is None or bool(visibility())


# --- Class Definition ---
class ExportManager:
    """Independent manager for export logic, ported from MainWindowExport mixin."""

    def __init__(self, host: Any) -> None:
        """Initialize ExportManager for file and scene exports."""
        self.host = host

    def _get_default_basename(self) -> str:
        """Helper to get a default filename base from the current file path."""
        try:
            if self.host.init_manager.current_file_path:
                base = os.path.basename(self.host.init_manager.current_file_path)
                name = os.path.splitext(base)[0]
                if name:
                    return str(name)
        except (AttributeError, RuntimeError, ValueError, TypeError):
            # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
            logging.debug("Suppressed non-critical error", exc_info=True)
        return "untitled"

    def _get_default_path(self, suffix: str = "") -> str:
        """Get the full default path (dir + basename + suffix) based on the current file."""
        basename = self._get_default_basename() + suffix
        try:
            cur_path = self.host.init_manager.current_file_path
            if cur_path:
                return os.path.join(os.path.dirname(cur_path), basename)
        except (AttributeError, RuntimeError, ValueError, TypeError):
            # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
            logging.debug("Suppressed non-critical error", exc_info=True)
        return basename

    def export_stl(self) -> None:
        """Export the current 3D model to an STL file chosen by the user."""
        default_path = self._get_default_path(suffix=".stl")

        file_path, _ = QFileDialog.getSaveFileName(
            self.host, "Export as STL", default_path, "STL Files (*.stl);;All Files (*)"
        )
        file_path = complete_save_path(self.host, file_path, ".stl")
        if not file_path:
            return

        try:
            # Get 3D data from view (no color)
            combined_mesh = self.export_from_3d_view_no_color()

            if combined_mesh is None or combined_mesh.n_points == 0:
                self.host.statusBar().showMessage("No 3D geometry to export.")
                return

            # VTK's STL writer does not report a file it cannot replace.
            check_writable(file_path)
            combined_mesh.save(file_path, binary=True)
            self.host.statusBar().showMessage(f"STL exported to {file_path}")

        except (AttributeError, OSError, RuntimeError, ValueError) as e:
            self.host.statusBar().showMessage(f"Error exporting STL: {e}")

    def export_obj_mtl(self) -> None:
        """Export as OBJ/MTL (with colors)."""
        default_path = self._get_default_path(suffix=".obj")

        file_path, _ = QFileDialog.getSaveFileName(
            self.host,
            "Export as OBJ/MTL (with colors)",
            default_path,
            "OBJ Files (*.obj);;All Files (*)",
        )
        file_path = complete_save_path(self.host, file_path, ".obj")
        if not file_path:
            return

        # splitext, not str.replace: ".OBJ" must not make mtl_path collide with file_path
        mtl_path = os.path.splitext(file_path)[0] + ".mtl"
        # An .obj the user agreed to replace includes its .mtl.
        if not os.path.exists(file_path) and not confirm_overwrite(self.host, mtl_path):
            return

        try:
            # Get mesh data with colors from 3D view
            meshes_with_colors = self.export_from_3d_view_with_colors()

            if not meshes_with_colors:
                self.host.statusBar().showMessage("No 3D geometry to export.")
                return

            self.create_multi_material_obj(meshes_with_colors, file_path, mtl_path)

            self.host.statusBar().showMessage(
                f"OBJ+MTL files with individual colors exported to {file_path} and {mtl_path}"
            )

        except (AttributeError, RuntimeError, ValueError) as e:
            self.host.statusBar().showMessage(f"Error exporting OBJ/MTL: {e}")

    def create_multi_material_obj(
        self, meshes_with_colors: List[Dict[str, Any]], obj_path: str, mtl_path: str
    ) -> None:
        """Create multi-material OBJ/MTL files.
        meshes_with_colors: list of dicts with 'mesh', 'color', 'name'
        """
        try:
            # Both or neither: the OBJ must not be replaced beside an old MTL
            check_writable(mtl_path)
            # Create OBJ file
            with open(obj_path, "w", encoding="utf-8") as obj_file:
                obj_file.write("# OBJ file with multiple materials\n")
                obj_file.write("# Generated with individual object colors\n")
                obj_file.write(f"mtllib {os.path.basename(mtl_path)}\n\n")

                vertex_offset = 1  # OBJ indices start at 1

                for i, mesh_data in enumerate(meshes_with_colors):
                    mesh = mesh_data["mesh"]
                    material_name = (
                        f"material_{i}_{mesh_data['name'].replace(' ', '_')}"
                    )

                    obj_file.write(f"# Object {i}: {mesh_data['name']}\n")
                    obj_file.write(
                        f"# Color: RGB({mesh_data['color'][0]}, {mesh_data['color'][1]}, {mesh_data['color'][2]})\n"
                    )
                    obj_file.write(f"o object_{i}\n")
                    obj_file.write(f"usemtl {material_name}\n")

                    # Write vertices
                    points = mesh.points
                    for point in points:
                        obj_file.write(
                            f"v {point[0]:.6f} {point[1]:.6f} {point[2]:.6f}\n"
                        )

                    # Write faces
                    faces_written = 0
                    for j in range(mesh.n_cells):
                        cell = mesh.get_cell(j)
                        if cell.type == 5:  # VTK_TRIANGLE
                            points_in_cell = cell.point_ids
                            v1 = points_in_cell[0] + vertex_offset
                            v2 = points_in_cell[1] + vertex_offset
                            v3 = points_in_cell[2] + vertex_offset
                            obj_file.write(f"f {v1} {v2} {v3}\n")
                            faces_written += 1
                        elif cell.type == 6:  # VTK_TRIANGLE_STRIP
                            # Triangle strips share vertices between adjacent triangles
                            # For n points, we get (n-2) triangles
                            points_in_cell = cell.point_ids
                            n_points = len(points_in_cell)
                            for k in range(n_points - 2):
                                if k % 2 == 0:
                                    # Even triangles: use points k, k+1, k+2
                                    v1 = points_in_cell[k] + vertex_offset
                                    v2 = points_in_cell[k + 1] + vertex_offset
                                    v3 = points_in_cell[k + 2] + vertex_offset
                                else:
                                    # Odd triangles: reverse winding to maintain consistent orientation
                                    v1 = points_in_cell[k + 1] + vertex_offset
                                    v2 = points_in_cell[k] + vertex_offset
                                    v3 = points_in_cell[k + 2] + vertex_offset
                                obj_file.write(f"f {v1} {v2} {v3}\n")
                                faces_written += 1
                        elif cell.type == 9:  # VTK_QUAD
                            points_in_cell = cell.point_ids
                            v1 = points_in_cell[0] + vertex_offset
                            v2 = points_in_cell[1] + vertex_offset
                            v3 = points_in_cell[2] + vertex_offset
                            v4 = points_in_cell[3] + vertex_offset
                            obj_file.write(f"f {v1} {v2} {v3} {v4}\n")
                            faces_written += 1

                    vertex_offset += mesh.n_points
                    obj_file.write("\n")

            # Create MTL file, last: a failed OBJ must not leave a new MTL beside an old OBJ
            with open(mtl_path, "w", encoding="utf-8") as mtl_file:
                mtl_file.write(f"# Material file for {os.path.basename(obj_path)}\n")
                mtl_file.write("# Generated with individual object colors\n\n")

                for i, mesh_data in enumerate(meshes_with_colors):
                    color = mesh_data["color"]
                    material_name = (
                        f"material_{i}_{mesh_data['name'].replace(' ', '_')}"
                    )

                    mtl_file.write(f"newmtl {material_name}\n")
                    mtl_file.write("Ka 0.2 0.2 0.2\n")  # Ambient
                    mtl_file.write(
                        f"Kd {color[0] / 255.0:.3f} {color[1] / 255.0:.3f} {color[2] / 255.0:.3f}\n"
                    )  # Diffuse
                    mtl_file.write("Ks 0.5 0.5 0.5\n")  # Specular
                    mtl_file.write("Ns 32.0\n")  # Specular exponent
                    mtl_file.write("illum 2\n")  # Illumination model
                    mtl_file.write("\n")

        except (AttributeError, OSError, RuntimeError, ValueError) as e:
            # ValueError, not Exception: export_obj_mtl catches this to report
            # the failure in the status bar.
            raise ValueError(f"Failed to create multi-material OBJ: {e}") from e

    def export_color_stl(self) -> None:
        """Export as Color STL."""
        default_path = self._get_default_path(suffix=".stl")

        file_path, _ = QFileDialog.getSaveFileName(
            self.host,
            "Export as Color STL",
            default_path,
            "STL Files (*.stl);;All Files (*)",
        )
        file_path = complete_save_path(self.host, file_path, ".stl")
        if not file_path:
            return

        try:
            # Get 3D data from view
            combined_mesh = self.export_from_3d_view()

            if combined_mesh is None or combined_mesh.n_points == 0:
                self.host.statusBar().showMessage("No 3D geometry to export.")
                return

            # Save as STL
            # VTK's STL writer does not report a file it cannot replace.
            check_writable(file_path)
            combined_mesh.save(file_path, binary=True)
            self.host.statusBar().showMessage(f"STL exported to {file_path}")

        except (AttributeError, OSError, RuntimeError, ValueError) as e:
            self.host.statusBar().showMessage(f"Error exporting STL: {e}")

    def export_from_3d_view(self) -> Optional[pv.PolyData]:
        """Get mesh data from 3D view."""
        try:
            # Get all actors from PyVista plotter
            combined_mesh = pv.PolyData()

            # Get actors from renderer
            renderer = self.host.view_3d_manager.plotter.renderer
            actors = renderer.actors

            for actor_name, actor in actors.items():
                if not _belongs_to_model(actor_name, actor):
                    continue
                try:
                    # Attempt to get polydata from VTK actor
                    mesh = None

                    # Method 1: Get from mapper input
                    mapper = getattr(actor, "mapper", None)
                    if mapper is None and hasattr(actor, "GetMapper"):
                        mapper = actor.GetMapper()

                    if mapper is not None:
                        # Try PyVista attributes first (test mocks usually set 'input')
                        for attr in ["input", "dataset"]:
                            m = getattr(mapper, attr, None)
                            try:
                                if m is not None and int(getattr(m, "n_points", 0)) > 0:
                                    mesh = m
                                    break
                            except (AttributeError, TypeError, ValueError):
                                continue

                        # Try VTK methods if PyVista attributes failed
                        if mesh is None:
                            for method in ["GetInput", "GetInputAsDataSet"]:
                                if hasattr(mapper, method):
                                    try:
                                        m = getattr(mapper, method)()
                                        if (
                                            m is not None
                                            and int(getattr(m, "n_points", 0)) > 0
                                        ):
                                            mesh = m
                                            break
                                    except (AttributeError, TypeError, ValueError):
                                        continue

                    # Skip actors without a valid mesh
                    if mesh is None:
                        continue

                    if mesh is not None:
                        # Convert to PyVista mesh (if necessary)
                        if not isinstance(mesh, pv.PolyData):
                            if hasattr(mesh, "extract_surface"):
                                mesh = mesh.extract_surface()
                            else:
                                mesh = pv.wrap(mesh)

                        # Create copy of mesh
                        mesh_copy = mesh.copy()

                        # Add color info
                        if hasattr(actor, "prop") and hasattr(actor.prop, "color"):
                            color = actor.prop.color
                            # Convert RGB to 0-255
                            rgb = np.array(
                                [int(c * 255) for c in color], dtype=np.uint8
                            )

                            # Set PLY color attributes for Blender
                            mesh_copy.point_data["diffuse_red"] = np.full(
                                mesh_copy.n_points, rgb[0], dtype=np.uint8
                            )
                            mesh_copy.point_data["diffuse_green"] = np.full(
                                mesh_copy.n_points, rgb[1], dtype=np.uint8
                            )
                            mesh_copy.point_data["diffuse_blue"] = np.full(
                                mesh_copy.n_points, rgb[2], dtype=np.uint8
                            )

                            # Support standard PLY
                            mesh_copy.point_data["red"] = np.full(
                                mesh_copy.n_points, rgb[0], dtype=np.uint8
                            )
                            mesh_copy.point_data["green"] = np.full(
                                mesh_copy.n_points, rgb[1], dtype=np.uint8
                            )
                            mesh_copy.point_data["blue"] = np.full(
                                mesh_copy.n_points, rgb[2], dtype=np.uint8
                            )

                            # Keep 'colors' array for STL
                            mesh_colors = np.tile(rgb, (mesh_copy.n_points, 1))
                            mesh_copy.point_data["colors"] = mesh_colors

                        # Combine meshes
                        if combined_mesh.n_points == 0:
                            combined_mesh = mesh_copy.copy()
                        else:
                            combined_mesh = combined_mesh.merge(mesh_copy)

                except (AttributeError, RuntimeError, ValueError, TypeError):
                    continue

            return combined_mesh

        except (AttributeError, RuntimeError, ValueError, TypeError):
            return None

    def export_from_3d_view_no_color(self) -> Optional[pv.PolyData]:
        """Get mesh data from 3D view (no color)."""
        try:
            # Get actors from PyVista plotter
            combined_mesh = pv.PolyData()

            # Get actors from renderer
            renderer = self.host.view_3d_manager.plotter.renderer
            actors = renderer.actors

            for actor_name, actor in actors.items():
                if not _belongs_to_model(actor_name, actor):
                    continue
                try:
                    # Attempt to get polydata from VTK actor
                    mesh = None

                    # Method 1: Get from mapper input
                    mapper = getattr(actor, "mapper", None)
                    if mapper is None and hasattr(actor, "GetMapper"):
                        mapper = actor.GetMapper()

                    if mapper is not None:
                        for attr in ["input", "dataset"]:
                            m = getattr(mapper, attr, None)
                            try:
                                if m is not None and int(getattr(m, "n_points", 0)) > 0:
                                    mesh = m
                                    break
                            except (AttributeError, TypeError, ValueError):
                                continue

                        if mesh is None:
                            for method in ["GetInput", "GetInputAsDataSet"]:
                                if hasattr(mapper, method):
                                    try:
                                        m = getattr(mapper, method)()
                                        if (
                                            m is not None
                                            and int(getattr(m, "n_points", 0)) > 0
                                        ):
                                            mesh = m
                                            break
                                    except (AttributeError, TypeError, ValueError):
                                        continue

                    # Skip actors without a valid mesh
                    if mesh is None:
                        continue

                    if mesh is not None:
                        # Convert to PyVista mesh if necessary
                        if not isinstance(mesh, pv.PolyData):
                            if hasattr(mesh, "extract_surface"):
                                mesh = mesh.extract_surface()
                            else:
                                mesh = pv.wrap(mesh)

                        # Create copy of mesh
                        mesh_copy = mesh.copy()

                        # Combine meshes
                        if combined_mesh.n_points == 0:
                            combined_mesh = mesh_copy.copy()
                        else:
                            combined_mesh = combined_mesh.merge(mesh_copy)

                except (AttributeError, RuntimeError, ValueError, TypeError):
                    continue

            return combined_mesh

        except (AttributeError, RuntimeError, ValueError, TypeError):
            return None

    def export_from_3d_view_with_colors(self) -> List[Dict[str, Any]]:
        """Get mesh data with colors from 3D view."""
        try:
            meshes_with_colors = []

            # Get actors from PyVista plotter
            renderer = self.host.view_3d_manager.plotter.renderer
            actors = renderer.actors

            actor_count = 0

            for actor_name, actor in actors.items():
                if not _belongs_to_model(actor_name, actor):
                    continue
                try:
                    # Reset mesh for each actor
                    mesh = None

                    # Method 1: Get from mapper input
                    mapper = getattr(actor, "mapper", None)
                    if mapper is None and hasattr(actor, "GetMapper"):
                        mapper = actor.GetMapper()

                    if mapper is not None:
                        for attr in ["input", "dataset"]:
                            m = getattr(mapper, attr, None)
                            try:
                                if m is not None and int(getattr(m, "n_points", 0)) > 0:
                                    mesh = m
                                    break
                            except (AttributeError, TypeError, ValueError):
                                continue

                        if mesh is None:
                            for method in ["GetInput", "GetInputAsDataSet"]:
                                if hasattr(mapper, method):
                                    try:
                                        m = getattr(mapper, method)()
                                        if (
                                            m is not None
                                            and int(getattr(m, "n_points", 0)) > 0
                                        ):
                                            mesh = m
                                            break
                                    except (AttributeError, TypeError, ValueError):
                                        continue

                    # Skip actors without a valid mesh
                    if mesh is None:
                        continue

                    if mesh is not None:
                        # Convert to PyVista mesh if necessary
                        if not isinstance(mesh, pv.PolyData):
                            if hasattr(mesh, "extract_surface"):
                                mesh = mesh.extract_surface()
                            else:
                                mesh = pv.wrap(mesh)

                        # Get color from actor
                        color = [128, 128, 128]  # Default color (gray)

                        try:
                            # Get color from properties
                            if hasattr(actor, "prop") and hasattr(actor.prop, "color"):
                                vtk_color = actor.prop.color
                                color = [int(c * 255) for c in vtk_color]
                            elif hasattr(actor, "GetProperty"):
                                prop = actor.GetProperty()
                                if prop is not None and hasattr(prop, "GetColor"):
                                    vtk_color = prop.GetColor()
                                    color = [int(c * 255) for c in vtk_color]
                            elif hasattr(actor, "prop") and hasattr(
                                actor.prop, "GetColor"
                            ):
                                vtk_color = actor.prop.GetColor()
                                color = [int(c * 255) for c in vtk_color]
                        except (AttributeError, RuntimeError, TypeError):
                            # Use default color on failure to avoid console noise during complex mesh export
                            # Safe defensive fallback catching AttributeError, RuntimeError, TypeError
                            logging.debug(
                                "Suppressed non-critical error", exc_info=True
                            )

                        # Create mesh copy
                        mesh_copy = mesh.copy()

                        # Split into submeshes by color if vertex colors exist
                        # This allows glyphs (where all atoms are in one mesh)
                        # to retain individual atom colors when exporting to OBJ/MTL.
                        try:
                            color_mesh = mesh_copy
                            colors = None
                            pd = mesh_copy.point_data
                            # Use red/green/blue arrays if available
                            if "red" in pd and "green" in pd and "blue" in pd:
                                r = np.asarray(pd["red"]).reshape(-1)
                                g = np.asarray(pd["green"]).reshape(-1)
                                b = np.asarray(pd["blue"]).reshape(-1)
                                colors = np.vstack([r, g, b]).T
                            # Support diffuse_* keys
                            elif (
                                "diffuse_red" in pd
                                and "diffuse_green" in pd
                                and "diffuse_blue" in pd
                            ):
                                r = np.asarray(pd["diffuse_red"]).reshape(-1)
                                g = np.asarray(pd["diffuse_green"]).reshape(-1)
                                b = np.asarray(pd["diffuse_blue"]).reshape(-1)
                                colors = np.vstack([r, g, b]).T
                            # Use 'colors' array if available
                            elif "colors" in pd:
                                colors = np.asarray(pd["colors"])

                            # Check cell_data colors
                            if colors is None and "colors" in mesh_copy.cell_data:
                                try:
                                    # Convert cell_data to point_data
                                    color_mesh = mesh_copy.cell_data_to_point_data()
                                    if "colors" in color_mesh.point_data:
                                        colors = np.asarray(
                                            color_mesh.point_data["colors"]
                                        )
                                except (
                                    AttributeError,
                                    RuntimeError,
                                    ValueError,
                                    TypeError,
                                ):  # [PYVISTA] Mesh color extraction may fail on headless/incomplete meshes; fall through to default.
                                    logging.debug(
                                        "Suppressed non-critical error", exc_info=True
                                    )
                            if colors is not None and colors.size > 0:
                                # Normalize float colors to 0-255
                                colors_arr = np.asarray(colors)
                                # Reshape to expected shape
                                if colors_arr.ndim == 1:
                                    # Treat as a single channel if 1D
                                    colors_arr = colors_arr.reshape(-1, 1)

                                # Normalize if float
                                if np.issubdtype(colors_arr.dtype, np.floating):
                                    # Assume 0-1 range if max <= 1.01
                                    if colors_arr.max() <= 1.01:
                                        colors_int = np.clip(
                                            (colors_arr * 255.0).round(), 0, 255
                                        ).astype(np.int32)
                                    else:
                                        # Round if already 0-255 float
                                        colors_int = np.clip(
                                            colors_arr.round(), 0, 255
                                        ).astype(np.int32)
                                else:
                                    colors_int = np.clip(colors_arr, 0, 255).astype(
                                        np.int32
                                    )
                                # Ensure shape is (n_points, 3)
                                if colors_int.ndim == 1:
                                    # Treat single color value as grayscale/same RGB
                                    colors_int = np.vstack(
                                        [colors_int, colors_int, colors_int]
                                    ).T

                                # Extract submeshes per unique color
                                unique_colors, inverse = np.unique(
                                    colors_int, axis=0, return_inverse=True
                                )

                                split_success = False
                                if unique_colors.shape[0] > 1:
                                    for uc_idx, uc in enumerate(unique_colors):
                                        point_inds = np.where(inverse == uc_idx)[0]
                                        if point_inds.size == 0:
                                            continue
                                        try:
                                            # extract_points with adjacent_cells=False to avoid pulling in neighbors
                                            submesh = color_mesh.extract_points(
                                                point_inds, adjacent_cells=False
                                            )

                                        except (
                                            AttributeError,
                                            RuntimeError,
                                            TypeError,
                                        ):
                                            # Skip if extraction unavailable
                                            continue
                                        if (
                                            submesh is None
                                            or getattr(submesh, "n_points", 0) == 0
                                        ):
                                            continue

                                        color_rgb = [int(uc[0]), int(uc[1]), int(uc[2])]
                                        meshes_with_colors.append(
                                            {
                                                "mesh": submesh,
                                                "color": color_rgb,
                                                "name": f"{actor_name}_color_{uc_idx}",
                                                "type": "display_actor",
                                                "actor_name": actor_name,
                                            }
                                        )
                                        split_success = True

                                    if split_success:
                                        actor_count += 1
                                        # Skip default addition on success
                                        continue
                                    # If splitting failed (no submeshes added), fall through to default
                                else:
                                    # Case: single color
                                    uc = unique_colors[0]
                                    color = [int(uc[0]), int(uc[1]), int(uc[2])]
                                    # Do not continue here; let the default addition handle it (color has been updated)
                        except (AttributeError, RuntimeError, ValueError, TypeError):
                            # Fallback: add single mesh on failure
                            # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
                            logging.debug(
                                "Suppressed non-critical error", exc_info=True
                            )

                        meshes_with_colors.append(
                            {
                                "mesh": mesh_copy,
                                "color": color,
                                "name": f"actor_{actor_count}_{actor_name}",
                                "type": "display_actor",
                                "actor_name": actor_name,
                            }
                        )

                        actor_count += 1

                except (AttributeError, RuntimeError, ValueError):
                    continue

            return meshes_with_colors

        except (AttributeError, RuntimeError, ValueError):
            logging.exception("Error in export_from_3d_view_with_colors")
            return []

    def _set_selected(self, items: List[Any], selected: bool) -> None:
        """Select or deselect scene items without telling the scene's listeners."""
        scene = self.host.init_manager.scene
        was_blocked = scene.blockSignals(True)
        try:
            for item in items:
                item.setSelected(selected)
        finally:
            scene.blockSignals(was_blocked)

    def export_2d_png(self) -> None:
        """Export the current 2D structure as a PNG image."""
        if not self.host.state_manager.data.atoms:
            self.host.statusBar().showMessage("Nothing to export.")
            return

        # default filename: based on current file, append -2d for 2D exports
        default_path = self._get_default_path(suffix="-2d.png")

        filePath, _ = QFileDialog.getSaveFileName(
            self.host, "Export 2D as PNG", default_path, "PNG Files (*.png)"
        )
        filePath = complete_save_path(self.host, filePath, ".png")
        if not filePath:
            return

        reply = QMessageBox.question(
            self.host,
            "Choose Background",
            'Do you want a transparent background?\n(Choose "No" to use the current background color)',
            QMessageBox.StandardButton.Yes
            | QMessageBox.StandardButton.No
            | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Yes,
        )

        if reply == QMessageBox.StandardButton.Cancel:
            self.host.statusBar().showMessage("Export cancelled.", 2000)
            return

        is_transparent = reply == QMessageBox.StandardButton.Yes

        items_to_restore = {}
        selected_items = list(self.host.init_manager.scene.selectedItems())
        original_background = None
        try:
            original_background = self.host.init_manager.scene.backgroundBrush()
        except (AttributeError, RuntimeError, ValueError, TypeError):
            # Minimal risk; keep default brush
            # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
            logging.debug("Suppressed non-critical error", exc_info=True)

        try:
            self._set_selected(selected_items, False)
            all_items = list(self.host.init_manager.scene.items())
            for item in all_items:
                is_mol_part = isinstance(item, (AtomItem, BondItem))
                if not (is_mol_part and item.isVisible()):
                    items_to_restore[item] = item.isVisible()
                    item.hide()

            molecule_bounds = QRectF()
            for item in self.host.init_manager.scene.items():
                if isinstance(item, (AtomItem, BondItem)) and item.isVisible():
                    molecule_bounds = molecule_bounds.united(item.sceneBoundingRect())

            if molecule_bounds.isEmpty() or not molecule_bounds.isValid():
                self.host.statusBar().showMessage(
                    "Error: Could not determine molecule bounds for export."
                )
                return

            # Handle transparency
            if is_transparent:
                self.host.init_manager.scene.setBackgroundBrush(
                    QBrush(Qt.BrushStyle.NoBrush)
                )

            rect_to_render = molecule_bounds.adjusted(-20, -20, 20, 20)

            w = max(1, int(math.ceil(rect_to_render.width())))
            h = max(1, int(math.ceil(rect_to_render.height())))

            if w <= 0 or h <= 0:
                self.host.statusBar().showMessage(
                    "Error: Invalid image size calculated."
                )
                return

            image = QImage(w, h, QImage.Format.Format_ARGB32_Premultiplied)
            # Initialize transparent image
            image.fill(Qt.GlobalColor.transparent)

            painter = QPainter()
            ok = painter.begin(image)
            if not ok or not painter.isActive():
                self.host.statusBar().showMessage(
                    "Failed to start QPainter for image rendering."
                )
                return

            try:
                painter.setRenderHint(QPainter.RenderHint.Antialiasing)
                target_rect = QRectF(0, 0, w, h)
                source_rect = rect_to_render
                self.host.init_manager.scene.render(painter, target_rect, source_rect)
            finally:
                painter.end()

            saved = image.save(filePath)
            if saved:
                self.host.statusBar().showMessage(f"2D view exported to {filePath}")
            else:
                self.host.statusBar().showMessage(
                    "Failed to save image. Check file path or permissions."
                )

        except (AttributeError, RuntimeError, ValueError) as e:
            self.host.statusBar().showMessage(
                f"An unexpected error occurred during 2D export: {e}"
            )

        finally:
            for item, was_visible in items_to_restore.items():
                item.setVisible(was_visible)
            self._set_selected(selected_items, True)
            if original_background is not None:
                self.host.init_manager.scene.setBackgroundBrush(original_background)
            if self.host.init_manager.view_2d:
                self.host.init_manager.view_2d.viewport().update()

    def export_2d_svg(self) -> None:
        """Export 2D drawing as SVG."""
        if not self.host.state_manager.data.atoms:
            self.host.statusBar().showMessage("Nothing to export.")
            return

        # prefer same directory
        default_path = self._get_default_path(suffix="-2d.svg")

        filePath, _ = QFileDialog.getSaveFileName(
            self.host, "Export 2D as SVG", default_path, "SVG Files (*.svg)"
        )
        filePath = complete_save_path(self.host, filePath, ".svg")
        if not filePath:
            return

        # Ask about transparency
        reply = QMessageBox.question(
            self.host,
            "Choose Background",
            'Do you want a transparent background?\n(Choose "No" to use the current background color)',
            QMessageBox.StandardButton.Yes
            | QMessageBox.StandardButton.No
            | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Yes,
        )

        if reply == QMessageBox.StandardButton.Cancel:
            self.host.statusBar().showMessage("Export cancelled.", 2000)
            return

        is_transparent = reply == QMessageBox.StandardButton.Yes

        selected_items = list(self.host.init_manager.scene.selectedItems())
        original_background = None
        try:
            self._set_selected(selected_items, False)
            # 1. Hide non-molecular items
            items_to_restore = {}
            original_background = self.host.init_manager.scene.backgroundBrush()

            all_items = list(self.host.init_manager.scene.items())
            for item in all_items:
                is_mol_part = isinstance(item, (AtomItem, BondItem))
                if not (is_mol_part and item.isVisible()):
                    # Hide non-atom/bond items for consistency with PNG export
                    items_to_restore[item] = item.isVisible()
                    item.hide()

            # 2. Calculate bounds
            molecule_bounds = QRectF()
            for item in self.host.init_manager.scene.items():
                if isinstance(item, (AtomItem, BondItem)) and item.isVisible():
                    molecule_bounds = molecule_bounds.united(item.sceneBoundingRect())

            if molecule_bounds.isEmpty() or not molecule_bounds.isValid():
                self.host.statusBar().showMessage(
                    "Error: Could not determine molecule bounds for export."
                )
                # Restore
                for item, was_visible in items_to_restore.items():
                    item.setVisible(was_visible)
                return

            if is_transparent:
                self.host.init_manager.scene.setBackgroundBrush(
                    QBrush(Qt.BrushStyle.NoBrush)
                )

            # Margin
            rect_to_render = molecule_bounds.adjusted(-20, -20, 20, 20)

            width = int(rect_to_render.width())
            height = int(rect_to_render.height())

            # 3. Setup QSvgGenerator
            generator = QSvgGenerator()
            generator.setFileName(filePath)
            generator.setSize(QSize(width, height))
            generator.setViewBox(rect_to_render)
            generator.setTitle("MoleditPy Molecule")
            dpi = 96
            try:
                dpi = int(self.host.logicalDpiX())
            except (AttributeError, RuntimeError, TypeError, ValueError):
                logging.debug("Suppressed non-critical error", exc_info=True)
            generator.setResolution(dpi)

            # 4. Render
            painter = QPainter()
            # begin() fails, without raising, when the file cannot be opened.
            if not painter.begin(generator):
                self.host.statusBar().showMessage(
                    "Failed to save SVG. Check file path or permissions."
                )
                return
            try:
                self.host.init_manager.scene.render(
                    painter, rect_to_render, rect_to_render
                )
            finally:
                painter.end()

            self.host.statusBar().showMessage(f"2D view exported to {filePath}")

        except (AttributeError, RuntimeError, ValueError) as e:
            self.host.statusBar().showMessage(
                f"An unexpected error occurred during SVG export: {e}"
            )

        finally:
            # Restore
            for item, was_visible in items_to_restore.items():
                item.setVisible(was_visible)
            self._set_selected(selected_items, True)
            if original_background is not None:
                self.host.init_manager.scene.setBackgroundBrush(original_background)
            if self.host.init_manager.view_2d:
                self.host.init_manager.view_2d.viewport().update()

    def export_3d_png(self) -> None:
        """Export 3D view as PNG."""
        # Default filename: {name}.png
        default_path = self._get_default_path(suffix=".png")

        filePath, _ = QFileDialog.getSaveFileName(
            self.host, "Export 3D as PNG", default_path, "PNG Files (*.png)"
        )
        filePath = complete_save_path(self.host, filePath, ".png")
        if not filePath:
            return

        reply = QMessageBox.question(
            self.host,
            "Choose Background",
            'Do you want a transparent background?\n(Choose "No" for current background)',
            QMessageBox.StandardButton.Yes
            | QMessageBox.StandardButton.No
            | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Yes,
        )

        if reply == QMessageBox.StandardButton.Cancel:
            self.host.statusBar().showMessage("Export cancelled.", 2000)
            return

        is_transparent = reply == QMessageBox.StandardButton.Yes

        try:
            self.host.view_3d_manager.plotter.screenshot(
                filePath, transparent_background=is_transparent
            )
            self.host.statusBar().showMessage(f"3D view exported to {filePath}", 3000)
        except (AttributeError, OSError, RuntimeError, ValueError) as e:
            self.host.statusBar().showMessage(f"Error exporting 3D PNG: {e}")

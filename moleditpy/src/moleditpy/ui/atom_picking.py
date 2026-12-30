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

from typing import Any, Optional
import logging

import numpy as np

from ..utils.constants import VDW_DISPLAY_RADII, pt


def _world_to_display(renderer: Any, pos: Any) -> Optional[tuple[float, float, float]]:
    """Project 3D world coordinates to 2D display viewport pixels."""
    try:
        renderer.SetWorldPoint(float(pos[0]), float(pos[1]), float(pos[2]), 1.0)
        renderer.WorldToDisplay()
        display = renderer.GetDisplayPoint()
        return (float(display[0]), float(display[1]), float(display[2]))
    except (AttributeError, RuntimeError, TypeError, ValueError, IndexError):
        return None


def _atom_world_radius(view_3d_manager: Any, mol: Any, atom_idx: int) -> float:
    """Calculate effective atom sphere radius in 3D world units."""
    try:
        atom = mol.GetAtomWithIdx(int(atom_idx))
        symbol = atom.GetSymbol()
    except (AttributeError, RuntimeError, TypeError, ValueError):
        symbol = "C"

    settings = {}
    try:
        settings = view_3d_manager.host.init_manager.settings
    except (AttributeError, RuntimeError, TypeError):
        # Safe defensive fallback catching AttributeError, RuntimeError, TypeError
        logging.debug("Suppressed non-critical error", exc_info=True)

    style = str(getattr(view_3d_manager, "current_3d_style", "ball_and_stick"))
    style = style.lower().replace(" ", "_")

    if style == "cpk":
        scale = settings.get("cpk_atom_scale", 1.0)
        try:
            radius = pt.GetRvdw(pt.GetAtomicNumber(symbol))
            return float(radius if radius > 0.1 else 1.5) * float(scale)
        except (AttributeError, RuntimeError, TypeError, ValueError):
            return 1.5 * float(scale)

    if style == "stick":
        return float(settings.get("stick_bond_radius", 0.15))

    if style == "wireframe":
        return 0.01

    scale = settings.get("ball_stick_atom_scale", 1.0)
    return float(VDW_DISPLAY_RADII.get(symbol, 0.4)) * float(scale)


def _world_radii(view_3d_manager: Any, mol: Any, count: int) -> np.ndarray:
    """Radii of the first *count* atoms, looked up once per element."""
    by_symbol: dict[str, float] = {}
    radii: np.ndarray = np.empty(count)
    for idx in range(count):
        try:
            symbol = mol.GetAtomWithIdx(idx).GetSymbol()
        except (AttributeError, RuntimeError, TypeError, ValueError):
            symbol = "C"
        if symbol not in by_symbol:
            by_symbol[symbol] = _atom_world_radius(view_3d_manager, mol, idx)
        radii[idx] = by_symbol[symbol]
    return radii


def _projected_radius_px(
    renderer: Any, center: Any, world_radius: float
) -> Optional[float]:
    """Calculate projected atom radius on screen in display pixels."""
    center_display = _world_to_display(renderer, center)
    if center_display is None:
        return None

    offsets = (
        (world_radius, 0.0, 0.0),
        (0.0, world_radius, 0.0),
        (0.0, 0.0, world_radius),
    )
    radius_px = 0.0
    for offset in offsets:
        edge = (
            float(center[0]) + offset[0],
            float(center[1]) + offset[1],
            float(center[2]) + offset[2],
        )
        edge_display = _world_to_display(renderer, edge)
        if edge_display is None:
            continue
        radius_px = max(
            radius_px,
            float(
                np.hypot(
                    edge_display[0] - center_display[0],
                    edge_display[1] - center_display[1],
                )
            ),
        )

    return radius_px


def pick_atom_index_from_screen_sequential(
    view_3d_manager: Any,
    click_pos: tuple[int, int],
    mol: Optional[Any] = None,
    padding_px: float = 8.0,
    min_radius_px: float = 14.0,
    max_radius_px: float = 96.0,
) -> Optional[int]:
    """Return the atom nearest a screen click without invoking VTK cell picking."""
    try:
        plotter = view_3d_manager.plotter
        renderer = plotter.renderer
        positions = view_3d_manager.atom_positions_3d
    except (AttributeError, RuntimeError, TypeError):
        return None

    if positions is None:
        return None

    try:
        positions_array = np.asarray(positions, dtype=float)
    except (TypeError, ValueError):
        return None

    if positions_array.ndim != 2 or positions_array.shape[1] < 3:
        return None

    if mol is None:
        mol = getattr(view_3d_manager, "current_mol", None)

    try:
        atom_count = int(mol.GetNumAtoms()) if mol is not None else len(positions_array)
    except (AttributeError, RuntimeError, TypeError, ValueError):
        atom_count = len(positions_array)

    best_idx: Optional[int] = None
    best_score: Optional[tuple[float, float]] = None

    for atom_idx in range(min(atom_count, len(positions_array))):
        center = positions_array[atom_idx]
        display = _world_to_display(renderer, center)
        if display is None or not np.all(np.isfinite(display[:2])):
            continue

        world_radius = _atom_world_radius(view_3d_manager, mol, atom_idx)
        projected_radius = _projected_radius_px(renderer, center, world_radius)
        hit_radius = max(
            float(min_radius_px),
            min(float(max_radius_px), float(projected_radius or 0.0) + padding_px),
        )
        distance = float(np.hypot(display[0] - click_pos[0], display[1] - click_pos[1]))
        if distance > hit_radius:
            continue

        score = (distance / hit_radius, distance)
        if best_score is None or score < best_score:
            best_idx = atom_idx
            best_score = score

    return best_idx


def pick_atom_index_from_screen_vectorized(
    view_3d_manager: Any,
    click_pos: tuple[int, int],
    mol: Optional[Any] = None,
    padding_px: float = 8.0,
    min_radius_px: float = 14.0,
    max_radius_px: float = 96.0,
) -> Optional[int]:
    """
    Vectorized atom picking using the camera's projection matrix.
    Eliminates the O(N) Python loop and VTK C++ boundary calls.
    """
    _ran, best_idx = _pick_vectorized(
        view_3d_manager, click_pos, mol, padding_px, min_radius_px, max_radius_px
    )
    return best_idx


def _pick_vectorized(
    view_3d_manager: Any,
    click_pos: tuple[int, int],
    mol: Optional[Any],
    padding_px: float,
    min_radius_px: float,
    max_radius_px: float,
) -> tuple[bool, Optional[int]]:
    """Vectorized pick: (whether it could run, atom index or None for a miss)."""
    try:
        plotter = view_3d_manager.plotter
        renderer = plotter.renderer
        positions = view_3d_manager.atom_positions_3d
    except (AttributeError, RuntimeError, TypeError):
        return False, None

    if positions is None or len(positions) == 0:
        return True, None

    try:
        positions_array = np.asarray(positions, dtype=float)  # Shape: (N, 3)
    except (TypeError, ValueError):
        return False, None

    if positions_array.ndim != 2 or positions_array.shape[1] < 3:
        return False, None

    if mol is None:
        mol = getattr(view_3d_manager, "current_mol", None)

    try:
        atom_count = int(mol.GetNumAtoms()) if mol is not None else len(positions_array)
    except (AttributeError, RuntimeError, TypeError, ValueError):
        atom_count = len(positions_array)

    active_atoms = min(atom_count, len(positions_array))
    if active_atoms == 0:
        return True, None

    positions_array = positions_array[:active_atoms]

    # 1. Retrieve the View-Projection (Composite) Matrix from the active camera
    try:
        camera = renderer.GetActiveCamera()
        aspect_ratio = renderer.GetTiledAspectRatio()
        # Get the 4x4 composite projection matrix (vtkMatrix4x4)
        vtk_matrix = camera.GetCompositeProjectionTransformMatrix(aspect_ratio, -1, 1)

        # Convert vtkMatrix4x4 to a NumPy 4x4 array
        matrix = np.zeros((4, 4))
        for i in range(4):
            for j in range(4):
                matrix[i, j] = vtk_matrix.GetElement(i, j)
    except (RuntimeError, TypeError, ValueError):
        return False, None

    # 2. Convert all N world coordinates to homogeneous coordinates (N, 4)
    homogeneous_coords = np.hstack([positions_array, np.ones((active_atoms, 1))])

    # 3. Apply Matrix Multiplication: (N, 4) x (4, 4).T -> Clip Space Coordinates
    clip_coords = homogeneous_coords @ matrix.T

    # 4. Perform Perspective Divide -> Normalized Device Coordinates (NDC)
    w = clip_coords[:, 3:4]
    w_copy = np.copy(w)
    w_copy[np.abs(w_copy) < 1e-5] = 1.0
    ndc_coords = clip_coords[:, :3] / w_copy

    # 5. Transform NDC to Screen/Display Coordinates
    try:
        size = renderer.GetSize()  # (width, height)
    except (RuntimeError, TypeError, ValueError):
        return False, None

    # VTK display space coordinates: X: [0, W], Y: [0, H]
    display_coords = np.zeros((active_atoms, 2))
    display_coords[:, 0] = (ndc_coords[:, 0] + 1.0) * 0.5 * size[0]
    display_coords[:, 1] = (ndc_coords[:, 1] + 1.0) * 0.5 * size[1]

    # 6. Vectorized Distance and Hit Radius Calculation
    dx = display_coords[:, 0] - click_pos[0]
    dy = display_coords[:, 1] - click_pos[1]
    distances = np.hypot(dx, dy)

    try:
        if camera.GetParallelProjection():
            pixel_scale = size[1] / (2.0 * camera.GetParallelScale())
        else:
            view_angle_rad = np.radians(camera.GetViewAngle())
            pixel_scale = size[1] / (
                2.0 * np.abs(w.flatten()) * np.tan(view_angle_rad / 2.0)
            )
    except (RuntimeError, TypeError, ValueError):
        pixel_scale = 20.0  # Safe fallback scale

    # Pre-calculate world radii for all atoms
    world_radii = _world_radii(view_3d_manager, mol, active_atoms)

    projected_radii = world_radii * pixel_scale
    hit_radii = np.maximum(
        min_radius_px, np.minimum(max_radius_px, projected_radii + padding_px)
    )

    # 7. The atom drawn under the cursor wins, whatever lies behind it
    # (atoms behind the camera have a mirrored projection and never count)
    in_front = w.flatten() > 1e-5
    front_idx = _first_sphere_under_cursor(
        positions_array[:, :3],
        np.where(in_front, world_radii, 0.0),
        matrix,
        (
            2.0 * click_pos[0] / max(size[0], 1) - 1.0,
            2.0 * click_pos[1] / max(size[1], 1) - 1.0,
        ),
    )
    if front_idx is not None:
        return True, front_idx

    # Otherwise mask out atoms that are further than their hit radius
    valid_mask = (distances <= hit_radii) & in_front
    if not np.any(valid_mask):
        return True, None

    # 8. Score calculation and find the best index
    # Tie-breaking logic: (ratio) + (distances * 1e-8)
    scores = (distances / hit_radii) + (distances * 1e-8)

    scores[~valid_mask] = np.inf
    best_idx = int(np.argmin(scores))

    return True, (best_idx if scores[best_idx] != np.inf else None)


def _first_sphere_under_cursor(
    centers: np.ndarray,
    radii: np.ndarray,
    matrix: np.ndarray,
    cursor_ndc: tuple[float, float],
) -> Optional[int]:
    """Return the sphere that the view ray through the cursor enters first."""
    try:
        # World points on the near and far plane, under the cursor
        ends = np.linalg.solve(
            matrix,
            np.array([[*cursor_ndc, -1.0, 1.0], [*cursor_ndc, 1.0, 1.0]]).T,
        ).T
    except np.linalg.LinAlgError:
        return None
    if np.any(np.abs(ends[:, 3]) < 1e-12):
        return None
    near, far = ends[:, :3] / ends[:, 3:4]
    length = float(np.linalg.norm(far - near))
    if not np.isfinite(length) or length == 0.0:
        return None
    direction = (far - near) / length

    to_centers = centers - near
    along = to_centers @ direction
    half_chord_sq = radii**2 - (np.sum(to_centers**2, axis=1) - along**2)
    hit = half_chord_sq > 0.0
    half_chord = np.sqrt(np.where(hit, half_chord_sq, 0.0))
    hit &= along + half_chord > 0.0  # not entirely before the near plane
    if not np.any(hit):
        return None
    return int(np.argmin(np.where(hit, along - half_chord, np.inf)))


def highlight_radius(view_3d_manager: Any, mol: Any, atom_idx: int) -> float:
    """Return the radius of a selection highlight that encloses the drawn atom."""
    symbol = mol.GetAtomWithIdx(int(atom_idx)).GetSymbol()
    drawn = _atom_world_radius(view_3d_manager, mol, atom_idx)
    return max(float(VDW_DISPLAY_RADII.get(symbol, 0.4)), drawn) * 1.3


def pick_atom_index_from_screen(
    view_3d_manager: Any,
    click_pos: tuple[int, int],
    mol: Optional[Any] = None,
    padding_px: float = 8.0,
    min_radius_px: float = 14.0,
    max_radius_px: float = 96.0,
) -> Optional[int]:
    """Return the atom nearest a screen click, trying vectorized first.

    The per-atom sequential picker is only a fallback for when the vectorized
    one cannot run. A vectorized miss is final: re-checking every atom with
    VTK calls on each miss made hovering empty space in 3D edit mode O(N)
    VTK round-trips per mouse move.
    """
    try:
        ran, best_idx = _pick_vectorized(
            view_3d_manager, click_pos, mol, padding_px, min_radius_px, max_radius_px
        )
        if ran:
            return best_idx
    except (RuntimeError, TypeError, ValueError) as e:
        logging.debug("Vectorized picking failed, falling back to sequential: %s", e)

    return pick_atom_index_from_screen_sequential(
        view_3d_manager, click_pos, mol, padding_px, min_radius_px, max_radius_px
    )

#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

import copy
import math
from typing import Any

from .label_style import DEFAULT_LABEL_SETTINGS

DEFAULT_SETTINGS = {
    # --- 3D Scene Visuals ---
    "background_color": "#919191",
    "projection_mode": "Perspective",
    "lighting_enabled": True,
    "specular": 0.20,
    "specular_power": 20,
    "light_intensity": 1.0,
    "show_3d_axes": True,
    # Camera rotation speed multiplier for the 3D scene (window-size independent).
    "mouse_rotation_sensitivity": 1.0,
    "realtime_3d_drag": True,
    "rotate_group_follow_mouse": False,
    # --- 3D Labels --- (keys and how stored values are checked: utils/label_style.py)
    **DEFAULT_LABEL_SETTINGS,
    "check_stereo_after_conversion": True,
    "check_stereo_after_optimization": False,
    # --- 3D Model Parameters (Ball and Stick) ---
    "ball_stick_atom_scale": 1.0,
    "ball_stick_bond_radius": 0.1,
    "ball_stick_resolution": 16,
    "ball_stick_bond_color": "#7F7F7F",
    "ball_stick_use_cpk_bond_color": False,
    "ball_stick_double_bond_offset_factor": 2.0,
    "ball_stick_triple_bond_offset_factor": 2.0,
    "ball_stick_double_bond_radius_factor": 0.8,
    "ball_stick_triple_bond_radius_factor": 0.75,
    # --- 3D Model Parameters (CPK) ---
    "cpk_atom_scale": 1.0,
    "cpk_resolution": 32,
    # --- 3D Model Parameters (Wireframe) ---
    "wireframe_bond_radius": 0.02,
    "wireframe_resolution": 6,
    "wireframe_double_bond_offset_factor": 3.0,
    "wireframe_triple_bond_offset_factor": 3.0,
    "wireframe_double_bond_radius_factor": 0.8,
    "wireframe_triple_bond_radius_factor": 0.75,
    # --- 3D Model Parameters (Stick) ---
    "stick_bond_radius": 0.15,
    "stick_resolution": 16,
    "stick_double_bond_offset_factor": 1.5,
    "stick_triple_bond_offset_factor": 1.0,
    "stick_double_bond_radius_factor": 0.6,
    "stick_triple_bond_radius_factor": 0.4,
    # --- Other 3D Rendering Options ---
    "aromatic_torus_thickness_factor": 0.6,
    "display_aromatic_circles_3d": False,
    "display_kekule_3d": False,
    # --- 3D Conversion and Optimization ---
    "3d_conversion_mode": "fallback",
    "optimization_method": "MMFF_RDKIT",
    "optimize_intermolecular_interaction_rdkit": True,
    "freeze_metals_uff": True,
    "skip_chemistry_checks": False,
    "always_ask_charge": False,
    "log_to_file": False,
    "log_level_debug": False,
    # --- Color ---
    "bond_color": "#808080",
    "cpk_colors": {},
    # --- 2D Settings ---
    "bond_width_2d": 3.0,
    "bond_spacing_double_2d": 5.0,
    "bond_spacing_triple_2d": 6.0,
    "atom_font_size_2d": 22,
    "background_color_2d": "#FFFFFF",
    "bond_color_2d": "#222222",
    "atom_use_bond_color_2d": False,
    "bond_cap_style_2d": "Round",
    "bond_wedge_width_2d": 8.0,
    "bond_dash_count_2d": 8,
    "atom_font_family_2d": "Arial",
    "atom_font_bold_2d": True,
    "atom_font_italic_2d": False,
    "atom_font_underline_2d": False,
    "template_fusing_enabled_2d": True,
    "template_fusing_distance_2d": 5.0,
    "template_snapping_distance_2d": 14.0,
    "bond_snapping_distance_2d": 14.0,
    "prefer_coordgen_2d": False,
    "cleanup_canonical_orientation_2d": True,
    "cleanup_use_ring_templates_2d": False,
    "cleanup_straighten_bonds_2d": False,
    "cleanup_avoid_clashes_2d": False,
}


def normalize_settings(loaded: dict[str, Any]) -> dict[str, Any]:
    """Keep plugin settings while replacing unsafe built-in values with defaults."""
    result = copy.deepcopy(DEFAULT_SETTINGS)
    result.update(loaded)
    for key, default in DEFAULT_SETTINGS.items():
        value = result[key]
        valid = True
        if isinstance(default, bool):
            valid = isinstance(value, bool)
        elif isinstance(default, (int, float)):
            try:
                number = float(value)
                valid = (
                    isinstance(value, (int, float))
                    and not isinstance(value, bool)
                    and math.isfinite(number)
                    and 0 <= number <= (2**31 - 1) / 1000
                )
                if isinstance(default, int):
                    valid = valid and number.is_integer()
                if key.endswith("_resolution") or key in (
                    "bond_dash_count_2d",
                    "atom_font_size_2d",
                ):
                    valid = valid and number >= 1
                if valid:
                    result[key] = int(number) if isinstance(default, int) else number
            except (ValueError, TypeError, OverflowError):
                valid = False
        elif isinstance(default, str):
            valid = isinstance(value, str) and bool(value.strip())
        elif isinstance(default, dict):
            valid = isinstance(value, dict)
            if valid:
                result[key] = {
                    symbol: color
                    for symbol, color in value.items()
                    if isinstance(symbol, str) and isinstance(color, str)
                }
        if not valid:
            result[key] = copy.deepcopy(default)
    return result

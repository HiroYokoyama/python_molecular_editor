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
import copy
import json
import math
import os
import shutil
import sys
from typing import Any, Dict, Optional

# PySide6 Modules
from PySide6.QtCore import QLineF, QPointF, QRectF, Qt, QTimer, QUrl
from PySide6.QtGui import (
    QAction,
    QActionGroup,
    QBrush,
    QColor,
    QDesktopServices,
    QFont,
    QIcon,
    QKeySequence,
    QPainter,
    QPalette,
    QPen,
    QPixmap,
    QPolygonF,
)
from PySide6.QtWidgets import (
    QApplication,
    QHBoxLayout,
    QLabel,
    QMenu,
    QMessageBox,
    QPushButton,
    QSizePolicy,
    QSplitter,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..utils.default_settings import normalize_settings
from ..plugins.plugin_manager import PluginManager
from ..utils.system_utils import detect_system_dark_mode

try:
    import winreg
except ImportError:
    winreg = None  # type: ignore[assignment]


from ..utils.constants import DEFAULT_CPK_COLORS, FONT_FAMILY, NUM_DASHES, VERSION
from .atom_item import warm_font_cache
from .custom_qt_interactor import CustomQtInteractor
from ..core.molecular_data import MolecularData
from .molecule_scene import MoleculeScene
from .plugin_menu_manager import PluginMenuManager
from .save_path import check_writable
from .settings_dialog import SettingsDialog
from .menu_utils import add_menu
from .zoomable_view import ZoomableView


# Distinct from None, which is a real answer meaning "OS preference unknown".
_UNQUERIED = object()


class MainInitManager:
    """Feature class separated from main_window.py"""

    def __init__(
        self, host: Any, initial_file: Optional[str] = None, safe_mode: bool = False
    ) -> None:
        """Initialize the main initialization manager, setting up state and references."""
        self.host = host
        # Explicit declarations for Mypy
        self._os_dark_pref: Any = _UNQUERIED
        self.scene: Any = None  # MoleculeScene, created during init
        self.data: Optional[MolecularData] = None
        self.formula_label: Optional[QLabel] = None
        self.status_bar: Optional[Any] = None
        self.undo_action: Optional[QAction] = None
        self.redo_action: Optional[QAction] = None
        self.cut_action: Optional[QAction] = None
        self.copy_action: Optional[QAction] = None
        self.import_menu: Optional[QMenu] = None
        self.toolbar: Any = None
        self.toolbar_bottom: Any = None
        self.plugin_toolbar: Optional[QToolBar] = None
        self.tool_group: Optional[QActionGroup] = None
        self.style_group: Optional[QActionGroup] = None
        self.other_atom_action: Optional[QAction] = None
        self.splitter: Optional[QSplitter] = None
        self.cleanup_button: Optional[QPushButton] = None
        self.convert_button: Optional[QPushButton] = None
        self.optimize_3d_button: Optional[QPushButton] = None
        self.export_button: Optional[QToolButton] = None
        self.style_button: Optional[QToolButton] = None
        self.optimization_method: str = "MMFF_RDKIT"

        self.host.init_manager = self
        # This helper is not used as a mixin in this project; initialization
        # happens on the `QMainWindow` base class in
        # `MainWindow.__init__` directly.
        self.host.setAcceptDrops(True)
        self.settings_dir = os.path.join(os.path.expanduser("~"), ".moleditpy")
        self.settings_file = os.path.join(self.settings_dir, "settings.json")
        self.settings: Dict[str, Any] = {}  # Will be populated by load_settings
        self.load_settings()
        self.host.initial_settings = copy.deepcopy(self.settings)
        self.host.setWindowTitle("MoleditPy Ver. " + VERSION)
        self.host.setGeometry(100, 100, 1400, 800)
        self.host.set_molecule_data(MolecularData())
        self.host.set_current_molecule(None)
        self.host.set_is_2d_editable(True)
        self.host.is_xyz_derived = (
            False  # Flag indicating if the molecule is derived from XYZ
        )
        # Chemical check flags: whether a chemical/sanitization check was attempted and whether it failed
        self.host.chem_check_tried = False
        self.host.chem_check_failed = False
        self.host.template_dialog = None
        self.host.picking_consumed = False
        self.mode_actions: Dict[str, Any] = {}

        # Variable tracking the saved state
        self.host.set_has_unsaved_changes(False)
        self.settings_dirty = True
        self.current_file_path: Optional[str] = None
        self.host.initialization_complete = False
        self.host.ih_update_counter = 0

        # Initialization of the plugin manager
        if safe_mode:
            logging.info("Safe mode: plugins disabled.")
            self.host.plugin_manager = None
        else:
            try:
                self.host.plugin_manager = PluginManager()
            except (AttributeError, RuntimeError, ValueError) as e:
                logging.warning(f"Failed to initialize PluginManager: {e}")
                self.host.plugin_manager = None

        # Dictionary holding data for plugins that haven't been loaded
        self._preserved_plugin_data: Dict[str, Any] = {}

        self.plugin_menubar_separator_added = False
        self.plugin_menu_manager = PluginMenuManager(self)
        self.active_worker_ids: set[int] = set()
        self.analysis_action: Any = None
        self.atom_index_base_0_action: Any = None
        self.atom_index_base_1_action: Any = None
        self.atom_index_base_menu: Any = None
        self.conv_actions: Any = None
        self.edit_3d_action: Any = None
        self.halt_ids: set[Any] = set()
        self.measurement_action: Any = None
        self.next_conversion_id = 1
        self.opt3d_actions: Any = None
        self.opt3d_method_labels: Dict[str, str] = {}
        self.paste_action: Any = None
        self.plugin_menu: Any = None
        self.show_atom_coords_action: Any = None
        self.show_atom_symbol_action: Any = None
        self.show_index_action: Any = None
        self.show_original_id_action: Any = None
        self.show_xyz_index_action: Any = None
        self.toggle_chiral_action: Any = None
        self.view_2d: Any = None
        self.init_ui()
        self.init_worker_thread()
        self.host.ui_manager.setup_3d_picker()
        # Install event filter to capture window close events (handled in UIManager)
        self.host.installEventFilter(self.host.ui_manager)

        self.host.state_manager.reset_undo_stack()
        self.scene.selectionChanged.connect(  # type: ignore[attr-defined]
            self.host.edit_actions_manager.update_edit_menu_actions
        )
        QApplication.clipboard().dataChanged.connect(  # type: ignore[union-attr]
            self.host.edit_actions_manager.update_edit_menu_actions
        )

        self.host.edit_actions_manager.update_edit_menu_actions()

        if initial_file:
            # Deferred: a load-error dialog raised in the constructor would block the window from showing
            QTimer.singleShot(
                0, self.host, lambda: self.load_command_line_file(initial_file)
            )

        QTimer.singleShot(0, self.host, self.apply_initial_settings)
        # After apply_initial_settings, so the user's own font family is warmed.
        QTimer.singleShot(0, self.host, self._warm_font_cache)
        # Camera initialization flag (permits reset only during the first draw)
        self._camera_initialized = False

        # Set initial menu text and state
        self.host.view_3d_manager.update_atom_id_menu_text()
        self.host.view_3d_manager.update_atom_id_menu_state()

        # Set initialization complete
        self.host.initialization_complete = True
        self.host.state_manager.update_window_title()  # Update title after initialization is complete
        # Ensure initial keyboard/mouse focus is placed on the 2D view
        # when opening a file or starting the application. This avoids
        # accidental focus landing on toolbar/buttons (e.g. Optimize 2D).
        try:
            QTimer.singleShot(0, self.host, self.view_2d.setFocus)  # type: ignore[attr-defined]
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress non-critical UI/menu initialization errors

    def _warm_font_cache(self) -> None:
        """Resolve the atom-label font now, in the user's configured family."""
        scene = getattr(self, "scene", None)
        font = None
        if scene is not None:
            family = scene.get_setting("atom_font_family_2d", FONT_FAMILY)
            size = scene.get_setting("atom_font_size_2d", 22)
            bold = scene.get_setting("atom_font_bold_2d", True)
            font = QFont(
                family, size, QFont.Weight.Bold if bold else QFont.Weight.Normal
            )
        warm_font_cache(font)

    def init_ui(self) -> None:
        """Set the window icon and initialize main layout, toolbars, and menu bar."""
        script_dir = os.path.dirname(os.path.abspath(__file__))
        if sys.platform == "win32":
            icon_path = os.path.join(script_dir, "..", "assets", "icon.ico")
        else:
            icon_path = os.path.join(script_dir, "..", "assets", "icon.png")

        # Create a QIcon object directly from the file path
        if os.path.exists(icon_path):
            app_icon = QIcon(icon_path)

            # Set the icon for both the window and the application
            self.host.setWindowIcon(app_icon)
            QApplication.instance().setWindowIcon(app_icon)  # type: ignore[union-attr]
        else:
            logging.warning(f"Warning: Icon file not found: {icon_path}")

        self._init_main_layout()
        self._init_toolbars()
        self.init_menu_bar()

        self._setup_action_groups(self.toolbar, self.toolbar_bottom)

    def init_menu_bar(self) -> None:
        """Populate the menu bar with all standard and plugin menus."""
        menu_bar = self.host.menuBar()

        self._init_file_menu(menu_bar)
        self._init_edit_menu(menu_bar)
        self._init_view_menu(menu_bar)
        self._init_analysis_menu(menu_bar)
        self._init_edit_3d_menu(menu_bar)
        self._init_plugin_menu(menu_bar)
        self._init_settings_menu(menu_bar)
        self._init_help_menu(menu_bar)

        # Consistently set initial state for 3D-related features
        self.host.ui_manager.enable_3d_features(False)

        # Finally, populate plugins now that all menus are created
        self.plugin_menu_manager.update_plugin_menu(self.plugin_menu)

    def init_worker_thread(self) -> None:
        """Initialize shared state for managing background calculation workers."""
        # Initialize shared state for calculation runs.
        self.halt_ids = set()
        self.next_conversion_id = 1
        self.active_worker_ids = set()
        self.host.reset_active_calc_threads()

    def load_command_line_file(self, file_path: str) -> None:
        """Open file specified by command-line argument"""
        if not file_path:
            return
        if not os.path.exists(file_path):
            self.host.statusBar().showMessage(f"File not found: {file_path}")
            return

        # Helper for extension
        _, ext_with_dot = os.path.splitext(file_path)
        ext_with_dot = ext_with_dot.lower()
        # Legacy variable name (no dot)
        file_ext = ext_with_dot.lstrip(".")

        # 1. Custom Plugin Openers
        if (
            self.host.plugin_manager
            and ext_with_dot in self.host.plugin_manager.file_openers
        ):
            openers = self.host.plugin_manager.file_openers[ext_with_dot]
            # Iterate through openers (already sorted by priority)
            for opener_info in openers:
                try:
                    callback = opener_info["callback"]
                    # Only an explicit False declines the file; None, the
                    # documented return of older plugins, still means handled.
                    if callback(file_path) is False:
                        continue

                    self.current_file_path = file_path
                    self.host.state_manager.update_window_title()
                    return  # Success
                except (Exception, SystemExit):
                    # plugins have full app access; any failure falls through to the next opener
                    logging.warning(
                        "Plugin opener failed for '%s'",
                        opener_info.get("plugin", "Unknown"),
                        exc_info=True,
                    )
                    continue

        if file_ext in ["mol", "sdf"]:
            self.host.io_manager.load_mol_file_for_3d_viewing(file_path)
        elif file_ext == "xyz":
            self.host.io_manager.load_xyz_for_3d_viewing(file_path)
        elif file_ext in ["pmeraw", "pmeprj"]:
            self.host.io_manager.open_project_file(file_path=file_path)
            QTimer.singleShot(100, self.host, self.host.view_3d_manager.fit_to_view)
        else:
            self.host.statusBar().showMessage(f"Unsupported file type: {file_ext}")

    def apply_initial_settings(self) -> None:
        """Apply saved settings to the 3D view after UI initialization is complete."""

        try:
            self.update_cpk_colors_from_settings()
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress non-critical UI/menu/settings sync errors

        if (
            self.host.view_3d_manager.plotter
            and self.host.view_3d_manager.plotter.renderer
        ):
            bg_color = self.settings.get("background_color", "#919191")
            self.host.view_3d_manager.plotter.set_background(bg_color)
            self.host.view_3d_manager.apply_3d_settings()

            # Redraw if molecule exists
            mol = self.host.view_3d_manager.current_mol
            if mol:
                self.host.view_3d_manager.draw_molecule_3d(mol)

        try:
            if hasattr(self, "scene") and self.scene:
                # Apply 2D background color
                bg_color_2d = self.settings.get("background_color_2d", "#FFFFFF")
                self.scene.setBackgroundBrush(QBrush(QColor(bg_color_2d)))

                for it in list(self.scene.items()):
                    if hasattr(it, "update_style"):  # Safe
                        it.update_style()
                self.scene.update()
                for v in list(self.scene.views()):
                    v.viewport().update()
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress non-critical UI/menu/settings sync errors

    def update_cpk_colors_from_settings(self) -> None:
        """Update global CPK_COLORS and CPK_COLORS_PV from saved settings overrides.

        This modifies the in-memory CPK_COLORS mapping (not persisted until settings are saved).
        Only keys present in self.settings['cpk_colors'] are changed; other elements keep the defaults.
        """
        try:
            overrides = self.settings.get("cpk_colors", {}) or {}

            modules_to_update = []
            for name, mod in sys.modules.items():
                if (
                    name.endswith("utils.constants")
                    or name == "constants"
                    or "moleditpy.utils.constants" in name
                ):
                    if hasattr(mod, "CPK_COLORS") and isinstance(mod.CPK_COLORS, dict):
                        modules_to_update.append(mod)

            if not modules_to_update:
                from ..utils import constants as constants_mod

                modules_to_update.append(constants_mod)

            for mod in modules_to_update:
                mod.CPK_COLORS.clear()
                for k, v in DEFAULT_CPK_COLORS.items():
                    mod.CPK_COLORS[k] = QColor(v) if not isinstance(v, QColor) else v

                # Apply overrides from settings
                for k, hexv in overrides.items():
                    if isinstance(hexv, str) and hexv:
                        mod.CPK_COLORS[k] = QColor(hexv)

                # Rebuild the PV representation in-place too
                if hasattr(mod, "CPK_COLORS_PV"):
                    mod.CPK_COLORS_PV.clear()
                    for k, c in mod.CPK_COLORS.items():
                        mod.CPK_COLORS_PV[k] = [
                            c.redF(),
                            c.greenF(),
                            c.blueF(),
                        ]
        except (AttributeError, RuntimeError, TypeError, ValueError) as e:
            logging.warning(f"Failed to update CPK colors from settings: {e}")

    def open_settings_dialog(self) -> None:
        """Open the application settings dialog."""
        dialog = SettingsDialog(self.settings, self.host)
        # Settings application and 3D view updates are handled by the accept() method.
        dialog.exec()

    def reset_all_settings_menu(self) -> None:
        """Prompt the user and reset all application settings to defaults."""
        if not self._confirm_settings_reset():
            return

        try:
            self._perform_settings_reset()
            self._refresh_ui_after_reset()
            QMessageBox.information(
                self.host, "Reset Complete", "All settings have been reset to defaults."
            )
        except (AttributeError, RuntimeError, ValueError, OSError) as e:
            logging.warning("Could not reset settings", exc_info=True)
            QMessageBox.warning(
                self.host, "Reset Failed", f"Could not reset settings: {e}"
            )

    def _confirm_settings_reset(self) -> bool:
        """Show a confirmation dialog for resetting settings."""
        return (
            QMessageBox.question(
                self.host,
                "Reset All Settings",
                "Are you sure you want to reset all settings to defaults?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            )
            == QMessageBox.StandardButton.Yes
        )

    def _perform_settings_reset(self) -> None:
        """Delete the settings file and reload defaults."""
        if os.path.exists(self.settings_file):
            os.remove(self.settings_file)
        self.load_settings()
        self.settings_dirty = True

    def _refresh_ui_after_reset(self) -> None:
        """Update all UI components to reflect the reset settings."""
        # 1. Refresh related dialogs if open
        for w in QApplication.topLevelWidgets():
            with suppress_log(AttributeError, RuntimeError, TypeError):
                # ColorSettingsDialog has no refresh method; reopening reflects the reset
                if isinstance(w, SettingsDialog):
                    w.update_ui_from_settings(self.settings)

        # 2. Update internal state and sync CPK colors
        self.optimization_method = self.settings.get(
            "optimization_method", "MMFF_RDKIT"
        )
        try:
            self.update_cpk_colors_from_settings()
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(f"Suppressed exception: {e}")

        # 3. Synchronize menu actions with new settings
        self._sync_settings_to_menu_actions()

        # 4. Refresh 2D and 3D views
        self._refresh_views_after_reset()

    def _sync_settings_to_menu_actions(self) -> None:
        """Synchronize menu action checked states with current settings."""
        with suppress_log(AttributeError, RuntimeError, TypeError):
            self.toggle_chiral_action.setChecked(
                self.host.view_3d_manager.show_chiral_labels
            )

        with suppress_log(AttributeError, RuntimeError, TypeError):
            # Optimization actions
            if hasattr(self, "opt3d_actions"):
                current_method = (
                    getattr(self, "optimization_method", "") or ""
                ).upper()
                for key, action in self.opt3d_actions.items():
                    # Use case-insensitive comparison for robustness
                    action.setChecked(key.upper() == current_method)

            # Conversion actions
            if self.conv_actions:
                mode = (
                    self.settings.get("3d_conversion_mode", "fallback") or ""
                ).lower()
                for key, action in self.conv_actions.items():
                    action.setChecked(key.lower() == mode)

            # Intermolecular interaction
            self.host.intermolecular_rdkit_action.setChecked(
                self.settings.get("optimize_intermolecular_interaction_rdkit", True)
            )
            self.host.freeze_metals_uff_action.setChecked(
                self.settings.get("freeze_metals_uff", True)
            )

    def _refresh_views_after_reset(self) -> None:
        """Refresh 2D and 3D views after settings reset."""
        # Refresh 3D View
        try:
            self.host.view_3d_manager.apply_3d_settings()
            if self.host.view_3d_manager.current_mol:
                self.host.view_3d_manager.draw_molecule_3d(
                    self.host.view_3d_manager.current_mol
                )
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(f"Suppressed exception: {e}")

        # Refresh 2D View
        if self.scene:
            try:
                bg_c = self.settings.get("background_color_2d", "#FFFFFF")
                self.scene.setBackgroundBrush(QBrush(QColor(bg_c)))
                for item in self.scene.items():
                    with suppress_log(AttributeError, RuntimeError, TypeError):
                        if type(item).__name__ not in ("AtomItem", "BondItem"):
                            continue
                        if hasattr(item, "update_style"):
                            item.update_style()
                self.scene.update()
                for v in self.scene.views():
                    v.viewport().update()
            except (AttributeError, RuntimeError, ValueError, TypeError) as e:
                logging.debug(f"Suppressed exception: {e}")

    def load_settings(self) -> None:
        """Load settings from a JSON file, or use defaults if the file is missing."""
        # 1. Start with default settings
        self.settings = self._get_default_settings()

        # 2. Try to load from user's settings file
        try:
            if os.path.exists(self.settings_file):
                with open(self.settings_file, "r", encoding="utf-8") as f:
                    loaded_settings = json.load(f)

                    # 3. Handle legacy settings migration
                    self._migrate_legacy_settings(loaded_settings)

                    # 4. Update settings with loaded values
                    self.settings = normalize_settings(loaded_settings)
        except (AttributeError, RuntimeError, ValueError, TypeError, IOError):
            # Use defaults on any error
            # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError, IOError
            logging.debug("Suppressed non-critical error", exc_info=True)

        # 4.5 Save initial settings copy for change detection
        self.host.initial_settings = copy.deepcopy(self.settings)

        # 5. Apply loaded settings to application state
        self.host.set_show_chiral_labels(self.settings.get("show_chiral_labels", False))
        # Apply optimization method
        if "optimization_method" in self.settings:
            self.optimization_method = self.settings["optimization_method"]

    def save_settings(self) -> None:
        """Persist the current settings to disk if they are dirty."""
        if not self.settings_dirty or self.settings == self.host.initial_settings:
            return
        try:
            if not os.path.exists(self.settings_dir):
                os.makedirs(self.settings_dir)
            # Replace the file only once the complete text is on the disk; the
            # real path, so that a linked settings file stays a link
            text = json.dumps(self.settings, indent=4)
            destination = os.path.realpath(self.settings_file)
            # os.replace needs only a writable folder and ignores a protected file
            check_writable(destination)
            temporary_path = f"{destination}.tmp"
            try:
                # Private from the start: the settings file may be so
                with open(
                    temporary_path,
                    "w",
                    encoding="utf-8",
                    opener=lambda path, flags: os.open(path, flags, 0o600),
                ) as f:
                    f.write(text)
                    f.flush()
                    os.fsync(f.fileno())
                if os.path.exists(destination):
                    shutil.copymode(destination, temporary_path)
                os.replace(temporary_path, destination)
            except OSError:
                if os.path.exists(temporary_path):
                    os.remove(temporary_path)
                raise
            self.settings_dirty = False
            self.host.initial_settings = copy.deepcopy(self.settings)
        except (AttributeError, RuntimeError, ValueError, TypeError, OSError) as e:
            logging.warning(f"Error saving settings: {e}")

    # --- UI Initialization Helpers ---
    def _init_main_layout(self) -> None:
        """Initialize the main layout with splitter and panels."""
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        # Make splitter handle thicker for visibility
        self.splitter.setHandleWidth(8)
        # Improve splitter handle style
        self.splitter.setStyleSheet("""
            QSplitter::handle {
                background-color: #ccc;
                border: 1px solid #999;
                border-radius: 4px;
                margin: 2px;
            }
            QSplitter::handle:hover {
                background-color: #aaa;
            }
            QSplitter::handle:pressed {
                background-color: #888;
            }
        """)
        self.host.setCentralWidget(self.splitter)

        left_pane = QWidget()
        left_pane.setAcceptDrops(True)
        left_layout = QVBoxLayout(left_pane)
        self._init_left_panel(left_layout)
        self.splitter.addWidget(left_pane)

        right_pane = QWidget()
        right_layout = QVBoxLayout(right_pane)
        self._init_right_panel(right_layout)
        self.splitter.addWidget(right_pane)

        # Monitor splitter movement
        self.splitter.splitterMoved.connect(self.host.ui_manager.on_splitter_moved)
        self.splitter.setSizes([600, 600])

        # Set tooltip for splitter handle
        QTimer.singleShot(100, self.host, self.host.ui_manager.setup_splitter_tooltip)

        # Settings to separate status bar segments
        self.status_bar = self.host.statusBar()
        self.formula_label = QLabel("")  # Create label to be displayed on the right
        # Add margin to the right end for better appearance
        self.formula_label.setStyleSheet("padding-right: 8px;")
        # Add label as a permanent widget on the right
        self.status_bar.addPermanentWidget(self.formula_label)

    # --- Settings and Plugin Helpers ---
    def _get_default_settings(self) -> Dict[str, Any]:
        """Return a dictionary of default application settings."""
        return normalize_settings({})

    def _migrate_legacy_settings(self, loaded_settings: Dict[str, Any]) -> None:
        """Handle migration of legacy settings keys."""
        # Migrate old key 'clean_up_2d_on_conversion'
        if "clean_up_2d_on_conversion" in loaded_settings:
            if loaded_settings["clean_up_2d_on_conversion"]:
                loaded_settings["3d_conversion_mode"] = "rdkit"
            del loaded_settings["clean_up_2d_on_conversion"]

        # Retired built-in optimizers cannot be restored as active methods.
        loaded_settings.pop("use_obabel_optimization", None)
        method = str(loaded_settings.get("optimization_method", ""))
        if method.upper().endswith("_OBABEL"):
            loaded_settings["optimization_method"] = "MMFF_RDKIT"
        if loaded_settings.get("3d_conversion_mode") == "obabel":
            loaded_settings["3d_conversion_mode"] = "fallback"

    def _init_left_panel(self, left_layout: Any) -> None:
        """Initialize the left panel (2D view and buttons)."""
        self.scene = MoleculeScene(self.host.state_manager.data, self.host)
        self.scene.setSceneRect(-4000, -4000, 4000, 4000)
        self.scene.setBackgroundBrush(QColor("#FFFFFF"))

        self.view_2d = ZoomableView(self.scene, self.host)
        self.view_2d.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.view_2d.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding
        )
        left_layout.addWidget(self.view_2d, 1)

        self.view_2d.scale(0.75, 0.75)

        # --- Left panel button layout ---
        left_buttons_layout = QHBoxLayout()
        self.cleanup_button = QPushButton("Clean Up 2D")
        self.cleanup_button.clicked.connect(
            self.host.edit_actions_manager.clean_up_2d_structure
        )
        left_buttons_layout.addWidget(self.cleanup_button)

        self.convert_button = QPushButton("Convert 2D to 3D")
        # Wrapped: clicked(bool) would otherwise arrive as conversion_mode.
        self.convert_button.clicked.connect(
            lambda: self.host.compute_manager.trigger_conversion()
        )
        # Allow right-click to open a temporary conversion-mode menu
        try:
            self.convert_button.setContextMenuPolicy(
                Qt.ContextMenuPolicy.CustomContextMenu
            )
            self.convert_button.customContextMenuRequested.connect(
                self.host.compute_manager.show_convert_menu
            )
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress non-critical UI/menu initialization errors

        left_buttons_layout.addWidget(self.convert_button)
        left_layout.addLayout(left_buttons_layout)

    def _init_right_panel(self, right_layout: Any) -> None:
        """Initialize the right panel (3D view and buttons)."""
        plotter = CustomQtInteractor(
            right_layout.parentWidget(), main_window=self.host, lighting="none"
        )
        self.host.set_plotter(plotter)
        self.host.view_3d_manager.plotter.setAcceptDrops(False)
        self.host.view_3d_manager.plotter.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding
        )
        self.host.view_3d_manager.plotter.setContextMenuPolicy(
            Qt.ContextMenuPolicy.NoContextMenu
        )

        # 2. Add 3D view to layout
        right_layout.addWidget(self.host.view_3d_manager.plotter, 1)
        # self.host.view_3d_manager.plotter.installEventFilter(self)
        # 3. Create horizontal layout for buttons
        right_buttons_layout = QHBoxLayout()

        # 3D Optimize button
        self.optimize_3d_button = QPushButton("Optimize 3D")
        self.optimize_3d_button.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )
        self.optimize_3d_button.clicked.connect(
            lambda: self.host.compute_manager.optimize_3d_structure()
        )
        self.optimize_3d_button.setEnabled(False)
        # Initialized via _enable_3d_features(False)
        # Allow right-click to open a temporary optimization-method menu
        try:
            self.optimize_3d_button.setContextMenuPolicy(
                Qt.ContextMenuPolicy.CustomContextMenu
            )
            self.optimize_3d_button.customContextMenuRequested.connect(
                self.host.compute_manager.show_optimize_menu
            )
        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            logging.debug(
                f"Suppressed exception: {e}"
            )  # Suppress non-critical UI/menu initialization errors

        right_buttons_layout.addWidget(self.optimize_3d_button)

        # Export button with menu
        self.export_button = QToolButton()
        self.export_button.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )
        self.export_button.setText("Export 3D")
        self.export_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.export_button.setEnabled(False)  # Initially disabled

        export_menu = QMenu(self.host)
        export_mol_action = QAction("Export as MOL...", self.host)
        export_mol_action.triggered.connect(self.host.io_manager.save_3d_as_mol)
        export_menu.addAction(export_mol_action)

        export_xyz_action = QAction("Export as XYZ...", self.host)
        export_xyz_action.triggered.connect(self.host.io_manager.save_as_xyz)
        export_menu.addAction(export_xyz_action)

        export_png_action = QAction("Export as PNG...", self.host)
        export_png_action.triggered.connect(self.host.export_manager.export_3d_png)
        export_menu.addAction(export_png_action)

        self.export_button.setMenu(export_menu)
        right_buttons_layout.addWidget(self.export_button)

        # 4. Add horizontal layout to vertical layout
        right_layout.addLayout(right_buttons_layout)

    def _init_toolbars(self) -> None:
        """Initialize and organize toolbars."""
        # Row 1: Main Toolbar
        self.toolbar = QToolBar("Main Toolbar")
        self.host.addToolBar(self.toolbar)

        # Row 2: Templates
        with suppress_log(AttributeError):
            self.host.addToolBarBreak(Qt.ToolBarArea.TopToolBarArea)
        self.toolbar_bottom = QToolBar("Templates Toolbar")
        self.host.addToolBar(Qt.ToolBarArea.TopToolBarArea, self.toolbar_bottom)

        # Row 3: Plugins
        with suppress_log(AttributeError):
            self.host.addToolBarBreak(Qt.ToolBarArea.TopToolBarArea)
        self.plugin_toolbar = QToolBar("Plugin Toolbar")
        self.host.addToolBar(Qt.ToolBarArea.TopToolBarArea, self.plugin_toolbar)
        self.plugin_toolbar.hide()

    def _setup_action_groups(self, toolbar: QToolBar, toolbar_bottom: QToolBar) -> None:
        """Set up action groups and tool actions."""
        self.tool_group = QActionGroup(self.host)
        self.tool_group.setExclusive(True)

        self._add_atom_actions(toolbar)
        self._add_bond_actions(toolbar)
        self._add_charge_radical_actions(toolbar)
        self._add_template_actions(toolbar_bottom)
        self._add_3d_edit_actions(toolbar)

        # Set default tool
        self.host.ui_manager.set_mode("atom_C")
        if "atom_C" in self.mode_actions:
            self.mode_actions["atom_C"].setChecked(True)

    def _add_atom_actions(self, toolbar: QToolBar) -> None:
        """Add standard atom selection actions to the toolbar."""
        actions_data = [
            ("Select", "select", "Space"),
            ("C", "atom_C", "c"),
            ("H", "atom_H", "h"),
            ("B", "atom_B", "b"),
            ("N", "atom_N", "n"),
            ("O", "atom_O", "o"),
            ("S", "atom_S", "s"),
            ("Si", "atom_Si", "Shift+S"),
            ("P", "atom_P", "p"),
            ("F", "atom_F", "f"),
            ("Cl", "atom_Cl", "Shift+C"),
            ("Br", "atom_Br", "Shift+B"),
            ("I", "atom_I", "i"),
            ("Other...", "atom_other", ""),
        ]

        for text, mode, shortcut in actions_data:
            if text == "C":
                toolbar.addSeparator()
            action = QAction(text, self.host)
            if mode == "select":
                action.setIcon(self._create_tool_icon(mode))
            if mode != "atom_other":
                action.setCheckable(True)
            if shortcut:
                action.setToolTip(f"{text} ({shortcut})")

            if mode == "atom_other":
                action.triggered.connect(
                    self.host.dialog_manager.open_periodic_table_dialog
                )
                self.other_atom_action = action
            else:
                action.triggered.connect(
                    lambda c, m=mode: self.host.ui_manager.set_mode(m)
                )
                self.mode_actions[mode] = action
                self.tool_group.addAction(action)  # type: ignore[union-attr]
            toolbar.addAction(action)
        toolbar.addSeparator()

    def _add_bond_actions(self, toolbar: QToolBar) -> None:
        """Add bond type selection actions with custom icons."""
        bonds = [
            ("Single Bond", "bond_1_0", "1", "single"),
            ("Double Bond", "bond_2_0", "2", "double"),
            ("Triple Bond", "bond_3_0", "3", "triple"),
            ("Dative Bond (donor → acceptor)", "bond_dative", "A", "dative"),
            ("Wedge Bond", "bond_1_1", "W", "wedge"),
            ("Dash Bond", "bond_1_2", "D", "dash"),
            ("Toggle R/S", "rs_label", "R", "rs_toggle"),
            ("Toggle E/Z", "bond_2_5", "E/Z", "ez_toggle"),
        ]

        for text, mode, shortcut, icon_type in bonds:
            action = QAction(self.host)
            action.setIcon(self._create_bond_icon(icon_type))
            action.setToolTip(f"{text} ({shortcut})")
            action.setCheckable(True)
            action.triggered.connect(
                lambda checked, m=mode: self.host.ui_manager.set_mode(m)
            )
            self.mode_actions[mode] = action
            toolbar.addAction(action)
            self.tool_group.addAction(action)  # type: ignore[union-attr]
        toolbar.addSeparator()

    def _add_chain_action(self, toolbar: QToolBar) -> None:
        """Add the drag-to-draw alkyl chain action."""
        action = QAction(self.host)
        action.setIcon(self._create_chain_icon())
        action.setToolTip("Alkyl Chain — drag to draw a zigzag chain")
        action.setCheckable(True)
        action.triggered.connect(lambda checked: self.host.ui_manager.set_mode("chain"))
        self.mode_actions["chain"] = action
        toolbar.addAction(action)
        self.tool_group.addAction(action)  # type: ignore[union-attr]

    def _add_charge_radical_actions(self, toolbar: QToolBar) -> None:
        """Add charge and radical modification actions."""
        ops = [
            ("+ Charge", "charge_plus", "Increase Atom Charge (+)"),
            ("- Charge", "charge_minus", "Decrease Atom Charge (-)"),
            ("Radical", "radical", "Toggle Radical (0/1/2) (.)"),
        ]

        for text, mode, tooltip in ops:
            action = QAction(text, self.host)
            action.setIcon(self._create_tool_icon(mode))
            action.setCheckable(True)
            action.setToolTip(tooltip)
            action.triggered.connect(lambda c, m=mode: self.host.ui_manager.set_mode(m))
            self.mode_actions[mode] = action
            toolbar.addAction(action)
            self.tool_group.addAction(action)  # type: ignore[union-attr]

    def _add_template_actions(self, toolbar_bottom: QToolBar) -> None:
        """Add structural template actions (rings, etc.) to the bottom toolbar."""
        toolbar_bottom.addWidget(QLabel(" Templates:"))
        templates = [("Benzene", "template_benzene", 6)] + [
            (f"{i}-Ring", f"template_{i}", i) for i in range(3, 10)
        ]

        for text, mode, n in templates:
            action = QAction(self.host)
            action.setCheckable(True)
            is_benzene = text == "Benzene"
            action.setIcon(self._create_template_icon(n, is_benzene=is_benzene))
            action.setToolTip(
                f"{text} Template (4)" if is_benzene else f"{text} Template"
            )
            action.triggered.connect(lambda c, m=mode: self.host.ui_manager.set_mode(m))
            self.mode_actions[mode] = action
            toolbar_bottom.addAction(action)
            self.tool_group.addAction(action)  # type: ignore[union-attr]

        self._add_chain_action(toolbar_bottom)

        user_action = QAction("USER", self.host)
        user_action.setCheckable(True)
        user_action.setToolTip("Open User Templates Dialog")
        user_action.triggered.connect(
            self.host.dialog_manager.open_template_dialog_and_activate
        )
        self.mode_actions["template_user"] = user_action
        toolbar_bottom.addAction(user_action)
        self.tool_group.addAction(user_action)  # type: ignore[union-attr]

    def _add_3d_edit_actions(self, toolbar: QToolBar) -> None:
        """Add 3D-specific selection and manipulation actions."""
        spacer = QWidget()
        spacer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        toolbar.addWidget(spacer)

        self.measurement_action = QAction("3D Select", self.host)
        self.measurement_action.setCheckable(True)
        self.measurement_action.setToolTip(
            "Enable distance, angle, and dihedral measurement in 3D view"
        )
        self.measurement_action.triggered.connect(
            self.host.edit_3d_manager.toggle_measurement_mode
        )
        toolbar.addAction(self.measurement_action)

        self.edit_3d_action = QAction("3D Drag", self.host)
        self.edit_3d_action.setCheckable(True)
        self.edit_3d_action.setToolTip(
            "Toggle 3D atom dragging mode (Hold Alt for temporary mode)"
        )
        self.edit_3d_action.toggled.connect(self.host.ui_manager.toggle_3d_edit_mode)
        toolbar.addAction(self.edit_3d_action)

        self.style_button = QToolButton()
        self.style_button.setText("3D Style")
        self.style_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        toolbar.addWidget(self.style_button)

        style_menu = QMenu(self.host)
        self.style_button.setMenu(style_menu)
        self.style_group = style_group = QActionGroup(self.host)
        style_group.setExclusive(True)

        for name, key in [
            ("Ball && Stick", "ball_and_stick"),
            ("CPK (Space-filling)", "cpk"),
            ("Wireframe", "wireframe"),
            ("Stick", "stick"),
        ]:
            action = QAction(name, self.host)
            action.setCheckable(True)
            action.setProperty("moleditpy_3d_style", key)
            if key == "ball_and_stick":
                action.setChecked(True)
            action.triggered.connect(
                lambda checked=False, k=key: self.host.view_3d_manager.set_3d_style(k)
            )
            style_menu.addAction(action)
            style_group.addAction(action)

        if self.host.plugin_manager:
            self.plugin_menu_manager.update_style_menu_with_plugins()

    def _create_bond_icon(self, bond_type: str, size: int = 32) -> QIcon:
        """Generate a QIcon for a specific bond type."""
        fg = self._get_icon_foreground_color()
        pixmap = QPixmap(size, size)
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        p1, p2 = QPointF(6, size / 2), QPointF(size - 6, size / 2)
        line = QLineF(p1, p2)
        painter.setPen(QPen(fg, 2))
        painter.setBrush(QBrush(fg))

        if bond_type == "single":
            painter.drawLine(line)
        elif bond_type == "double":
            v = line.unitVector().normalVector()
            offset = QPointF(v.dx(), v.dy()) * 2.5
            painter.drawLine(line.translated(offset))
            painter.drawLine(line.translated(-offset))
        elif bond_type == "triple":
            v = line.unitVector().normalVector()
            offset = QPointF(v.dx(), v.dy()) * 3.0
            painter.drawLine(line)
            painter.drawLine(line.translated(offset))
            painter.drawLine(line.translated(-offset))
        elif bond_type == "dative":
            head = size * 0.34
            painter.drawLine(p1, p2 - QPointF(head * 0.7, 0))
            painter.setPen(Qt.PenStyle.NoPen)
            painter.drawPolygon(
                QPolygonF(
                    [
                        p2,
                        p2 + QPointF(-head, head * 0.45),
                        p2 + QPointF(-head * 0.8, 0),
                        p2 + QPointF(-head, -head * 0.45),
                    ]
                )
            )
        elif bond_type == "wedge":
            normal = line.unitVector().normalVector()
            offset = QPointF(normal.dx(), normal.dy()) * 5.0
            painter.drawPolygon(QPolygonF([p1, p2 + offset, p2 - offset]))
        elif bond_type == "dash":
            normal = line.unitVector().normalVector()
            for i in range(NUM_DASHES + 1):
                t = i / NUM_DASHES
                start = p1 * (1 - t) + p2 * t
                offset = QPointF(normal.dx(), normal.dy()) * (10 * t) / 2.0
                painter.setPen(QPen(fg, 1.5))
                painter.drawLine(start - offset, start + offset)
        elif bond_type == "ez_toggle":
            p1z, p2z = QPointF(6, size * 0.75), QPointF(size - 6, size * 0.75)
            linez = QLineF(p1z, p2z)
            v = linez.unitVector().normalVector()
            offset = QPointF(v.dx(), v.dy()) * 2.0
            painter.drawLine(linez.translated(offset))
            painter.drawLine(linez.translated(-offset))
            self._draw_icon_caption(painter, size, "Z⇌E")
        elif bond_type == "rs_toggle":
            p1z, p2z = QPointF(6, size * 0.75), QPointF(size - 6, size * 0.75)
            normal = QLineF(p1z, p2z).unitVector().normalVector()
            offset = QPointF(normal.dx(), normal.dy()) * 3.0
            painter.drawPolygon(QPolygonF([p1z, p2z + offset, p2z - offset]))
            self._draw_icon_caption(painter, size, "R⇌S")

        painter.end()
        return QIcon(pixmap)

    def _create_tool_icon(self, mode: str, size: int = 32) -> QIcon:
        """Icon of the select, charge_plus, charge_minus or radical tool."""
        fg = self._get_icon_foreground_color()
        pixmap = QPixmap(size, size)
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.scale(size / 32.0, size / 32.0)
        pen = QPen(fg, 2)

        if mode == "select":
            # Three dash periods a side, shifted so that a dash turns each corner.
            pen.setDashPattern([2, 4 / 3])
            pen.setDashOffset(1)
            pen.setCapStyle(Qt.PenCapStyle.FlatCap)
            painter.setPen(pen)
            painter.drawRect(QRectF(6, 6, 20, 20))
        elif mode == "radical":
            font = painter.font()
            font.setPixelSize(20)
            font.setBold(True)
            painter.setFont(font)
            painter.setPen(pen)
            painter.drawText(QRectF(3, 4, 20, 24), Qt.AlignmentFlag.AlignCenter, "C")
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QBrush(fg))
            painter.drawEllipse(QPointF(25.5, 16), 2.8, 2.8)
        else:
            painter.setPen(pen)
            painter.drawEllipse(QPointF(16, 16), 9.5, 9.5)
            painter.drawLine(QPointF(11, 16), QPointF(21, 16))
            if mode == "charge_plus":
                painter.drawLine(QPointF(16, 11), QPointF(16, 21))

        painter.end()
        return QIcon(pixmap)

    @staticmethod
    def _draw_icon_caption(painter: QPainter, size: int, text: str) -> None:
        """Bold caption across the top of a toolbar icon (e.g. "Z⇌E")."""
        font = painter.font()
        font.setPointSize(10)
        font.setBold(True)
        painter.setFont(font)
        painter.drawText(
            QRectF(0, 0, size, size * 0.6), Qt.AlignmentFlag.AlignCenter, text
        )

    def _create_chain_icon(self, size: int = 32) -> QIcon:
        """Generate the -(-)n- repeat-unit icon for the alkyl chain tool."""
        fg = self._get_icon_foreground_color()
        pixmap = QPixmap(size, size)
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(QPen(fg, max(1.8, size / 16.0)))
        painter.setBrush(Qt.BrushStyle.NoBrush)

        cy = size * 0.375
        amp = size * 0.17
        # Backbone zigzag spans the full width so the repeat brackets cross it.
        zig = [
            QPointF(1 + i * (size - 2) / 2.0, cy + (amp if i % 2 == 0 else -amp))
            for i in range(3)
        ]
        for start, end in zip(zig, zig[1:]):
            painter.drawLine(start, end)

        painter.setPen(QPen(fg, max(1.5, size / 20.0)))
        bracket_h = size * 0.55
        bracket_w = size * 0.19
        inset = size * 0.13
        painter.drawArc(
            QRectF(inset, cy - bracket_h / 2, bracket_w, bracket_h), 118 * 16, 124 * 16
        )
        painter.drawArc(
            QRectF(size - inset - bracket_w, cy - bracket_h / 2, bracket_w, bracket_h),
            -62 * 16,
            124 * 16,
        )

        font = painter.font()
        font.setPixelSize(max(8, int(size * 0.30)))
        font.setBold(True)
        painter.setFont(font)
        painter.drawText(
            QRectF(
                size - size * 0.26,
                cy + bracket_h / 2 - size * 0.06,
                size * 0.24,
                size * 0.36,
            ),
            Qt.AlignmentFlag.AlignCenter,
            "n",
        )

        painter.end()
        return QIcon(pixmap)

    def _create_template_icon(
        self, n: int, is_benzene: bool = False, size: int = 32
    ) -> QIcon:
        """Generate a QIcon for a structural template (ring)."""
        fg = self._get_icon_foreground_color()
        pixmap = QPixmap(size, size)
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(QPen(fg, 2))
        center = QPointF(size / 2, size / 2)
        radius = size / 2 - 4
        points = []
        angle_step = 2 * math.pi / n
        start_angle = -math.pi / 2 if n % 2 != 0 else -math.pi / 2 - angle_step / 2
        for i in range(n):
            angle = start_angle + i * angle_step
            points.append(
                QPointF(
                    center.x() + radius * math.cos(angle),
                    center.y() + radius * math.sin(angle),
                )
            )
        painter.drawPolygon(QPolygonF(points))
        if is_benzene:
            painter.drawEllipse(center, radius * 0.6, radius * 0.6)
        if n in [7, 8, 9]:
            painter.setFont(QFont("Arial", 10, QFont.Weight.Bold))
            painter.setPen(QPen(fg, 1))
            painter.drawText(
                QRectF(0, 0, size, size), Qt.AlignmentFlag.AlignCenter, str(n)
            )
        painter.end()
        return QIcon(pixmap)

    def _get_icon_foreground_color(self) -> QColor:
        """Determine appropriate icon foreground color based on theme/settings."""
        with suppress_log(Exception):
            fg = self.settings.get("icon_foreground")
            if fg and QColor(fg).isValid():
                return QColor(fg)

        with suppress_log(Exception):
            # Cached: this forks `defaults`/`gsettings` on macOS and Linux, and
            # icon painting asks once per icon (15+ during startup).
            if self._os_dark_pref is _UNQUERIED:
                self._os_dark_pref = detect_system_dark_mode()
            os_pref = self._os_dark_pref
            if os_pref is not None:
                return QColor("#FFFFFF") if os_pref else QColor("#000000")

        # The OS could not say. The icons lie on the toolbar, so its own color
        # decides; the 3D background says nothing about the toolbar.
        window = QApplication.palette().color(QPalette.ColorRole.Window)
        return QColor("#FFFFFF") if window.lightnessF() < 0.5 else QColor("#000000")

    # --- Menu Bar Initialization Helpers ---
    def _init_file_menu(self, menu_bar: Any) -> None:
        """Initialize the File menu."""
        file_menu = add_menu(menu_bar, "&File")

        # === Project Operations ===
        new_action = QAction("&New", self.host)
        new_action.setShortcut("Ctrl+N")
        new_action.triggered.connect(self.host.edit_actions_manager.clear_all)
        file_menu.addAction(new_action)

        load_project_action = QAction("&Open Project...", self.host)
        load_project_action.setShortcut("Ctrl+O")
        load_project_action.triggered.connect(self.host.io_manager.open_project)
        file_menu.addAction(load_project_action)

        save_action = QAction("&Save Project", self.host)
        save_action.setShortcut("Ctrl+S")
        save_action.triggered.connect(self.host.io_manager.save_project)
        file_menu.addAction(save_action)

        save_as_action = QAction("Save Project &As...", self.host)
        save_as_action.setShortcut("Ctrl+Shift+S")
        save_as_action.triggered.connect(self.host.io_manager.save_project_as)
        file_menu.addAction(save_as_action)

        save_template_action = QAction("Save 2D as Template...", self.host)
        save_template_action.triggered.connect(
            self.host.dialog_manager.save_2d_as_template
        )
        file_menu.addAction(save_template_action)

        file_menu.addSeparator()

        # === Import ===
        self.import_menu = add_menu(file_menu, "Import")
        load_mol_action = QAction("MOL/SDF File...", self.host)
        load_mol_action.triggered.connect(self.host.io_manager.load_mol_file)
        self.import_menu.addAction(load_mol_action)

        import_smiles_action = QAction("SMILES...", self.host)
        import_smiles_action.triggered.connect(
            self.host.string_importer_manager.import_smiles_dialog
        )
        self.import_menu.addAction(import_smiles_action)

        import_inchi_action = QAction("InChI...", self.host)
        import_inchi_action.triggered.connect(
            self.host.string_importer_manager.import_inchi_dialog
        )
        self.import_menu.addAction(import_inchi_action)

        self.import_menu.addSeparator()
        load_3d_mol_action = QAction("3D MOL/SDF (3D View Only)...", self.host)
        load_3d_mol_action.triggered.connect(
            self.host.io_manager.load_mol_file_for_3d_viewing
        )
        self.import_menu.addAction(load_3d_mol_action)

        load_3d_xyz_action = QAction("3D XYZ (3D View Only)...", self.host)
        load_3d_xyz_action.triggered.connect(
            self.host.io_manager.load_xyz_for_3d_viewing
        )
        self.import_menu.addAction(load_3d_xyz_action)

        # === Export ===
        export_menu = add_menu(file_menu, "Export")
        export_pmeraw_action = QAction("PME Raw Format...", self.host)
        export_pmeraw_action.triggered.connect(self.host.io_manager.save_raw_data)
        export_menu.addAction(export_pmeraw_action)
        export_menu.addSeparator()

        export_2d_menu = add_menu(export_menu, "2D Formats")
        save_mol_action = QAction("MOL File...", self.host)
        save_mol_action.triggered.connect(self.host.io_manager.save_as_mol)
        export_2d_menu.addAction(save_mol_action)

        export_2d_png_action = QAction("PNG Image...", self.host)
        export_2d_png_action.triggered.connect(self.host.export_manager.export_2d_png)
        export_2d_menu.addAction(export_2d_png_action)

        export_2d_svg_action = QAction("SVG Image...", self.host)
        export_2d_svg_action.triggered.connect(self.host.export_manager.export_2d_svg)
        export_2d_menu.addAction(export_2d_svg_action)

        export_3d_menu = add_menu(export_menu, "3D Formats")
        save_3d_mol_action = QAction("MOL File...", self.host)
        save_3d_mol_action.triggered.connect(self.host.io_manager.save_3d_as_mol)
        export_3d_menu.addAction(save_3d_mol_action)

        save_xyz_action = QAction("XYZ File...", self.host)
        save_xyz_action.triggered.connect(self.host.io_manager.save_as_xyz)
        export_3d_menu.addAction(save_xyz_action)

        export_3d_png_action = QAction("PNG Image...", self.host)
        export_3d_png_action.triggered.connect(self.host.export_manager.export_3d_png)
        export_3d_menu.addAction(export_3d_png_action)
        export_3d_menu.addSeparator()

        export_stl_action = QAction("STL File...", self.host)
        export_stl_action.triggered.connect(self.host.export_manager.export_stl)
        export_3d_menu.addAction(export_stl_action)

        export_obj_action = QAction("OBJ/MTL (with colors)...", self.host)
        export_obj_action.triggered.connect(self.host.export_manager.export_obj_mtl)
        export_3d_menu.addAction(export_obj_action)

        file_menu.addSeparator()
        quit_action = QAction("Quit", self.host)
        quit_action.setMenuRole(QAction.MenuRole.NoRole)
        quit_action.setShortcut("Ctrl+Q")
        quit_action.triggered.connect(self.host.close)
        file_menu.addAction(quit_action)

    def _init_edit_menu(self, menu_bar: Any) -> None:
        """Initialize the Edit menu."""
        edit_menu = add_menu(menu_bar, "&Edit")
        self.undo_action = QAction("Undo", self.host)
        self.undo_action.setShortcut(QKeySequence.StandardKey.Undo)
        self.undo_action.triggered.connect(self.host.edit_actions_manager.undo)
        edit_menu.addAction(self.undo_action)

        self.redo_action = QAction("Redo", self.host)
        self.redo_action.setShortcut(QKeySequence.StandardKey.Redo)
        self.redo_action.triggered.connect(self.host.edit_actions_manager.redo)
        edit_menu.addAction(self.redo_action)

        edit_menu.addSeparator()
        self.cut_action = QAction("Cut", self.host)
        self.cut_action.setShortcut(QKeySequence.StandardKey.Cut)
        self.cut_action.triggered.connect(self.host.edit_actions_manager.cut_selection)
        edit_menu.addAction(self.cut_action)

        self.copy_action = QAction("Copy", self.host)
        self.copy_action.setShortcut(QKeySequence.StandardKey.Copy)
        self.copy_action.triggered.connect(
            self.host.edit_actions_manager.copy_selection
        )
        edit_menu.addAction(self.copy_action)

        self.paste_action = QAction("Paste", self.host)
        self.paste_action.setShortcut(QKeySequence.StandardKey.Paste)
        self.paste_action.triggered.connect(
            self.host.edit_actions_manager.paste_from_clipboard
        )
        edit_menu.addAction(self.paste_action)

        edit_menu.addSeparator()
        add_hydrogen_action = QAction("Add Hydrogens", self.host)
        add_hydrogen_action.setToolTip(
            "Add explicit hydrogens based on RDKit implicit counts"
        )
        add_hydrogen_action.triggered.connect(
            self.host.edit_actions_manager.add_hydrogen_atoms
        )
        edit_menu.addAction(add_hydrogen_action)

        remove_hydrogen_action = QAction("Remove Hydrogens", self.host)
        remove_hydrogen_action.triggered.connect(
            self.host.edit_actions_manager.remove_hydrogen_atoms
        )
        edit_menu.addAction(remove_hydrogen_action)

        adjust_charge_action = QAction("Adjust Charge", self.host)
        adjust_charge_action.setShortcut(QKeySequence("Ctrl+E"))
        adjust_charge_action.setToolTip(
            "Repair unambiguous invalid B/C/N/O formal charges using RDKit; "
            "preserve valid charges and ambiguous cases"
        )
        adjust_charge_action.triggered.connect(
            self.host.edit_actions_manager.adjust_formal_charges
        )
        edit_menu.addAction(adjust_charge_action)

        self.fuse_atoms_action = QAction("Fuse Atoms", self.host)
        self.fuse_atoms_action.setShortcut(QKeySequence("Ctrl+F"))
        self.fuse_atoms_action.setToolTip(
            "Fuse the two selected atoms into one; the atom with the larger "
            "atomic number survives and takes over the removed atom's bonds"
        )
        self.fuse_atoms_action.triggered.connect(
            self.host.edit_actions_manager.fuse_selected_atoms
        )
        edit_menu.addAction(self.fuse_atoms_action)

        edit_menu.addSeparator()
        rotate_2d_action = QAction("Rotate 2D...", self.host)
        rotate_2d_action.setShortcut(QKeySequence("Ctrl+R"))
        rotate_2d_action.triggered.connect(
            self.host.edit_actions_manager.open_rotate_2d_dialog
        )
        edit_menu.addAction(rotate_2d_action)

        edit_menu.addSeparator()
        optimize_2d_action = QAction("Clean Up 2D", self.host)
        optimize_2d_action.setShortcut(QKeySequence("Ctrl+J"))
        optimize_2d_action.triggered.connect(
            self.host.edit_actions_manager.clean_up_2d_structure
        )
        edit_menu.addAction(optimize_2d_action)

        convert_3d_action = QAction("Convert 2D to 3D", self.host)
        convert_3d_action.setShortcut(QKeySequence("Ctrl+K"))
        convert_3d_action.triggered.connect(
            self.host.compute_manager.trigger_conversion
        )
        edit_menu.addAction(convert_3d_action)

        optimize_3d_action = QAction("Optimize 3D", self.host)
        optimize_3d_action.setShortcut(QKeySequence("Ctrl+L"))
        optimize_3d_action.triggered.connect(
            self.host.compute_manager.optimize_3d_structure
        )
        edit_menu.addAction(optimize_3d_action)

        edit_menu.addSeparator()
        select_all_action = QAction("Select All", self.host)
        select_all_action.setShortcut(QKeySequence.StandardKey.SelectAll)
        select_all_action.triggered.connect(self.host.edit_actions_manager.select_all)
        edit_menu.addAction(select_all_action)

        clear_all_action = QAction("Clear All", self.host)
        clear_all_action.setShortcut(QKeySequence("Ctrl+Shift+C"))
        clear_all_action.triggered.connect(self.host.edit_actions_manager.clear_all)
        edit_menu.addAction(clear_all_action)

    def _init_view_menu(self, menu_bar: Any) -> None:
        """Initialize the View menu."""
        view_menu = add_menu(menu_bar, "&View")
        zoom_in_action = QAction("Zoom In", self.host)
        zoom_in_action.setShortcut(QKeySequence.StandardKey.ZoomIn)
        zoom_in_action.triggered.connect(self.host.view_3d_manager.zoom_in)
        view_menu.addAction(zoom_in_action)

        zoom_out_action = QAction("Zoom Out", self.host)
        zoom_out_action.setShortcut(QKeySequence.StandardKey.ZoomOut)
        zoom_out_action.triggered.connect(self.host.view_3d_manager.zoom_out)
        view_menu.addAction(zoom_out_action)

        reset_zoom_action = QAction("Reset Zoom", self.host)
        reset_zoom_action.setShortcut(QKeySequence("Ctrl+0"))
        reset_zoom_action.triggered.connect(self.host.view_3d_manager.reset_zoom)
        view_menu.addAction(reset_zoom_action)

        fit_action = QAction("Fit to View", self.host)
        fit_action.setShortcut(QKeySequence("Ctrl+9"))
        fit_action.triggered.connect(self.host.view_3d_manager.fit_to_view)
        view_menu.addAction(fit_action)

        view_menu.addSeparator()
        reset_3d_view_action = QAction("Reset 3D View", self.host)
        reset_3d_view_action.triggered.connect(
            lambda: (
                self.host.view_3d_manager.plotter.reset_camera()
                if self.host.view_3d_manager.plotter
                else None
            )
        )
        reset_3d_view_action.setShortcut(QKeySequence("Ctrl+Shift+R"))
        view_menu.addAction(reset_3d_view_action)

        redraw_menu_action = QAction("Redraw 3D Molecule", self.host)
        redraw_menu_action.triggered.connect(
            self.host.edit_actions_manager.redraw_molecule_3d
        )
        self.host.redraw_menu_action = redraw_menu_action
        view_menu.addAction(self.host.redraw_menu_action)

        view_menu.addSeparator()
        layout_menu = add_menu(view_menu, "Panel Layout")
        equal_panels_action = QAction("Equal Panels (50:50)", self.host)
        equal_panels_action.setShortcut(QKeySequence("Ctrl+1"))
        equal_panels_action.triggered.connect(
            lambda: self.host.ui_manager.set_panel_layout(50, 50)
        )
        layout_menu.addAction(equal_panels_action)

        layout_2d_focus_action = QAction("2D Focus (70:30)", self.host)
        layout_2d_focus_action.setShortcut(QKeySequence("Ctrl+2"))
        layout_2d_focus_action.triggered.connect(
            lambda: self.host.ui_manager.set_panel_layout(70, 30)
        )
        layout_menu.addAction(layout_2d_focus_action)

        layout_3d_focus_action = QAction("3D Focus (30:70)", self.host)
        layout_3d_focus_action.setShortcut(QKeySequence("Ctrl+3"))
        layout_3d_focus_action.triggered.connect(
            lambda: self.host.ui_manager.set_panel_layout(30, 70)
        )
        layout_menu.addAction(layout_3d_focus_action)

        layout_menu.addSeparator()
        toggle_2d_panel_action = QAction("Toggle 2D Panel", self.host)
        toggle_2d_panel_action.setShortcut(QKeySequence("Ctrl+H"))
        toggle_2d_panel_action.triggered.connect(self.host.ui_manager.toggle_2d_panel)
        layout_menu.addAction(toggle_2d_panel_action)

        view_menu.addSeparator()
        self.toggle_chiral_action = QAction("Show Chiral Labels", self.host)
        self.toggle_chiral_action.setCheckable(True)
        self.toggle_chiral_action.setChecked(
            self.host.view_3d_manager.show_chiral_labels
        )
        self.toggle_chiral_action.triggered.connect(
            self.host.view_3d_manager.toggle_chiral_labels_display
        )
        view_menu.addAction(self.toggle_chiral_action)

        view_menu.addSeparator()
        atom_info_menu = add_menu(view_menu, "3D Atom Info Display")

        self.show_index_action = QAction("Show Index", self.host)
        self.show_index_action.setCheckable(True)
        self.show_index_action.triggered.connect(
            lambda: self.host.view_3d_manager.toggle_atom_info_display("rdkit_index")
        )
        atom_info_menu.addAction(self.show_index_action)

        self.show_original_id_action = QAction("Show Original ID", self.host)
        self.show_original_id_action.setCheckable(True)
        self.show_original_id_action.triggered.connect(
            lambda: self.host.view_3d_manager.toggle_atom_info_display("original_id")
        )
        atom_info_menu.addAction(self.show_original_id_action)

        self.show_xyz_index_action = QAction("Show XYZ Index", self.host)
        self.show_xyz_index_action.setCheckable(True)
        self.show_xyz_index_action.triggered.connect(
            lambda: self.host.view_3d_manager.toggle_atom_info_display("xyz_index")
        )
        atom_info_menu.addAction(self.show_xyz_index_action)

        self.show_atom_coords_action = QAction("Show Coordinates (X,Y,Z)", self.host)
        self.show_atom_coords_action.setCheckable(True)
        self.show_atom_coords_action.triggered.connect(
            lambda: self.host.view_3d_manager.toggle_atom_info_display("coords")
        )
        atom_info_menu.addAction(self.show_atom_coords_action)

        self.show_atom_symbol_action = QAction("Show Element Symbol", self.host)
        self.show_atom_symbol_action.setCheckable(True)
        self.show_atom_symbol_action.triggered.connect(
            lambda: self.host.view_3d_manager.toggle_atom_info_display("symbol")
        )
        atom_info_menu.addAction(self.show_atom_symbol_action)

        atom_info_menu.addSeparator()
        self.atom_index_base_menu = add_menu(atom_info_menu, "Index Base")
        index_base_group = QActionGroup(self.host)
        index_base_group.setExclusive(True)

        self.atom_index_base_0_action = QAction("0-based", self.host)
        self.atom_index_base_0_action.setCheckable(True)
        self.atom_index_base_0_action.setChecked(True)
        self.atom_index_base_0_action.triggered.connect(
            lambda: self.host.view_3d_manager.set_atom_index_base(0)
        )
        self.atom_index_base_menu.addAction(self.atom_index_base_0_action)
        index_base_group.addAction(self.atom_index_base_0_action)

        self.atom_index_base_1_action = QAction("1-based", self.host)
        self.atom_index_base_1_action.setCheckable(True)
        self.atom_index_base_1_action.triggered.connect(
            lambda: self.host.view_3d_manager.set_atom_index_base(1)
        )
        self.atom_index_base_menu.addAction(self.atom_index_base_1_action)
        index_base_group.addAction(self.atom_index_base_1_action)

        # Index Base is only meaningful when an index-type mode is active
        self.atom_index_base_menu.setEnabled(False)

    def _init_analysis_menu(self, menu_bar: Any) -> None:
        """Initialize the Analysis menu."""
        analysis_menu = add_menu(menu_bar, "&Analysis")
        self.analysis_action = QAction("Show Analysis...", self.host)
        self.analysis_action.triggered.connect(
            self.host.dialog_manager.open_analysis_window
        )
        self.analysis_action.setEnabled(False)
        analysis_menu.addAction(self.analysis_action)

    def _init_edit_3d_menu(self, menu_bar: Any) -> None:
        """Initialize the 3D Edit menu."""
        edit_3d_menu = add_menu(menu_bar, "3D &Edit")
        translation_action = QAction("Translation...", self.host)
        translation_action.triggered.connect(
            self.host.dialog_manager.open_translation_dialog
        )
        translation_action.setEnabled(False)
        edit_3d_menu.addAction(translation_action)
        self.host.translation_action = translation_action

        move_selected_atoms_action = QAction("Move Selected Atoms...", self.host)
        move_selected_atoms_action.triggered.connect(
            self.host.dialog_manager.open_move_selected_atoms_dialog
        )
        move_selected_atoms_action.setEnabled(False)
        edit_3d_menu.addAction(move_selected_atoms_action)
        self.host.move_selected_atoms_action = move_selected_atoms_action

        move_group_action = QAction("Move Group...", self.host)
        move_group_action.triggered.connect(
            self.host.dialog_manager.open_move_group_dialog
        )
        move_group_action.setEnabled(False)
        edit_3d_menu.addAction(move_group_action)
        self.host.move_group_action = move_group_action

        edit_3d_menu.addSeparator()
        align_menu = add_menu(edit_3d_menu, "Align to")
        align_menu.setEnabled(False)
        self.host.align_menu = align_menu

        axis_align_menu = add_menu(align_menu, "Axis")
        align_x_action = QAction("X-axis", self.host)
        align_x_action.triggered.connect(
            lambda: self.host.dialog_manager.open_alignment_dialog("x")
        )
        align_x_action.setEnabled(False)
        axis_align_menu.addAction(align_x_action)
        self.host.align_x_action = align_x_action

        align_y_action = QAction("Y-axis", self.host)
        align_y_action.triggered.connect(
            lambda: self.host.dialog_manager.open_alignment_dialog("y")
        )
        align_y_action.setEnabled(False)
        axis_align_menu.addAction(align_y_action)
        self.host.align_y_action = align_y_action

        align_z_action = QAction("Z-axis", self.host)
        align_z_action.triggered.connect(
            lambda: self.host.dialog_manager.open_alignment_dialog("z")
        )
        align_z_action.setEnabled(False)
        axis_align_menu.addAction(align_z_action)
        self.host.align_z_action = align_z_action

        plane_align_menu = add_menu(align_menu, "Plane")
        alignplane_xy_action = QAction("XY-plane", self.host)
        alignplane_xy_action.triggered.connect(
            lambda: self.host.dialog_manager.open_align_plane_dialog("xy")
        )
        alignplane_xy_action.setEnabled(False)
        plane_align_menu.addAction(alignplane_xy_action)
        self.host.alignplane_xy_action = alignplane_xy_action

        alignplane_xz_action = QAction("XZ-plane", self.host)
        alignplane_xz_action.triggered.connect(
            lambda: self.host.dialog_manager.open_align_plane_dialog("xz")
        )
        alignplane_xz_action.setEnabled(False)
        plane_align_menu.addAction(alignplane_xz_action)
        self.host.alignplane_xz_action = alignplane_xz_action

        alignplane_yz_action = QAction("YZ-plane", self.host)
        alignplane_yz_action.triggered.connect(
            lambda: self.host.dialog_manager.open_align_plane_dialog("yz")
        )
        alignplane_yz_action.setEnabled(False)
        plane_align_menu.addAction(alignplane_yz_action)
        self.host.alignplane_yz_action = alignplane_yz_action

        edit_3d_menu.addSeparator()
        mirror_action = QAction("Mirror...", self.host)
        mirror_action.triggered.connect(self.host.dialog_manager.open_mirror_dialog)
        mirror_action.setEnabled(False)
        edit_3d_menu.addAction(mirror_action)
        self.host.mirror_action = mirror_action

        edit_3d_menu.addSeparator()
        planarize_action = QAction("Planarize...", self.host)
        planarize_action.triggered.connect(
            lambda: self.host.dialog_manager.open_planarize_dialog(None)
        )
        planarize_action.setEnabled(False)
        edit_3d_menu.addAction(planarize_action)
        self.host.planarize_action = planarize_action

        edit_3d_menu.addSeparator()
        bond_length_action = QAction("Adjust Bond Length...", self.host)
        bond_length_action.triggered.connect(
            self.host.dialog_manager.open_bond_length_dialog
        )
        bond_length_action.setEnabled(False)
        edit_3d_menu.addAction(bond_length_action)
        self.host.bond_length_action = bond_length_action

        angle_action = QAction("Adjust Angle...", self.host)
        angle_action.triggered.connect(self.host.dialog_manager.open_angle_dialog)
        angle_action.setEnabled(False)
        edit_3d_menu.addAction(angle_action)
        self.host.angle_action = angle_action

        dihedral_action = QAction("Adjust Dihedral Angle...", self.host)
        dihedral_action.triggered.connect(self.host.dialog_manager.open_dihedral_dialog)
        dihedral_action.setEnabled(False)
        edit_3d_menu.addAction(dihedral_action)
        self.host.dihedral_action = dihedral_action

        edit_3d_menu.addSeparator()
        constrained_opt_action = QAction("Constrained Optimization...", self.host)
        constrained_opt_action.triggered.connect(
            self.host.dialog_manager.open_constrained_optimization_dialog
        )
        constrained_opt_action.setEnabled(False)
        edit_3d_menu.addAction(constrained_opt_action)
        self.host.constrained_opt_action = constrained_opt_action

    def _init_plugin_menu(self, menu_bar: Any) -> None:
        """Initialize the Plugin menu."""
        self.plugin_menu = add_menu(menu_bar, "&Plugin")
        manage_plugins_action = QAction("Plugin Manager...", self.host)

        def show_plugin_manager() -> None:
            """Open the plugin manager dialog and refresh the plugin menu."""
            if not self.host.plugin_manager:
                QMessageBox.information(
                    self.host, "Safe Mode", "Plugins are disabled (safe mode)."
                )
                return
            from ..plugins.plugin_manager_window import PluginManagerWindow

            dlg = PluginManagerWindow(self.host.plugin_manager, self.host)
            dlg.exec()

        manage_plugins_action.triggered.connect(show_plugin_manager)
        self.plugin_menu.addAction(manage_plugins_action)
        self.plugin_menu.addSeparator()

    def _init_settings_menu(self, menu_bar: Any) -> None:
        """Initialize the Settings menu."""
        settings_menu = add_menu(menu_bar, "&Settings")
        view_settings_action = QAction("Settings...", self.host)
        view_settings_action.setMenuRole(QAction.MenuRole.NoRole)
        view_settings_action.triggered.connect(
            self.host.dialog_manager.open_settings_dialog
        )
        settings_menu.addAction(view_settings_action)

        color_action = QAction("CPK Colors...", self.host)
        color_action.triggered.connect(
            self.host.dialog_manager.open_color_settings_dialog
        )
        settings_menu.addAction(color_action)

        conversion_menu = add_menu(settings_menu, "3D Conversion")
        conv_group = QActionGroup(self.host)
        conv_group.setExclusive(True)

        def _set_conv_mode(mode: Any) -> None:
            """Update 3D conversion mode preference and show status notification."""
            try:
                self.settings["3d_conversion_mode"] = mode
                self.settings_dirty = True
                self.host.statusBar().showMessage(f"3D conversion mode set to: {mode}")
            except (RuntimeError, AttributeError, KeyError) as e:
                logging.debug(f"Suppressed exception: {e}")

        conv_options = [
            ("Fallback", "fallback"),
            ("RDKit only", "rdkit"),
            ("Direct (use 2D coords + add H)", "direct"),
        ]
        self.conv_actions = {}
        for label, key in conv_options:
            a = QAction(label, self.host)
            a.setCheckable(True)
            a.triggered.connect(lambda checked, m=key: _set_conv_mode(m))
            conversion_menu.addAction(a)
            conv_group.addAction(a)
            self.conv_actions[key] = a

        saved_conv = self.settings.get("3d_conversion_mode", "fallback")
        if (
            saved_conv not in self.conv_actions
            or not self.conv_actions[saved_conv].isEnabled()
        ):
            saved_conv = (
                "rdkit"
                if self.conv_actions.get("rdkit", QAction(self.host)).isEnabled()
                else "fallback"
            )

        if saved_conv in self.conv_actions:
            self.conv_actions[saved_conv].setChecked(True)
        self.settings["3d_conversion_mode"] = saved_conv

        self.optimization_menu = add_menu(settings_menu, "3D Optimization Settings")
        opt_methods = [
            ("MMFF94s (RDKit)", "MMFF_RDKIT"),
            ("MMFF94 (RDKit)", "MMFF94_RDKIT"),
            ("UFF (RDKit)", "UFF_RDKIT"),
        ]
        self.opt3d_method_labels = {key.upper(): label for (label, key) in opt_methods}
        self.opt_group = QActionGroup(self.host)
        self.opt_group.setExclusive(True)
        self.opt3d_actions = {}
        for label, key in opt_methods:
            action = QAction(label, self.host)
            action.setCheckable(True)
            action.triggered.connect(
                lambda checked, m=key: (
                    self.host.compute_manager.set_optimization_method(m)
                )
            )
            self.optimization_menu.addAction(action)
            self.opt_group.addAction(action)
            self.opt3d_actions[key] = action

        self.opt3d_separator = self.optimization_menu.addSeparator()
        self.host.intermolecular_rdkit_action = QAction(
            "Consider Intermolecular Interaction for RDKit", self.host
        )
        self.host.intermolecular_rdkit_action.setCheckable(True)
        self.host.intermolecular_rdkit_action.setChecked(
            self.settings.get("optimize_intermolecular_interaction_rdkit", True)
        )
        self.host.intermolecular_rdkit_action.triggered.connect(
            self.host.compute_manager.toggle_intermolecular_interaction_rdkit
        )
        self.optimization_menu.addAction(self.host.intermolecular_rdkit_action)
        self.host.freeze_metals_uff_action = QAction("Freeze Metals (UFF)", self.host)
        self.host.freeze_metals_uff_action.setCheckable(True)
        self.host.freeze_metals_uff_action.setChecked(
            self.settings.get("freeze_metals_uff", True)
        )
        self.host.freeze_metals_uff_action.setToolTip(
            "Keeps metals that UFF has no parameters for, and the atoms bonded to "
            "them, in place.\nOff: plain RDKit UFF; ligands may collapse."
        )
        self.host.freeze_metals_uff_action.triggered.connect(
            self.host.compute_manager.toggle_freeze_metals_uff
        )
        self.optimization_menu.addAction(self.host.freeze_metals_uff_action)
        self.optimization_menu.setToolTipsVisible(True)

        saved_opt = (self.settings.get("optimization_method") or "MMFF_RDKIT").upper()
        if (
            saved_opt in self.opt3d_actions
            and self.opt3d_actions[saved_opt].isEnabled()
        ):
            self.opt3d_actions[saved_opt].setChecked(True)
            self.optimization_method = saved_opt
        else:
            self.opt3d_actions["MMFF_RDKIT"].setChecked(True)
            self.optimization_method = "MMFF_RDKIT"

        settings_menu.addSeparator()
        reset_settings_action = QAction("Reset All Settings", self.host)
        reset_settings_action.triggered.connect(self.reset_all_settings_menu)
        settings_menu.addAction(reset_settings_action)

    def add_optimization_method(self, label: str, key: str) -> None:
        """Dynamically add an optimization method to the menu."""
        key_upper = key.upper()
        if key_upper in self.opt3d_actions:
            return

        self.opt3d_method_labels[key_upper] = label
        action = QAction(label, self.host)
        action.setCheckable(True)
        action.triggered.connect(
            lambda checked, m=key_upper: (
                self.host.compute_manager.set_optimization_method(m)
            )
        )

        self.optimization_menu.insertAction(self.opt3d_separator, action)
        self.opt_group.addAction(action)
        self.opt3d_actions[key_upper] = action

        # Plugins register after menu-init, so restore the saved default here
        # if it names this method (menu-init fell back to MMFF_RDKIT).
        saved_opt = (self.settings.get("optimization_method") or "").upper()
        if key_upper == saved_opt:
            action.setChecked(True)
            self.optimization_method = key_upper

    def _init_help_menu(self, menu_bar: Any) -> None:
        """Initialize the Help menu."""
        help_menu = add_menu(menu_bar, "&Help")
        about_action = QAction("About", self.host)
        about_action.setMenuRole(QAction.MenuRole.NoRole)
        about_action.triggered.connect(self.host.dialog_manager.show_about_dialog)
        help_menu.addAction(about_action)

        github_action = QAction("GitHub", self.host)
        github_action.triggered.connect(
            lambda: QDesktopServices.openUrl(
                QUrl("https://github.com/HiroYokoyama/python_molecular_editor")
            )
        )
        help_menu.addAction(github_action)

        github_wiki_action = QAction("GitHub Wiki", self.host)
        github_wiki_action.triggered.connect(
            lambda: QDesktopServices.openUrl(
                QUrl("https://github.com/HiroYokoyama/python_molecular_editor/wiki")
            )
        )
        help_menu.addAction(github_wiki_action)

        manual_action = QAction("User Manual", self.host)
        manual_action.triggered.connect(
            lambda: QDesktopServices.openUrl(
                QUrl(
                    "https://hiroyokoyama.github.io/python_molecular_editor/manual/manual"
                )
            )
        )
        help_menu.addAction(manual_action)

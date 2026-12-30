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

import json
import logging
from typing import (
    TYPE_CHECKING,
    Any,
    Callable,
    Dict,
    List,
    Mapping,
    Optional,
    Tuple,
    Union,
)

if TYPE_CHECKING:
    # Annotation-only: plugin test suites import this module without RDKit.
    from rdkit import Chem


class PluginContext:
    """
    PluginContext provides a safe interface for plugins to interact with the application.
    It is passed to the `initialize(context)` function of the plugin.
    """

    def __init__(self, manager: Any, plugin_name: str) -> None:
        """Initialize plugin execution context with host reference."""
        self._manager = manager
        self._plugin_name = plugin_name

    def add_menu_action(
        self,
        path: str,
        callback: Callable[..., Any],
        text: Optional[str] = None,
        icon: Optional[str] = None,
        shortcut: Optional[str] = None,
        pin: Optional[str] = None,
    ) -> None:
        """
        Register a menu action.

        Args:
            path: Menu path, e.g., "File/Import", "Edit", or "MyPlugin" (top level).
            callback: Function to call when triggered.
            text: Label for the action (defaults to last part of path if None).
            icon: Path to icon or icon name (optional).
            shortcut: Keyboard shortcut (optional).
            pin: Placement request. ``"header"`` puts a direct "Plugin/<entry>"
                registration next to "Plugin Manager..." above the first
                divider, for plugins that manage the plugin system itself.
                Anything else is ignored, so unknown values stay forward
                compatible. Added in 4.8.1 — passing it to an older MoleditPy
                raises TypeError, so guard the call if your plugin supports
                both (see PLUGIN_DEVELOPMENT_MANUAL_V5.md).
        """
        self._manager.register_menu_action(
            self._plugin_name, path, callback, text, icon, shortcut, pin
        )

    def register_menu_action(
        self,
        path: str,
        text_or_callback: Union[str, Callable[..., Any]],
        callback: Optional[Callable[..., Any]] = None,
        icon: Optional[str] = None,
        shortcut: Optional[str] = None,
    ) -> None:
        """Backward-compatible alias for add_menu_action.
        Supports old 3-arg style: register_menu_action(path, text, callback).
        """
        if callable(text_or_callback):
            # New style: (path, callback, ...)
            self.add_menu_action(path, text_or_callback, None, icon, shortcut)
        else:
            # Old style: (path, text, callback)
            if callback is not None:
                self.add_menu_action(path, callback, text_or_callback, icon, shortcut)

    def add_plugin_menu(
        self,
        path: str,
        callback: Callable[..., Any],
        text: Optional[str] = None,
        icon: Optional[str] = None,
        shortcut: Optional[str] = None,
        pin: Optional[str] = None,
    ) -> None:
        """
        Register an action nested inside the Plugin menu.

        Equivalent to add_menu_action("Plugin/<path>", ...).
        Use this instead of add_menu_action when you want your plugin to appear
        as a nested folder inside the Plugin menu rather than as a top-level menu.

        Args:
            path: Sub-path within the Plugin menu, e.g. "Utility/My Tool"
                  results in Plugin > Utility > My Tool.
            callback: Function to call when triggered.
            text: Label override (defaults to last part of path).
            icon: Path to icon (optional).
            shortcut: Keyboard shortcut (optional).
            pin: Placement request; see add_menu_action.
        """
        full_path = f"Plugin/{path.lstrip('/')}"
        self.add_menu_action(full_path, callback, text, icon, shortcut, pin)

    def add_toolbar_action(
        self,
        callback: Callable[..., Any],
        text: str,
        icon: Optional[str] = None,
        tooltip: Optional[str] = None,
    ) -> None:
        """
        Register a toolbar action.
        """
        self._manager.register_toolbar_action(
            self._plugin_name, callback, text, icon, tooltip
        )

    def register_drop_handler(
        self, callback: Callable[[str], bool], priority: int = 0
    ) -> None:
        """
        Register a handler for file drops.

        Args:
            callback: Function taking (file_path) -> bool. Returns True if handled.
            priority: Higher priority handlers are tried first.
        """
        self._manager.register_drop_handler(self._plugin_name, callback, priority)

    def get_3d_controller(self) -> "Plugin3DController":
        """
        Returns a controller to manipulate the 3D scene (e.g. colors).
        """
        return Plugin3DController(self._manager.get_main_window())

    def push_undo_checkpoint(self) -> None:
        """
        Create an undo checkpoint for the current state.
        Call this AFTER making modifications to the molecule to ensure the
        new state is saved to the undo history.
        """
        self._manager.push_undo_checkpoint()

    def get_selected_atom_indices(self) -> List[int]:
        """
        Returns a list of RDKit atom indices currently selected in the 2D view.
        Note: RDKit indices are returned, which map to the current_mol.
        """
        return self._manager.get_selected_atom_indices()  # type: ignore[no-any-return]

    def register_window(self, window_id: str, window: Any) -> None:
        """
        Register a custom plugin window/dialog with the application.
        This allows the application to manage the window lifecycle.
        Windows are namespaced by the plugin name automatically.
        """
        self._manager.register_window(self._plugin_name, window_id, window)

    def get_window(self, window_id: str) -> Optional[Any]:
        """
        Retrieve a previously registered window by its ID.
        """
        return self._manager.get_window(self._plugin_name, window_id)

    def get_main_window(self) -> Any:
        """
        Returns the raw MainWindow instance.
        Use with caution; prefer specific methods when available.
        """
        return self._manager.get_main_window()

    @property
    def moleditpy_version(self) -> str:
        """Version of the running application, e.g. "5.2.0" (5.2.0 and later)."""
        # Imported here: plugin test suites import this module without Qt or RDKit.
        from ..utils.constants import VERSION

        return VERSION

    def show_status_message(self, message: str, timeout: int = 3000) -> None:
        """
        Display a temporary message in the status bar of the main window.
        """
        self._manager.show_status_message(message, timeout)

    def rebuild_menus(self) -> None:
        """Rebuild plugin-managed menus and toolbars to apply changes immediately (Public API)."""
        if hasattr(self._manager, "rebuild_plugin_menus"):
            self._manager.rebuild_plugin_menus()

    def enter_3d_viewer_mode(self) -> None:
        """Switch the application UI layout to 3D viewer mode (Public API)."""
        mw = self.get_main_window()
        if mw is not None and hasattr(mw, "ui_manager"):
            fn = getattr(mw.ui_manager, "enter_3d_viewer_mode", None) or getattr(
                mw.ui_manager, "enter_3d_viewer_ui_mode", None
            )
            if fn:
                fn()

    def enter_3d_mode(self) -> None:
        """Switch UI layout to 3D viewer mode. Alias for enter_3d_viewer_mode."""
        self.enter_3d_viewer_mode()

    @property
    def current_mol(self) -> Optional[Chem.Mol]:
        """
        Get or set the current molecule (RDKit Mol object). Shortcut for current_molecule.
        """
        mw = self.get_main_window()
        if mw and hasattr(mw, "view_3d_manager"):
            mol: Optional[Chem.Mol] = mw.view_3d_manager.current_mol
            return mol
        return None

    @current_mol.setter
    def current_mol(self, mol: Optional[Chem.Mol]) -> None:
        """Set active RDKit molecule and redraw 3D view."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "view_3d_manager"):
            mw.set_current_molecule(mol)
            mw.view_3d_manager.draw_molecule_3d(mol)

    @property
    def current_molecule(self) -> Optional[Chem.Mol]:
        """Alias for current_mol for backward compatibility."""
        return self.current_mol

    @current_molecule.setter
    def current_molecule(self, mol: Optional[Chem.Mol]) -> None:
        """Set active molecule via current_mol setter."""
        self.current_mol = mol

    @property
    def is_xyz_derived(self) -> bool:
        """
        Whether the bond orders of the 3D structure are unknown.

        Get or set the flag of the main window, which keeps "Optimize 3D"
        disabled. Clearing the document resets it to False; setting
        current_molecule does not change it.
        """
        return bool(getattr(self.get_main_window(), "is_xyz_derived", False))

    @is_xyz_derived.setter
    def is_xyz_derived(self, value: bool) -> None:
        """Set the flag of the main window."""
        mw = self.get_main_window()
        if mw is not None:
            mw.is_xyz_derived = value

    @property
    def plotter(self) -> Any:
        """
        Returns the PyVista plotter from the MainWindow.
        """
        mw = self.get_main_window()
        return (
            mw.view_3d_manager.plotter
            if mw and hasattr(mw, "view_3d_manager")
            else None
        )

    @property
    def scene(self) -> Any:
        """
        Returns the 2D MoleculeScene from the MainWindow.
        """
        mw = self.get_main_window()
        return mw.init_manager.scene if mw and hasattr(mw, "init_manager") else None

    def draw_molecule_3d(self, mol: Chem.Mol) -> None:
        """Draw a molecule in the 3D scene (Direct manager call)."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "view_3d_manager"):
            mw.view_3d_manager.draw_molecule_3d(mol)

    def refresh_3d_view(self) -> None:
        """Force the 3D window to redraw using the current molecule."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "view_3d_manager"):
            mol = mw.view_3d_manager.current_mol
            if mol:
                mw.view_3d_manager.draw_molecule_3d(mol)
            elif mw.view_3d_manager.plotter:
                mw.view_3d_manager.plotter.render()

    def reset_3d_camera(self) -> None:
        """Zoom in and re-center the 3D viewport to fit the current molecule."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "view_3d_manager") and mw.view_3d_manager.plotter:
            mw.view_3d_manager.plotter.reset_camera()

    def add_export_action(self, label: str, callback: Callable[..., Any]) -> None:
        """
        Register a custom export action.

        Args:
            label: Text to display in the Export menu (e.g., "Export as MyFormat...").
            callback: Function to call when triggered.
        """
        self._manager.register_export_action(self._plugin_name, label, callback)

    def register_optimization_method(
        self, method_name: str, callback: Callable[[Chem.Mol], bool]
    ) -> None:
        """
        Register a custom 3D optimization method.

        Args:
            method_name: Name of the method to display in 3D Optimization menu.
            callback: Function taking (rdkit_mol) -> bool (success).
                      Modifies the molecule in-place.
        """
        self._manager.register_optimization_method(
            self._plugin_name, method_name, callback
        )

    def register_file_opener(
        self,
        extension: str,
        callback: Callable[[str], Optional[bool]],
        priority: int = 0,
    ) -> None:
        """
        Register a handler for opening a specific file extension.

        Args:
            extension: File extension including dot, e.g. ".xyz".
            callback: Function taking (file_path) -> Optional[bool].
                      Should load the file into the main window.
                      Return False to decline the file, so that the next
                      opener or the built-in loader is tried (5.2.0 and
                      later). Any other value, including None, means handled.
            priority: Higher priority handlers are tried first (default 0).
        """
        self._manager.register_file_opener(
            self._plugin_name, extension, callback, priority
        )

    def add_analysis_tool(self, label: str, callback: Callable[..., Any]) -> None:
        """
        Register a tool in the Analysis menu.

        Args:
            label: Text to display in the menu.
            callback: Function to contact when triggered.
        """
        self._manager.register_analysis_tool(self._plugin_name, label, callback)

    def register_save_handler(self, callback: Callable[[], Dict[str, Any]]) -> None:
        """
        Register a callback to save state into the project file.

        Args:
            callback: Function returning a dict of serializable data.
        """
        self._manager.register_save_handler(self._plugin_name, callback)

    def register_load_handler(self, callback: Callable[[Dict[str, Any]], None]) -> None:
        """
        Register a callback to restore state from the project file.

        Args:
            callback: Function receiving the dict of saved data.
        """
        self._manager.register_load_handler(self._plugin_name, callback)

    def register_3d_context_menu(
        self, callback: Callable[..., Any], label: str
    ) -> None:
        """Deprecated: This method does nothing. Kept for backward compatibility."""
        import warnings

        warnings.warn(
            f"Plugin '{self._plugin_name}' uses deprecated 'register_3d_context_menu'. This API has been removed.",
            category=DeprecationWarning,
            stacklevel=2,
        )

    def register_3d_style(
        self, style_name: str, callback: Callable[[Any, Chem.Mol], None]
    ) -> None:
        """
        Register a custom 3D rendering style.

        Args:
            style_name: Name of the style (must be unique).
            callback: Function taking (main_window, mol) -> None.
                      Should fully handle drawing the molecule in the 3D view.
        """
        self._manager.register_3d_style(self._plugin_name, style_name, callback)

    def register_after_draw_handler(
        self, callback: Callable[[Optional[Chem.Mol]], None]
    ) -> None:
        """
        Register a callback to be called each time the 3D molecule was drawn.

        A draw clears the 3D scene, and what a plugin added to it. Unlike a
        3D style, which draws the molecule itself, this leaves the molecule
        alone and runs with every style, so use it to add an overlay again.

        Args:
            callback: Function taking (rdkit_mol) -> None, with the molecule
                      that was drawn, or None when the view was cleared.
                      If it draws the molecule again, the handlers are not
                      called for that draw.
        """
        self._manager.register_after_draw_handler(self._plugin_name, callback)

    def register_document_reset_handler(self, callback: Callable[[], None]) -> None:
        """
        Register a callback to be called when a new document is created (File→New)
        or another file replaces the document. It is not called when this plugin
        starts the document itself with new_document().

        Args:
            callback: Function with no arguments that resets plugin state.
        """
        self._manager.register_document_reset_handler(self._plugin_name, callback)

    def register_atom_drag_handler(
        self,
        callback: Callable[
            [str, List[int], Dict[int, Tuple[float, float, float]]], None
        ],
    ) -> None:
        """Register a handler called during 3D atom or group dragging.

        The callback receives:
            event_type (str): ``"start"``, ``"move"``, or ``"end"``.
            atom_indices (List[int]): RDKit atom indices being dragged.
            positions (dict[int, tuple[float, float, float]]):
                Current 3D positions of the dragged atoms.
                Empty dict on ``"start"``.
        """
        self._manager.register_atom_drag_handler(self._plugin_name, callback)

    @property
    def is_dragging_atom(self) -> bool:
        """Return True if an atom or group is currently being dragged in 3D."""
        return self._manager.is_dragging_atom()  # type: ignore[no-any-return]

    def get_setting(self, key: str, default: Any = None) -> Any:
        """
        Get a plugin-specific persistent setting.

        Settings are stored in the app settings dict under 'plugin.<plugin_name>.<key>'
        and are persisted across sessions with the application settings.

        Args:
            key: Setting key name.
            default: Value to return if the setting is not found.
        """
        mw = self.get_main_window()
        if mw and hasattr(mw, "init_manager"):
            namespaced = f"plugin.{self._plugin_name}.{key}"
            return mw.init_manager.settings.get(namespaced, default)
        return default

    def set_setting(self, key: str, value: Any) -> None:
        """
        Save a plugin-specific persistent setting.

        Settings are stored in the app settings dict under 'plugin.<plugin_name>.<key>'
        and are saved when the application saves its settings.

        Args:
            key: Setting key name.
            value: Value to store (must be JSON-serializable).

        Raises:
            TypeError, ValueError: *value* cannot be written as JSON. Kept, it
                would stop all settings of the application from being saved.
        """
        json.dumps(value)
        mw = self.get_main_window()
        if mw and hasattr(mw, "init_manager"):
            namespaced = f"plugin.{self._plugin_name}.{key}"
            mw.init_manager.settings[namespaced] = value
            mw.init_manager.settings_dirty = True

    def get_current_file(self) -> Optional[str]:
        """
        Path of the file the application currently has open, or None.

        Returns:
            The path, or None when nothing is open.
        """
        mw = self.get_main_window()
        if mw and hasattr(mw, "init_manager"):
            path = mw.init_manager.current_file_path
            return str(path) if path else None
        return None

    def set_current_file(self, path: Optional[str]) -> None:
        """
        Record *path* as the file the application has open and retitle its window.

        Use this after a plugin file opener loads a file, so the window names it
        the way it names a project. Assigning ``init_manager.current_file_path``
        directly leaves the title showing the previous file: it is only rebuilt
        on demand.

        Args:
            path: File path to show, or None for "Untitled".
        """
        mw = self.get_main_window()
        if mw is None or not hasattr(mw, "init_manager"):
            return
        try:
            mw.init_manager.current_file_path = path
            if hasattr(mw, "state_manager"):
                fn = getattr(mw.state_manager, "update_window_title", None)
                if fn:
                    fn()
        except (AttributeError, RuntimeError):
            logging.debug("set_current_file failed", exc_info=True)

    def new_document(self) -> bool:
        """
        Start a new document, as File > New does.

        Unsaved work is offered for saving first. The document reset handlers
        of the other plugins are called, but not those of this plugin, so a
        window that is opening a file stays open. Call finish_new_document()
        once the new structure is drawn.

        Returns:
            True when the document was cleared, False when the user cancelled
            and the open document was kept.
        """
        mw = self.get_main_window()
        if mw is None or not hasattr(mw, "edit_actions_manager"):
            return False
        return bool(mw.edit_actions_manager.clear_all(skip_plugin=self._plugin_name))

    def finish_new_document(self, path: Optional[str] = None) -> None:
        """
        Make what is drawn now the saved starting point of the document.

        Call this after new_document() and drawing the structure. The undo
        history restarts from the current state, so Undo does not go back to
        the empty document, and the document counts as saved.

        Args:
            path: File the document was read from, or None for "Untitled".
        """
        mw = self.get_main_window()
        if mw is None or not hasattr(mw, "edit_actions_manager"):
            return
        mw.set_current_file_path(path)
        # Restarting the history marks the document as changed.
        mw.edit_actions_manager.reset_history()
        mw.set_has_unsaved_changes(False)
        mw.state_manager.update_window_title()

    def mark_project_modified(self) -> None:
        """Mark the current project as having unsaved changes and update the window title."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "state_manager"):
            try:
                mw.state_manager.has_unsaved_changes = True
                fn = getattr(mw.state_manager, "update_window_title", None)
                if fn:
                    fn()
            except (AttributeError, RuntimeError):
                logging.debug("mark_project_modified failed", exc_info=True)

    def refresh_ui(self) -> None:
        """Refresh all UI state after modifying the molecule.

        Calls update_realtime_info, update_undo_redo_actions, and update_window_title
        in one shot. Call this at the end of any edit that changes atom/bond data.
        """
        mw = self.get_main_window()
        if mw is None:
            return
        if hasattr(mw, "state_manager"):
            fn = getattr(mw.state_manager, "update_realtime_info", None)
            if fn:
                fn()
            fn = getattr(mw.state_manager, "update_window_title", None)
            if fn:
                fn()
        if hasattr(mw, "edit_actions_manager"):
            fn = getattr(mw.edit_actions_manager, "update_undo_redo_actions", None)
            if fn:
                fn()

    def fit_2d_view(self) -> None:
        """Fit all 2D scene items into the 2D editor viewport."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "view_3d_manager"):
            fit = getattr(mw.view_3d_manager, "fit_to_view", None)
            if fit is not None:
                fit()

    def clear_canvas(self, push_to_undo: bool = True) -> None:
        """Clear the 2D editor canvas.

        Args:
            push_to_undo: Whether to push the cleared state onto the undo stack
                          before clearing (default True).
        """
        mw = self.get_main_window()
        if mw and hasattr(mw, "edit_actions_manager"):
            clear = getattr(mw.edit_actions_manager, "clear_2d_editor", None)
            if clear is not None:
                clear(push_to_undo=push_to_undo)

    def set_3d_features_enabled(self, enabled: bool) -> None:
        """Enable or disable the 3D visualization panel and related UI actions.

        Args:
            enabled: True to enable 3D features, False to disable.
        """
        mw = self.get_main_window()
        if mw and hasattr(mw, "ui_manager"):
            enable = getattr(mw.ui_manager, "enable_3d_features", None)
            if enable is not None:
                enable(enabled)

    def set_analysis_enabled(self, enabled: bool) -> None:
        """Enable or disable the Analysis action in the main menu.

        Args:
            enabled: True to enable, False to disable.
        """
        mw = self.get_main_window()
        if mw and hasattr(mw, "init_manager"):
            action = getattr(mw.init_manager, "analysis_action", None)
            if action is not None:
                action.setEnabled(enabled)

    def check_chemistry_problems(self) -> None:
        """Trigger a chemistry validation pass and update problem flags on atoms."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "compute_manager"):
            check = getattr(
                mw.compute_manager, "check_chemistry_problems_fallback", None
            )
            if check is not None:
                check()

    def refresh_2d_scene(self) -> None:
        """Force a full redraw of the 2D canvas.

        Recalculates ring geometry, then repaints every atom and bond item.
        Use this after directly manipulating scene items (e.g. via scene.create_atom)
        without going through context.current_molecule.
        For a lightweight Qt repaint only, use context.scene.update() instead.
        """
        mw = self.get_main_window()
        if mw and hasattr(mw, "init_manager"):
            scene = getattr(mw.init_manager, "scene", None)
            if scene is not None:
                fn = getattr(scene, "update_all_items", None)
                if fn:
                    fn()

    def load_from_smiles(self, smiles: str) -> None:
        """Add a molecule from a SMILES string to the 2D editor."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "string_importer_manager"):
            mw.string_importer_manager.load_from_smiles(smiles)

    def show_xyz_data(
        self, xyz_text: str, source_name: str = "XYZ data"
    ) -> Optional[Chem.Mol]:
        """Display XYZ text in the 3D viewer and return the loaded RDKit Mol."""
        mw = self.get_main_window()
        if mw and hasattr(mw, "io_manager"):
            show = getattr(mw.io_manager, "show_xyz_data", None)
            if show is not None:
                loaded: Optional[Chem.Mol] = show(xyz_text, source_name=source_name)
                return loaded
        return None

    def set_charge_and_multiplicity(self, charge: int, multiplicity: int) -> None:
        """
        Record the total charge and spin multiplicity of the 3D molecule.

        Use this when they are known, for example from an output file. The
        record ends when atoms are added, removed or changed; moving atoms
        keeps it. Call it before finishing the undo step.

        Args:
            charge: Total charge.
            multiplicity: Spin multiplicity (2S+1), at least 1.
        """
        mol = self.current_mol
        if mol is None:
            logging.warning("set_charge_and_multiplicity: no 3D molecule")
            return
        # Imported here: plugin test suites import this module without RDKit.
        from ..core.spin_state import record_charge_and_multiplicity

        record_charge_and_multiplicity(mol, charge, multiplicity)

    def get_charge_and_multiplicity(self) -> Optional[Tuple[int, int]]:
        """
        Total charge and spin multiplicity of the 3D molecule.

        Returns:
            The recorded values while they apply, else an estimate from the
            charges and radicals of the structure, or None without a molecule.
        """
        mol = self.current_mol
        if mol is None:
            return None
        from ..core.spin_state import (
            estimate_charge_and_multiplicity,
            recorded_charge_and_multiplicity,
        )

        recorded = recorded_charge_and_multiplicity(mol)
        if recorded is not None:
            return recorded
        bonds_unknown = getattr(
            self.get_main_window(), "is_xyz_derived", False
        ) or mol.HasProp("_xyz_skip_checks")
        return estimate_charge_and_multiplicity(mol, bonds_known=not bonds_unknown)

    def to_xyz_block(self) -> Optional[str]:
        """Return the current 3D structure as an XYZ block (only element x y z lines)."""
        mol = self.current_mol
        if not mol:
            return None

        try:
            conf = mol.GetConformer()
            num_atoms = mol.GetNumAtoms()
            xyz_lines = []

            for i in range(num_atoms):
                pos = conf.GetAtomPosition(i)
                atom = mol.GetAtomWithIdx(i)
                symbol = atom.GetSymbol()
                if atom.GetAtomicNum() == 0 and atom.HasProp("xyz_original_symbol"):
                    symbol = atom.GetProp("xyz_original_symbol")
                xyz_lines.append(
                    f"  {symbol:<5}{pos.x:>15.8f}{pos.y:>15.8f}{pos.z:>15.8f}"
                )

            return "\n".join(xyz_lines)
        except (AttributeError, RuntimeError, ValueError):
            logging.debug("to_xyz_block failed", exc_info=True)
            return None


class Plugin3DController:
    """Helper to manipulate the 3D scene."""

    def __init__(self, main_window: Any) -> None:
        """Initialize Plugin3DController with main window reference."""
        self._mw = main_window

    def _get_v3d(self) -> Optional[Any]:
        """Helper to get the 3D manager."""
        return getattr(self._mw, "view_3d_manager", None)

    def set_atom_color(self, atom_index: int, color_hex: str) -> None:
        """
        Set the color of a specific atom in the 3D view.
        Args:
            atom_index: RDKit atom index.
            color_hex: Hex string e.g., "#FF0000".
        """
        v3d = self._get_v3d()
        if v3d:
            v3d.update_atom_color_override(atom_index, color_hex)
            if v3d.plotter:
                v3d.plotter.render()

    def set_bond_color(self, bond_index: int, color_hex: str) -> None:
        """
        Set the color of a specific bond in the 3D view.

        Args:
             bond_index: RDKit bond index.
             color_hex: Hex string e.g., "#00FF00".
        """
        v3d = self._get_v3d()
        if v3d:
            v3d.update_bond_color_override(bond_index, color_hex)
            if v3d.plotter:
                v3d.plotter.render()

    def set_atom_colors(self, colors: Mapping[int, Optional[str]]) -> None:
        """
        Set the colors of many atoms in the 3D view with a single redraw.

        ``set_atom_color`` redraws the molecule on every call, so coloring
        hundreds of atoms one by one is slow; use this for batches.

        Args:
            colors: RDKit atom index -> hex string e.g. "#FF0000".
                ``None`` removes that atom's override.
        """
        v3d = self._get_v3d()
        if v3d:
            v3d.update_atom_color_overrides(colors)
            if v3d.plotter:
                v3d.plotter.render()

    def set_bond_colors(self, colors: Mapping[int, Optional[str]]) -> None:
        """
        Set the colors of many bonds in the 3D view with a single redraw.

        ``set_bond_color`` redraws the molecule on every call, so coloring
        hundreds of bonds one by one is slow; use this for batches.

        Args:
            colors: RDKit bond index -> hex string e.g. "#00FF00".
                ``None`` removes that bond's override.
        """
        v3d = self._get_v3d()
        if v3d:
            v3d.update_bond_color_overrides(colors)
            if v3d.plotter:
                v3d.plotter.render()

    def set_bond_color_by_atoms(
        self, atom_idx1: int, atom_idx2: int, color_hex: str
    ) -> None:
        """
        Set the color of the bond between two atoms.

        Args:
            atom_idx1: First RDKit atom index.
            atom_idx2: Second RDKit atom index.
            color_hex: Hex string e.g., "#00FF00".
        """
        v3d = self._get_v3d()
        mol = v3d.current_mol if v3d else None
        if not mol:
            return

        bond = mol.GetBondBetweenAtoms(atom_idx1, atom_idx2)
        if bond:
            self.set_bond_color(bond.GetIdx(), color_hex)

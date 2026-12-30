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
from contextlib import contextmanager
from ..utils.suppress_log import suppress_log
from typing import (
    Any,
    Dict,
    Iterator,
    List,
    Optional,
    Sequence,
    Set,
    Tuple,
    Union,
    TYPE_CHECKING,
)

import numpy as np
from PySide6.QtCore import QObject, QThread, QTimer, QPoint, Slot
from PySide6.QtGui import QAction, QColor
from PySide6.QtWidgets import QMenu, QMessageBox, QWidget
from rdkit import Chem
from rdkit.Chem import rdDepictor


from .calculation_worker import CalculationWorker
from ..core.dative_bond import is_dative
from ..core.metal_arrangement import lay_out_keeping_arrangements
from ..core.mol_geometry import (
    identify_valence_problems,
    inject_ez_stereo_to_mol_block,
)
from ..core.stereo_check import (
    drawn_chirality,
    drawn_ez,
    find_ambiguous_centers,
    find_chirality_mismatches,
    find_ez_mismatches,
)
from ..core.stereo_edit import ez_labels_match_drawing
from .chirality_warning_dialog import ChiralityWarningDialog


if TYPE_CHECKING:
    from .main_window import MainWindow


class _CalculationReceiver(QObject):
    """Deliver calculation callbacks on the GUI thread with an explicit receiver."""

    def __init__(
        self, manager: ComputeManager, thread: QThread, worker: CalculationWorker
    ) -> None:
        super().__init__()
        self.manager = manager
        self.calculation_thread = thread
        self.worker = worker

    @Slot(str)
    def status(self, message: str) -> None:
        self.manager.host.ui_manager.update_status_bar(message)

    @Slot(object)
    def finished(self, result: Any) -> None:
        try:
            self.manager.on_calculation_finished(result)
        finally:
            self.worker.deleteLater()
            self.calculation_thread.quit()

    @Slot(object)
    def error(self, message: Any) -> None:
        try:
            self.manager.on_calculation_error(message)
        finally:
            self.worker.deleteLater()
            self.calculation_thread.quit()

    @Slot()
    def cleanup(self) -> None:
        with suppress_log(ValueError):
            self.manager._active_calc_threads.remove(self.calculation_thread)
        # The Python reference goes when Qt has deleted the object (see
        # _retain_until_destroyed). Releasing it here would let shiboken
        # delete this receiver inside its own queued slot call.
        self.deleteLater()
        if (
            self.manager._close_after_calculation
            and not self.manager._active_calc_threads
        ):
            self.manager._close_after_calculation = False
            QTimer.singleShot(0, self.manager.host.close)


class ComputeManager:
    """Independent manager for molecular computations, ported from MainWindowCompute mixin."""

    def __init__(self, host: MainWindow) -> None:
        """Initialize ComputeManager with reference to host window."""
        self._calculating_text_actor: Any = None
        self.original_atom_properties: Dict[int, int] = {}
        self._worker_atom_properties: Dict[int, Dict[int, int]] = {}
        self.host = host
        self.last_successful_optimization_method: Optional[str] = None
        self._active_calc_threads: List[QThread] = []
        self._close_after_calculation = False
        # id(QObject) -> Python objects kept alive until that QObject is destroyed.
        self._calc_objects: Dict[int, Tuple[Any, ...]] = {}
        self.halt_ids: Set[int] = set()
        self.next_conversion_id: int = 1
        self.active_worker_ids: Set[int] = set()
        # worker_id -> (method_key, plugin_entry) for a plugin optimizer to run
        # as a post-step once conversion's built-in pre-optimization completes.
        self._pending_plugin_opt: Dict[int, Tuple[str, Dict[str, Any]]] = {}
        self._chirality_dialog: Optional[ChiralityWarningDialog] = None
        # Worker ids of 2D->3D conversions; the stereo check runs only for these,
        # not for Optimize 3D, which uses the same worker and finish handler.
        self._conversion_run_ids: Set[int] = set()
        # What a running conversion took off the 3D view: molecule, constraints
        # and optimization method. Put back when it is halted or fails.
        self._before_conversion: Optional[
            Tuple[Optional[Chem.Mol], List[Any], Optional[str]]
        ] = None
        # worker_id -> the molecule an Optimize 3D run started from and its
        # coordinates then; the drawing a conversion started from.
        self._optimized_from: Dict[int, Tuple[Chem.Mol, np.ndarray]] = {}
        self._converted_from: Dict[int, Tuple[Any, Any]] = {}

    def reset_active_threads(self) -> None:
        """Reset active calculation threads list."""
        self._active_calc_threads = []

    def prepare_calculation_shutdown(self) -> bool:
        """Cancel calculations and defer window destruction until Qt finishes them."""
        running = [thread for thread in self._active_calc_threads if thread.isRunning()]
        if not running:
            return True
        self._close_after_calculation = True
        self.halt_conversion()
        for thread in running:
            thread.requestInterruption()
        self.host.update_status_message("Canceling calculation before closing...")
        return False

    def _safe_disconnect(self, signal: Any) -> None:
        """Disconnect a signal, tolerating one that has nothing connected."""
        try:
            signal.disconnect()
        except (RuntimeError, TypeError):
            # PyQt raises TypeError, not RuntimeError, when nothing is attached.
            logging.debug("Nothing to disconnect from %s", signal, exc_info=True)

    def _remove_calculating_text(self) -> None:
        """Safely remove the 'Calculating...' text actor from the plotter."""
        actor = getattr(self, "_calculating_text_actor", None)
        plotter = self.host.view_3d_manager.plotter
        if actor and plotter is not None and getattr(plotter, "renderer", None):
            with suppress_log(AttributeError, RuntimeError, TypeError):
                plotter.renderer.RemoveActor(actor)
        self._calculating_text_actor = None
        # Legacy: older versions stored the actor on the host
        with suppress_log(AttributeError):
            if "_calculating_text_actor" in self.host.__dict__:
                delattr(self.host, "_calculating_text_actor")

    def _restore_button_ui(self) -> None:
        """Restore the Convert and Optimize buttons to their default state."""
        self._safe_disconnect(self.host.init_manager.convert_button.clicked)  # type: ignore[union-attr]
        self.host.init_manager.convert_button.setText("Convert 2D to 3D")  # type: ignore[union-attr]
        # Wrapped: clicked(bool) would otherwise arrive as conversion_mode.
        self.host.init_manager.convert_button.clicked.connect(  # type: ignore[union-attr]
            lambda: self.trigger_conversion()
        )
        # 3D viewer mode has no drawing to convert.
        self.host.init_manager.convert_button.setEnabled(  # type: ignore[union-attr]
            bool(self.host.ui_manager.is_2d_editable)
        )

        if self.host.init_manager.optimize_3d_button:
            self._safe_disconnect(self.host.init_manager.optimize_3d_button.clicked)
            self.host.init_manager.optimize_3d_button.setText("Optimize 3D")
            self.host.init_manager.optimize_3d_button.clicked.connect(
                lambda: self.optimize_3d_structure()
            )
            self.host.init_manager.optimize_3d_button.setEnabled(True)

    def _refresh_ui_state(self) -> None:
        """Consolidate UI state updates."""
        try:
            has_mol = self.host.view_3d_manager.current_mol is not None

            if self.host.init_manager.cleanup_button:
                self.host.init_manager.cleanup_button.setEnabled(
                    bool(self.host.ui_manager.is_2d_editable)
                )

            self._restore_button_ui()

            if self.host.init_manager.optimize_3d_button:
                self.host.init_manager.optimize_3d_button.setEnabled(has_mol)
            if self.host.init_manager.export_button:
                self.host.init_manager.export_button.setEnabled(has_mol)

            # ui_manager and its methods are guaranteed on the host
            self.host.ui_manager.enable_3d_features(has_mol)
            self.host.ui_manager.enable_3d_edit_actions(has_mol)

            if self.host.init_manager.analysis_action:
                self.host.init_manager.analysis_action.setEnabled(has_mol)

            # plotter and view_2d are fundamental host components
            if self.host.view_3d_manager.plotter:
                self.host.view_3d_manager.plotter.render()
            if self.host.init_manager.view_2d:
                self.host.init_manager.view_2d.setFocus()
        except (AttributeError, RuntimeError, TypeError) as e:
            logging.debug(f"Non-critical UI refresh error: {e}")

    def set_optimization_method(self, method_name: str) -> None:
        """Set preferred 3D optimization method."""
        if not method_name:
            return
        method = str(method_name).strip().upper()
        self.host.set_optimization_method(method)
        self.host.get_settings()["optimization_method"] = method
        self.host.set_settings_dirty(True)

        if self.host.init_manager.opt3d_actions:
            for k, act in self.host.init_manager.opt3d_actions.items():
                act.setChecked(k.upper() == method)

        label = self.host.init_manager.opt3d_method_labels.get(method, method)
        self.host.statusBar().showMessage(f"3D optimization method set to: {label}")  # type: ignore[union-attr]

    def toggle_intermolecular_interaction_rdkit(self, checked: bool) -> None:
        """Toggle intermolecular interactions for RDKit optimization."""
        self.host.get_settings()["optimize_intermolecular_interaction_rdkit"] = checked
        self.host.set_settings_dirty(True)
        state_str = "Enabled" if checked else "Disabled"
        self.host.statusBar().showMessage(  # type: ignore[union-attr]
            f"Intermolecular interaction for RDKit: {state_str}"
        )

    def toggle_freeze_metals_uff(self, checked: bool) -> None:
        """Toggle whether UFF keeps metals it has no parameters for in place."""
        self.host.get_settings()["freeze_metals_uff"] = checked
        self.host.set_settings_dirty(True)
        state_str = "Enabled" if checked else "Disabled"
        self.host.update_status_message(f"Freeze metals in UFF: {state_str}")

    def show_convert_menu(self, pos: QPoint) -> None:
        """Temporary 3D conversion menu (right-click)."""
        if not self.host.init_manager.convert_button.isEnabled():  # type: ignore[union-attr]
            return

        menu = QMenu(self.host)
        conv_options = [
            ("Fallback", "fallback"),
            ("RDKit only", "rdkit"),
            ("Direct", "direct"),
        ]
        for label, key in conv_options:
            a = QAction(label, self.host)
            a.triggered.connect(
                lambda checked=False, k=key: self._trigger_conversion_with_temp_mode(k)
            )
            menu.addAction(a)
        menu.exec(self.host.init_manager.convert_button.mapToGlobal(pos))  # type: ignore[union-attr]

    def _trigger_conversion_with_temp_mode(self, mode_key: str) -> None:
        """Trigger 2D to 3D conversion with temporary mode override."""
        # Store mode as instance attribute so it reaches trigger_conversion
        # without passing a kwarg — plugins may wrap trigger_conversion without
        # forwarding **kwargs, which would cause a TypeError.
        self._pending_conversion_mode = mode_key
        QTimer.singleShot(0, self.trigger_conversion)

    def show_optimize_menu(self, pos: QPoint) -> None:
        """Temporary 3D optimization menu (right-click)."""
        if not self.host.init_manager.optimize_3d_button.isEnabled():  # type: ignore[union-attr]
            return

        menu = QMenu(self.host)
        for key, source_action in self.host.init_manager.opt3d_actions.items():
            label = source_action.text().replace("&", "")
            a = QAction(label, self.host)
            a.setEnabled(source_action.isEnabled())
            a.triggered.connect(
                lambda checked=False, k=key: self._trigger_optimize_with_temp_method(k)
            )
            menu.addAction(a)
        menu.exec(self.host.init_manager.optimize_3d_button.mapToGlobal(pos))  # type: ignore[union-attr]

    def _trigger_optimize_with_temp_method(self, method_key: str) -> None:
        """Trigger 3D optimization with temporary method override."""
        QTimer.singleShot(0, lambda: self.optimize_3d_structure(method_key))

    def trigger_conversion(
        self,
        conversion_mode: Optional[str] = None,
        optimization_method: Optional[str] = None,
    ) -> None:
        """Main entry point for 2D to 3D conversion."""
        if conversion_mode is None:
            conversion_mode = self.__dict__.get("_pending_conversion_mode")
            self.__dict__.pop("_pending_conversion_mode", None)
        if not self.host.ui_manager.is_2d_editable:
            self.host.update_status_message(
                "Convert 2D to 3D is not available in 3D viewer mode."
            )
            return

        if not self.host.state_manager.data.atoms:
            if self.active_worker_ids:
                self.halt_conversion(restore=False)
            self.last_successful_optimization_method = None
            self.host.set_constraints_3d([])
            self.host.clear_3d_view()
            self.host.ui_manager.enable_3d_features(False)
            self.host.init_manager.analysis_action.setEnabled(False)
            self.host.edit_actions_manager.push_undo_state()
            self.host.update_status_message("3D view cleared.")
            self.host.init_manager.view_2d.setFocus()
            return

        # Reset modes
        if self.host.edit_3d_manager.measurement_mode:
            self.host.init_manager.measurement_action.setChecked(False)
            self.host.edit_3d_manager.toggle_measurement_mode(False)
        if self.host.edit_3d_manager.is_3d_edit_mode:
            self.host.init_manager.edit_3d_action.setChecked(False)
            self.host.ui_manager.toggle_3d_edit_mode(False)

        mol = self._prepare_rdkit_mol_for_conversion()
        if not mol:
            # A conversion of an earlier drawing may still be running.
            if not self.active_worker_ids:
                self._refresh_ui_state()
            return

        before = self._before_conversion
        if before is None or self.host.view_3d_manager.current_mol is not None:
            before = (
                self.host.view_3d_manager.current_mol,
                self.host.get_constraints_3d(),
                self.last_successful_optimization_method,
            )
        if self.active_worker_ids:
            self.halt_conversion(restore=False)
        self._before_conversion = before
        self.last_successful_optimization_method = None
        self.host.set_constraints_3d([])

        num_frags = len(Chem.GetMolFrags(mol))
        if num_frags > 1:
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                f"Converting {num_frags} molecules to 3D with collision detection..."
            )
        else:
            self.host.statusBar().showMessage("Calculating 3D structure...")  # type: ignore[union-attr]

        mol_block = self._setup_mol_block_for_worker(mol)

        run_id = self.next_conversion_id
        self.next_conversion_id = run_id + 1
        self.active_worker_ids.add(run_id)
        self._conversion_run_ids.add(run_id)
        self._converted_from[run_id] = self._drawing()
        self._worker_atom_properties[run_id] = self.original_atom_properties.copy()

        # The worker only runs built-in force fields. If the selected method is a
        # plugin optimizer, pre-optimize with MMFF (RDKit) in the worker (which
        # auto-falls-back to UFF if MMFF setup fails), then run the plugin
        # callback as a post-step in on_calculation_finished.
        effective_method = (
            optimization_method
            or self.host.init_manager.optimization_method
            or "MMFF_RDKIT"
        ).upper()
        _reg = getattr(
            getattr(self.host, "plugin_manager", None), "optimization_methods", None
        )
        plugin_entry = _reg.get(effective_method) if isinstance(_reg, dict) else None
        if plugin_entry:
            self._pending_plugin_opt[run_id] = (effective_method, plugin_entry)
            worker_method = "MMFF_RDKIT"
        else:
            worker_method = effective_method

        # UI Updates
        self.host.init_manager.convert_button.setText("Halt conversion")  # type: ignore[union-attr]
        self._safe_disconnect(self.host.init_manager.convert_button.clicked)  # type: ignore[union-attr]
        self.host.init_manager.convert_button.clicked.connect(self.halt_conversion)  # type: ignore[union-attr]
        self.host.init_manager.cleanup_button.setEnabled(False)  # type: ignore[union-attr]
        self.host.ui_manager.enable_3d_features(False)
        self.host.clear_3d_view()

        # Add 'Calculating...' overlay
        bg_qcolor = QColor(self.host.get_settings().get("background_color", "#919191"))
        text_color = (
            "black"
            if (bg_qcolor.isValid() and bg_qcolor.toHsl().lightness() > 128)
            else "white"
        )
        if self.host.view_3d_manager.plotter:
            self._calculating_text_actor = self.host.view_3d_manager.plotter.add_text(
                "Calculating...",
                position="lower_right",
                font_size=15,
                color=text_color,
                name="calculating_text",
            )
            self.host.view_3d_manager.plotter.render()

        options = {
            "conversion_mode": conversion_mode
            or self.host.init_manager.settings.get("3d_conversion_mode", "fallback"),
            "optimization_method": worker_method,
            "optimize_intermolecular_interaction_rdkit": self.host.init_manager.settings.get(
                "optimize_intermolecular_interaction_rdkit", True
            ),
            "freeze_metals_uff": self.host.init_manager.settings.get(
                "freeze_metals_uff", True
            ),
            "worker_id": run_id,
        }

        self._start_calculation_worker(mol_block, options, run_id)
        self.host.view_3d_manager.update_chiral_labels()
        self.host.init_manager.view_2d.setFocus()

    def _drawing(self) -> Tuple[Any, Any]:
        """What of the 2D drawing decides the structure a conversion makes."""
        data = self.host.state_manager.data
        return (
            {
                atom_id: (
                    atom["symbol"],
                    atom.get("charge", 0),
                    atom.get("radical", 0),
                    atom.get("rs"),
                )
                for atom_id, atom in data.atoms.items()
            },
            {
                key: (bond["order"], bond.get("stereo", 0), is_dative(bond))
                for key, bond in data.bonds.items()
            },
        )

    def _restore_before_conversion(self) -> None:
        """Put back the 3D structure that a conversion without a result removed."""
        before, self._before_conversion = self._before_conversion, None
        if before is None or self.host.view_3d_manager.current_mol is not None:
            return
        mol, constraints, method = before
        self.host.set_constraints_3d(constraints)
        if mol is not None:
            self.host.set_current_molecule(mol)
            self.create_atom_id_mapping()
            self.host.view_3d_manager.update_atom_id_menu_state()
            self.host.view_3d_manager.update_chiral_labels()
            self.host.view_3d_manager.draw_molecule_3d(mol)
            self.host.view_3d_manager.setup_3d_hover()
        self.last_successful_optimization_method = method
        # Records nothing unless the drawing was edited during the conversion.
        self.host.edit_actions_manager.push_undo_state()

    @contextmanager
    def structure_before_conversion(self) -> Iterator[None]:
        """Save within this block what a running conversion took off the 3D view.

        Halting puts it back without a change to the document, so a file saved
        meanwhile must hold it as well. Nothing happens at any other time.
        """
        view, edit = self.host.view_3d_manager, self.host.edit_3d_manager
        if self._before_conversion is None or view.current_mol is not None:
            yield
            return
        constraints, method = (
            edit.constraints_3d,
            self.last_successful_optimization_method,
        )
        before = self._before_conversion
        (
            view.current_mol,
            edit.constraints_3d,
            self.last_successful_optimization_method,
        ) = before
        try:
            yield
        finally:
            # The conversion ended meanwhile if a plugin let events through.
            if self._before_conversion is before:
                view.current_mol = None
                edit.constraints_3d = constraints
                self.last_successful_optimization_method = method

    def halt_conversion(self, *, restore: bool = True) -> None:
        """Halt the running calculation.

        The 3D structure a conversion removed comes back, unless the caller is
        about to replace the document (*restore* False).
        """
        wids_to_halt = set(self.active_worker_ids)
        if wids_to_halt:
            self.halt_ids.update(wids_to_halt)
        self.active_worker_ids.clear()
        self._pending_plugin_opt.clear()
        self._worker_atom_properties.clear()
        getattr(self, "_conversion_run_ids", set()).clear()
        self._optimized_from.clear()
        self._converted_from.clear()

        self._remove_calculating_text()
        if restore:
            self._restore_before_conversion()
        self._before_conversion = None
        # The molecule is unchanged, so its editing and export come back too.
        self._refresh_ui_state()
        self.host.statusBar().showMessage("Halted")  # type: ignore[union-attr]

    def optimize_3d_structure(self, method_key: Optional[str] = None) -> None:
        """Optimize 3D structure."""
        if not self.host.view_3d_manager.current_mol:
            self.host.statusBar().showMessage("No 3D molecule to optimize.")  # type: ignore[union-attr]
            return

        if self.host.view_3d_manager.current_mol.GetNumConformers() == 0:
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                "No conformer found. Generate 3D structure first."
            )
            return

        method = method_key or self.host.init_manager.optimization_method
        method = method.upper() if method else "MMFF_RDKIT"

        # Validate method against known labels (from init_manager) and registered plugins
        _init_methods = set(self.host.init_manager.opt3d_method_labels or {})
        _plugin_mgr = getattr(self.host, "plugin_manager", None)
        _plugin_methods = set(getattr(_plugin_mgr, "optimization_methods", {}) or {})
        _all_known = _init_methods | _plugin_methods | {"OPTIMIZE_ONLY"}
        if _all_known and method not in _all_known:
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                f"Selected optimization method '{method}' is not available."
            )
            return

        _reg = getattr(_plugin_mgr, "optimization_methods", None)
        plugin_entry = _reg.get(method) if isinstance(_reg, dict) else None
        # A plugin's method may need no bonds; the force fields here do.
        if not plugin_entry and self.host.is_xyz_derived:
            self.host.update_status_message(
                "Cannot optimize with a force field: the bonds of this structure "
                "were only guessed from distances."
            )
            return
        if self.active_worker_ids:
            self.halt_conversion()
        if plugin_entry:
            optimization_succeeded = self._run_plugin_optimization(method, plugin_entry)
            # Plugin optimizers run in-process, not through the worker.
            if optimization_succeeded:
                self.check_chirality_against_2d(after_optimization=True)
            return

        self.host.statusBar().showMessage(f"Optimizing 3D structure ({method})...")  # type: ignore[union-attr]

        mol_block = Chem.MolToMolBlock(
            self.host.view_3d_manager.current_mol, includeStereo=True
        )
        options = {
            "conversion_mode": "optimize_only",
            "optimization_method": method,
            "optimize_intermolecular_interaction_rdkit": self.host.init_manager.settings.get(
                "optimize_intermolecular_interaction_rdkit", True
            ),
            "freeze_metals_uff": self.host.init_manager.settings.get(
                "freeze_metals_uff", True
            ),
        }

        run_id = int(getattr(self, "next_conversion_id", 1))
        self.next_conversion_id = run_id + 1
        options["worker_id"] = run_id
        self._optimized_from[run_id] = (
            self.host.view_3d_manager.current_mol,
            self.host.view_3d_manager.current_mol.GetConformer().GetPositions(),
        )

        self.active_worker_ids.add(run_id)

        if self.host.init_manager.optimize_3d_button:
            self.host.init_manager.optimize_3d_button.setText("Halt optimize")
            self._safe_disconnect(self.host.init_manager.optimize_3d_button.clicked)
            self.host.init_manager.optimize_3d_button.clicked.connect(
                self.halt_conversion
            )

        self.host.ui_manager.enable_3d_features(False)
        # Re-enable the button so it can be clicked to Halt
        if self.host.init_manager.optimize_3d_button:
            self.host.init_manager.optimize_3d_button.setEnabled(True)

        self._start_calculation_worker(mol_block, options, run_id)

    def _run_plugin_optimization(self, method: str, entry: Dict[str, Any]) -> bool:
        """Run a plugin-registered optimization callback synchronously.

        The callback receives the current RDKit mol, modifies it in place,
        and returns True on success (see register_optimization_method).
        """
        mol = self.host.view_3d_manager.current_mol
        label = entry.get("label", method)
        if mol is None:
            self.host.update_status_message(
                f"Optimization with {label} needs a 3D structure."
            )
            return False
        self.host.update_status_message(f"Optimizing 3D structure ({label})...")
        positions = (
            mol.GetConformer().GetPositions() if mol.GetNumConformers() else None
        )
        try:
            success = bool(entry["callback"](mol))
        except (Exception, SystemExit):  # plugins have full app access
            logging.warning(
                "Plugin optimization method '%s' failed", label, exc_info=True
            )
            self._restore_positions(mol, positions)
            self._refresh_ui_state()
            self.host.update_status_message(
                f"Plugin optimization '{label}' failed (see log)."
            )
            return False

        if not success:
            self._restore_positions(mol, positions)
            self._refresh_ui_state()
            self.host.update_status_message(f"Optimization with {label} failed.")
            return False

        self.last_successful_optimization_method = label
        self.host.view_3d_manager.draw_molecule_3d(mol)
        self.host.edit_3d_manager.refresh_3d_edit_dialogs()
        self._refresh_ui_state()
        self.host.edit_actions_manager.push_undo_state()
        if self.host.view_3d_manager.plotter:
            self.host.view_3d_manager.plotter.reset_camera()  # type: ignore[call-arg]
        self.host.update_status_message(f"Process completed ({label}).")
        return True

    def _restore_positions(
        self, mol: Chem.Mol, positions: Optional[np.ndarray]
    ) -> None:
        """Undo what a failed optimizer did to the coordinates, and redraw."""
        if positions is None or np.array_equal(
            mol.GetConformer().GetPositions(), positions
        ):
            return
        conf = mol.GetConformer()
        if self.host.view_3d_manager.current_mol is not mol:
            return  # the optimizer put another molecule in its place
        for i, position in enumerate(positions):
            conf.SetAtomPosition(i, position.tolist())
        self.host.view_3d_manager.draw_molecule_3d(mol)
        self.host.edit_3d_manager.refresh_3d_edit_dialogs()

    def _prepare_rdkit_mol_for_conversion(self) -> Optional[Chem.Mol]:
        """Prepare and sanitize RDKit molecule for 3D conversion."""
        mol = self.host.state_manager.data.to_rdkit_mol(use_2d_stereo=False)
        if not mol or mol.GetNumAtoms() == 0:
            self.check_chemistry_problems_fallback()
            return None

        self.original_atom_properties = {}
        for i in range(mol.GetNumAtoms()):
            atom = mol.GetAtomWithIdx(i)
            with suppress_log(KeyError):
                self.original_atom_properties[i] = atom.GetIntProp("_original_atom_id")

        problems = Chem.DetectChemistryProblems(mol)
        if problems:
            self._handle_chemistry_problems(mol, problems)
            return None

        self.host.init_manager.scene.clear_all_problem_flags()
        try:
            Chem.SanitizeMol(mol)
        except (ValueError, RuntimeError) as e:
            logging.warning(f"Sanitization failed: {e}")
            self.host.statusBar().showMessage("Error: Invalid chemical structure.")  # type: ignore[union-attr]
            return None
        return mol

    def _handle_chemistry_problems(
        self, mol: Chem.Mol, problems: Sequence[Any]
    ) -> None:
        """Handle chemical sanitization issues before conversion."""
        self.host.init_manager.scene.clear_all_problem_flags()
        msg = f"Error: {len(problems)} chemistry problem(s) found (e.g., hypervalency). Fix the 2D layout before converting."
        self.host.statusBar().showMessage(msg)  # type: ignore[union-attr]

        with suppress_log(RuntimeError):
            QMessageBox.critical(self.host, "Chemistry Problem", msg)

        for prob in problems:
            with suppress_log(AttributeError, KeyError, RuntimeError):
                atom_idx = prob.GetAtomIdx()
                rd_atom = mol.GetAtomWithIdx(atom_idx)
                orig_id = rd_atom.GetIntProp("_original_atom_id")
                item = self.host.init_manager.scene.atom_items.get(orig_id)
                if item:
                    item.has_problem = True
                    item.update()
        # Defer so Qt finishes routing the modal result before restoring focus.
        QTimer.singleShot(0, self.host.init_manager.view_2d.setFocus)

    def ez_consistent_mol_block(self) -> Optional[str]:
        """MOL block whose 2D geometry encodes the editor's E/Z labels.

        None when the drawing already shows what the labels say: its own
        layout is right then.
        """
        data = self.host.state_manager.data
        if not any(b.get("stereo", 0) in (3, 4) for b in data.bonds.values()):
            return None
        stereo_mol = data.to_rdkit_mol(use_2d_stereo=False)
        if stereo_mol is None or ez_labels_match_drawing(data):
            return None
        try:
            # MDL carries double-bond cis/trans only in the 2D coordinates, so a
            # label that contradicts how the user drew the bond is lost unless
            # the layout is rebuilt from the stereo. These coordinates only seed
            # 3D generation; the 2D canvas keeps the user's own layout.
            planar = Chem.Mol(stereo_mol)
            # A wedge only means something against the coordinates it was drawn
            # on. Read it into a chiral tag first, then wedge afresh on the new
            # layout; a wedge carried over as-is can invert the stereocenter.
            Chem.AssignChiralTypesFromBondDirs(planar)
            for bond in planar.GetBonds():
                if bond.GetBondDir() in (
                    Chem.BondDir.BEGINWEDGE,
                    Chem.BondDir.BEGINDASH,
                ):
                    bond.SetBondDir(Chem.BondDir.NONE)
            lay_out_keeping_arrangements(planar, rdDepictor.Compute2DCoords)
            Chem.WedgeMolBonds(planar, planar.GetConformer())
            return str(Chem.MolToMolBlock(planar, includeStereo=True))
        except (RuntimeError, ValueError) as e:
            logging.warning("E/Z-consistent 2D layout failed: %s", e)
            return None

    _ez_consistent_mol_block = ez_consistent_mol_block  # former name, for plugins

    def _setup_mol_block_for_worker(self, mol: Chem.Mol) -> str:
        """Construct molecule block data for background worker."""
        ez_block = self.ez_consistent_mol_block()
        if ez_block:
            return ez_block
        mol_block = self.host.state_manager.data.to_mol_block()
        if not mol_block:
            mol_block = Chem.MolToMolBlock(mol, includeStereo=True)
        return inject_ez_stereo_to_mol_block(  # type: ignore[no-any-return]
            mol_block, mol, self.host.state_manager.data.bonds
        )

    def _retain_until_destroyed(self, owner: QObject, *extra: Any) -> None:
        """Keep *owner* (and *extra*) referenced until Qt deletes *owner*.

        These objects have no Qt parent, so shiboken deletes the C++ object
        as soon as the last Python reference goes. Dropping that reference
        only from ``destroyed`` leaves every deletion to ``deleteLater``.
        """
        key = id(owner)
        self._calc_objects[key] = (owner, *extra)
        owner.destroyed.connect(
            lambda *_args, key=key: self._calc_objects.pop(key, None)
        )

    def _start_calculation_worker(
        self, mol_block: str, options: Dict[str, Any], run_id: int
    ) -> None:
        """Start background thread calculation worker."""
        thread = QThread()
        worker = CalculationWorker()
        worker.halt_ids = self.halt_ids
        worker.moveToThread(thread)
        receiver = _CalculationReceiver(self, thread, worker)
        worker.status_update.connect(receiver.status)
        worker.finished.connect(receiver.finished)
        worker.error.connect(receiver.error)
        thread.finished.connect(receiver.cleanup)
        thread.finished.connect(thread.deleteLater)
        # The worker is deleted on its own thread before ~QThread returns, so
        # it is released with the thread rather than by its own destroyed
        # signal, which would be emitted off the GUI thread.
        self._retain_until_destroyed(thread, worker)
        self._retain_until_destroyed(receiver)
        thread.start()
        QTimer.singleShot(10, lambda: worker.start_work.emit(mol_block, options))
        self._active_calc_threads.append(thread)

    def on_calculation_finished(
        self, result: Union[Chem.Mol, Tuple[int, Chem.Mol]]
    ) -> None:
        """Handle a completed 3D optimization result from the background worker."""
        worker_id, mol = result if isinstance(result, tuple) else (None, result)
        if worker_id is not None:
            if worker_id not in self.active_worker_ids:
                # Still show something if the user wants to see 'staled' result
                self.host.update_status_message(
                    f"Ignored halted worker result (ID = {worker_id})"
                )
                return  # stale worker, ignore
            self.active_worker_ids.discard(worker_id)
            self.halt_ids.discard(worker_id)

        conversions: Set[int] = getattr(self, "_conversion_run_ids", set())
        # No worker id: a legacy/direct caller, which only conversions use.
        is_conversion = worker_id is None or worker_id in conversions
        conversions.discard(worker_id)  # type: ignore[arg-type]
        converted_from = self._converted_from.pop(worker_id, None)  # type: ignore[arg-type]
        optimized_from = self._optimized_from.pop(worker_id, None)  # type: ignore[arg-type]
        self._before_conversion = None

        current = self.host.view_3d_manager.current_mol
        if optimized_from is not None and (
            current is not optimized_from[0]
            or not np.array_equal(
                current.GetConformer().GetPositions(), optimized_from[1]
            )
        ):
            self._refresh_ui_state()
            self.host.update_status_message(
                "Optimization discarded: the 3D structure changed while it was running."
            )
            return

        if mol and current and current is not mol and not is_conversion:
            # The worker had a MOL block, which holds the atoms and bonds but
            # none of the data kept on them.
            self._take_coordinates(current, mol)
            mol = current
        else:
            self.host.set_current_molecule(mol)
            self.host.is_xyz_derived = False

        # MOL blocks omit custom atom properties; restore the drawing's IDs.
        atom_properties = (
            self._worker_atom_properties.pop(worker_id, {})
            if worker_id is not None
            else self.original_atom_properties
        )
        if mol:
            for i, orig_id in atom_properties.items():
                if i < mol.GetNumAtoms():
                    mol.GetAtomWithIdx(i).SetIntProp("_original_atom_id", orig_id)

        self.create_atom_id_mapping()
        self.host.view_3d_manager.update_chiral_labels()
        self.host.view_3d_manager.draw_molecule_3d(mol)
        self.host.edit_3d_manager.refresh_3d_edit_dialogs()
        self._remove_calculating_text()
        self._refresh_ui_state()
        # Record the successful optimization method from mol property or current
        # setting, before the undo snapshot so that undo/redo carry it.
        try:
            method_key = None
            if mol and mol.HasProp("_pme_optimization_method"):
                method_key = mol.GetProp("_pme_optimization_method")
            if method_key:
                labels = self.host.init_manager.opt3d_method_labels or {}
                self.last_successful_optimization_method = labels.get(
                    method_key, method_key
                )
            else:
                self.last_successful_optimization_method = "Unoptimized"
        except (AttributeError, TypeError):
            # Safe defensive fallback catching AttributeError, TypeError
            logging.debug("Suppressed non-critical error", exc_info=True)
        self.host.edit_actions_manager.push_undo_state()
        if self.host.view_3d_manager.plotter:
            self.host.view_3d_manager.plotter.reset_camera()  # type: ignore[call-arg]

        # Update 3D interactive features (hovers, menus)
        self.host.view_3d_manager.setup_3d_hover()
        self.host.view_3d_manager.update_atom_id_menu_text()
        self.host.view_3d_manager.update_atom_id_menu_state()

        # If the selected method was a plugin optimizer, the worker only did the
        # built-in pre-optimization; run the plugin callback now on the result.
        pending = (
            self._pending_plugin_opt.pop(worker_id, None)
            if worker_id is not None
            else None
        )
        plugin_succeeded = True
        if pending:
            plugin_succeeded = self._run_plugin_optimization(*pending)

        if converted_from is not None and converted_from != self._drawing():
            self.host.update_status_message(
                "The drawing was edited during the conversion: the 3D structure "
                "shows it as it was before. Convert again to update it."
            )
        elif is_conversion and not plugin_succeeded:
            self.check_chirality_against_2d(
                after_optimization=False, report_status=False
            )
        elif plugin_succeeded:
            self.check_chirality_against_2d(after_optimization=not is_conversion)

    @staticmethod
    def _take_coordinates(target: Chem.Mol, optimized: Chem.Mol) -> None:
        """Move the atoms of *target* to where they are in *optimized*."""
        conf, new_conf = target.GetConformer(), optimized.GetConformer()
        for i in range(target.GetNumAtoms()):
            conf.SetAtomPosition(i, new_conf.GetAtomPosition(i))
        try:
            Chem.AssignStereochemistryFrom3D(target)
        except (RuntimeError, ValueError):
            logging.warning("Stereo of the optimized structure not set", exc_info=True)
        if optimized.HasProp("_pme_optimization_method"):
            target.SetProp(
                "_pme_optimization_method",
                optimized.GetProp("_pme_optimization_method"),
            )

    def close_chirality_warning(self) -> None:
        """Close the stereochemistry warning, whose atoms are of one molecule."""
        dialog = getattr(self, "_chirality_dialog", None)
        if dialog is not None:
            self._chirality_dialog = None
            with suppress_log(RuntimeError):
                dialog.close()

    def check_chirality_against_2d(
        self, after_optimization: bool = False, report_status: bool = True
    ) -> None:
        """Warn when the 3D result does not keep the stereo drawn in 2D.

        Compares wedged/hashed stereocenters (R/S) and E/Z-labelled double
        bonds with the 3D structure. Runs after a 2D->3D conversion when
        check_stereo_after_conversion is on (default), and after Optimize 3D
        only when check_stereo_after_optimization is on (default off).
        """
        # A new result replaces the warning about the previous one.
        self.close_chirality_warning()

        settings = getattr(self.host.init_manager, "settings", {}) or {}
        key, default = (
            ("check_stereo_after_optimization", False)
            if after_optimization
            else ("check_stereo_after_conversion", True)
        )
        if not settings.get(key, default):
            return
        mol = self.host.view_3d_manager.current_mol
        data = self.host.state_manager.data
        if mol is None or not data.atoms:
            return

        mismatches = find_chirality_mismatches(data, mol)
        mismatches += find_ambiguous_centers(data, mol)
        ez_mismatches = find_ez_mismatches(data, mol)
        if not mismatches and not ez_mismatches:
            return
        self._chirality_dialog = ChiralityWarningDialog(
            self.host,
            mismatches,
            len(drawn_chirality(data)),
            parent=self.host,
            ez_mismatches=ez_mismatches,
            total_double_bonds=len(drawn_ez(data)),
        )
        self._chirality_dialog.show()
        count = len(mismatches) + len(ez_mismatches)
        if report_status:
            self.host.update_status_message(
                f"Warning: {count} stereo element(s) differ from the 2D drawing "
                "or are drawn ambiguously."
            )

    def on_calculation_error(self, message: Union[str, Tuple[int, str]]) -> None:
        """Handle an error or halt signal from the background optimization worker."""
        # Accept either a string or (worker_id, message) tuple from the worker signal
        if isinstance(message, tuple) and len(message) == 2:
            worker_id, msg = message
            self._worker_atom_properties.pop(worker_id, None)
            getattr(self, "_conversion_run_ids", set()).discard(worker_id)
            self._converted_from.pop(worker_id, None)
            self._optimized_from.pop(worker_id, None)
            if worker_id not in self.active_worker_ids:
                # A stale worker must not reset the current calculation's UI.
                # If it was a halt or error from a stale worker, show with ID
                if msg == "Halt" or msg == "Halted":
                    self.host.statusBar().showMessage(  # type: ignore[union-attr]
                        f"Ignored halted worker (ID = {worker_id})"
                    )
                else:
                    self.host.statusBar().showMessage(  # type: ignore[union-attr]
                        f"Ignored stale worker error: {msg} (ID = {worker_id})"
                    )
                self._pending_plugin_opt.pop(worker_id, None)
                return  # stale worker, ignore
            self.active_worker_ids.discard(worker_id)
            self._pending_plugin_opt.pop(worker_id, None)
        else:
            msg = str(message)

        self._remove_calculating_text()
        self._restore_before_conversion()
        # Full restore like the success path, else Export stays disabled on error.
        self._refresh_ui_state()

        if msg == "Halt" or msg == "Halted":
            self.host.statusBar().showMessage("Halted")  # type: ignore[union-attr]
        else:
            self.host.statusBar().showMessage(f"Calculation Error: {msg}")  # type: ignore[union-attr]

        # Offer UFF fallback when MMFF fails
        if "MMFF" in msg.upper() and "fail" in msg.lower():
            try:
                reply = QMessageBox.question(
                    self.host if isinstance(self.host, QWidget) else None,
                    "Retry with UFF?",
                    f"{msg}\n\nWould you like to retry using UFF (RDKit) instead?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.Yes,
                )
                if reply == QMessageBox.StandardButton.Yes:
                    self.optimize_3d_structure("UFF_RDKIT")
                    return
            except (TypeError, RuntimeError):
                # Safe defensive fallback catching TypeError, RuntimeError
                logging.debug("Suppressed non-critical error", exc_info=True)

        with suppress_log(TypeError, RuntimeError):
            QMessageBox.critical(self.host, "Calculation Error", msg)

        # Restore 2D editor focus so keyboard shortcuts remain active.
        QTimer.singleShot(0, self.host.init_manager.view_2d.setFocus)

    def create_atom_id_mapping(self) -> None:
        """Map 2D atom IDs to 3D RDKit indices."""
        if not self.host.view_3d_manager.current_mol:
            return

        self.host.atom_id_to_rdkit_idx_map = {}

        # Create mapping from RDKit properties
        for i in range(self.host.view_3d_manager.current_mol.GetNumAtoms()):
            rdkit_atom = self.host.view_3d_manager.current_mol.GetAtomWithIdx(i)
            try:
                original_atom_id = rdkit_atom.GetIntProp("_original_atom_id")
                self.host.atom_id_to_rdkit_idx_map[original_atom_id] = i
            except KeyError:
                # Skip if property missing
                continue

    def check_chemistry_problems_fallback(self) -> None:
        """Mark valence-problem atoms in the 2D scene when RDKit validation is unavailable."""
        problem_atom_ids = identify_valence_problems(
            self.host.state_manager.data.atoms, self.host.state_manager.data.bonds
        )
        if problem_atom_ids:
            for aid in problem_atom_ids:
                item = self.host.init_manager.scene.atom_items.get(aid)
                if item:
                    item.has_problem = True
                    item.update()
            self.host.statusBar().showMessage(  # type: ignore[union-attr]
                f"Error: {len(problem_atom_ids)} chemistry problems found."
            )
        self.host.init_manager.view_2d.setFocus()

    def update_aromatic_rings(self) -> None:
        """Update aromatic ring visualization."""
        try:
            mol = self.host.state_manager.data.to_rdkit_mol(use_rs_labels=False)
            if not mol:
                return
            Chem.SanitizeMol(mol)
            ri = mol.GetRingInfo()
            aromatic_rings = []
            for ring in ri.AtomRings():
                if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                    aromatic_rings.append(ring)
            self.host.init_manager.scene.set_aromatic_rings(aromatic_rings)
        except (RuntimeError, AttributeError) as e:
            logging.debug(f"Aromatic ring update failed: {e}")

    def select_connected_atoms(self) -> None:
        """Select all atoms connected to the current selection."""
        selected_items = self.host.init_manager.scene.selectedItems()
        if not selected_items:
            return

        atom_ids = set()
        for item in selected_items:
            atom_id = getattr(item, "atom_id", None)
            if atom_id is not None:
                atom_ids.add(atom_id)

        if not atom_ids:
            return

        connected = set(atom_ids)
        stack = list(atom_ids)
        while stack:
            curr = stack.pop()
            for neighbor in self.host.state_manager.data.adjacency_list.get(curr, []):
                if neighbor not in connected:
                    connected.add(neighbor)
                    stack.append(neighbor)

        for aid in connected:
            item = self.host.init_manager.scene.atom_items.get(aid)
            if item:
                item.setSelected(True)

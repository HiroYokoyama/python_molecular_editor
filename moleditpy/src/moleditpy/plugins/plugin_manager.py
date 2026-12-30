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
import ast
import hashlib
import importlib.util
import json
import logging
import ntpath
import os
import shutil
import stat
import sys
import tempfile
import tokenize
import zipfile
from contextlib import contextmanager
from typing import Any, Callable, Dict, Iterator, List, Optional, Tuple

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QApplication, QMessageBox

from ..utils.constants import MOVE_DIALOG_TYPES
from .plugin_interface import PluginContext


def _error_text(error: BaseException) -> str:
    """Return the message of *error*, naming those that say little themselves."""
    return str(error) if isinstance(error, Exception) else repr(error)


class PluginManager:
    """Discovers, loads, and manages lifecycle of all installed plugins."""

    def compute_sha256(self, path: str) -> str:
        """Computes SHA-256 for a file or a directory (concatenated hashes of all files)."""
        if os.path.isfile(path):
            return self._sha256_for_file(path)
        if os.path.isdir(path):
            return self._sha256_for_directory(path)
        return "N/A"

    def _sha256_for_file(self, path: str) -> str:
        """Computes SHA-256 for a single file."""
        hasher = hashlib.sha256()
        try:
            with open(path, "rb") as f:
                for chunk in iter(lambda: f.read(8192), b""):
                    hasher.update(chunk)
            return hasher.hexdigest()
        except (AttributeError, OSError, RuntimeError, ValueError, TypeError):
            return "N/A"

    def _sha256_for_directory(self, dir_path: str) -> str:
        """Computes SHA-256 for a directory by hashing all files in sorted order."""
        hasher = hashlib.sha256()
        try:
            root = os.path.abspath(dir_path)
            for current_root, _dirs, files in os.walk(root):
                rel_root = os.path.relpath(current_root, root)
                for filename in sorted(files):
                    file_path = os.path.join(current_root, filename)
                    rel_path = os.path.normpath(os.path.join(rel_root, filename))
                    # Hash the path to ensure directory structure is captured
                    hasher.update(rel_path.encode("utf-8", errors="replace"))
                    hasher.update(b"\0")
                    with open(file_path, "rb") as f:
                        while True:
                            chunk = f.read(8192)
                            if not chunk:
                                break
                            hasher.update(chunk)
                    hasher.update(b"\0")
            return hasher.hexdigest()
        except (AttributeError, OSError, RuntimeError, ValueError, TypeError):
            return "N/A"

    def __init__(self, main_window: Any = None) -> None:
        """Initialize PluginManager with plugin search directories."""
        self.plugin_dir: str = os.path.join(
            os.path.expanduser("~"), ".moleditpy", "plugins"
        )
        self.disabled_plugins_path: str = os.path.join(
            os.path.expanduser("~"), ".moleditpy", "disabled_plugins.json"
        )
        self.disabled_plugins: set[str] = self._read_disabled_plugins()
        self.plugins: List[Dict[str, Any]] = []  # List of dicts
        self.main_window: Any = main_window
        # Destination of the most recent successful install_plugin call.
        self.last_installed_path: Optional[str] = None
        # Files that call brought in and discovery will load as plugins.
        self.last_installed_entries: List[str] = []

        # Registries for actions
        self.menu_actions: List[Dict[str, Any]] = []
        self.toolbar_actions: List[Dict[str, Any]] = []
        self.drop_handlers: List[Dict[str, Any]] = []

        # Extended Registries
        self.export_actions: List[Dict[str, Any]] = []
        self.optimization_methods: Dict[str, Dict[str, Any]] = {}
        self.file_openers: Dict[str, List[Dict[str, Any]]] = {}
        self.analysis_tools: List[Dict[str, Any]] = []
        self.save_handlers: Dict[str, Callable[..., Any]] = {}
        self.load_handlers: Dict[str, Callable[..., Any]] = {}
        self.custom_3d_styles: Dict[str, Dict[str, Any]] = {}
        self.document_reset_handlers: List[Dict[str, Any]] = []
        self.after_draw_handlers: List[Dict[str, Any]] = []
        self.atom_drag_handlers: List[Dict[str, Any]] = []
        self.plugin_windows: Dict[
            str, Dict[str, Any]
        ] = {}  # Map of plugin_name -> {window_id -> window}
        # Closed windows of plugin versions that a reload replaced
        self._retired_windows: List[Any] = []

    def get_main_window(self) -> Any:
        """Return the current main window reference."""
        return self.main_window

    def set_main_window(self, mw: Any) -> None:
        """Set the main window reference."""
        self.main_window = mw

    def ensure_plugin_dir(self) -> None:
        """Creates the plugin directory if it doesn't exist."""
        if not os.path.exists(self.plugin_dir):
            try:
                os.makedirs(self.plugin_dir)
            except OSError as e:
                logging.warning(f"Error creating plugin directory: {e}")

    def _read_disabled_plugins(self) -> set[str]:
        """Read disabled plugin paths without making a malformed file fatal."""
        try:
            with open(self.disabled_plugins_path, "r", encoding="utf-8") as file:
                data = json.load(file)
            if isinstance(data, list):
                values = data
            elif isinstance(data, dict) and isinstance(
                data.get("disabled_plugins"), list
            ):
                values = data["disabled_plugins"]
            else:
                values = []
            return {str(value).replace("\\", "/") for value in values if value}
        except (OSError, TypeError, ValueError, json.JSONDecodeError):
            return set()

    def save_disabled_plugins(self, disabled_paths: set[str]) -> None:
        """Persist disabled plugin paths for the next application launch."""
        normalized = sorted(path.replace("\\", "/") for path in disabled_paths if path)
        try:
            os.makedirs(os.path.dirname(self.disabled_plugins_path), exist_ok=True)
            with open(self.disabled_plugins_path, "w", encoding="utf-8") as file:
                json.dump(normalized, file, indent=2, ensure_ascii=False)
            self.disabled_plugins = set(normalized)
        except (OSError, TypeError, ValueError):
            logging.warning("Unable to save disabled plugin list", exc_info=True)

    def plugin_path_key(self, filepath: str) -> str:
        """Return the stable, portable key used in the disabled-plugin file."""
        return os.path.relpath(filepath, self.plugin_dir).replace("\\", "/")

    def is_plugin_disabled(self, filepath: str) -> bool:
        """Return whether *filepath* is disabled in the current settings."""
        return self.plugin_path_key(filepath) in self.disabled_plugins

    def open_plugin_folder(self) -> None:
        """Opens the plugin directory in the OS file explorer."""
        self.ensure_plugin_dir()
        QDesktopServices.openUrl(QUrl.fromLocalFile(self.plugin_dir))

    @staticmethod
    def _safe_install_path(root: str, name: str) -> str:
        """Resolve a portable relative path strictly within an install directory."""
        normalized = name.replace("\\", "/").rstrip("/")
        parts = normalized.split("/")
        reserved = {"CON", "PRN", "AUX", "NUL"} | {
            f"{prefix}{number}" for prefix in ("COM", "LPT") for number in range(1, 10)
        }
        if (
            not normalized
            or normalized.startswith("/")
            or ntpath.splitdrive(normalized)[0]
            or any(
                part in ("", ".", "..")
                or part.endswith((".", " "))
                or any(char in part for char in '<>:"|?*\0')
                or part.split(".")[0].upper() in reserved
                for part in parts
            )
        ):
            raise ValueError(f"Unsafe plugin path: {name!r}")
        destination = os.path.abspath(os.path.join(root, *parts))
        resolved_root = os.path.normcase(os.path.realpath(root))
        resolved_destination = os.path.normcase(os.path.realpath(destination))
        if (
            resolved_destination == resolved_root
            or os.path.commonpath([resolved_root, resolved_destination])
            != resolved_root
        ):
            raise ValueError(f"Plugin path escapes install directory: {name!r}")
        return destination

    @staticmethod
    def _entry_points(folder: str) -> List[str]:
        """Return the plugin files below *folder*, by the rules of discovery."""
        entries = []
        for root, dirs, files in os.walk(folder):
            dirs[:] = sorted(d for d in dirs if not d.startswith(("__", ".")))
            if "__init__.py" in files:
                dirs[:] = []
                entries.append(os.path.join(root, "__init__.py"))
                continue
            entries.extend(
                os.path.join(root, name)
                for name in sorted(files)
                if name.endswith(".py") and not name.startswith("__")
            )
        return entries

    @contextmanager
    def _staging_path(self) -> Iterator[str]:
        """Give a path to build the new files at, before anything is replaced."""
        # Hidden, so discovery skips it, and on the drive of the plugins
        staging_dir = tempfile.mkdtemp(prefix=".install-", dir=self.plugin_dir)
        try:
            yield os.path.join(staging_dir, "new")
        finally:
            shutil.rmtree(staging_dir, ignore_errors=True)

    def _exchange(self, new_path: str, dest_path: str) -> None:
        """Move *new_path* to *dest_path*; on failure what was there stays."""
        backup_dir = tempfile.mkdtemp(prefix=".old-", dir=self.plugin_dir)
        old_path = os.path.join(backup_dir, "old")
        try:
            if os.path.lexists(dest_path):
                os.replace(dest_path, old_path)
            os.replace(new_path, dest_path)
        except OSError:
            if os.path.lexists(old_path):
                # If this fails too, the old plugin is left in backup_dir
                os.replace(old_path, dest_path)
            os.rmdir(backup_dir)
            raise
        shutil.rmtree(backup_dir, ignore_errors=True)

    def _check_category_conflicts(self, new_path: str, dest_path: str) -> None:
        """Raise if a package in *new_path* would hide plugins in a category."""
        for root, dirs, files in os.walk(new_path):
            target = os.path.normpath(
                os.path.join(dest_path, os.path.relpath(root, new_path))
            )
            if (
                not os.path.isdir(target)
                or os.path.islink(target)
                or os.path.exists(os.path.join(target, "__init__.py"))
            ):
                dirs[:] = []  # New, or replaced as a whole
            elif "__init__.py" in files and self._entry_points(target):
                raise ValueError(
                    f"The folder '{os.path.basename(target)}' already holds "
                    "other plugins. Remove them or rename the new package first."
                )

    def _put_in_place(self, new_path: str, dest_path: str) -> None:
        """Install the complete copy *new_path* as *dest_path*.

        A package replaces the old one but keeps its ``settings.json``. A
        category folder is merged, so that the other plugins in it stay.
        """
        both_folders = (
            os.path.isdir(new_path)
            and os.path.isdir(dest_path)
            and not os.path.islink(dest_path)
        )
        if both_folders and not os.path.exists(os.path.join(dest_path, "__init__.py")):
            for name in sorted(os.listdir(new_path)):
                target = os.path.join(dest_path, name)
                if name != "settings.json" or not os.path.exists(target):
                    self._put_in_place(os.path.join(new_path, name), target)
            return

        old_settings = os.path.join(dest_path, "settings.json")
        if both_folders and os.path.isfile(old_settings):
            shutil.copy2(old_settings, os.path.join(new_path, "settings.json"))
        self._exchange(new_path, dest_path)

    def _install_staged(self, new_path: str, dest_path: str) -> None:
        """Put the staged copy in place and note the plugins it holds."""
        if os.path.isdir(new_path):
            entries = [
                os.path.join(dest_path, os.path.relpath(entry, new_path))
                for entry in self._entry_points(new_path)
            ]
        else:
            entries = [dest_path]
        # Checked for all of it first, so that a refused install changes nothing
        self._check_category_conflicts(new_path, dest_path)
        self._put_in_place(new_path, dest_path)
        self.last_installed_entries = entries

    def _install_zip(self, file_path: str, filename: str) -> Tuple[str, str]:
        """Validate every archive member before removing or writing plugin files.

        Returns the install message and the destination folder.
        """
        with zipfile.ZipFile(file_path, "r") as archive:
            members = []
            for member in archive.infolist():
                self._safe_install_path(self.plugin_dir, member.orig_filename)
                if stat.S_ISLNK(member.external_attr >> 16):
                    raise ValueError(
                        "Plugin ZIP archives cannot contain symbolic links"
                    )
                members.append((member, member.filename.replace("\\", "/")))
            if not members:
                raise ValueError("Plugin ZIP archive is empty")

            roots = {name.split("/")[0] for _, name in members}
            nested = (
                len(roots) == 1
                and any("/" in name for _, name in members)
                and next(iter(roots)) != "__init__.py"
            )
            folder = next(iter(roots)) if nested else os.path.splitext(filename)[0]
            destination = self._safe_install_path(self.plugin_dir, folder)
            relative_members = [
                (member, name.partition("/")[2] if nested else name)
                for member, name in members
            ]
            # Validate against the package boundary as well as the plugin root.
            for _, name in relative_members:
                if name:
                    self._safe_install_path(destination, name)

            # Unpacked aside first: a damaged archive must not cost the old plugin
            with self._staging_path() as staged:
                os.makedirs(staged)
                for member, name in relative_members:
                    if not name:
                        continue
                    target = self._safe_install_path(staged, name)
                    if name.endswith("/"):
                        os.makedirs(target, exist_ok=True)
                    else:
                        os.makedirs(os.path.dirname(target), exist_ok=True)
                        with archive.open(member) as source:
                            with open(target, "wb") as output:
                                shutil.copyfileobj(source, output)
                self._install_staged(staged, destination)
            kind = "ZIP" if nested else "Flat ZIP"
            return f"Installed package {folder} (from {kind})", destination

    def install_plugin(
        self, file_path: str, reload_plugins: bool = True
    ) -> Tuple[bool, str]:
        """Copies a plugin file to the plugin directory. Supports .py and .zip.

        With ``reload_plugins=False`` the copy is made without running
        discovery or rebuilding the menus, for callers that reload
        once later (the Plugin Manager dialog reloads on close).
        """
        self.ensure_plugin_dir()
        self.last_installed_path = None
        self.last_installed_entries = []
        try:
            # Handle trailing slash and normalize path
            file_path = os.path.normpath(file_path)
            if os.path.basename(file_path) == "__init__.py":
                # The package is its folder, not this one file
                file_path = os.path.dirname(os.path.abspath(file_path))
            filename = os.path.basename(file_path)
            dest_path: Optional[str] = None

            if os.path.isdir(file_path):
                # Copy entire directory
                dest_path = self._safe_install_path(self.plugin_dir, filename)
                source = os.path.normcase(os.path.realpath(file_path))
                destination = os.path.normcase(os.path.realpath(dest_path))
                if source == destination:
                    raise ValueError(
                        "Source and installed package are the same directory"
                    )
                if (
                    os.path.splitdrive(source)[0] == os.path.splitdrive(destination)[0]
                    and os.path.commonpath([source, destination]) == source
                ):
                    raise ValueError(
                        "Cannot install a package inside its source directory"
                    )
                # Copy directory, ignoring cache files
                with self._staging_path() as staged:
                    shutil.copytree(
                        file_path,
                        staged,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".git"),
                    )
                    self._install_staged(staged, dest_path)
                msg = f"Installed package {filename}"
            elif filename.lower().endswith(".zip"):
                msg, dest_path = self._install_zip(file_path, filename)
            else:
                # Standard file copy
                dest_path = self._safe_install_path(self.plugin_dir, filename)
                with self._staging_path() as staged:
                    shutil.copy2(file_path, staged)
                    self._install_staged(staged, dest_path)
                msg = f"Installed {filename}"
            self.last_installed_path = dest_path

            # Reload plugins after install and rebuild UI immediately
            if reload_plugins and self.main_window:
                self.discover_plugins(self.main_window)
                self.rebuild_plugin_menus()
            return True, msg
        except (
            AttributeError,
            RuntimeError,
            ValueError,
            OSError,
            ImportError,
            SyntaxError,
            zipfile.BadZipFile,
        ) as e:
            logging.warning("Plugin installation failed: %s", e, exc_info=True)
            return False, str(e)

    def discover_plugins(self, parent: Any = None) -> List[Dict[str, Any]]:
        """
        Hybrid discovery:
        - Folders with '__init__.py' -> Treated as single package plugin.
        - Folders without '__init__.py' -> Treated as category folders (scan for .py inside).
        """
        if parent:
            self.main_window = parent

        self.ensure_plugin_dir()
        self.disabled_plugins = self._read_disabled_plugins()
        # The new modules start empty: carry the data of the open project over
        state_manager = getattr(self.main_window, "state_manager", None)
        plugin_data = state_manager.collect_plugin_data() if state_manager else {}
        self._drop_hidden_windows()
        self.plugins = []
        # Clear registries
        self.menu_actions = []
        self.toolbar_actions = []
        self.drop_handlers = []
        self.export_actions = []
        self.optimization_methods = {}
        self.file_openers = {}
        self.analysis_tools = []
        self.save_handlers = {}
        self.load_handlers = {}
        self.custom_3d_styles = {}
        self.document_reset_handlers = []
        self.after_draw_handlers = []
        self.atom_drag_handlers = []

        # A missing plugin directory yields nothing here
        for root, dirs, files in os.walk(self.plugin_dir):
            # Exclude hidden and dunder directories (e.g. .git, __pycache__)
            dirs[:] = sorted(
                d for d in dirs if not d.startswith("__") and not d.startswith(".")
            )

            # [Check] Is current dir a package (plugin body)?
            # A stray __init__.py in the plugin directory itself is not one.
            if "__init__.py" in files and root != self.plugin_dir:
                # === Case 1: Package Plugin (Folder is the plugin) ===

                # Stop recursion into this folder
                dirs[:] = []

                entry_point = os.path.join(root, "__init__.py")
                # Category is relative path to parent folder
                rel_path = os.path.relpath(os.path.dirname(root), self.plugin_dir)
                category = rel_path if rel_path != "." else ""

                # Module name is the folder name
                module_name = os.path.basename(root)

                if self.is_plugin_disabled(entry_point):
                    self._register_disabled_plugin(entry_point, module_name, category)
                else:
                    self._load_single_plugin(entry_point, module_name, category)

            else:
                # === Case 2: Category Folder (Load individual .py files) ===

                # Category is relative path to current folder
                rel_path = os.path.relpath(root, self.plugin_dir)
                category = rel_path if rel_path != "." else ""

                for filename in sorted(files):
                    if filename.endswith(".py") and not filename.startswith("__"):
                        entry_point = os.path.join(root, filename)
                        module_name = os.path.splitext(filename)[0]

                        if self.is_plugin_disabled(entry_point):
                            self._register_disabled_plugin(
                                entry_point, module_name, category
                            )
                        else:
                            self._load_single_plugin(entry_point, module_name, category)

        if state_manager:
            state_manager.restore_plugin_data(plugin_data)
        return self.plugins

    def _drop_hidden_windows(self) -> None:
        """Unregister closed plugin windows, which would go on running the old code."""
        for windows in self.plugin_windows.values():
            for window_id, window in list(windows.items()):
                try:
                    if window.isVisible():
                        continue
                    # Kept alive: a thread of the window may still be running
                    self._retired_windows.append(window)
                except (AttributeError, RuntimeError):
                    logging.debug("Plugin window %s is gone", window_id, exc_info=True)
                del windows[window_id]

    def _register_disabled_plugin(
        self, filepath: str, module_name: str, category: str
    ) -> None:
        """Add a disabled plugin without importing or initializing its code."""
        # Same fallback as _load_single_plugin's getattr(..., module_name).
        info = self.get_plugin_info_safe(filepath, fallback_name=module_name)
        self.plugins.append(
            {
                "name": info["name"],
                "version": info.get("version", "Unknown"),
                "author": info.get("author", "Unknown"),
                "description": info.get("description", ""),
                "module": None,
                "category": category or info.get("category", ""),
                "status": "Disabled",
                "filepath": filepath,
                "has_run": False,
                "disabled": True,
            }
        )

    def _load_single_plugin(
        self, filepath: str, module_name: str, category: str
    ) -> None:
        """Common loading logic for both single-file and package plugins."""
        try:
            self._check_qt_binding_compatibility(filepath)
            # Ensure unique module name by including category path
            # e.g. Analysis.Docking
            unique_module_name = (
                f"{category.replace(os.sep, '.')}.{module_name}"
                if category
                else module_name
            )
            unique_module_name = unique_module_name.strip(".")

            is_package = os.path.basename(filepath) == "__init__.py"
            pkg_dir = os.path.dirname(filepath) if is_package else None

            # For package plugins, register stub parent packages so that
            # relative imports (e.g. "from . import parser") resolve correctly.
            if is_package and "." in unique_module_name:
                parts = unique_module_name.split(".")
                for i in range(1, len(parts)):
                    parent_name = ".".join(parts[:i])
                    if parent_name not in sys.modules:
                        import types as _types

                        stub = _types.ModuleType(parent_name)
                        stub.__path__ = []
                        stub.__package__ = parent_name
                        sys.modules[parent_name] = stub

            # Purge stale cache so package submodules reload from disk on re-exec
            for _cached_key in list(sys.modules.keys()):
                if _cached_key == unique_module_name or _cached_key.startswith(
                    unique_module_name + "."
                ):
                    del sys.modules[_cached_key]

            spec = importlib.util.spec_from_file_location(
                unique_module_name,
                filepath,
                submodule_search_locations=([pkg_dir] if is_package else None),  # type: ignore[list-item]
            )
            if spec and spec.loader:
                module = importlib.util.module_from_spec(spec)
                sys.modules[spec.name] = module

                # Inject category info
                module.PLUGIN_CATEGORY = category  # type: ignore[attr-defined]

                spec.loader.exec_module(module)

                # --- Metadata Extraction ---
                # Metadata
                # Priority: PLUGIN_XXX > __xxx__ > Fallback
                plugin_name = getattr(module, "PLUGIN_NAME", module_name)
                plugin_version = getattr(
                    module, "PLUGIN_VERSION", getattr(module, "__version__", "Unknown")
                )
                plugin_author = getattr(
                    module, "PLUGIN_AUTHOR", getattr(module, "__author__", "Unknown")
                )
                plugin_desc = getattr(
                    module, "PLUGIN_DESCRIPTION", getattr(module, "__doc__", "")
                )
                # The folder the user filed the plugin under wins: that
                # placement is a deliberate, user-controlled ordering. A
                # plugin's own PLUGIN_CATEGORY only applies when the file sits
                # at the plugins root, where there is no folder to honour.
                plugin_category = category or str(
                    getattr(module, "PLUGIN_CATEGORY", "") or ""
                )

                # Additional cleanup for docstring (strip whitespace)
                if plugin_desc is None:
                    plugin_desc = ""
                plugin_desc = str(plugin_desc).strip()

                # Handle version tuple
                if isinstance(plugin_version, tuple):
                    plugin_version = ".".join(map(str, plugin_version))

                # Interface compliance
                has_run = hasattr(module, "run") and callable(module.run)
                has_autorun = hasattr(module, "autorun") and callable(module.autorun)
                has_init = hasattr(module, "initialize") and callable(module.initialize)

                status = "Loaded"

                # Execute initialization
                if has_init:
                    context = PluginContext(self, plugin_name)
                    # Pass category to context if needed, currently not storing it in context directly but could be useful
                    try:
                        module.initialize(context)
                    except KeyboardInterrupt:
                        raise
                    except BaseException as e:
                        # plugins have full app access; catch everything, sys.exit() too, to isolate faults
                        status = f"Error (Init): {_error_text(e)}"
                        logging.warning(
                            "Plugin %s initialize error", plugin_name, exc_info=True
                        )
                elif has_autorun:
                    try:
                        if self.main_window:
                            module.autorun(self.main_window)
                        else:
                            status = "Skipped (No MW)"
                    except KeyboardInterrupt:
                        raise
                    except BaseException as e:
                        # plugins have full app access; catch everything, sys.exit() too, to isolate faults
                        status = f"Error (Autorun): {_error_text(e)}"
                        logging.warning(
                            "Plugin %s autorun error", plugin_name, exc_info=True
                        )
                elif not has_run:
                    status = "No Entry Point"

                self.plugins.append(
                    {
                        "name": plugin_name,
                        "version": plugin_version,
                        "author": plugin_author,
                        "description": plugin_desc,
                        "module": module,
                        "category": plugin_category,  # Store category
                        "status": status,
                        "filepath": filepath,
                        "has_run": has_run,
                    }
                )

        except KeyboardInterrupt:
            raise
        except BaseException as e:
            # plugins have full app access; isolate any load failure, sys.exit() and pytest's Skipped too, to prevent crashing discovery
            logging.warning(
                "Failed to load plugin %s: %s", module_name, e, exc_info=True
            )
            self._register_failed_plugin(filepath, module_name, category, e)

    def _check_qt_binding_compatibility(self, filepath: str) -> None:
        """Reject legacy Qt imports before plugin code can load another binding."""
        if not os.path.isfile(filepath):
            return
        paths = [filepath]
        if os.path.basename(filepath) == "__init__.py":
            paths = [
                os.path.join(directory, name)
                for directory, _, names in os.walk(os.path.dirname(filepath))
                for name in names
                if name.endswith(".py")
            ]
        unsupported = {"PyQt6", "PyQt5", "PySide2"}
        for path in paths:
            with tokenize.open(path) as source:
                tree = ast.parse(source.read(), filename=path)
            imports: List[str] = []
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    imports.extend(alias.name for alias in node.names)
                elif isinstance(node, ast.ImportFrom) and node.module:
                    imports.append(node.module)
                elif isinstance(node, ast.Call) and node.args:
                    function = node.func
                    dynamic_import = (
                        isinstance(function, ast.Name) and function.id == "__import__"
                    ) or (
                        isinstance(function, ast.Attribute)
                        and function.attr == "import_module"
                    )
                    if dynamic_import and isinstance(node.args[0], ast.Constant):
                        imports.append(str(node.args[0].value))
            legacy = next(
                (name for name in imports if name.split(".")[0] in unsupported), None
            )
            if legacy:
                raise ImportError(
                    f"Plugin requires migration to PySide6: unsupported Qt binding {legacy} in {os.path.basename(path)}. "
                    "Install a MoleditPy 5 compatible plugin version."
                )

    def _register_failed_plugin(
        self, filepath: str, module_name: str, category: str, error: BaseException
    ) -> None:
        """List a plugin whose import failed, so the Plugin Manager shows why.

        The half-executed module is dropped from ``sys.modules``; the entry
        carries no module, like a disabled plugin, so no menu is built for it.
        """
        for key in [k for k in sys.modules if k.endswith(module_name)]:
            if getattr(sys.modules[key], "__file__", None) == filepath:
                del sys.modules[key]
        info = self.get_plugin_info_safe(filepath, fallback_name=module_name)
        self.plugins.append(
            {
                "name": info["name"],
                "version": info.get("version", "Unknown"),
                "author": info.get("author", "Unknown"),
                "description": info.get("description", ""),
                "module": None,
                "category": category or info.get("category", ""),
                "status": f"Error (Load): {_error_text(error)}",
                "filepath": filepath,
                "has_run": False,
            }
        )

    def run_plugin(self, module: Any, main_window: Any) -> None:
        """Executes the plugin's run method (Legacy manual trigger)."""
        try:
            module.run(main_window)
        except (Exception, SystemExit) as e:
            # plugins have full app access; catch everything so the error dialog can show the cause
            QMessageBox.critical(
                main_window,
                "Plugin Error",
                f"Error running plugin '{getattr(module, 'PLUGIN_NAME', 'Unknown')}':\n{_error_text(e)}",
            )

    def rebuild_plugin_menus(self) -> None:
        """Rebuild all plugin menus and toolbars."""
        if self.main_window and hasattr(self.main_window, "plugin_menu_manager"):
            self.main_window.plugin_menu_manager.rebuild_plugin_menus()

    # --- Registration Callbacks ---
    def register_menu_action(
        self,
        plugin_name: str,
        path: str,
        callback: Callable[..., Any],
        text: str,
        icon: str,
        shortcut: str,
        pin: Optional[str] = None,
    ) -> None:
        """Register a plugin menu action with its path, callback, and display metadata.

        ``pin`` is optional so a V3-era caller reaching this method directly
        keeps working.
        """
        self.menu_actions.append(
            {
                "plugin": plugin_name,
                "path": path,
                "callback": callback,
                "text": text,
                "icon": icon,
                "shortcut": shortcut,
                "pin": pin,
            }
        )

    def register_toolbar_action(
        self,
        plugin_name: str,
        callback: Callable[..., Any],
        text: str,
        icon: str,
        tooltip: str,
    ) -> None:
        """Register a plugin toolbar button with its callback and display metadata."""
        self.toolbar_actions.append(
            {
                "plugin": plugin_name,
                "callback": callback,
                "text": text,
                "icon": icon,
                "tooltip": tooltip,
            }
        )

    def register_drop_handler(
        self, plugin_name: str, callback: Callable[..., Any], priority: int
    ) -> None:
        """Register a drag-and-drop handler with a given priority."""
        self.drop_handlers.append(
            {"priority": priority, "plugin": plugin_name, "callback": callback}
        )
        # Sort by priority desc
        self.drop_handlers.sort(key=lambda x: x["priority"], reverse=True)

    def register_export_action(
        self, plugin_name: str, label: str, callback: Callable[..., Any]
    ) -> None:
        """Register a plugin export action with its label and callback."""
        self.export_actions.append(
            {"plugin": plugin_name, "label": label, "callback": callback}
        )

    def register_optimization_method(
        self, plugin_name: str, method_name: str, callback: Callable[..., Any]
    ) -> None:
        """Register a named 3D optimization method provided by a plugin."""
        method_key = method_name.upper()
        self.optimization_methods[method_key] = {
            "plugin": plugin_name,
            "callback": callback,
            "label": method_name,
        }
        if hasattr(self.main_window, "init_manager") and hasattr(
            self.main_window.init_manager, "add_optimization_method"
        ):
            self.main_window.init_manager.add_optimization_method(
                method_name, method_key
            )

    def register_file_opener(
        self,
        plugin_name: str,
        extension: str,
        callback: Callable[..., Any],
        priority: int = 0,
    ) -> None:
        """Register a file-type handler for the given extension."""
        # Normalize extension to lowercase
        ext = extension.lower()
        if not ext.startswith("."):
            ext = "." + ext

        if ext not in self.file_openers:
            self.file_openers[ext] = []

        self.file_openers[ext].append(
            {"plugin": plugin_name, "callback": callback, "priority": priority}
        )

        # Sort by priority descending
        self.file_openers[ext].sort(key=lambda x: x["priority"], reverse=True)

    # Analysis Tools registration
    def register_analysis_tool(
        self, plugin_name: str, label: str, callback: Callable[..., Any]
    ) -> None:
        """Register a plugin analysis tool with its label and callback."""
        self.analysis_tools.append(
            {"plugin": plugin_name, "label": label, "callback": callback}
        )

    # State Persistence registration
    def register_save_handler(
        self, plugin_name: str, callback: Callable[..., Any]
    ) -> None:
        """Register a plugin session-save callback."""
        self.save_handlers[plugin_name] = callback

    def register_load_handler(
        self, plugin_name: str, callback: Callable[..., Any]
    ) -> None:
        """Register a plugin session-load callback."""
        self.load_handlers[plugin_name] = callback

    def register_3d_style(
        self, plugin_name: str, style_name: str, callback: Callable[..., Any]
    ) -> None:
        """Register a named custom 3D rendering style."""
        self.custom_3d_styles[style_name] = {
            "plugin": plugin_name,
            "callback": callback,
        }

    def register_document_reset_handler(
        self, plugin_name: str, callback: Callable[..., Any]
    ) -> None:
        """Register callback to be invoked when a new document is created."""
        self.document_reset_handlers.append(
            {"plugin": plugin_name, "callback": callback}
        )

    def register_after_draw_handler(
        self, plugin_name: str, callback: Callable[..., Any]
    ) -> None:
        """Register a handler called after the 3D molecule was drawn."""
        self.after_draw_handlers.append({"plugin": plugin_name, "callback": callback})

    def register_atom_drag_handler(
        self, plugin_name: str, callback: Callable[..., Any]
    ) -> None:
        """Register a handler called during 3D atom/group dragging."""
        self.atom_drag_handlers.append({"plugin": plugin_name, "callback": callback})

    # --- New API Implementation ---
    def show_status_message(self, message: str, timeout: int = 3000) -> None:
        """Display a message in the MainWindow status bar."""
        if self.main_window and hasattr(self.main_window, "statusBar"):
            status_bar = self.main_window.statusBar()
            if status_bar:
                status_bar.showMessage(message, timeout)

    def push_undo_checkpoint(self) -> None:
        """Triggers an undo checkpoint in the application state."""
        if self.main_window and hasattr(self.main_window, "state_manager"):
            self.main_window.state_manager.push_undo_state()

    def refresh_3d_view(self) -> None:
        """Force a re-render of the 3D scene."""
        if (
            self.main_window
            and hasattr(self.main_window, "plotter")
            and self.main_window.plotter
        ):
            self.main_window.plotter.render()

    def reset_3d_camera(self) -> None:
        """Reset the 3D camera to fit the current molecule."""
        if (
            self.main_window
            and hasattr(self.main_window, "plotter")
            and self.main_window.plotter
        ):
            self.main_window.plotter.reset_camera()
            self.main_window.plotter.render()

    def get_selected_atom_indices(self) -> List[int]:
        """Retrieve RDKit atom indices currently selected in the 2D scene."""
        selected_indices = []
        if not self.main_window:
            return []

        # Check 2D selection
        try:
            # We need to access the scene items.
            # In MoleditPy, atoms in the scene are AtomItem objects which have an 'atom_id'.
            # These atom_ids map to entries in state_manager.data.atoms.
            # RDKit molecule atoms have an '_original_atom_id' property.

            scene = getattr(self.main_window, "scene", None)
            if scene:
                selected_items = scene.selectedItems()
                selected_atom_ids = set()
                for item in selected_items:
                    # Relying on duck-typing for AtomItem
                    if hasattr(item, "atom_id"):
                        selected_atom_ids.add(item.atom_id)

                # Now map these editor IDs to RDKit indices
                v3d = getattr(self.main_window, "view_3d_manager", None)
                mol = v3d.current_mol if v3d else None
                if mol and selected_atom_ids:
                    for i in range(mol.GetNumAtoms()):
                        atom = mol.GetAtomWithIdx(i)
                        if atom.HasProp("_original_atom_id"):
                            try:
                                orig_id = atom.GetIntProp("_original_atom_id")
                                if orig_id in selected_atom_ids:
                                    selected_indices.append(i)
                            except (RuntimeError, ValueError, TypeError):
                                continue
        except (RuntimeError, AttributeError) as e:
            logging.warning(f"Error retrieving selected atom indices: {e}")

        return selected_indices

    def register_window(self, plugin_name: str, window_id: str, window: Any) -> None:
        """Register a plugin window to keep it alive and manageable."""
        if plugin_name not in self.plugin_windows:
            self.plugin_windows[plugin_name] = {}
        self.plugin_windows[plugin_name][window_id] = window

    def get_window(self, plugin_name: str, window_id: str) -> Optional[Any]:
        """Retrieve a registered plugin window."""
        return self.plugin_windows.get(plugin_name, {}).get(window_id)

    def invoke_document_reset_handlers(self, skip_plugin: Optional[str] = None) -> None:
        """Call the registered document reset handlers, except *skip_plugin*'s."""
        for handler in self.document_reset_handlers:
            if skip_plugin is not None and handler["plugin"] == skip_plugin:
                continue
            try:
                handler["callback"]()
            except (Exception, SystemExit) as e:
                # plugins have full app access; catch everything to prevent data loss on document reset
                logging.warning(
                    "Error in document reset handler for %s: %s",
                    handler["plugin"],
                    e,
                    exc_info=True,
                )

    def invoke_after_draw_handlers(self, mol: Optional[Any]) -> None:
        """Call all registered after-draw handlers."""
        for handler in self.after_draw_handlers:
            try:
                handler["callback"](mol)
            except (Exception, SystemExit) as e:
                # plugins have full app access; catch everything to keep the 3D view functional
                logging.warning(
                    "Error in after-draw handler for %s: %s",
                    handler["plugin"],
                    e,
                    exc_info=True,
                )

    def invoke_atom_drag_handlers(
        self,
        event_type: str,
        atom_indices: List[int],
        positions: Dict[int, Tuple[float, ...]],
    ) -> None:
        """Call all registered atom drag handlers."""
        for handler in self.atom_drag_handlers:
            try:
                handler["callback"](event_type, atom_indices, positions)
            except (Exception, SystemExit) as e:
                # plugins have full app access; catch everything to keep the drag alive
                logging.warning(
                    "Error in atom drag handler for %s: %s",
                    handler["plugin"],
                    e,
                    exc_info=True,
                )

    def is_dragging_atom(self) -> bool:
        """Return True if an atom or group is currently being dragged in 3D."""
        mw = self.main_window
        if mw is None:
            return False
        if getattr(mw, "dragged_atom_info", None) is not None:
            return True
        return self._is_dragging_group()

    @staticmethod
    def _is_dragging_group() -> bool:
        """Return True while a Move Group / Move Selected Atoms gesture is active."""
        try:
            for widget in QApplication.topLevelWidgets():
                if type(widget).__name__ not in MOVE_DIALOG_TYPES:
                    continue
                if getattr(widget, "is_dragging_group_vtk", False) or getattr(
                    widget, "is_rotating_group_vtk", False
                ):
                    return True
        except (AttributeError, RuntimeError, TypeError):
            logging.debug("Suppressed non-critical error", exc_info=True)
        return False

    def get_plugin_info_safe(
        self, file_path: str, fallback_name: Optional[str] = None
    ) -> Dict[str, str]:
        """Extract plugin metadata by AST parsing; ``fallback_name`` stands in
        for a missing PLUGIN_NAME, defaulting to the file's basename."""
        info = {
            "name": fallback_name or os.path.basename(file_path),
            "version": "Unknown",
            "author": "Unknown",
            "description": "",
        }
        try:
            # Bytes: the parser honours a byte order mark or coding line
            with open(file_path, "rb") as f:
                tree = ast.parse(f.read())

            for node in tree.body:
                targets = []
                if isinstance(node, ast.Assign):
                    targets = node.targets
                elif isinstance(node, ast.AnnAssign):
                    targets = [node.target]

                for target in targets:
                    if isinstance(target, ast.Name):
                        # Helper to extract value
                        val = None
                        if node.value:  # type: ignore[attr-defined]  # AnnAssign might presumably not have value? (though usually does for module globals)
                            if isinstance(node.value, ast.Constant):  # type: ignore[attr-defined]  # Py3.8+
                                val = node.value.value  # type: ignore[attr-defined]
                            elif isinstance(node.value, ast.Tuple):  # type: ignore[attr-defined]
                                # Handle version tuples e.g. (1, 0, 0)
                                try:
                                    # Extract simple constants from tuple
                                    elts = []
                                    for elt in node.value.elts:  # type: ignore[attr-defined]
                                        if isinstance(elt, ast.Constant):
                                            elts.append(elt.value)
                                    val = ".".join(map(str, elts))
                                except (
                                    AttributeError,
                                    RuntimeError,
                                    ValueError,
                                    TypeError,
                                ):  # [AST PARSE] Complex/unexpected AST node shapes during metadata extraction; skip gracefully.
                                    logging.debug(
                                        "Suppressed non-critical error", exc_info=True
                                    )

                        if val is not None:
                            if target.id == "PLUGIN_NAME":
                                info["name"] = str(val)
                            elif target.id == "PLUGIN_VERSION":
                                info["version"] = str(val)
                            elif target.id == "PLUGIN_AUTHOR":
                                info["author"] = str(val)
                            elif target.id == "PLUGIN_DESCRIPTION":
                                info["description"] = str(val)
                            elif target.id == "PLUGIN_CATEGORY":
                                info["category"] = str(val)
                            elif (
                                target.id == "__version__"
                                and info["version"] == "Unknown"
                            ):
                                info["version"] = str(val)
                            elif (
                                target.id == "__author__"
                                and info["author"] == "Unknown"
                            ):
                                info["author"] = str(val)

                # Docstring extraction
                if isinstance(node, ast.Expr):
                    val = None
                    if isinstance(node.value, ast.Constant) and isinstance(
                        node.value.value, str
                    ):
                        val = node.value.value
                    elif hasattr(ast, "Str") and isinstance(
                        node.value, getattr(ast, "Str", type(None))
                    ):
                        val = node.value.s  # type: ignore[attr-defined]

                    if val and not info["description"]:
                        info["description"] = val.strip().split("\n")[0]

        except (
            AttributeError,
            RuntimeError,
            ValueError,
            OSError,
            ImportError,
            SyntaxError,
        ) as e:
            # Metadata extraction is best-effort and should not block the app.
            logging.debug(f"Error parsing plugin info for {file_path}: {e}")
        return info

# Plugin System Internals

This document explains the internal architecture of the MoleditPy plugin system. For a guide on *how to write* plugins, please refer to the [Plugin Development Manual (V5)](PLUGIN_DEVELOPMENT_MANUAL_V5.md) (or the archived [V4](old/PLUGIN_DEVELOPMENT_MANUAL_V4.md) and [V3](old/PLUGIN_DEVELOPMENT_MANUAL_V3.md)).

## Overview

The MoleditPy plugin system allows developers to extend the application's functionality without modifying the core codebase. It provides a managed API surface to ensure stability across architectural refactors.

| Component | Responsibility | Key Class | Location |
| :--- | :--- | :--- | :--- |
| **`PluginManager`** | The backend engine. Discovers, loads, and manages the lifecycle of plugins. | `PluginManager` | `plugins/plugin_manager.py` |
| **`PluginContext`** | The API surface exposed to plugins. Scoped interface for developers. | `PluginContext` | `plugins/plugin_interface.py` |
| **`PluginManagerWindow`** | The frontend UI. Allows users to view, install, and remove plugins. | `PluginManagerWindow` | `plugins/plugin_manager_window.py` |

---

## 1. Discovery and Loading

### Location
Plugins are discovered from the `~/.moleditpy/plugins` directory in the user's home folder.

### Discovery Strategy
The `PluginManager` scans the directory for two types of extensions:
1.  **Package Plugins**: Folders containing an `__init__.py` file. The folder name serves as the module name.
2.  **Script Plugins**: Individual `.py` files, either directly in `plugins/` or within "Category Folders" (e.g., `plugins/Analysis/calc.py`).

### Metadata Parsing
The manager uses Python's `ast` (Abstract Syntax Tree) module to safely extract metadata (e.g., `PLUGIN_NAME`, `PLUGIN_VERSION`) without executing the plugin's code. This allows the Plugin Manager UI to display information even for plugins that might have syntax errors or missing dependencies.

---

## 2. Extension Points

Plugins interact with the application through the `PluginContext`. Key extension points include:

- **UI Customization**: Adding actions to the main menu or toolbars.
- **File I/O**: Registering custom file openers or exporters for specialized chemical formats.
- **Analysis**: Adding new tools to the Analysis menu or the 3D viewer.
- **State Persistence**: Registering custom save/load handlers for plugin-specific data within the `.pmeprj` project file.
- **Document Lifecycle**: Starting a new document, and resetting plugin state when the document is cleared.
- **3D View**: Drawing the molecule in a custom style, and adding overlays again after each redraw.

### Starting a document

`PluginContext.new_document()` calls `EditActionsManager.clear_all(skip_plugin=<plugin name>)`. The steps run in this order:

1. `StateManager.check_unsaved_changes()` offers to save. On a cancel, `clear_all()` returns `False` and nothing else happens.
2. The 2D data, the 3D view, the constraints, the undo history and the file path are cleared. Clearing the 3D view calls the after-draw handlers with `None`.
3. `PluginManager.invoke_document_reset_handlers()` calls the reset handlers. With `skip_plugin`, those registered under that plugin name are left out. All other callers of `clear_all()` (the menus and the built-in loaders) do not pass it, so every handler runs.

`PluginContext.finish_new_document(path)` then sets the file path, calls `EditActionsManager.reset_history()`, clears the unsaved mark (which `reset_history()` sets) and updates the title. The built-in loaders do the same.

### After-draw handlers

`View3DManager.draw_molecule_3d()` draws with the selected plugin style or, if there is none or it fails, with the built-in one. Then `notify_after_draw()` passes the molecule to `PluginManager.invoke_after_draw_handlers()`. `MainWindow.clear_3d_view()` passes `None`.

- No notification is sent from inside another draw or from inside a handler. A handler that draws the molecule again therefore cannot loop.
- A handler that raises is logged, and the next one still runs.
- `draw_standard_3d_style()` does not notify by itself. Plugin styles call it as part of their own draw.

### Charge and multiplicity

`core/spin_state.py` stores the recorded values in one molecule property, `_charge_multiplicity`, with a checksum of the atoms (element, formal charge, radicals, explicit hydrogens, `custom_symbol` label). A record whose checksum no longer fits is ignored, so no code has to clear it. `ComputeManager.on_calculation_finished()` copies a valid record to the molecule that **Optimize 3D** rebuilds; a conversion from 2D does not carry one.

---

## 3. Plugin Management UI

The `PluginManagerWindow` (`plugins/plugin_manager_window.py`) provides a user-friendly interface for:
- **Status Monitoring**: Viewing which plugins are successfully loaded and which encountered errors.
- **Installation**: Drag-and-drop support for `.py` or `.zip` files, including smart unzipping logic.
- **Hot Reloading**: Removing a plugin or adding a new one triggers an immediate refresh of the application menus.

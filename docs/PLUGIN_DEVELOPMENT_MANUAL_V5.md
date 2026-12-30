# MoleditPy Plugin Development Manual (Version 5.0)

> [!TIP]
> [Use this link to download the manual for offline reading or sharing with AI assistants.](https://hiroyokoyama.github.io/python_molecular_editor/docs/PLUGIN_DEVELOPMENT_MANUAL_V5.md)

> [!NOTE]
> This manual targets **MoleditPy 5**. Everything described here is available on every 5.x host unless a section names a later 5.x version. Manuals for older hosts are archived: [Version 4](old/PLUGIN_DEVELOPMENT_MANUAL_V4.md), [Version 3](old/PLUGIN_DEVELOPMENT_MANUAL_V3.md).

MoleditPy 5 uses PySide6-Essentials, RDKit and PyVista on Python 3.9–3.15. Use the documented PluginContext methods below to extend the editor.

> [!IMPORTANT]
> **API PHILOSOPHY**: It is strongly recommended that you avoid accessing the `MainWindow` directly via monkey-patching or unverified attributes. Instead, you should use the stable methods provided by the `PluginContext`. 
> 
> While we aim to maintain internal stability as much as possible, the application's core structure (e.g., manager names, attribute paths) may change significantly between major versions. By using the `PluginContext`, your plugin is protected by a stable abstraction layer that ensures long-term compatibility even when the core application is refactored.

---

## Changes for MoleditPy 5

- Use `PySide6` imports and `Signal`, `Slot`, and `Property`. Replace SIP validity checks with `shiboken6.isValid`. PyQt6, PyQt5 and PySide2 cannot share the running host process.
- Set `PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"`. Plugin versions are independent of the app version. The host's numeric compatibility check accepts its 5.0 prereleases without putting an alpha suffix in this range.
- The app selects `QT_API=pyside6` in its own process before importing Qt adapters. Plugins should use the existing QApplication and selected binding.
- Keep QObject/widget ownership explicit. Parent timers and controller objects to their native window, and deliver worker results to GUI-thread QObject slots before updating widgets. Retain Python references where a native callback or wrapper requires them; stop work when its owner is destroyed.
- Open Babel is absent from the core and frozen bundles. Conversion uses RDKit with Direct fallback; Direct preserves supplied coordinates. Additional optimizers use `register_optimization_method`, described below, and declare their own dependencies and license obligations.
- Every OS uses the `MoleditPy` package. Do not import `moleditpy_linux` or depend on the retired Linux distribution.

### Added in 5.5.0

| Before | From 5.5.0 |
|---|---|
| Calling `mw.edit_actions_manager.clear_all()` and resetting the undo history to open a file | [`new_document()` / `finish_new_document()`](#new_document--finish_new_documentpathnone) |
| Polling with a timer, or replacing `draw_molecule_3d()`, to put an overlay back after a redraw | [`register_after_draw_handler()`](#register_after_draw_handlercallback) |
| Setting `mw.is_xyz_derived` for a structure with unknown bond orders | [`is_xyz_derived`](#is_xyz_derived-property) |
| Drawing a coordinate bond as a plain single bond | [`"dative"` bond mark and `create_bond(..., bond_dative=True)`](#data-model-notes) |
| Estimating the charge and multiplicity in each plugin | [`set_charge_and_multiplicity()` / `get_charge_and_multiplicity()`](#set_charge_and_multiplicitycharge-multiplicity--get_charge_and_multiplicity) |

The old ways keep working. A plugin that relies on the new methods sets `PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.5.0, <6.0.0"`. One that also supports older 5.x hosts checks for each method, for example with `hasattr(context, "new_document")`. [Section 10.8](#108-result-viewer-a-new-document-with-an-overlay) shows all of them together.

### Plugin licensing

The core is LGPL-3.0-or-later. Its copyright holder explicitly permits independently developed plugins that use the documented API to choose their own license. This does not relicense core code you copy into your plugin, or third-party components. See [LICENSING.md](../LICENSING.md) and [DISTRIBUTION.md](../DISTRIBUTION.md).

Whatever license you choose, the libraries and data you bundle keep their own terms: a GPL or AGPL dependency does not become something else because your plugin uses another license. Ship their license notices with your plugin.

### Data model notes

- `data.atoms` and `data.bonds` hold chemistry only; they have no `'item'` key. Reach the 2D scene items through `scene.atom_items` and `scene.bond_items`.
- The next free atom ID is `data.next_atom_id`.
- **Dative bonds (5.5.0+):** a bond record may carry `"dative": True`. Its order is 1 and its stereo 0, so code that does not know the mark sees a plain single bond. The key is `(donor, acceptor)`, and `bond_item.dative` tells the same of the 2D item, whose `atom1` is the donor. To draw one, call `scene.create_bond(donor_item, acceptor_item, bond_order=1, bond_stereo=0, bond_dative=True)`; hosts before 5.5.0 do not take `bond_dative`. A plugin that copies bonds with `create_bond()` should pass the mark on: without it the donor is counted with one hydrogen fewer. `data.to_rdkit_mol()` returns RDKit `DATIVE` bonds for metal acceptors, and a single bond with charges on both ends for main-group ones.

---

## 1. Getting Started

A MoleditPy plugin is either a **single `.py` file** or a **folder package**. Both are placed in your **user plugin directory** and discovered automatically at startup.

**Plugin directory location:**
- **Windows**: `C:\Users\<YourName>\.moleditpy\plugins\`
- **Linux / macOS**: `~/.moleditpy/plugins/`

Create the folder if it does not exist, drop your `.py` file in, and restart the app (or open **Plugin > Plugin Manager...** and click **Reload Plugins**).

### 1.1 Quick Start: The Minimal Plugin

The absolute smallest working plugin. Save as `~/.moleditpy/plugins/hello_world.py`:

```python
PLUGIN_NAME = "Hello World"

def initialize(context):
    context.add_menu_action("Tools/Say Hello", lambda: context.show_status_message("Hello!"))
```

Two lines. No imports needed for basic status messages. The plugin appears under **Tools > Say Hello** after the next reload.

### 1.2 Single-File vs. Folder Plugins

| | Single file (`my_plugin.py`) | Folder package (`MyPlugin/`) |
|---|---|---|
| **Best for** | Simple tools, one-file scripts | Complex tools with sub-modules or assets |
| **Entry point** | `my_plugin.py` | `MyPlugin/__init__.py` |
| **Imports** | Top-level only | Use relative imports (`from .logic import …`) |

Start with a single file. Promote to a folder package only when the file needs splitting.

### 1.3 Plugin Metadata
Define these at the top of your script. They are used for the UI and the internal registry.

| Variable | Description |
| :--- | :--- |
| `PLUGIN_NAME` | **(Required)** The human-readable name of the plugin. |
| `PLUGIN_VERSION` | Version string (e.g., `"1.0.2"` or `"2026.03.31"`). |
| `PLUGIN_AUTHOR` | Name of the developer. |
| `PLUGIN_LICENSE` | Optional: SPDX identifier/expression for your plugin code, e.g. `"MIT"` or `"LGPL-3.0-or-later"`. Registry update workflows read this constant without importing the plugin. It describes the existing license; it does not relicense code or dependencies. |
| `PLUGIN_DESCRIPTION` | A short summary shown in the Plugin Manager. |
| `PLUGIN_CATEGORY` | Optional category (e.g., `"Analysis"`, `"Visualization"`), used as the sub-menu for `run()`-based plugins. **Applies only when the plugin file sits directly in the plugins root.** If the user filed it inside a category folder, that folder wins — where they put it is their decision, not the plugin's. |
| `PLUGIN_SUPPORTED_MOLEDITPY_VERSION` | Version specifier matching the host app, e.g. `">=5.0.0, <6.0.0"` for a MoleditPy 5 plugin. |
| `PLUGIN_SUPPORTED_PYTHON_VERSION` | Optional: supported Python specifier, e.g. `">=3.9, <3.16"` (the range MoleditPy 5 itself supports). Registry scripts default visible plugins that omit it to `">=3.10, <3.15"`; declare the actual range explicitly when different. |
| `PLUGIN_SUPPORTED_OS` | Optional: supported platform tokens from `"Windows"`, `"macOS"`, `"Linux"`, `"WSL"`. Declare restrictions when required by the plugin's execution backend; visible registry entries otherwise default to all four. |
| `PLUGIN_TAGS` | Optional: List of tags/categories (e.g., `["Utility", "Analysis"]`). |
| `PLUGIN_DEPENDENCIES` | Optional: List of package dependency strings the plugin **requires**. Supports standard PEP-508 version constraints (e.g. `["numpy>=1.20", "rdkit>=2022.03"]`) or packages without version constraints. |
| `PLUGIN_OPTIONAL_DEPENDENCIES` | Optional: Same format, for packages that unlock **extra features** but are not needed for the plugin to run (e.g. `["matplotlib>=3.5"]`). The Plugin Installer lists them separately and never warns about them when installing. |

For license metadata, registry workflows use **`PLUGIN_LICENSE` → maintainer
`license` input → existing registry value → `NOASSERTION`**. The Explorer and
Plugin Installer display `NOASSERTION` or absent metadata as **Not specified**.
Existing plugins do not need a new constant or release: maintainers can populate
the registry from the current license documents, and updates preserve that value
when the constant is omitted or blank. Include the actual license documents in
your distribution; separately licensed dependencies and data keep their own terms.

### 1.4 Folder-based Plugins (Packages)
For complex plugins, use a folder structure. MoleditPy will treat the folder as a single plugin if it contains an `__init__.py`.

**Structure:**
```text
plugins/
  └── HighValuePlugin/      <-- Folder Name
       ├── __init__.py      <-- Entry point & Metadata (REQUIRED)
       ├── logic.py         <-- Sub-module
       └── assets/          <-- Icons or data
```

In your `__init__.py`, use **relative imports**:
```python
from .logic import process_data

PLUGIN_NAME = "High Value Tool"
PLUGIN_VERSION = "1.0"

def initialize(context):
    context.add_menu_action("Tools/Process", lambda: process_data(context))
```

### 1.5 Running a Plugin from the Command Line
A package plugin can also be started on its own, without the editor, by shipping a `__main__.py` next to its `__init__.py`:

```text
moleditpy --run-plugin HighValuePlugin ARGS...
moleditpy -r HighValuePlugin ARGS...
moleditpy --list-plugins
```

This works like `python -m HighValuePlugin ARGS...` with the plugin's parent folder on `sys.path`. The working directory is not changed, so relative paths, including file arguments, resolve from wherever the command was run. `__main__.py` runs as `__main__`, `sys.argv[1:]` holds `ARGS` unchanged (options included, so `argparse` in the plugin sees them as given), and `sys.exit(code)` sets the process's exit status. MoleditPy creates no `QApplication` and no main window and does not call `initialize()`; a plugin that wants a window creates its own `QApplication`.

- Only enabled plugins that opt in can be run. For a package plugin the name is the folder name, which must be a valid Python identifier. Folders inside category folders are found too. `--list-plugins` prints every installed plugin and marks the runnable ones `[run]`.
- The package's `__init__.py` is imported first, as with `python -m`, so it must import without a running editor. Keep imports that need the main window inside `initialize()`.
- `--safe` loads no plugins, so it cannot be combined with `--run-plugin`.

From 5.3.2 a single-file plugin can opt in too, with a top-level `if __name__ == "__main__":` block:

```python
# my_tool.py
import sys

def initialize(context):
    ...

def cli_main(argv):
    print("my_tool got", argv)
    return 0

if __name__ == "__main__":
    sys.exit(cli_main(sys.argv[1:]))
```

`moleditpy -r my_tool ARGS...` then works like `python my_tool.py ARGS...`: `sys.argv[0]` is the file's path, its folder is on `sys.path`, and the block runs as `__main__` without `initialize()` being called. The name is the file name without `.py`, which must be a valid Python identifier as for a package: `my_tool.py` can be run, `my-tool.py` cannot. The guard is found by parsing the file, so listing plugins runs none of their code; a guard inside a function or class does not count. As with a package, the module's top level runs first, so it must import without a running editor.

---

## 2. Core API: The PluginContext Reference

The `context` object passed to `initialize(context)` is your safe proxy to the application's core logic.

### Quick Reference

| Category | Method / Property | Description |
|---|---|---|
| **UI** | `add_menu_action(path, cb, ...)` | Add item to any main menu |
| **UI** | `add_plugin_menu(path, cb, ...)` | Add item inside the Plugin menu |
| **UI** | `add_analysis_tool(label, cb)` | Add tool to the Analysis menu |
| **UI** | `add_export_action(label, cb)` | Add option to the Export menu |
| **UI** | `add_toolbar_action(cb, text, ...)` | Add button to the Plugin Toolbar |
| **UI** | `show_status_message(msg, ms)` | Temporary message in status bar |
| **UI** | `enter_3d_mode()` | Switch layout to 3D mode (alias of `enter_3d_viewer_mode`) |
| **UI** | `enter_3d_viewer_mode()` | Switch layout to 3D viewer mode |
| **UI** | `mark_project_modified()` | Mark project as modified and update the title bar |
| **UI** | `refresh_ui()` | Sync info panel, undo buttons, and title bar after an edit |
| **UI** | `set_3d_features_enabled(bool)` | Enable / disable the 3D panel and related actions |
| **UI** | `set_analysis_enabled(bool)` | Enable / disable the Analysis menu action |
| **Files** | `register_file_opener(ext, cb, priority)` | Handle a file extension (Import + CLI); return `False` to decline |
| **Files** | `register_drop_handler(cb, priority)` | Handle drag-and-drop onto the window |
| **Files** | `new_document()` | Offer to save unsaved work, then clear the document; `False` if cancelled (5.5.0+) |
| **Files** | `finish_new_document(path=None)` | Make the drawn structure the saved start of the document (5.5.0+) |
| **Files** | `set_current_file(path)` | Name *path* in the window title as the open file |
| **Files** | `get_current_file()` | Path the application currently has open, or `None` |
| **Molecule** | `current_molecule` | Get / set the active RDKit mol |
| **Molecule** | `is_xyz_derived` | Get / set whether the bond orders of the 3D structure are unknown (5.5.0+) |
| **Molecule** | `load_from_smiles(smiles)` | Add molecule from SMILES string |
| **Molecule** | `show_xyz_data(xyz_text, source_name="XYZ data")` | Display XYZ text in the 3D viewer |
| **Molecule** | `set_charge_and_multiplicity(charge, multiplicity)` | Record both on the 3D molecule until its atoms change (5.5.0+) |
| **Molecule** | `get_charge_and_multiplicity()` | The recorded values, else an estimate (5.5.0+) |
| **Molecule** | `to_xyz_block()` | Export current 3D coordinates as an XYZ block |
| **Molecule** | `get_selected_atom_indices()` | Indices of user-selected atoms |
| **Molecule** | `push_undo_checkpoint()` | Snapshot state to undo stack |
| **Molecule** | `clear_canvas(push_to_undo=True)` | Clear the 2D editor canvas |
| **Molecule** | `check_chemistry_problems()` | Trigger chemistry validation pass |
| **2D** | `refresh_2d_scene()` | Full 2D canvas redraw — recalculates rings and repaints all atoms/bonds |
| **3D** | `refresh_3d_view()` | Redraw the current molecule |
| **3D** | `draw_molecule_3d(mol)` | Full 3D scene rebuild |
| **3D** | `reset_3d_camera()` | Fit camera to molecule |
| **2D** | `fit_2d_view()` | Fit all 2D scene items into the 2D editor viewport |
| **3D** | `get_3d_controller()` | Atom/bond color overrides |
| **3D** | `register_3d_style(name, cb)` | Custom visualization mode |
| **3D** | `register_after_draw_handler(cb)` | Add an overlay again after each 3D redraw (5.5.0+) |
| **3D** | `register_optimization_method(name, cb)` | Custom geometry optimizer |
| **3D** | `plotter` | Direct PyVista plotter access |
| **3D** | `register_atom_drag_handler(cb)` | Observe live 3D atom / group dragging |
| **3D** | `is_dragging_atom` | True while a 3D drag gesture is in progress |
| **Project** | `register_save_handler(cb)` | Save plugin data to `.pmeprj` |
| **Project** | `register_load_handler(cb)` | Restore plugin data from `.pmeprj` |
| **Project** | `register_document_reset_handler(cb)` | Reset when the document is cleared or replaced |
| **Settings** | `get_setting(key, default)` | Read a persisted setting |
| **Settings** | `set_setting(key, value)` | Write a persisted setting |
| **Windows** | `register_window(id, win)` | Keep a Qt window alive |
| **Windows** | `get_window(id)` | Retrieve a registered window |
| **Access** | `get_main_window()` | Raw `MainWindow` (use sparingly) |
| **Access** | `scene` | Direct 2D `MoleculeScene` access |
| **App** | `moleditpy_version` | Version of the running application (5.2.0+) |

---

### 2.1 UI & Feedback

The following methods allow your plugin to communicate with the user via the main interface.

#### `show_status_message(message, timeout=3000)`
Display a temporary message in the application's bottom status bar.
- **message** (`str`): The text to display.
- **timeout** (`int`): Duration in milliseconds before the message disappears. Default is 3000ms.

#### `add_menu_action(path, callback, text=None, icon=None, shortcut=None, pin=None)`
Register a custom item in the main menu. MoleditPy will automatically create any sub-menus defined in the path.
- **path** (`str`): The full menu path.
    - Use `File/My Action` to add to existing menus.
    - Use `MyPlugin/Action` to create a new top-level menu.
- **callback** (`Callable`): Function to execute when the action is triggered.
- **text** (`str`, optional): The label of the menu item. Defaults to the last part of `path`.
- **icon** (`str`, optional): Path to an image file. A path that does not exist is ignored.
- **shortcut** (`str`, optional): Keyboard shortcut (e.g., `"Ctrl+Shift+X"`).
- **pin** (`str`, optional): Placement request — see [Pinning to the Plugin menu header](#pinning-to-the-plugin-menu-header) below.

> [!NOTE]
> `register_menu_action` is a deprecated alias kept for old plugins. New plugins should always use `add_menu_action`.

##### Pinning to the Plugin menu header

The Plugin menu opens with `Plugin Manager...`, then a divider, then the installed plugins. A plugin that **manages the plugin system itself** — rather than acting on a molecule — belongs with the manager above that divider, not among the plugins it installs. Pass `pin="header"` to ask for that slot:

```python
context.add_menu_action("Plugin/My Installer...", open_installer, pin="header")
```

The request is granted only for a direct `Plugin/<entry>` path — a nested path such as `Plugin/Tools/My Installer...` is placed normally. Any other `pin` value is ignored, so unrecognised values stay forward compatible.

This is for plugin-management tools. An ordinary plugin that pins itself just crowds the header and pushes the real plugin list further down.

#### `add_plugin_menu(path, callback, text=None, icon=None, shortcut=None, pin=None)`
Register an action nested inside the **Plugin** menu. This is the preferred way to keep the main menu bar clean if your plugin has many tools.
- **path** (`str`): The sub-path within the Plugin menu (e.g., `"Utils/My Tool"`).
- **callback** (`Callable`): Function to execute.
- **text** (`str`, optional): Label for the action.
- **icon** (`str`, optional): Icon path.
- **shortcut** (`str`, optional): Keyboard shortcut.
- **pin** (`str`, optional): Placement request; see `add_menu_action`.

#### `add_toolbar_action(callback, text, icon=None, tooltip=None)`
Add a button to the dedicated **Plugin Toolbar**. The toolbar is hidden until at least one plugin registers an action — it appears automatically the first time this method is called.
- **callback** (`Callable`): Function to execute when clicked.
- **text** (`str`): Label for the button.
- **icon** (`str`, optional): Icon path.
- **tooltip** (`str`, optional): Hover text.

#### `add_analysis_tool(label, callback)`
Register a tool in the top-level **Analysis** menu. This is the preferred location for non-modifying data processing tools.
- **label** (`str`): Text to display in the menu.
- **callback** (`Callable`): Function to execute.

#### `add_export_action(label, callback)`
Register an action in the **Export** menu. Use this for custom file formats or data summaries.
- **label** (`str`): Text to display (e.g., `"Export as MyFormat..."`).
- **callback** (`Callable`): Function to execute.

#### `enter_3d_mode()`
Switch the application UI layout to 3D mode. This minimizes the 2D drawing canvas and maximizes the 3D viewer panel, while enabling all 3D interaction tools. This is a public API alias for `enter_3d_viewer_mode()`.

#### `enter_3d_viewer_mode()`
Switch the application UI layout to 3D viewer mode. Minimizes the 2D panel, maximizes the 3D scene, and activates 3D features.

#### `mark_project_modified()`
Signal to the application that the current project has unsaved changes. This updates the title bar with a modification indicator and sets the internal `has_unsaved_changes` flag.

> [!TIP]
> Call this after any operation that changes project-level state, for example after saving calculation results, updating plugin-managed project data, or replacing the molecule through the `current_molecule` setter (which only updates the 3D view). To make a change undoable, also call `push_undo_checkpoint()`.

```python
def on_calculation_finished(self, result_data):
    # ... save result_data to plugin settings ...
    self.context.mark_project_modified()
```

#### `refresh_ui()`
Synchronize all UI chrome after modifying molecular data: updates the realtime-info panel, the undo/redo button states, and the window title bar in one call.

> [!TIP]
> Call this at the end of any edit that touches `scene.atom_items` / `scene.bond_items` directly instead of going through `context.current_molecule`. The three-line manual block `update_realtime_info(); update_undo_redo_actions(); update_window_title()` should always be replaced with this single call.

```python
# After manually adding atoms via scene.create_atom(...)
context.push_undo_checkpoint()
context.refresh_ui()
```

#### `set_3d_features_enabled(enabled)`
Enable or disable the 3D visualization panel and its related toolbar/menu actions.
- **enabled** (`bool`): `True` to show and activate 3D features, `False` to hide/disable them.

```python
# Disable 3D panel while showing a 2D-only result
context.set_3d_features_enabled(False)
```

#### `set_analysis_enabled(enabled)`
Enable or disable the **Analysis** menu action.
- **enabled** (`bool`): `True` to make the action clickable, `False` to grey it out.

```python
# Enable analysis only when a molecule is loaded
context.set_analysis_enabled(bool(context.current_molecule))
```

---

### 2.2 Files & Interoperability

These methods allow your plugin to handle external files and drag-and-drop events.

#### `register_file_opener(extension, callback, priority=0)`
Register a handler for opening a specific file type. Used for the **File > Import** menu and **Command Line** startup. If multiple plugins register the same extension, all appear in the Import menu as separate entries (e.g., "Import .xyz (Plugin A)"). For CLI/open commands, the plugin with the highest priority wins.
- **extension** (`str`): File extension including the dot (e.g., `".xyz"`, `".cub"`).
- **callback** (`Callable[[str], Optional[bool]]`): Function that receives the absolute file path and handles the loading logic. Return `False` to decline a file that is not yours (an extension such as `.out` or `.log` is shared by many programs): the next opener, or the built-in loader, is then tried. Any other return value, including `None`, means the file was handled.
- **priority** (`int`): Higher values run first. Use **negative values** (e.g., `-1`) for fallback handlers that only run when no other plugin claims the file.

```python
context.register_file_opener(".xyz", open_xyz)          # standard
context.register_file_opener(".xyz", my_opener, priority=100)   # takes precedence
context.register_file_opener(".xyz", fallback, priority=-1)     # last resort
```

Declining with `False` needs MoleditPy 5.2.0. An older host treats `False` as handled, and there the only way to pass a file on is to raise an exception, which the host logs with a traceback. A plugin that supports both checks `moleditpy_version`, which older hosts do not have:

```python
def _can_decline(context):
    version = getattr(context, "moleditpy_version", "")
    try:
        return tuple(int(part) for part in version.split(".")[:2]) >= (5, 2)
    except ValueError:
        return False

def initialize(context):
    def open_out(path):
        if not is_my_format(path):
            if _can_decline(context):
                return False
            raise ValueError(f"{path} is not my format")
        load(path)

    context.register_file_opener(".out", open_out, priority=-1)
```

#### `moleditpy_version`
The version of the running application as a string, e.g. `"5.2.0"`. Added in 5.2.0; read it with `getattr(context, "moleditpy_version", "")` when the plugin also runs on older hosts.

#### `register_drop_handler(callback, priority=0)`
Register a handler for files dropped onto the main 2D/3D editor window. **This is distinct from `register_file_opener`** — drop handlers are only triggered by drag-and-drop, not by the Import menu or command-line file arguments. Register both if you need both paths.
- **callback** (`Callable[[str], bool]`): Function that receives the dropped file path. Must return `True` if it successfully handled the file, `False` to pass to the next handler.
- **priority** (`int`): Handlers with higher priority are checked first. Use negative values (e.g., `-1`) for fallback handlers that run only when nothing else claims the file.

#### `set_current_file(path)` / `get_current_file()`

Tell the application which file it now has open, and read it back. The window
title is built from this path — `job.out - MoleditPy Ver. 5.x` — exactly as it
is for a project file, so call `set_current_file()` at the end of a file opener
or drop handler. From 5.5.0, `finish_new_document(path)` does this as well.

- **path** (`str | None`): Path to show. `None` retitles the window "Untitled".
- **returns** (`get_current_file`): The path, or `None` when nothing is open.

```python
def open_my_format(path):
    load(path)
    context.set_current_file(path)   # window now reads "sample.myext - MoleditPy ..."
```

> [!IMPORTANT]
> Assigning `mw.init_manager.current_file_path` yourself sets the value but does
> **not** repaint the title — it is rebuilt only on demand, so the window keeps
> naming the previous file. There is no `mw.current_file_path` attribute either;
> reading one always came back empty. Use these two methods.

**File > Import** and a file given on the command line set the path for you (the
host does it around the file opener). A file dropped onto the window, or picked
inside your own dialog, does not, so a plugin that wants the file named must call
`set_current_file()` on those paths.

Saving is unaffected: **Ctrl+S** only writes back to a `.pmeprj`, so any other
extension recorded here falls through to *Save As* rather than being overwritten.

#### `new_document()` / `finish_new_document(path=None)`

Open a file as a new document, the way the built-in loaders do. Added in 5.5.0.

- **`new_document()`** offers to save unsaved work, then clears the 2D and 3D
  views, the undo history and the file name. It returns `False` if the user
  cancels, and the open document is then unchanged. The document reset handlers
  of the other plugins run, but not those of your own plugin, so the window that
  is opening the file stays open. Anything else your handler does, such as
  dropping color overrides, you must do yourself. After-draw handlers, yours
  included, are called with `None`. The editor is back in 2D mode, so call
  `enter_3d_viewer_mode()` for a structure that has no 2D drawing.
- **`finish_new_document(path)`** is called once the structure is drawn. It
  restarts the undo history from it, so Undo does not go back to the empty
  document, records *path* as the open file (`None` for "Untitled") and marks
  the document as saved.

```python
def open_my_format(path):
    mol = parse(path)                # first: a bad file leaves the document alone
    if not context.new_document():
        return False                 # cancelled
    context.current_molecule = mol
    context.enter_3d_viewer_mode()
    context.reset_3d_camera()
    context.finish_new_document(path)
```

After a cancel, a **file opener** returns `False`, and the status bar says that
the file was not opened; with `None` the host would name the document that stays
after the file. A **drop handler** returns `True`;
with `False` the next handler is tried and may ask again.

`finish_new_document()` marks the document as saved. If your plugin built the
structure and no file holds it, call `mark_project_modified()` afterwards.

Older hosts do not have these methods. Raise your minimum MoleditPy version, or
check `hasattr(context, "new_document")` and keep a fallback.

#### `register_atom_drag_handler(callback)`
Register a callback to receive real-time notifications during 3D atom or group dragging (single atom drag, group translate, group rotate).
- **callback** (`Callable[[str, List[int], Dict[int, Tuple[float, float, float]]], None]`): Function receiving `(event_type, atom_indices, positions)`.
  - `event_type`: `"start"`, `"move"`, or `"end"`.
  - `atom_indices`: List of RDKit atom indices being dragged.
  - `positions`: Dictionary mapping RDKit atom index to current `(x, y, z)` 3D tuple. Empty dict on `"start"`; on `"end"` it holds the final coordinates.

`"end"` is always delivered exactly once for every `"start"`, including when the gesture is cancelled or its mouse-release is lost. `"move"` is throttled to roughly 30 fps and is not emitted at all when the user disables **Real-time 3D Drag** in Settings, or when the molecule has more than 300 atoms (the per-frame scene rebuild is skipped for large structures). `"start"` and `"end"` are always emitted regardless.

```python
def on_atom_drag(event_type, indices, positions):
    if event_type == "move":
        print(f"Dragging atoms {indices}: {positions}")

context.register_atom_drag_handler(on_atom_drag)
```

#### `is_dragging_atom` (Property)
Check whether an atom or group is currently being dragged in the 3D viewport.
- **Returns** (`bool`): `True` if dragging is active, `False` otherwise.

#### Working with other plugins
Plugins cannot import each other, but a few publish an interface for this purpose:
- the Large System Viewer trajectory hub;
- the CIF Viewer structure API (`mw.moleditpy_cif_viewer`, CIF Viewer 2.1.0 and later);
- the ORCA NICS Analyzer's `open_file(path)` handoff (NICS Analyzer 0.8.2 and later);
- the `moleditpy_cell` and `moleditpy_trajectory` molecule properties;
- the `custom_symbol` atom property: a label written in place of the element symbol, used for ghost atoms (`Bq`, `El-Bq`, `El:` such as `H:`). From 5.4.0 the host keeps atom properties through undo/redo and in the project file; up to 5.3.6 it kept neither, so a plugin that set labels had to save and restore them itself;
- Job Manager's `submit_file()` handoff and its local API;
- the Job Server and MCP Server APIs.

[Public interfaces between plugins](https://github.com/HiroYokoyama/moleditpy-plugins/blob/main/docs/PLUGIN_PUBLIC_INTERFACES.md) lists how to find and call each one. Use only those interfaces. A plugin's other attributes, windows and private functions can change in any release.

---

### 2.3 Molecular State & Undo

Methods for interacting with the active molecule and managing the undo stack.

#### `current_molecule` (Property)
Get or set the active RDKit molecule object.
- **Getter**: Returns the `rdkit.Chem.Mol` currently loaded in the editor.
- **Setter**: Replaces the active 3D molecule and redraws the 3D view. It does not redraw the 2D canvas or add an Undo history entry.

> [!NOTE]
> `current_mol` is a shorthand alias for `current_molecule` — both are available.

#### `is_xyz_derived` (Property)
Get or set whether the bond orders of the 3D structure are unknown, as for a structure read from coordinates alone. The host then keeps **Optimize 3D** disabled, and the analysis window counts atoms instead of trusting the bonds. Added in 5.5.0.

```python
context.current_molecule = mol
context.is_xyz_derived = True        # before the 3D features are enabled
context.enter_3d_viewer_mode()
```

- It is a proxy for `is_xyz_derived` of the main window. Setting that directly keeps working.
- Clearing the document (**File > New**, `new_document()`, `clear_canvas()`) and a conversion from 2D set it to `False`. Setting `current_molecule` does not change it, so set it for every structure you load, `False` included.
- Set it before `enter_3d_viewer_mode()` or `set_3d_features_enabled(True)`, which work out the state of the **Optimize 3D** button.
- Undo and redo restore the value that was set when the state was recorded. A project file keeps it as well; for a project saved before 5.5.0 it is `True` if the molecule has the property `_xyz_skip_checks`, or comes from an XYZ file and has no bonds.
- On an older host the assignment has no effect. If you support both, check `hasattr(context, "is_xyz_derived")` first, and otherwise set it on `context.get_main_window()`.

#### Properties on the active molecule
RDKit properties set on the 3D molecule are kept with it. An undo/redo snapshot or a saved project file keeps:
- molecule properties (`mol.SetProp`);
- atom properties (`atom.SetProp`);
- bond properties (`bond.SetProp`).

This includes private properties whose names start with `_`. A plugin can therefore record data on the molecule (a periodic cell, ghost-atom labels) without its own undo handling.
- RDKit's computed properties are not kept, for example `_GasteigerCharge`. Recompute them after an undo or a load.
- This holds from 5.4.0. Up to 5.3.6, undo/redo and the project file dropped every property except the host's `_original_atom_id`.
- Coordinates are stored in single precision, about seven significant digits.

#### `load_from_smiles(smiles)`
Generate a 2D structure from a SMILES string and automatically add it to the 2D editor canvas.
- **smiles** (`str`): The SMILES string.

#### `show_xyz_data(xyz_text, source_name="XYZ data")`
Parse XYZ text, set it as the active molecule, switch to the 3D viewer, and draw it immediately.
- **xyz_text** (`str`): Either a full XYZ block with atom count/comment lines, or headerless atom rows in `symbol x y z` format.
- **source_name** (`str`): Optional label used in the status bar.
- **Returns** (`Optional[rdkit.Chem.Mol]`): The loaded molecule, or None if parsing fails.

Dummy or non-standard atom labels are loaded as RDKit dummy atoms (`*`). This includes labels such as `-`, `X`, `X:`, and any unrecognized element token. Dummy atoms keep their original token in the atom property `xyz_original_symbol`.

```python
xyz_text = """- 0.000 0.000 0.000
C 1.250 0.000 0.000
O 2.400 0.000 0.000
"""

mol = context.show_xyz_data(xyz_text, source_name="ORCA result")
if mol is None:
    context.show_status_message("Failed to display XYZ data.", 3000)
```

#### `set_charge_and_multiplicity(charge, multiplicity)` / `get_charge_and_multiplicity()`
Pass the total charge and the spin multiplicity of a structure on to other plugins. Added in 5.5.0.

- **`set_charge_and_multiplicity(charge, multiplicity)`** records them on the active 3D molecule. Use it when you know them, for example from an output file. Call it after setting `current_molecule` and before `push_undo_checkpoint()` or `finish_new_document()`, so that undo keeps them. A multiplicity below 1 raises `ValueError`.
- **`get_charge_and_multiplicity()`** returns `(charge, multiplicity)`, or `None` without a 3D molecule. Without a valid record it returns an estimate: the charge the structure was loaded or drawn with, and the lowest multiplicity that fits its radicals and number of electrons. Ghost and dummy atoms count no electrons.

```python
# in a result analyzer
context.current_molecule = mol
context.set_charge_and_multiplicity(0, 3)     # triplet O2

# in an input generator or a calculator
state = context.get_charge_and_multiplicity()
if state is not None:
    charge, multiplicity = state
```

- The record ends as soon as an atom is added, removed, reordered or replaced, or a charge, radical or label changes, whichever plugin does it. Moving atoms and **Optimize 3D** keep it, and so do undo and project files. A conversion from the 2D drawing starts without one.
- The two calls do not tell a recorded value from an estimate. An estimate cannot know a high-spin state, so let the user see and change the values.
- The XYZ export writes recorded values into the comment line.
- Older hosts do not have these methods: check `hasattr(context, "get_charge_and_multiplicity")`.

#### `to_xyz_block()`
Extracts the current 3D molecule structure and returns it as a string containing only the atomic elements and X, Y, Z coordinates. Omits standard XYZ headers (like atom count).
- **Returns** (`Optional[str]`): XYZ coordinate block, or None if no molecule is loaded.

#### `get_selected_atom_indices()`
Returns the RDKit indices of atoms currently selected by the user in the 2D canvas. Atoms picked in the 3D viewer are not included.

#### `push_undo_checkpoint()`
Snapshots the current application state and adds it to the Undo history.
> [!IMPORTANT]
> **Usage Timing**: You should call this method **AFTER** you have finished modifying the molecule. The system only pushes a new state if it detects a difference from the previous one.

#### `clear_canvas(push_to_undo=True)`
Clear the 2D editor canvas, removing all atoms and bonds from the scene.
- **push_to_undo** (`bool`): Whether to push the cleared state onto the undo stack before clearing (default `True`). Pass `False` when you intend to immediately reconstruct a new molecule on the same undo level.

```python
# Clear and then draw new structure from SMILES
context.clear_canvas(push_to_undo=False)
# ... add atoms via scene API ...
context.push_undo_checkpoint()
```

#### `check_chemistry_problems()`
Trigger a chemistry validation pass on the current molecule. Updates problem flags on atoms (e.g., valence violations), which are reflected in the 2D view.

```python
# After a structural edit, validate chemistry
context.check_chemistry_problems()
context.refresh_ui()
```

#### `refresh_2d_scene()`
Force a full redraw of the 2D canvas. This recalculates ring geometry, then repaints every `AtomItem` and `BondItem` in the scene.

Use this after directly manipulating scene items (e.g., via `context.scene.create_atom()`) without going through the undo system or `context.current_molecule`. For a lightweight Qt repaint only (no geometry recalculation), use `context.scene.update()` instead.

```python
# After manually placing atoms on the scene, force a full visual refresh
context.push_undo_checkpoint()
context.refresh_2d_scene()
```

---

### 2.4 Lifecycle & Project Data

Manage how your plugin interacts with the application's overall lifecycle and the `.pmeprj` project format.

#### `register_save_handler(callback)`
Register a callback to save custom state into the application's project file.
- **callback** (`Callable[[], dict]`): Must return a dictionary of JSON-serializable data.
- **Note**: From 5.5.0, if the callback raises, or returns data that JSON cannot store, the project is still saved with the last data the host knows from your plugin, and the user is told which plugin failed. Older hosts drop your data from the file, or cannot save.
- **Note**: The callback also runs when plugins are reloaded, see [Hot Reloading](#85-hot-reloading).
- **Note**: A project is saved even when the document has no molecule, so state that does not depend on a molecule is kept on its own. Your save handler may therefore run with an empty editor.

#### `register_load_handler(callback)`
Register a callback to restore custom state from the project file.
- **callback** (`Callable[[dict], None]`): Receives the dictionary previously saved by your save handler.
- **Note**: The order on opening a project is: the document reset handlers, then the load handlers, then the 2D drawing and the 3D molecule. In a load handler `context.current_molecule` is therefore still `None` and the drawing is empty. Keep the data, and apply what belongs to the molecule in an after-draw handler or with `QTimer.singleShot(0, ...)`.
- **Note**: From 5.5.0, if the callback raises, the data stays in the project exactly as it was read, and what your plugin would save is left out. Raise for data you cannot read, such as that of a newer version, instead of starting empty. Older hosts replace the data on the next save: if you support them, keep what you could not read and return it from your save handler.

#### `register_document_reset_handler(callback)`
Register a callback to be invoked when a new document is created (**File > New**) or another file replaces the document. Use this to reset your plugin's internal state when the user clears all data.
- **callback** (`Callable[[], None]`): Function with no arguments that resets plugin state.
- **Note**: This handler is called AFTER the main application has cleared all molecular data but BEFORE the "Cleared" message.
- **Note**: It is not called when your own plugin starts the document with `new_document()`.

---

### 2.5 3D Visualization & Engine

These methods and properties allow your plugin to extend the core rendering and computational capabilities of MoleditPy.

#### `refresh_3d_view()`
Redraw the current molecule. Use this after performing minor visual changes (like color overrides) or manual coordinate updates. It rebuilds the scene, so actors that plugins added are removed; see `register_after_draw_handler()`.

#### `draw_molecule_3d(mol)`
Directly trigger a full redraw of the 3D scene using a specific RDKit molecule. `refresh_3d_view()` does the same for the current molecule.
- **mol** (`rdkit.Chem.Mol`): The molecule to render.

#### `reset_3d_camera()`
Zoom in and re-center the 3D viewport to perfectly fit the current molecule.

#### `fit_2d_view()`
Fit all visible items in the 2D editor canvas into the viewport. Equivalent to the **Fit to View** toolbar action in the 2D editor.

#### `get_3d_controller()`
Returns a `Plugin3DController` instance (see Section 3). Use this for high-level visual overrides (atom/bond colors).

#### `register_3d_style(style_name, callback)`
Register a fully custom 3D visualization mode. This allows you to completely bypass the standard engine's rendering for specific research needs.
- **style_name** (`str`): Unique name for the style (e.g., `"vdw_surface"`).
- **callback** (`Callable[[MainWindow, rdkit.Chem.Mol], None]`): Function responsible for the entire drawing process. Access the PyVista plotter via `mw.plotter`.

#### `register_after_draw_handler(callback)`
Register a callback to be called each time the host has drawn the 3D molecule. Every redraw (a style, color or setting change, an optimization, an undo) clears the scene, and with it anything your plugin added. Use this to add it again, instead of polling or replacing the host's draw method. Added in 5.5.0.
- **callback** (`Callable[[Optional[rdkit.Chem.Mol]], None]`): Receives the molecule that was drawn, or `None` when the view was cleared, as on **File > New** or when a conversion starts. Undo and Redo first call it with `None` and then, if there is a 3D structure, with that molecule. So do not drop your data on `None`; use a document reset handler for that.

```python
my_positions = my_molecule.GetConformer().GetPositions()   # a copy

def on_drawn(mol):
    if mol is None or mol.GetNumAtoms() != len(my_positions):
        return                       # no structure, or another one
    if not numpy.allclose(mol.GetConformer().GetPositions(), my_positions):
        return                       # moved since the surface was made
    context.plotter.add_mesh(surface, name="my_surface", reset_camera=False)

context.register_after_draw_handler(on_drawn)
```

- It differs from `register_3d_style`: a style draws the molecule itself, and only the selected one runs. After-draw handlers run with every style, and all of them run.
- Give your actors a `name`, so that a second call replaces them. The callback can run several times in a row, and on every frame while an atom is dragged (see `is_dragging_atom`).
- Compare the coordinates with a copy of your own, not the molecule object: 3D edits and **Optimize 3D** move the atoms of the same object, and after an undo the molecule is a new object with the same atoms.
- If the callback draws the molecule again, that draw is carried out, but no handler is called for it.
- Exceptions are logged, and the other handlers still run.
- Older hosts do not have this method: check `hasattr(context, "register_after_draw_handler")`.

#### `register_optimization_method(method_name, callback)`
Add a custom geometry optimizer. As soon as it is registered, the method appears **dynamically** in **two** places (no restart or manual menu rebuild required):
1. **`Settings ▸ 3D Optimization Settings`** — as a checkable entry alongside the built-in force fields (MMFF, UFF, …). Selecting it makes your method the persistent default used by the **Optimize 3D** button.
2. The **right-click menu of the "Optimize 3D" button** — for a one-off run without changing the persistent default.

- **method_name** (`str`): Name as it appears in the menu. The label is shown as-is; internally it is stored upper-cased as the method key.
- **callback** (`Callable[[rdkit.Chem.Mol], bool]`): Receives the current 3D RDKit molecule. Modify its conformer coordinates **in place** and return `True` on success or `False` on failure.

Behaviour notes:
- Registration is wired straight into the live UI: `register_optimization_method` calls into the main window's menu manager, so the entry shows up immediately for the running session. A full `rebuild_menus()` also preserves plugin methods.
- The callback runs **synchronously on the GUI thread** (unlike built-in force fields, which run on a worker thread) — keep it fast or drive your own progress UI.
- On success the app redraws the 3D view, pushes an undo state, and records the method as the last successful optimization.
- Exceptions are caught, logged with traceback, and reported in the status bar; they never crash the app.

#### `plotter` (Property)
Direct access to the `pyvista.Plotter` instance. Use for adding custom actors, text, or shapes to the 3D scene (e.g., `context.plotter.add_mesh(...)`).

---

### 2.6 Window & State Management (Namespaced)

Use the **Namespaced Registry** to keep your windows alive in memory and prevent ID collisions with other plugins.

| Method | Description |
| :--- | :--- |
| `register_window(id, window)` | Stores a Qt window/dialog. The ID is automatically prefixed with your `PLUGIN_NAME`. |
| `get_window(id)` | Retrieves your registered window by ID. Returns `None` if not found. It does not check whether the underlying Qt window has been deleted. After a plugin reload, windows that were closed are no longer returned, so that the new version makes its own. |

---

### 2.7 Settings & Persistence

Plugins can store persistent settings that are saved in the global application configuration.

#### `get_setting(key, default=None)`
Retrieve a plugin-specific setting. The key is automatically namespaced by your plugin name.
- **key** (`str`): The setting name.
- **default** (`Any`): Value to return if the setting is not found.

#### `set_setting(key, value)`
Save a plugin-specific setting. These are saved to the user's disk when the application closes.
- **key** (`str`): The setting name.
- **value** (`Any`): The value to store. From 5.5.0, raises `TypeError` or `ValueError` if it is not JSON-serializable. On older hosts such a value can keep the settings from being saved.

> [!CAUTION]
> **Persistence Limit**: Settings saved via `set_setting` reside in the application's global `settings.json`. If the user triggers **"Reset All Settings"** via the main menu, these settings will be **REMOVED**.

#### Isolated Storage (Companion JSON)
If your plugin needs to persist data that must survive an application-wide reset, or if you have complex data structures, use a dedicated JSON file instead of `set_setting`.

The correct file name and location depend on your plugin type:

| Plugin type | File to use | Why it survives updates |
|---|---|---|
| **Single-file** (`my_plugin.py`) | `my_plugin.json` — same name, same folder | Installer only overwrites the `.py` file |
| **Folder** (`MyPlugin/__init__.py`) | `MyPlugin/settings.json` | The Plugin Installer plugin and, from 5.5.0, the Plugin Manager and `--install-plugin` carry `settings.json` over when they replace the folder |

> [!IMPORTANT]
> For folder plugins, the file **must** be named exactly `settings.json`. Only this specific filename is preserved during updates — any other name will be wiped.

**Single-file plugin** — name your JSON after the plugin file:

```python
import os, json

def _config_path():
    base = os.path.splitext(os.path.abspath(__file__))[0]
    return base + ".json"          # e.g. my_plugin.json next to my_plugin.py

def load_config():
    path = _config_path()
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)
    return {"my_prop": 42}         # defaults

def save_config(data):
    with open(_config_path(), "w", encoding="utf-8") as f:
        json.dump(data, f, indent=4)
```

**Folder plugin** — always use `settings.json` in the package directory:

```python
import os, json

def _config_path():
    plugin_dir = os.path.dirname(os.path.abspath(__file__))
    return os.path.join(plugin_dir, "settings.json")   # MyPlugin/settings.json

def load_config():
    path = _config_path()
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)
    return {"my_prop": 42}         # defaults

def save_config(data):
    with open(_config_path(), "w", encoding="utf-8") as f:
        json.dump(data, f, indent=4)
```

---

## 3. Visual Overrides: Plugin3DController

Obtain a controller via `ctrl = context.get_3d_controller()`. These overrides are temporary visual changes that do not modify the actual RDKit molecule coordinates or properties.

- `set_atom_color(atom_index: int, color_hex: str)`: Override the color of a specific atom (e.g., `"#FF0000"` for red).
- `set_bond_color(bond_index: int, color_hex: str)`: Override the color of a specific RDKit bond by its index.
- `set_bond_color_by_atoms(idx1: int, idx2: int, color_hex: str)`: Helper to find and color the bond connecting two atom indices.
- `set_atom_colors(colors: Mapping[int, str | None])` / `set_bond_colors(colors: Mapping[int, str | None])`: Apply many overrides at once (index → color, `None` removes an override) with a single redraw. The single-item methods above redraw the whole molecule on every call, so use these when coloring more than a handful of atoms or bonds.

---

## 4. Modern Workflow Examples

These patterns come up repeatedly in real plugins. Each snippet shows the helper function and how it is wired into `initialize`.

### 4.1 The "Singleton Dialog" Pattern
Always check if your window is already open before creating a new one.

```python
PLUGIN_NAME = "My Tool"

def initialize(context):
    context.add_menu_action("Tools/Open Viewer", lambda: toggle_viewer(context))

def toggle_viewer(context):
    win = context.get_window("main_panel")
    if win:
        win.show()
        win.raise_()
        return

    win = MyCustomDialog(context.get_main_window())
    context.register_window("main_panel", win)
    win.show()
```

### 4.2 The "Modify-Then-Push" Undo Pattern
Correct ordering is essential for the Undo/Redo system to function.

```python
from rdkit.Chem import rdMolTransforms

PLUGIN_NAME = "Geometry Tools"

def initialize(context):
    context.add_menu_action("Tools/Center Molecule", lambda: center_molecule(context))

def center_molecule(context):
    mol = context.current_molecule
    if not mol:
        return

    # 1. Modify coordinates (centroid to the origin, principal axes along x, y, z)
    rdMolTransforms.CanonicalizeConformer(mol.GetConformer())

    # 2. Push back — this triggers the redraw
    context.current_molecule = mol

    # 3. Checkpoint AFTER setting (only saves if state changed)
    context.push_undo_checkpoint()

    context.show_status_message("Molecule centered.", 2000)
```

### 4.3 Highlighting Selection
Color atoms the user has selected.

```python
PLUGIN_NAME = "Selection Highlighter"

def initialize(context):
    context.add_menu_action("Tools/Highlight Selection", lambda: highlight_selection(context))

def highlight_selection(context):
    indices = context.get_selected_atom_indices()
    ctrl = context.get_3d_controller()

    for idx in indices:
        ctrl.set_atom_color(idx, "#00FF00")  # green

    context.refresh_3d_view()
```

---

## 5. Legacy vs. Modern API Quick Reference

| Legacy Pattern (Direct Access) | Modern Pattern (Best Practice) |
| :--- | :--- |
| `mw.statusBar().showMessage(m)` | `context.show_status_message(m)` |
| `mw.push_undo_state()` | `context.push_undo_checkpoint()` |
| `mw.current_mol` | `context.current_molecule` |
| `mw.is_xyz_derived = True` | `context.is_xyz_derived = True` |
| `mw.plotter.reset_camera()` | `context.reset_3d_camera()` |
| `mw.my_tool = win` | `context.register_window("my_tool", win)` |
| `mw.draw_molecule_3d(...)` | `context.refresh_3d_view()` or `context.draw_molecule_3d(mol)` |
| `context.register_menu_action(path, text, cb)` | `context.add_menu_action(path, cb, text)` |
| `mw.settings["my_plugin_key"]` | `context.get_setting(key)` and `context.set_setting(key, value)`. They reach your plugin's own keys only; read a setting of the application, such as `optimization_method`, with `mw.init_manager.settings.get(key)` |
| `mw.state_manager.has_unsaved_changes = True` + `mw.state_manager.update_window_title()` | `context.mark_project_modified()` |
| `mw.init_manager.current_file_path = p` (title never repaints) | `context.set_current_file(p)` |
| `mw.edit_actions_manager.clear_all()` | `if context.new_document():` draw the structure, then `context.finish_new_document(p)`. On `False`, stop: the user kept the document |
| `mw.current_file_path` (not an attribute — always empty) | `context.get_current_file()` |
| `mw.state_manager.update_realtime_info()` + `mw.edit_actions_manager.update_undo_redo_actions()` + `mw.state_manager.update_window_title()` | `context.refresh_ui()` |
| `mw.view_3d_manager.fit_to_view()` | `context.fit_2d_view()` |
| `mw.edit_actions_manager.clear_2d_editor(push_to_undo=False)` | `context.clear_canvas(push_to_undo=False)` |
| `mw.ui_manager.enable_3d_features(enabled)` | `context.set_3d_features_enabled(enabled)` |
| `mw.init_manager.analysis_action.setEnabled(enabled)` | `context.set_analysis_enabled(enabled)` |
| `mw.compute_manager.check_chemistry_problems_fallback()` | `context.check_chemistry_problems()` |
| `mw.init_manager.scene.update_all_items()` | `context.refresh_2d_scene()` |
| `mw.view_3d_manager.draw_molecule_3d(mol)` | `context.draw_molecule_3d(mol)` |

> [!NOTE]
> `MainWindow` has no `trigger_conversion()` method; call `mw.compute_manager.trigger_conversion()` through `context.get_main_window()`. Prefer `context.add_menu_action` or `context.add_analysis_tool` for triggering computation workflows from menus.

---

## 6. Advanced: MainWindow Internals (Low-Level)

While the `PluginContext` API covers most use cases, sometimes you need direct access to the `MainWindow` (`mw`) for specialized Qt or PyVista operations. Obtain it via `mw = context.get_main_window()`.

### 6.1 Core Proxy Properties (Convenience)
Several proxy properties on `mw` are available for convenience.

| Attribute / Method | Description |
| :--- | :--- |
| `mw.plotter` | Proxy for `mw.view_3d_manager.plotter`. Direct PyVista plotter access. |
| `mw.scene` | Proxy for `mw.init_manager.scene`. Direct 2D graphics scene access. |
| `mw.current_mol` | Proxy for `mw.view_3d_manager.current_mol`. The active RDKit molecule. |
| `mw.draw_molecule_3d(mol)` | Proxy method to trigger a full 3D redraw of the scene. |

### 6.2 The Managed Architecture
Most core logic is separated into specialized **Managers**. If a feature is not available as a proxy on `mw`, look in the corresponding manager.

| Attribute Path | Type | Description |
| :--- | :--- | :--- |
| `mw.init_manager.settings` | `dict` | Global application settings (stored in `settings.json`). |
| `mw.init_manager.splitter` | `QSplitter` | The UI divider between the 2D and 3D editor panels. |
| `mw.ui_manager` | `UIManager` | Handles status bar messages, editor modes, and UI state updates. |
| `mw.io_manager` | `IOManager` | Handles loading/saving molecules and project files. |
| `mw.compute_manager` | `ComputeManager` | Manages 3D coordinate conversion and background calculations. |
| `mw.view_3d_manager` | `View3DManager` | Manages the PyVista engine, styles, and 3D visualization. |
| `mw.state_manager` | `StateManager` | Manages the undo/redo stack and molecular data lifecycle. |

#### Example: Setting the Editor Mode
```python
mw = context.get_main_window()
mw.ui_manager.set_mode("atom_C")
```

#### Example: Triggering Coordinate Conversion (2D to 3D)
```python
mw = context.get_main_window()
mw.compute_manager.trigger_conversion()
```

### 6.3 Common Tasks (Quick Reference)

For operations not yet wrapped by `PluginContext`, access `mw` directly:

| Task | Code |
|---|---|
| Load a MOL/SDF file | `mw.io_manager.load_mol_file("path/to/file.mol")` |
| Load XYZ for 3D viewing only | `mw.io_manager.load_xyz_for_3d_viewing("path/to/file.xyz")` |
| Clear the 3D scene only (the molecule stays loaded) | `mw.plotter.clear()` |
| Switch the active 3D style | `mw.view_3d_manager.set_3d_style("ball_and_stick")` |
| Center the 3D camera | `mw.plotter.reset_camera()` |
| Show a status message | `mw.statusBar().showMessage("msg", 3000)` |
| Switch 2D editor mode | `mw.ui_manager.set_mode("atom_C")` |
| Trigger 2D→3D conversion | `mw.compute_manager.trigger_conversion()` |

---

## 7. Legacy Support (Compatibility Mode)

MoleditPy remains compatible with older plugin patterns, though they are considered deprecated.

### 7.1 The `run(mw)` Function

The simplest possible plugin with a `run` function. MoleditPy automatically adds an entry under the **Plugin** menu using `PLUGIN_NAME`. No `initialize` needed.

```python
# plugins/simple_counter.py
PLUGIN_NAME = "Atom Counter"
PLUGIN_VERSION = "1.0"

def run(main_window):
    """Called when the user clicks Plugin > Atom Counter."""
    mol = main_window.current_mol
    if mol is None:
        main_window.statusBar().showMessage("No molecule loaded.", 3000)
        return
    n = mol.GetNumAtoms()
    main_window.statusBar().showMessage(f"Atom count: {n}", 4000)
```

This is the fastest way to ship a one-action tool. The trade-off is that you get `main_window` directly instead of the stable `PluginContext` proxy. For new plugins, prefer `initialize(context)`.

> [!TIP]
> You can mix both: define `run(mw)` for the quick Plugin-menu entry **and** `initialize(context)` for additional menu actions or file handlers in the same file.

```python
# Mixing run() and initialize() in the same file
PLUGIN_NAME = "Bond Inspector"
PLUGIN_VERSION = "1.0"

def run(main_window):
    """Quick Plugin-menu action."""
    mol = main_window.current_mol
    if mol:
        main_window.statusBar().showMessage(f"Bonds: {mol.GetNumBonds()}", 3000)

def initialize(context):
    """Register extra menu entries."""
    context.add_analysis_tool("Bond Inspector", lambda: _show_bonds(context))

def _show_bonds(context):
    mol = context.current_molecule
    if mol:
        context.show_status_message(f"Bonds: {mol.GetNumBonds()}", 3000)
```

### 7.2 The `autorun(mw)` Function

Executed while plugins are loaded: once at startup, and again at every plugin reload (after a plugin was installed, removed, enabled or disabled, or with **Reload Plugins**). It is called **only when the file has no `initialize()`**: a plugin that defines both never has its `autorun` run. Use sparingly — slow `autorun` code delays application launch.

```python
PLUGIN_NAME = "Startup Logger"

def autorun(main_window):
    """Runs at startup and at every plugin reload."""
    import logging
    logging.info("MoleditPy started — Startup Logger active.")
```

Prefer `initialize(context)` for all modern plugins. `autorun` has no equivalent in the modern API on purpose; startup side-effects belong inside `initialize`.

---

## 8. Best Practices & Troubleshooting

### 8.1 Thread Safety
**CRITICAL**: All plugin callbacks run in the Main UI Thread.
- **Fast operations** (< 100ms) are fine.
- **Slow operations** (heavy QM, large loops) will **freeze the entire application**.
- **Solution**: Use `QThread` or Python's `threading` for heavy work and return results via signals.

### 8.2 Error Handling
The host catches an exception that escapes a menu, toolbar or export callback and logs it with its traceback, so an error does not crash the application. That log record is an ERROR, so the user sees the host's generic error dialog (see 8.6). For a failure you expect, such as a file that cannot be parsed, catch it yourself and tell the user what went wrong:
```python
import logging

def my_callback(context):
    try:
        ...
    except ValueError as e:
        logging.warning("MyPlugin: could not read input", exc_info=True)
        context.show_status_message(f"Could not read input: {e}", 5000)
```

### 8.3 Memory Safety
Use `context.register_window()` for all persistent UI elements (dialogs, panels). If you don't register them, Python's garbage collector might delete the window while it's still being used by the user.

### 8.4 Atom Indices
MoleditPy uses **0-based RDKit indices**. These may differ from atom numbers in some chemical file formats. Always verify your mappings.

### 8.5 Hot Reloading
Click **Reload Plugins** in **Plugin > Plugin Manager...** to pick up code changes without restarting. Installing, removing, enabling or disabling a plugin reloads all plugins too: every module is executed again and starts with empty state.

- From 5.5.0, data of the open project is carried over: the host calls your save handler before the reload and passes the result to the load handler of the new module, unless that already returns the same data. On older hosts it is lost. A plugin that is disabled or removed leaves its data in the project if the project held data of it when it was opened or last saved. Otherwise the data is not written; the plugin gets it back if it is enabled again while the document is open.
- Everything else kept in module or object variables is lost, so keep it in a setting or a file.
- Register all persistent windows via `context.register_window()`. A window that is open during the reload stays open and goes on with the old code, so close it before the reload. One closed only afterwards stays registered: `get_window()` returns it until the next reload.

### 8.6 Logging & Debugging
Use Python's standard `logging` module for all diagnostics — **never `print()`** and **never a silent `except: pass`**. The host configures the root logger at startup, so a plugin only needs to call `logging` and its output is captured automatically.

```python
import logging

logger = logging.getLogger(__name__)  # optional; module-scoped logger

def my_callback(context):
    try:
        ...
    except Exception:
        logging.exception("MyPlugin: operation failed")  # ERROR + traceback
```

**Where the output goes**
- All records stream to **stdout**.
- When **Settings ▸ Other ▸ "Save log to file"** is enabled, records are also written to `~/.moleditpy/moleditpy.log` (rotating).
- **DEBUG-level** records are shown **only** when **Settings ▸ Other ▸ "Enable DEBUG level logging"** is enabled. Otherwise the threshold is `INFO`.

**Choosing a level** — pick the level by how much the user needs to know, so DEBUG mode stays useful and the normal log stays quiet:

| Level | Use for |
|-------|---------|
| `logging.debug()` | Non-important, best-effort failures you deliberately swallow (parse-skip of a malformed line, optional settings load, dialog teardown races). Replaces `except: pass`. |
| `logging.info()` | Notable lifecycle events (plugin loaded, file imported). |
| `logging.warning()` | Something recoverable that the user may care about. **Do not** downgrade these to DEBUG just to quiet the log. |
| `logging.error()` / `logging.exception()` | A real failure. `exception()` adds the traceback. **These also pop an error dialog** — see below. |

**Suppressing "best-effort" blocks at DEBUG level** — instead of a silent `except: pass`, route the swallowed exception to DEBUG so it stays diagnosable. Either call `logging.debug("...", exc_info=True)` directly, or use the host helper `suppress_log`, a drop-in `contextlib.suppress` that logs the suppressed exception at DEBUG with a full traceback:

```python
from moleditpy.utils.suppress_log import suppress_log

with suppress_log(RuntimeError, AttributeError, note="teardown"):
    self._detach_event_filter()   # best-effort; failure is non-fatal but still logged at DEBUG
```

**Error records surface a dialog** — the host attaches a global handler that shows the user a modal **error dialog** for every `logging.error()`, `logging.exception()`, and `logging.critical()` record. `warning`/`info`/`debug` never do. Practical consequences for plugins:

- **Pick the level for the user, not just the log.** Use `error`/`exception` only for a genuine failure the user should be told about; use `logging.warning()` for something recoverable/background — it stays log-only, no dialog. (A noisy `logging.error` in a redraw or polling loop is user-visible.)
- **The dialog is deduped and non-blocking.** The same message is shown at most once per ~10 s (a fast repeat from a `QTimer` slot won't storm the user), it never blocks the event loop, and its *Details* expander shows the source `file:line` and traceback. Records logged off the GUI thread (e.g. from a `QThread` worker) stay log-only — a dialog there is unsafe.
- **Avoid a double dialog when you show your own.** If your plugin logs the error **and** shows its own `QMessageBox.critical`, **log first, then show your dialog** — the host defers its generic dialog one tick and suppresses it when it sees your modal already open. The reverse order (dialog first, then log) pops **two** dialogs.

```python
except Exception as e:
    logging.exception("MyPlugin: export failed")     # log FIRST
    QMessageBox.critical(self, "Export failed", str(e))  # your dialog suppresses the host's
```

- **Opt a record out of the dialog** (still logged) with the `no_dialog` extra — for a genuine error you want recorded but don't want to interrupt the user with:

```python
logging.error("MyPlugin: background sync failed", extra={"no_dialog": True})
```

---

## 9. Complete Integrated Example

Combines menu registration, file import, atom selection, undo, and a singleton dialog.

```python
from rdkit import Chem
from rdkit.Chem import AllChem
from PySide6.QtWidgets import QMessageBox, QDockWidget, QLabel, QVBoxLayout, QWidget
from PySide6.QtCore import Qt

PLUGIN_NAME = "Research Assistant"
PLUGIN_VERSION = "3.1.0"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.5.0, <6.0.0"   # new_document()

def initialize(context):
    context.add_menu_action("Research/Analyze Selection", lambda: analyze(context))
    context.add_menu_action("Research/Show Panel", lambda: show_panel(context))
    context.register_file_opener(".res", lambda path: load_res(path, context))

# --- Actions ---

def analyze(context):
    indices = context.get_selected_atom_indices()
    if not indices:
        context.show_status_message("Select atoms first.", 2000)
        return
    mol = context.current_molecule
    symbols = [mol.GetAtomWithIdx(i).GetSymbol() for i in indices]
    context.show_status_message(f"Selected: {', '.join(symbols)}", 4000)

def show_panel(context):
    dock = context.get_window("panel")
    if dock:
        dock.show()
        dock.raise_()
        return

    mw = context.get_main_window()
    dock = QDockWidget("Research Assistant", mw)
    content = QWidget()
    layout = QVBoxLayout(content)
    layout.addWidget(QLabel("Research Assistant active."))
    dock.setWidget(content)
    mw.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
    context.register_window("panel", dock)
    dock.show()

def load_res(path, context):
    try:
        with open(path, "r") as f:
            smiles = f.read().strip()
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError("Could not parse SMILES in file.")
        mol = Chem.AddHs(mol)
        if AllChem.EmbedMolecule(mol) != 0:
            raise ValueError("Could not build 3D coordinates.")
    except (OSError, ValueError) as e:
        QMessageBox.critical(context.get_main_window(), "Load Error", str(e))
        return False

    if not context.new_document():      # the user kept the open document
        return False
    context.current_molecule = mol
    context.enter_3d_viewer_mode()
    context.reset_3d_camera()
    context.finish_new_document(path)
    context.show_status_message(f"Loaded {path}")
```

---

## 10. Cookbook & Examples

### 10.1 Analysis Tool: Molecular Weight
A tool that calculates properties and shows them in a popup. Use `context.current_molecule` and `context.show_status_message`.

```python
from rdkit.Chem import Descriptors
from PySide6.QtWidgets import QMessageBox

PLUGIN_NAME = "Weight Calculator"

def initialize(context):
    def run_calc():
        mol = context.current_molecule
        if not mol:
            context.show_status_message("Error: No molecule loaded!", 2000)
            return

        weight = Descriptors.MolWt(mol)
        num_atoms = mol.GetNumAtoms()

        QMessageBox.information(
            context.get_main_window(),
            "Stats",
            f"Molecular Weight: {weight:.2f}\nAtoms: {num_atoms}"
        )

    context.add_analysis_tool("Show Molecular Weight", run_calc)
```

### 10.2 Custom 3D Component: Add Sphere
Use the `plotter` object to add custom 3D geometries. Every redraw removes them, so add them again in an after-draw handler (5.5.0+).

```python
import pyvista as pv

PLUGIN_NAME = "3D Decorator"

def initialize(context):
    shown = {"sphere": False}

    def add_sphere():
        shown["sphere"] = True
        draw_sphere(context)
        context.show_status_message("Sphere added to scene.")

    def on_drawn(mol):
        # None: the view was cleared, also at the start of an undo
        if mol is not None and shown["sphere"]:
            draw_sphere(context)

    def on_reset():                      # File > New, or another file
        shown["sphere"] = False

    context.add_menu_action("Visuals/Add Red Sphere", add_sphere)
    context.register_after_draw_handler(on_drawn)
    context.register_document_reset_handler(on_reset)

def draw_sphere(context):
    # The name makes a second call replace the first sphere
    sphere = pv.Sphere(radius=2.0)
    context.plotter.add_mesh(sphere, color="red", opacity=0.3,
                             name="custom_plugin_sphere", reset_camera=False)
```

### 10.3 Persistent Dock Panel (Singleton)
Use `register_window` to keep panels alive and manage their unique identity across the entire session.

```python
from PySide6.QtWidgets import QDockWidget, QLabel, QVBoxLayout, QWidget
from PySide6.QtCore import Qt

PLUGIN_NAME = "Info Panel"

def initialize(context):
    context.add_menu_action("Tools/Show Info Panel", lambda: toggle_panel(context))

def toggle_panel(context):
    # 1. Check if the panel already exists in the manager
    dock = context.get_window("main_dock")
    if dock:
        dock.show()
        dock.raise_()
        return

    # 2. Create new panel if not found
    mw = context.get_main_window()
    dock = QDockWidget("Plugin Information", mw)
    content = QWidget()
    layout = QVBoxLayout(content)
    layout.addWidget(QLabel("Telemetry Active..."))
    dock.setWidget(content)

    mw.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)

    # 3. Register it so context.get_window() works next time
    context.register_window("main_dock", dock)
    dock.show()
```

### 10.4 Custom File Importer
Read the file first, then start a new document (5.5.0+). The user is asked about unsaved work, and the imported structure becomes the first undo state.

```python
from rdkit import Chem
from rdkit.Chem import AllChem

PLUGIN_NAME = "Simple SMILES Loader"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.5.0, <6.0.0"

def initialize(context):
    context.register_file_opener(".smiles", lambda path: load_smiles(path, context))

def load_smiles(path, context):
    # 1. Read and check the file while the open document is still there
    with open(path, "r") as f:
        mol = Chem.MolFromSmiles(f.read().strip())
    if mol is None:
        return False
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol) != 0:
        return False

    # 2. Ask about unsaved work and clear the document
    if not context.new_document():
        return False                     # cancelled: the document stays

    # 3. Draw, then make this the saved start of the document
    context.current_molecule = mol
    context.enter_3d_viewer_mode()
    context.reset_3d_camera()
    context.finish_new_document(path)
```

To add a structure to the open document instead of replacing it, change the molecule and call `push_undo_checkpoint()`, so that the user can undo the import.

### 10.5 Custom 3D Style (Dynamic Overrides)
Custom styles should combine standard drawing with custom elements.

```python
PLUGIN_NAME = "High-Contrast Style"

def initialize(context):
    context.register_3d_style("High Contrast", draw_hc_style)

def draw_hc_style(mw, mol):
    # 1. Get the plotter from the window passed by the engine
    plotter = mw.plotter

    # 2. Standard draw with a style override. It clears the scene, so do it first.
    # Note: Accessing view_3d_manager on mw is allowed in style callbacks
    mw.view_3d_manager.draw_standard_3d_style(mol, style_override='stick')

    # 3. Add a background gradient or text
    plotter.set_background("black", top="gray")
    plotter.add_text("HIGH CONTRAST MODE", position='upper_left', color='yellow')
```

### 10.6 Custom Optimization Method
Optimization callbacks must modify the molecule **in-place**. Once registered, the method shows up immediately under `Settings ▸ 3D Optimization Settings` (as a selectable default) and in the **Optimize 3D** button's right-click menu — see [`register_optimization_method`](#register_optimization_methodmethod_name-callback) for the full behaviour.

```python
from rdkit.Chem import AllChem

PLUGIN_NAME = "Fast UFF Optimizer"

def initialize(context):
    context.register_optimization_method("Quick UFF", run_uff)

def run_uff(mol):
    """
    Called by the 'Optimize' logic.
    Modify 'mol' in-place. Return True on success.
    """
    if mol.GetNumAtoms() == 0:
        return False

    AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    return True
```

### 10.7 Persistent User Preferences
Use `get_setting` and `set_setting` to remember simple user choices across sessions. For preferences that must survive an application-wide settings reset or plugin updates, use the companion JSON pattern from [Section 2.7](#27-settings--persistence) instead.

```python
PLUGIN_NAME = "Smart Labels"

def initialize(context):
    # Load user preference (default to True)
    show_labels = context.get_setting("show_labels", True)
    
    context.add_menu_action("Labels/Toggle", lambda: toggle_labels(context))
    context.show_status_message(f"Labels are {'on' if show_labels else 'off'}")

def toggle_labels(context):
    current = context.get_setting("show_labels", True)
    new_state = not current
    context.set_setting("show_labels", new_state)
    context.show_status_message(f"Labels {'on' if new_state else 'off'}")
    context.refresh_3d_view()
```

### 10.8 Result Viewer: a New Document with an Overlay
A result analyzer uses all the methods added in 5.5.0: it opens a structure as a new document, says what it knows about it, and keeps a surface on it. `read_output()` and `same_geometry()` stand for your own code.

```python
from rdkit import Chem

PLUGIN_NAME = "Surface Viewer"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.5.0, <6.0.0"

def initialize(context):
    viewer = SurfaceViewer(context)
    context.register_file_opener(".myout", viewer.open_file)
    context.register_after_draw_handler(viewer.on_drawn)
    context.register_document_reset_handler(viewer.forget)

class SurfaceViewer:
    def __init__(self, context):
        self.context = context
        self.forget()

    def forget(self):
        self.mol = None
        self.surface = None

    def open_file(self, path):
        result = read_output(path)       # an exception here leaves the document alone
        if not self.context.new_document():
            return False
        # Our own reset handler was not called, so replace the old state here.
        # A copy: edits and Optimize 3D move the atoms of result.mol itself.
        self.mol, self.surface = Chem.Mol(result.mol), result.surface

        self.context.current_molecule = result.mol       # draws, and calls on_drawn()
        self.context.is_xyz_derived = True               # bond orders are not in the file
        self.context.set_charge_and_multiplicity(result.charge, result.multiplicity)
        self.context.enter_3d_viewer_mode()
        self.context.reset_3d_camera()
        self.context.finish_new_document(path)

    def on_drawn(self, mol):
        # None: the view was cleared. After an undo, mol is another object.
        if mol is None or self.surface is None or not same_geometry(mol, self.mol):
            return
        self.context.plotter.add_mesh(
            self.surface, name="surface_viewer", reset_camera=False
        )
```

---

## 11. UI & UX Style Guide

To ensure your plugin feels like a native part of MoleditPy, follow these design principles:

### 11.1 Colors
MoleditPy uses the standard Qt style of the user's platform. Build widgets with the default palette (`widget.palette()`) instead of hard-coded colors, so they follow the system's light or dark theme.

### 11.2 Icons
Prefer using the system's built-in icons where possible. If you provide your own, use **24x24 pixel PNGs** with transparency for toolbars.

---

## 12. Testing Your Plugins

You can test your plugin logic without running the full MoleditPy GUI by mocking the `PluginContext`.

```python
import unittest
from unittest.mock import MagicMock
from rdkit import Chem

class TestMyPlugin(unittest.TestCase):
    def test_logic(self):
        # 1. Create a mock context
        context = MagicMock()
        context.current_molecule = Chem.MolFromSmiles("CCO")

        # 2. Run your logic
        my_plugin_function(context)

        # 3. Verify side effects
        context.push_undo_checkpoint.assert_called_once()
```

---

## 13. Conclusion & Support

Thank you for contributing to the MoleditPy ecosystem! If you encounter any bugs or need new API features, please reach out via GitHub Issues.

**Happy Coding!**

---

*Documents the MoleditPy 5 plugin API, as of MoleditPy 5.5.0. Updated 2026-12-30.*

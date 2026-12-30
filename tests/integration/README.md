# Integration Tests

This directory contains integration tests for MoleditPy, focusing on component interactions and real scientific calculations.

## Purpose

While unit tests verify individual components in isolation, integration tests ensure that multiple components work together correctly. Our primary focus here is the **CalculationWorker** and its ability to perform 2D→3D conversions and optimizations using RDKit.

## Key Features

- **Real Calculations**: These tests do *not* mock RDKit's 3D embedding or optimization logic. They execute the full `CalculationWorker.run_calculation` pipeline.
- **Meaningful Geometry Validation**: Instead of hardcoding expected coordinates, these tests validate the *physics* of the result:
  - **Bond Lengths**: Measured against RDKit-computed reference values (MMFF94s).
  - **Bond Angles**: Verified against ideal or reference optimized geometries.
  - **Dihedral Angles**: Checked for convergence to stable staggered conformations (e.g., in n-Butane).
- **Topology-Based Atom Identification**: Since re-parsing MOL blocks can lose atom metadata, these tests use topological identification (connectivity and atomic counts) or `_original_atom_id` to reliably track atoms through the 3D conversion process.

## Running Tests

From the project root:

```bash
# Run only integration tests
python tests/run_all_tests.py --integration

# Or use pytest directly
python -m pytest tests/integration -v
```

## Test Descriptions

| Test File | Component | Verification Scope |
| :--- | :--- | :--- |
| **`test_calculation_worker.py`** | **CalculationWorker Pipeline** | Validates real 3D geometry against physics-based reference values.<br>• **Bond Lengths**: Measured against RDKit MMFF94s reference values.<br>• **Bond Angles**: Verified against ideal or reference optimized geometries.<br>• **Dihedral Angles**: Checked for convergence to stable staggered conformations (e.g., n-Butane). |
| **`test_chiral_labels_integration.py`** | **Chiral Label Display** | Integration tests for the chiral label lifecycle in the 3D viewer.<br>• **Show/Hide Toggle**: Verifies that "Show Chiral Labels" correctly creates and removes R/S label actors.<br>• **Mirror Inversion**: Confirms that R/S assignments are correctly inverted after a mirror transformation. |
| **`test_headless_install.py`** | **Headless CLI Plugin Installer** | Integration tests for installing plugins from the command line interface.<br>• **Success Scenario**: Verifies proper extraction, SHA-256 checks, installation, and user prompt approvals.<br>• **Abort Scenario**: Confirms installation terminates gracefully on user cancellation.<br>• **Path Checks**: Validates robust handling of non-existent or invalid plugin files. |
| **`test_plugin_project_data.py`** | **Plugin Project Data** | Project data of plugins survives a reload, a disabled or missing plugin and a failing handler, stays out of the next document, and is asked about when unsaved. |
| **`test_plugin_menu_rebuild.py`** | **Plugin Menu Rebuild** | Verifies `PluginMenuManager.rebuild_plugin_menus` fully rebuilds all six integration points (menus, toolbar, export, file-openers, analysis, 3D styles) and that `MainInitManager` delegates to it. |
| **`test_plugin_opt_method_rebuild.py`** | **Plugin Optimization Method Rebuild** | Regression test: plugin-registered optimization methods must survive a plugin-menu rebuild instead of vanishing from the 3D Optimization Settings menu after install/uninstall/reload. |
| **`test_trigger_conversion_plugin_wrap.py`** | **Conversion Plugin-Wrap Safety** | Verifies `trigger_conversion` works when a plugin wraps it without forwarding `**kwargs`, and that `_pending_conversion_mode` is passed without kwargs and consumed exactly once. |
| **`test_about_dialog_integration.py`** | **About Dialog 3D Integration** | Integration test for the About dialog hidden shortcut.<br>• **3D Generation**: Verifies that right-clicking the About dialog image loads the sample molecule and triggers conversion to a valid 3D structure in `View3DManager`. |
| **`test_fused_ring_valence.py`** | **Fused Ring Valence & Chemistry** | Integration test for chemical validity when fusing ring templates.<br>• **Valence Consistency**: Confirms fused ring systems (e.g. Naphthalene, Anthracene) maintain valid Kekulé bonding and valency without invalid hypervalent atoms. |
| **`test_template_preview_in_editor.py`** | **Template Ghost Preview in Editor** | Integration tests for live template preview rendering in the real 2D scene.<br>• **Visual Rendering**: Validates ghost template preview positioning, bond orders, heteroatoms, and rotation angle scoring on the live canvas. |
| **`test_atom_fusion.py`** | **Fuse Atoms** | Edit > Fuse Atoms (Ctrl+F): survivor selection, bond and stereo transfer, and action guards. |
| **`test_stereo_through_edits.py`** | **Stereochemistry Through Edits** | Clean Up 2D, Add/Remove Hydrogens, element and bond edits, copy, templates, MOL import and export keep the drawn configuration; labels follow the CIP letter. |
| **`test_dative_bond_editing.py`** | **Dative Bonds** | Drawing, reversing, editing, copying, saving and importing arrows on the real 2D scene, with the hydrogen counts of complexes and boron adducts. |
| **`test_toolbar_icons.py`** | **Toolbar Icons** | Select, the charge tools and Radical show an icon, keep their names, and select their tool. |
| **`test_geometry_dialog_lifecycle.py`** | **Geometry Dialog Lifecycle** | Stale geometry dialogs after a molecule is replaced, and constrained-optimization threads on close. |
| **`test_project_load_validation.py`** | **Project Load Validation** | A malformed project file must not destroy the open document. |
| **`test_qt_binding_selection.py`** | **Qt Binding Selection** | The app selects PySide6 before `pyvistaqt` is imported. |
| **`test_qt_graphics_lifetime.py`** | **Qt Graphics Lifetime** | Adding and removing scene items does not corrupt interpreter-owned objects. |
| **`test_save_without_molecule.py`** | **Save Without Molecule** | A project with no molecule still saves and keeps plugin data. |
| **`test_settings_persistence.py`** | **Settings Persistence** | Settings reach the disk whole and in time, also those of plugins; resetting them reports a locked file. |
| **`test_string_import_rs_labels.py`** | **SMILES/InChI Import** | R/S labels, undo/redo and placement of imported structures on the 2D scene. |
| **`test_style_menu_selection.py`** | **3D Style Menu** | Exactly one style stays selected, including plugin styles. |
| **`test_template_stereochemistry.py`** | **User Templates** | R/S annotations survive saving, previewing and placing a template. |
| **`test_viewer_import_history.py`** | **Viewer Import History** | Viewer-only imports protect the open document and provide an undo baseline. |
| **`test_xyz_symbol_roundtrip.py`** | **XYZ Export** | Pseudo-atom symbols survive both XYZ export paths. |

## Requirements

- **PySide6**: Required for the `CalculationWorker` signals and event loop.
- **RDKit**: Required for the 3D structure generation and geometry validation.
- **pytest-qt**: Used to wait for worker signals (`qtbot.waitSignal`).

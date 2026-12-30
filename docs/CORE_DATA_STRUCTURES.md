# Core Data Structures & Scene Graph

This document details the internal data models and the visual scene graph architecture used in **MoleditPy**.

## Overview

The application maintains a strict separation between the persistent chemical data model (`MolecularData`) and the interactive visual representation (`MoleculeScene`).

| Component | Responsibility | Key Class | Location |
| :--- | :--- | :--- | :--- |
| **Data Model** | Pure chemical state (atoms, bonds, connectivity). | `MolecularData` | `core/molecular_data.py` |
| **State Manager**| Undo/Redo tracking and state serialization. | `StateManager` | `ui/app_state.py` |
| **Persistent IO** | Project saving and loading logic. | `IOManager` | `ui/io_logic.py` |
| **Scene Graph** | 2D visualization and interaction logic. | `MoleculeScene` | `ui/molecule_scene.py` |
| **Visual Items** | Rendering individual atoms and bonds. | `AtomItem`, `BondItem` | `ui/` package |

---

## 1. Data Model (`core/molecular_data.py`)

`MolecularData` is the source of truth for the chemistry being edited. It is designed to be independent of the UI framework.

### Internal Storage
- **`atoms`**: A dictionary mapping a unique `atom_id` (int) to a property dictionary:
    - `"symbol"`: Element symbol (e.g., "C", "N", "O").
    - `"pos"`: Coordinates (stored as `PointTuple` for UI independence).
    - `"charge"`: Formal charge (int).
    - `"radical"`: Number of radical electrons (int).
- **`bonds`**: A dictionary mapping an atom ID pair `(id1, id2)` to bond properties:
    - `"order"`: Bond order (1, 2, 3, 1.5).
    - `"stereo"`: Stereochemistry flag (0=None, 1=Wedge, 2=Dash, 3=Z, 4=E).
    - `"dative"`: `True` on a dative (coordinate) bond, absent on any other (from 5.5.0). Such a bond has order 1 and stereo 0, so a reader that does not know the mark sees a plain single bond. As with a wedge, the key gives the direction: `(donor, acceptor)`.
- **`adjacency_list`**: A dictionary mapping `atom_id` to a set of neighbor IDs for high-performance topological traversal.

### Key Operations
- **`to_rdkit_mol()`**: The bridge to RDKit. It handles the reconstruction of a 3D-aware RDKit molecule object, preserving atom properties and explicit stereochemical directions (Wedges/Dashes).
- **`add_atom()` / `add_bond()`**: the construction API. There is no reverse `from_rdkit_mol()` method — importers and the 2D scene populate `MolecularData` incrementally through these calls.
- **Dative bonds** (`core/dative_bond.py`): `to_rdkit_mol()` gives RDKit a `DATIVE` bond where the acceptor is a metal. RDKit counts a dative bond toward the acceptor's valence, which is wrong for main-group elements (it rejects F₃B←OEt₂), so there the bond becomes a single bond from donor(+1) to acceptor(−1). The charges in `atoms` stay as drawn.

### The 3D molecule
The structure in the 3D view is a separate RDKit molecule, `View3DManager.current_mol`. A conversion builds it from `MolecularData`; files and plugins can set it directly. Its molecule, atom and bond properties are part of undo snapshots and project files. The host uses these:

- **`_original_atom_id`** (atom): The `atom_id` in `MolecularData` that the atom came from.
- **`_xyz_charge`** (molecule): The charge an XYZ file was loaded with. Missing if nobody stated one and the bonds are only estimated from distances.
- **`_xyz_skip_checks`** (molecule): The bonds are estimated from distances, without bond orders.
- **`_charge_multiplicity`** (molecule): Charge and spin multiplicity recorded through the plugin API or read from the comment line of an XYZ file, with a checksum of the atoms. Read and write it with `core/spin_state.py`.

`MainWindow.is_xyz_derived` tells whether the bond orders of the 3D structure are unknown. It belongs to the window. Undo and project files store it as it was set; for a project saved before 5.5.0 it is worked out from `_xyz_skip_checks`.

---

## 2. Interactive Scene (`ui/molecule_scene.py`)

`MoleculeScene` manages the 2D canvas using the Qt Graphics View Framework. It is composed of multiple functional handlers (located in `ui/molecular_scene_handler.py`):

- **Template Handling**: Manages ghost-previews of chemical fragments (rings) and handles their merger with existing structures.
- **Keyboard Interaction**: Maps shortcuts (e.g., `1`, `2`, `3` for bond orders, `C`, `O` for elements) to local editing actions.
- **Query Logic**: Provides spatial methods (e.g., `find_atom_near(pos)`) used by mouse event handlers.

---

## 3. Visual Items (`ui/atom_item.py`, `ui/bond_item.py`)

The visual representation layer handles custom painting and user feedback.

### AtomItem
Renders the element symbol and related notations.
- **Dynamic Labeling**: Automatically calculates and renders implicit hydrogens (e.g., "H", "CH₂") based on the atom's valency and current bonding state.
- **Electronic State**: Renders formal charges and radical dots using standard chemical notation.
- **Syncing**: Holds a reference back to its `atom_id` in the `MolecularData` model.

### BondItem
Renders a line or wedge between two `AtomItem` objects.
- **Order Rendering**: Renders single, double, triple, and aromatic (dashed) bonds. 
- **Stereo Rendering**: Implements filled wedges and hashed dashes for stereochemical visualization.
- **Dative Rendering**: An arrow from `atom1` (donor) to `atom2` (acceptor) where `dative` is set.
- **Dynamic Layout**: Automatically updates its start and end points as the connected `AtomItem`s are moved on the canvas.

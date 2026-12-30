# MoleditPy User Manual

## Table of Contents

- [1. Introduction](#1-introduction)
- [2. Installation and Launch](#2-installation-and-launch)
- [3. Screen Layout](#3-screen-layout)
- [4. Basic Operations (2D Edit View)](#4-basic-operations-2d-edit-view)
  - [4.1. Selecting a Drawing Mode](#41-selecting-a-drawing-mode)
  - [4.2. Atom and Bond Operations](#42-atom-and-bond-operations)
  - [4.3. Using Templates](#43-using-templates)
  - [4.4. Undo/Redo](#44-undoredo)
  - [4.5. Copy/Cut/Paste](#45-copycutpaste)
  - [4.6. Other Edit/View Functions](#46-other-editview-functions)
- [5. 3D Functions](#5-3d-functions)
  - [5.1. 2D to 3D Conversion](#51-2d-to-3d-conversion)
  - [5.2. 3D Structure Optimization](#52-3d-structure-optimization)
  - [5.3. Changing 3D Display Style](#53-changing-3d-display-style)
  - [5.4. 3D View Operations](#54-3d-view-operations)
  - [5.5. 3D Measurement Function ("3D Select" Mode)](#55-3d-measurement-function-3d-select-mode)
  - [5.6. 3D Editing Function ("3D Drag" Mode / Alt Key)](#56-3d-editing-function-3d-drag-mode--alt-key)
  - [5.7. Other 3D Editing Functions (Menu `3D Edit`)](#57-other-3d-editing-functions-menu-3d-edit)
  - [5.8. Constrained Optimization](#58-constrained-optimization)
  - [5.9. Displaying Atom Information](#59-displaying-atom-information)
- [6. File Operations](#6-file-operations)
  - [6.1. Project Files (.pmeprj (Python Molecular Editor Project File))](#61-project-files-pmeprj-python-molecular-editor-project-file)
  - [6.2. Import](#62-import)
  - [6.3. Export](#63-export)
- [7. Molecular Analysis](#7-molecular-analysis)
- [8. Settings](#8-settings)
- [9. Plugin System](#9-plugin-system)
  - [9.1. Plugin Management](#91-plugin-management)
  - [9.2. Installing Plugins](#92-installing-plugins)
  - [9.3. Finding Plugins and Examples](#93-finding-plugins-and-examples)
- [10. Keyboard Shortcuts](#10-keyboard-shortcuts)
- [11. Version / License](#11-version--license)

## 1\. Introduction

MoleditPy is a molecular editing software developed in Python. Through an intuitive interface, it allows for the drawing and editing of molecular structures in 2D, as well as the generation, display, and editing of 3D structures.

**Main Features:**

  * **2D Molecular Editing:** Add, delete, or modify atoms and bonds; create structures using templates. Also supports user templates, allowing users to save and use their own specified structures.
  * **3D Structure Generation:** Generate 3D coordinates using RDKit or Direct mode, then optimize with RDKit or a separately installed optimizer plugin.
  * **3D Molecular Display:** Display 3D molecules in multiple styles, including Ball & Stick, CPK (Space-filling), Wireframe, and Stick.
  * **File Operations:** Save and load projects in a proprietary format (.pmeprj). Supports import and export of standard chemical file formats (MOL, SDF, XYZ) and SMILES, InChI strings. Exported files can be used for DFT calculations. Also supports exporting as images (PNG) or 3D models (STL, OBJ) for 3D printing.
  * **Molecular Analysis:** Display basic molecular properties such as SMILES, InChI, Molecular Formula, Molecular Weight, LogP, and TPSA.
  * **3D Measurement:** Measure distances between atoms, angles between three atoms, and dihedral angles between four atoms in the 3D view.
  * **3D Editing:** Translate the entire molecule, **planarize selected atoms**, align to specific axes, adjust bond lengths, angles, and dihedral angles, and create mirror images.
  * **Customization:** Configure 3D display settings such as background color, lighting, and detailed display styles.
  * **Plugin System:** Extend functionality with Python scripts. Place custom scripts in `~/.moleditpy/plugins` to add new features to the "Plugin" menu.

  ![](img/icon.png)

  ![](img/main.png)

-----

## 2\. Installation and Launch

MoleditPy 5 requires Python 3.9–3.15 (3.9–3.14 on Intel macOS, where RDKit publishes no Python 3.15 wheel) and uses the same `moleditpy` package on Windows, macOS, and Linux, using PySide6-Essentials for the GUI. The core no longer requires Open Babel. When upgrading, first remove the old distributions with `python -m pip uninstall moleditpy-linux openbabel-wheel`, then run `python -m pip install MoleditPy`. The installer helper creates shortcuts and file associations; it does not bundle the application.



Install MoleditPy and its shortcut helper from PyPI with the following steps.

1.  **Install the Shortcut Helper**
    This installs the unified `moleditpy` package as a dependency.

    ```bash
    python -m pip install moleditpy-installer
    ```

2.  **Create the Shortcut**
    After installation, run this command to create the shortcut in your application menu (e.g., Start Menu or Applications folder).

    ```bash
    python -m moleditpy_installer
    ```

**Launch:**

You can launch it with the following command.

```bash
moleditpy
```

**Command-line Options:**

| Option | Description |
| :--- | :--- |
| `moleditpy [file]` | Open the specified file on startup |
| `moleditpy --version` | Print the version number and exit |
| `moleditpy --safe` | Start in **safe mode**: all plugins are skipped on launch. Use this if a plugin is causing a crash or preventing startup. |
| `moleditpy --install-plugin [PATH]` | Install a plugin from a `.py`, `.zip`, or folder in headless mode (requires manual confirmation). |
| `moleditpy --run-plugin NAME [ARGS]` (`-r`) | Run an installed plugin on its own, without opening the editor. Everything after `NAME` is passed to the plugin unchanged. Only plugins that support it can be run: a package plugin with a `__main__.py`, or (from 5.3.2) a single-file plugin with a top-level `if __name__ == "__main__":` block. |
| `moleditpy --list-plugins` | List every installed plugin with its name, version and folder. Plugins that can be started with `--run-plugin` are marked `[run]`, disabled ones `[disabled]`. Works in safe mode too. |

**Windows Installer**

MoleditPy offers a Windows installer. This allows you to easily install MoleditPy without manually setting up a Python environment.

[Windows Installer](https://hiroyokoyama.github.io/python_molecular_editor/windows-installer/windows_installer)

**macOS App Bundle**

A self-contained `MoleditPy.app` for Apple Silicon is also available, with the same "no Python setup required" trade-offs.

[macOS App Bundle](https://hiroyokoyama.github.io/python_molecular_editor/macos-installer/macos_installer)


-----

## 3\. Screen Layout

The MoleditPy main window is primarily composed of the following elements:

1.  **Menu Bar:** Contains functions for file operations, editing, viewing, analysis, settings, and help.
2.  **Main Toolbar:** Provides basic tools for selecting atom/bond drawing modes, setting charges/radicals, and changing 3D display styles.
3.  **Template Toolbar:** Contains buttons for selecting templates such as ring structures, and the alkyl chain tool.
4.  **2D Edit View:** The main canvas for drawing and editing molecular structures. You can add and edit atoms and bonds using mouse operations.
5.  **3D View:** Displays the 3D structure of the generated or loaded molecule. You can rotate, zoom, and pan with the mouse. 3D measurement and editing are also performed in this view.
6.  **Splitter:** The boundary line between the 2D view and the 3D view. You can drag it to resize the display area of each view. You can also quickly switch split ratios via `View` \> `Panel Layout` (or Ctrl+1, 2, 3).
7.  **Status Bar:** Displays the current operating mode, messages, and the molecular formula/atom count being calculated.

-----

## 4\. Basic Operations (2D Edit View)

In the 2D Edit View, you create and edit molecular structures using the mouse, toolbar, and keyboard shortcuts.

### 4.1. Selecting a Drawing Mode

Select a drawing mode by clicking a button on the main toolbar or pressing the corresponding keyboard shortcut.

  * **Select (Space, dashed square icon):** Mode for selecting and moving atoms or bonds.
  * **Atom buttons (C, H, N, O, etc.):** Mode for adding the corresponding element's atom. Click to place an atom; drag to add an atom and a bond.
  * **Bond buttons (Single bond, Double bond, etc.):** Mode for adding or changing the corresponding type of bond. Drag between atoms to create a bond; click an existing bond to change its type.
  * **Charge buttons (⊕/⊖):** Mode for increasing or decreasing the charge on an atom by clicking it. Right-click to reset the charge to 0.
  * **Radical button (C•):** Mode for toggling the number of radical electrons on an atom (0 -\> 1 -\> 2 -\> 0) by clicking it. Right-click to reset to 0.
  * **Template buttons (Benzene ring, etc.):** Mode for adding a template structure by clicking on the canvas. It can also snap to and merge with existing atoms or bonds.
  * **Alkyl chain button (`-(-)n-` icon, at the end of the template toolbar):** Mode for drawing a zigzag carbon chain of any length by dragging on the canvas.

### 4.2. Atom and Bond Operations

  * **Adding an Atom:**
    1.  Select the desired element button from the toolbar (e.g., 'C').
    2.  Click anywhere on the canvas to place an atom of that element.
  * **Adding a Bond:**
    1.  Select the desired bond button from the toolbar (e.g., Single bond).
    2.  Press the mouse button on Atom A, drag to Atom B, and release to create a bond between A and B.
    3.  Start dragging in an empty area and release on Atom A to create a new atom (default Carbon) at the start point, bonded to Atom A.
    4.  Start dragging on Atom A and release in an empty area to create a new atom (default Carbon) at the release point, bonded to Atom A.
  * **Selecting Atoms/Bonds:**
    1.  Select 'Select' mode from the toolbar.
    2.  Click an atom or bond to select it (Ctrl + Click for multiple selections).
    3.  Drag in an empty area of the canvas to make a rectangular selection.
  * **Moving:**
    1.  In 'Select' mode, drag the selected atom or bond. When an atom is moved, its connected bonds follow.
  * **Deleting:**
    1.  In 'Select' mode or any drawing mode (except template, charge, radical, or R/S), **right-click** the atom or bond you want to delete.
    2.  In 'Select' mode, select items and press the `Delete` or `Backspace` key.
  * **Changing an Element:**
    1.  Select the button for the element you want to change to from the toolbar.
    2.  Click an existing atom to change its element. In Carbon (`C`) mode, clicking an existing carbon instead adds a new carbon with a single bond, the same as hovering over it and pressing `1`.
    3.  Alternatively, hover the mouse cursor over an atom and press the keyboard shortcut (e.g., 'N' for Nitrogen).
  * **Changing Bond Order:**
    1.  Select the button for the bond type you want to change to from the toolbar.
    2.  Click an existing bond to change its type.
    3.  Alternatively, in 'Select' mode, select a bond and press a keyboard shortcut (e.g., '2' for a double bond).
  * **Setting Stereo Bonds (Wedge/Dash):**
    1.  Select the Wedge (solid) or Dash (dashed) button from the toolbar.
    2.  Click an existing single bond to set the stereo display. Click again to reverse the direction.
    3.  Alternatively, in 'Select' mode, select a single bond and press 'W' (Wedge) or 'D' (Dash).
  * **Dative (Coordinate) Bonds:**
    1.  Select the 'Dative Bond' button (arrow icon, between Triple Bond and Wedge) from the toolbar.
    2.  Drag from the donor atom to the acceptor, for example from N to Pt. The bond is drawn as an arrow pointing to the acceptor. It does not count toward the donor's valence, so the NH₃ ligands of cisplatin keep their three hydrogens.
    3.  Click an existing bond to turn it into a dative bond; the arrow points to the metal. Click again to reverse it. Any other bond button turns it back.
    4.  Alternatively, hover the mouse cursor over the bond or select it and press the 'A' key.
    5.  An arrow cannot be a wedge or hash at the same time. MoleditPy 5.4 and older open such a project with a plain single bond in its place, and so count fewer hydrogens on the donor.
    6.  Where the acceptor is not a metal (B, Al, Si, O, ...), the 3D structure and exported MOL files hold the equivalent form with charges, for example H₃N⁺–B⁻H₃ for H₃N→BH₃. Hydrogens and total charge are the same. An arrow to the sulfur of SO₃ is not supported.
  * **R/S Configuration of Stereocenters:**
    1.  Select the 'Toggle R/S' button (R⇌S icon) from the toolbar.
    2.  Click a stereocenter atom to set its label in the order R -\> S -\> (unspecified). Right-click removes the label.
    3.  Alternatively, hover the mouse cursor over the atom and press the 'R' key (same order).
    4.  The label takes priority over the wedges and hashes at that atom: 3D conversion, the Stereo Check and MOL export all use the labelled configuration. If the atom already has wedges or hashes that read the other way, they are redrawn to match; an atom drawn with plain bonds keeps them, and the label alone sets the configuration.
    5.  When you change the elements or bonds around a labelled atom, its wedges still show the same configuration, but the letter of that configuration can change (L-alanine is S, L-cysteine R). A label that agreed with the wedges is then renewed, and removed where the atom is no longer a stereocenter. E/Z labels follow the drawn double bond in the same way. When you delete one substituent of a stereocenter, or add a carbon with `1`, `2`, `3` or a click with the C tool, the configuration stays: the wedge is redrawn on another bond if necessary. A bond you drag yourself is read as you drew it.
    6.  The label is shown next to the atom as "(R)" or "(S)" and is saved in project files. Clicking an atom that is not a stereocenter shows a message and sets nothing.
  * **E/Z Configuration of Double Bonds:**
    1.  Select the 'Toggle E/Z' button (Z⇌E icon) from the toolbar.
    2.  Click an existing double bond to toggle its stereo configuration in the order Z -\> E -\> (unspecified).
    3.  Alternatively, hover the mouse cursor over the bond and press the 'Z' or 'E' key.
    4.  A double bond that cannot be E or Z, such as that of ethylene or a C=C of benzene, gets no label; the status bar says so.

### 4.3. Using Templates

  * **Standard Templates:** Click a button on the template toolbar (benzene ring, cyclohexane ring, etc.) to select the mode, then click on the canvas to place it. Clicking on an existing atom or bond allows you to merge the structures. Template snapping distance and fusing settings can be adjusted in the `Settings` menu. **Hold down the `Alt` key to temporarily bypass atom fusing; the template preview will deform to show fusing points visually unless the `Alt` key is pressed.**

  * **Alkyl Chains:** Click the `-(-)n-` button on the template toolbar, then drag on the canvas. Every bond keeps the standard 2D bond length and the chain axis snaps to 15° steps, so the drag distance decides the chain length and the drag direction decides its orientation; the zigzag bends toward whichever side of the axis the cursor is on. The number of carbon atoms that will be added (`n = ...`) is shown next to the cursor while dragging, and the chain is only created when the mouse is released. Starting the drag on an existing atom extends that atom instead of duplicating it — the reused atom is not counted in `n`. Releasing on or near an existing atom joins the chain to it, using the same bond snapping distance as ordinary bond drawing (adjustable in `Settings`). Only the final bond takes up the slack, coming out a little longer or shorter so that every other bond keeps its exact length.

  * **User Templates:**

    1.  Click the 'USER' button on the template toolbar or use the menu `File` \> `Save 2D as Template...` to save the current structure as a template.
    2.  Clicking the 'USER' button opens the user template dialog.
    3.  Click the template you want to use in the dialog to enter that template's mode. Click on the canvas to place it. The dialog remains open, allowing you to continuously use different templates.
    4.  **The template's first atom is its attachment point.** Clicking empty space centres the template on the cursor, but clicking an existing atom lands the template's *first* atom on that atom and merges the two — the existing atom is **overwritten** with the first atom's element, charge and radical, so placing a template that starts with `N⁺` on a carbon turns that carbon into `N⁺`.
    5.  The first atom is simply the atom that was drawn first in the structure you saved, so draw the intended attachment atom first when you create a template. In the placement preview, that atom is marked with a **pale blue circle** so you can always see which atom will merge with the atom under the cursor.

    ![](img/template.png)

### 4.4. Undo/Redo

  * Use `Edit` \> `Undo` (Ctrl+Z) and `Redo` (Ctrl+Y / Ctrl+Shift+Z) from the menu to undo or redo operations.

### 4.5. Copy/Cut/Paste

  * In 'Select' mode, select atoms (the bonds between them come along) and execute `Edit` \> `Copy` (Ctrl+C) or `Cut` (Ctrl+X) from the menu.
  * Execute `Edit` \> `Paste` (Ctrl+V) from the menu to paste the clipboard contents at the cursor's position. This supports internal copy & paste within MoleditPy.

### 4.6. Other Edit/View Functions

  * **Clean Up 2D:** To tidy up the 2D structure, click the `Clean Up 2D` button at the bottom left or press `Ctrl+J`. Wedges and hashes are redrawn for the new layout, so that every stereocenter keeps its configuration. The ligands of a metal with four of them keep their order around it, so cis stays cis.
  * **Rotate 2D...:** Select `Edit` \> `Rotate 2D...` (Ctrl+R) from the menu to open a dialog for rotating the 2D molecule by a specified angle. The angle can have up to three decimals and can be larger than 360°; the slider covers -360° to 360°.
  * **Add Hydrogens:** Select `Edit` \> `Add Hydrogens` from the menu to explicitly add hydrogen atoms based on the current bonding. Stereocenters keep their configuration; a wedge becomes a hash, or the other way round, where the new C–H bond requires it.
  * **Remove Hydrogens:** Select `Edit` \> `Remove Hydrogens` from the menu to remove all hydrogen atoms. A wedge or hash drawn to a hydrogen moves to another bond of its stereocenter.
  * **Adjust Charge:** Select `Edit` \> `Adjust Charge` (Ctrl+E), below Remove Hydrogens, to repair invalid formal charges on B/C/N/O atoms when exactly one of -1, 0, or +1 passes RDKit's valence check (for example, four-bonded nitrogen becomes +1). Valid existing charges, radicals, unsupported elements, and ambiguous cases are preserved. Bonds and hydrogens are unchanged. Supports Undo/Redo; this does not predict protonation states or partial charges.
  * **Fuse Atoms:** Select two atoms and execute `Edit` \> `Fuse Atoms` (Ctrl+F) to fuse them into one atom. The atom with the larger atomic number survives — a carbon is removed in favour of a heteroatom heavier than carbon, a hydrogen in favour of anything heavier — and for the same element the atom drawn first survives. The removed atom's bonds are re-attached to the surviving atom. Exception: if both atoms are bonded to the same neighbour, the removed atom's bond to that neighbour is dropped, and the surviving atom's existing bond keeps its order and stereo. This joins overlapping fragments and removes duplicate atoms.
  * **Clear All:** To delete all atoms and bonds on the canvas, execute `Edit` \> `Clear All` (Ctrl+Shift+C) from the menu.
  * **Show Chiral Labels:** Check `View` \> `Show Chiral Labels` from the menu to display R/S labels for chiral centers. Label colors, sizes and font are set in `Settings` \> `Settings...` \> **3D Labels**.

-----

## 5\. 3D Functions

MoleditPy provides functions to generate, display, measure, and edit 3D structures from the drawn 2D structure.

### 5.1. 2D to 3D Conversion

1.  Draw a molecular structure in the 2D Edit View.
2.  Click the **Convert 2D to 3D** button in the bottom left, or select `Edit` \> `Convert 2D to 3D` (Ctrl+K) from the menu.
3.  The calculation begins, and progress is displayed in the status bar. 3D coordinates are generated using RDKit (ETKDGv2 algorithm), and a simple structure optimization is performed using a force field (MMFF94 or UFF).
4.  Upon success, the generated 3D structure is displayed in the 3D View.

While it runs, the button reads **Halt conversion**. If you halt it, or it fails, the 3D structure you had before comes back. Undo, Redo and a new conversion stop it as well. If you save the project while it runs, the file contains the 3D structure you had before. If you edit the drawing in the meantime, the result shows the drawing as it was, and the status bar says so.

**Square-planar metals:** The drawing decides between cis and trans: ligands drawn opposite each other are opposite in the 3D structure too. This holds for four-coordinate Pt(II), Pd(II), Ni(II) (except with four halides), Rh(I), Ir(I), Au(III) and Ag(III). If the metal should not be flat, as in a tetrahedral Ni(II) complex, draw one bond at the metal as a wedge and one as a hash (a MOL file does not keep them for the metal when it is imported again). Draw a Pd(0) or Pt(0) complex such as Pd(PPh₃)₄ with arrows; with four plain bonds the metal counts as flat. If the drawn arrangement cannot be built, the status bar says "not as drawn". For other metals, such as Zn or Cu, and for metals with five or six ligands, only Direct mode follows the drawn arrangement.

**(Settings):** Choose RDKit, Direct, or Fallback from `Settings` > `3D Conversion`. Direct mode preserves the drawn coordinates and adds hydrogens without requiring an embedding engine.

**Conversion Modes:**
*   **Fallback Mode (Default)**: Tries RDKit first and falls back to Direct mode if embedding fails.
*   **RDKit Mode**: Uses RDKit's ETKDGv2 (Experimental-Torsion Knowledge Distance Geometry) algorithm for conformer generation. If the initial embedding fails, it applies bounds matrix triangle smoothing with explicit stereochemistry constraints before trying again.
*   **Direct Mode**: Bypasses 3D conformer embedding to retain your exact 2D layout. Atoms are placed on the $Z = 0.0$ plane, with missing hydrogen atoms added geometrically. Stereochemistry is preserved by adding offset Z-coordinates ($Z = \pm 1.5$ Å) to wedge/dash atoms.

**Stereo Check:** After each conversion, every stereocenter you drew with a wedge or hash or labelled R or S, and every double bond you labelled E or Z is compared with the 3D result. If any of them comes out inverted or lost, a **Stereochemistry Check** window lists each one with its drawn and 3D configuration. It also lists stereocenters whose wedges are drawn ambiguously, for example a wedge and a hash on opposite bonds, with "ambiguous" as the drawn configuration: such a drawing specifies no configuration, so the 3D one is arbitrary. Redraw them with a single wedge or hash, or with the wedge and hash on adjacent bonds. The window stays on top but does not block the main window, and while it is open the 3D view shows chiral and E/Z labels, with the wrong ones in red until they match the drawing and the correct ones in the usual color; closing it restores the `View` \> `Show Chiral Labels` setting. It closes by itself when the 3D structure is replaced. This happens most often with Direct Mode, which does not reliably reproduce stereochemistry. Flip the listed stereocenters and double bonds manually in the 3D structure. The check can be turned off in `Settings` \> `Settings...` \> **3D Scene** (Check After 3D Conversion). It can also be run after `Optimize 3D` (Check After 3D Optimization, off by default).

### 5.2. 3D Structure Optimization

  * With a 3D structure displayed, click the **Optimize 3D** button in the bottom right, or select `Edit` \> `Optimize 3D` (Ctrl+L) from the menu.
  * A more detailed structure optimization calculation is performed using the selected force field (MMFF or UFF).
  * If an optimization method fails, an interactive fallback prompt may appear, offering a temporary UFF override.
  * When completed, the optimized structure is redrawn in the 3D view.
  * While it runs, the button reads **Halt optimize**. The result is discarded if the 3D structure is changed in the meantime.
  * It is not available for a structure whose bonds were only guessed from distances (an XYZ file loaded with **Skip chemistry** or with a transition metal), except with a plugin's method.

**(Settings):** You can select the force field calculation library and method (RDKit MMFF94/MMFF94s/UFF, plus methods registered by installed plugins) from the menu `Settings` \> `3D Optimization Settings`.

**(Quick select):** **Right-click** the **Optimize 3D** button to run any available method once, without changing your default selection.

**Optimization Methods:**
*   **RDKit Backend**: Supports **MMFF94s** (spectroscopic/default), **MMFF94**, and **UFF** (Universal Force Field). If MMFF94s fails setup due to unsupported elements (such as transition metals), the conversion automatically falls back to UFF. UFF itself has no parameters for many metals as they are drawn (for example Pt, Pd, Cu, Ru): the program then leaves the metal and the atoms bonded to it where they are, optimizes only the rest, and names the metal in the status bar. This keeps the ligands apart and their order around the metal, so cis stays cis and trans stays trans; it does not give good bond lengths or angles. The surroundings of the metal are those of the starting structure, which are rough: opposite ligands of a square-planar metal can be 30° or more off a straight line, and the donor atoms of a tetradentate ligand (such as salen on zinc) can be too close to each other. If the 3D structure cannot follow the drawn order, the status bar says "not as drawn". For a real geometry of the metal, use the PMEFF plugin. You can turn this off with `Settings` \> `3D Optimization Settings` \> **Freeze Metals (UFF)** (on by default, also used by Constrained Optimization). Plain RDKit UFF then moves these atoms too, which can put several ligands on one point and lose cis and trans. RDKit cannot set up UFF for some five-coordinate metals, such as RuCl₅; **Optimize 3D** then fails and leaves the structure as it is. If the calculation ends before the minimum is reached, the status bar says "not converged".
*   **Plugin methods**: Installed plugins can add their own optimizers. When present, they appear in `Settings` \> `3D Optimization Settings` (selectable as the default) and in the **Optimize 3D** right-click menu, alongside the built-in force fields.

### 5.3. Changing 3D Display Style

You can select the display style from the **3D Style** dropdown menu on the right side of the main toolbar.

  * **Ball & Stick:** Displays atoms as spheres (a scaled-down version of van der Waals radii) and bonds as sticks. This is the standard style.
  * **CPK (Space-filling):** Displays atoms as space-filling spheres based on their van der Waals radii. Suitable for visualizing the volume and shape of the molecule.
  * **Wireframe:** Displays only bonds as thin lines. Atoms are not displayed.
  * **Stick:** Displays bonds as thick sticks and atoms as small spheres.
  * **Aromatic Ring:** By default, aromatic rings (e.g. benzene) are displayed as single bonds. You can change this to show aromatic circles (torus) or Kekulé structures (alternating double bonds) in Settings.

**(Settings):** Details for each display style (atom size, bond radius, **multiple bond offsets**, rendering quality, etc.) can be adjusted from the menu `Settings` \> `Settings...`. You can also change **CPK Colors** from `Settings` \> `CPK Colors...`.

### 5.4. 3D View Operations

  * **Rotate:** Left mouse button drag.
  * **Zoom:** Mouse wheel scroll (or Ctrl + Wheel).
  * **Pan (Move):** Middle mouse button drag, or Shift + Left mouse button drag.
  * **Reset View:** `View` \> `Reset 3D View` (Ctrl+Shift+R) from the menu resets the camera position and zoom to their initial state.
  * **Redraw 3D Molecule:** `View` \> `Redraw 3D Molecule` from the menu forces a redraw of the 3D structure.

### 5.5. 3D Measurement Function ("3D Select" Mode)

1.  Click the **3D Select** button on the main toolbar to enable selection and measurement.

2.  Click atoms in the 3D view to select them. Selected atoms are displayed with red labels in order (1, 2, 3, 4).

3.  Depending on the number of selected atoms, the following measurements are calculated and displayed in the upper-left corner of the 3D view:

      * **2 atoms selected:** Distance between atoms (Å)
      * **3 atoms selected:** Distance (1-2) and Angle (1-2-3) (°)
      * **4 atoms selected:** Distance (1-2), Angle (1-2-3), and Dihedral Angle (1-2-3-4) (°)

4.  Clicking anywhere other than an atom, or clicking the **3D Select** button again to exit the mode will clear the selection and measurements.

 ![](img/measurement.png)

### 5.6. 3D Editing Function ("3D Drag" Mode / Alt Key)

You can directly edit the atomic coordinates of the 3D structure. Turn on the **3D Drag** button on the main toolbar, or perform operations **while holding down the Alt key**.

  * **Atom Drag:** In 3D Drag mode, clicking and dragging an atom allows you to move it in 3D space. The position is confirmed when you release the mouse button.

   ![](img/atom-drag.png)

### 5.7. Other 3D Editing Functions (Menu `3D Edit`)

These functions are available from the menu when a 3D structure is displayed. Many open a dedicated dialog where you can select atoms or input parameters.

  * **Translation...:** Translates the entire molecule or a selected group of atoms. You can specify translation using relative coordinates (shift amount) or absolute coordinate mode to move the selection to an exact position in 3D space. **An option to translate only the selected atoms is also available.**

  * **Move Selected Atoms...:** Translates or rotates only the selected atoms. You can input numeric translation values (dX, dY, dZ in Å) and rotation angles (Around X/Y/Z in degrees) around the selected atoms' centroid, or interactively drag the selected atoms in the 3D view (left-drag to translate, right-drag to rotate).

  * **Move Group...:** Allows for the selection and manipulation of connected molecular fragments (groups).

      * **Selection:** In the 3D view, **left-click** an atom to select its entire connected group (highlighted in yellow). **Ctrl + left-click** allows for adding/removing groups from the selection.
      * **Interactive Move:** **Left-drag** a highlighted atom to move all selected groups.
      * **Interactive Rotate:** **Right-drag** a highlighted atom to rotate all selected groups around their combined center of mass.
      * **Numeric Input:** Use the dialog to apply precise translation (Å) or rotation (degrees) to all selected groups.

  * **Align to \> Axis \> (X/Y/Z)-axis...:** Rotates and moves the entire molecule so that the line connecting two selected atoms aligns with the specified coordinate axis (X, Y, or Z) (the first atom is placed at the origin, the second on the axis).

  * **Align to \> Plane \> (XY/XZ/YZ)-plane...:** Rotates the entire molecule so that the plane containing three or more selected atoms becomes parallel to the specified coordinate plane (XY, XZ, or YZ).

  * **Mirror...:** Creates a mirror image of the entire molecule with respect to a specified plane (XY, XZ, YZ).

  * **Adjust Bond Length...:** Changes the distance between two selected atoms to a specified value. You can choose to fix one atom (or its connected group) or move both. Includes an interactive slider for real-time adjustments.

  * **Adjust Angle...:** Changes the angle formed by three selected atoms (1-2-3) to a specified value. You can choose to rotate the atom 3 side (or its connected group) or rotate both arms equally. Includes an interactive slider for real-time adjustments.

  * **Adjust Dihedral Angle...:** Changes the dihedral angle formed by four selected atoms (1-2-3-4) to a specified value. You can choose to rotate the atom 4 side (or its connected group) or rotate both groups equally. Includes an interactive slider for real-time adjustments.

  * **Planarize...:** Calculates the best-fit plane for three or more selected atoms and projects those atoms onto that plane.

  ![](img/3d-edit-menu.png)
  
  ![](img/dihedral.png)

  ![](img/multiple-molecules-edit.png)

### 5.8. Constrained Optimization

Geometry dialogs close when Undo, Redo, importing a document, or a 2D to 3D conversion replaces the molecule. Reopen the tool to edit the current molecule. They stay open over **Optimize 3D** and then show the new values; a value you typed but did not apply is replaced.

This is an advanced feature that performs a molecular structure optimization (force field calculation) while keeping the values of specific atomic distances, angles, or dihedral angles fixed (constrained).

Closing the dialog while optimization is running discards its result without changing the molecule's coordinates. A result is also discarded if the molecule or its geometry changes before completion. Accepted results can be undone. Each change to the constraint list becomes part of the project at once and can be undone. Closing a running optimization stays responsive; application shutdown completes after the worker exits.

  * **Adding Constraints:**
    1.  Select `3D Edit` \> `Constrained Optimization...` to open the dialog.
    2.  In the 3D view, click 2 atoms (for distance), 3 atoms (for angle), or 4 atoms (for dihedral) to select them. The selected atoms are highlighted with yellow labels (A1, A2...).
    3.  Press the "Add Constraint" button (e.g., "Add Distance Constraint"), and the current structural value will be added to the table.
  * **Editing and Deleting Constraints:**
      * **Edit:** Double-click (or select and press Enter) the "Value" column in the table to edit the constraint value directly. Distances and force constants must be greater than 0, angles at most 180°.
      * **Delete:** Select the constraint row(s) you wish to remove in the table and press the "Remove Selected" button or the `Delete` / `Backspace` key.
      * **Verify:** Selecting a row in the table highlights the corresponding atoms in the 3D view in cyan.
  * **Running the Optimization:**
    1.  Select the desired force field (MMFF94s, MMFF94, or UFF) from the "Force Field" dropdown. (The default value is loaded from the `Settings` menu.)
    2.  Press the "Optimize" button (or the `Enter` key) to run the optimization while preserving all constraints listed in the table.
    3.  If the chosen force field has no parameters for the molecule, the program offers UFF. Constraints that could not be reached are named in the status bar with the value they have.
    4.  At a metal that **Freeze Metals (UFF)** keeps in place (see 5.2), a constraint on a metal-ligand distance, an angle at the metal or a distance between two ligands moves only those ligands to the value. Other constraints between atoms bonded to the metal, such as a dihedral inside a chelate ring, cannot be reached; turn the setting off for them.

  ![](img/constrained-opt.png)

### 5.9. Displaying Atom Information

From the menu `View` \> `3D Atom Info Display`, you can select the information to be displayed above each atom in the 3D view.

  * **Show Index:** Displays the internal RDKit atom index.
  * **Show Original ID:** Displays the original ID assigned in the 2D editor.
  * **Show XYZ Index:** Displays the index within the imported XYZ file.
  * **Show Coordinates (X,Y,Z):** Displays the 3D coordinates of each atom.
  * **Show Element Symbol:** Displays the element symbol for each atom.
  * **Index Base:** A submenu to switch the starting index (0-based / 1-based) for the displayed indices.

Selecting the same menu item again will turn off the display.

-----

## 6\. File Operations

Perform various file operations from the `File` menu in the menu bar.

### 6.1. Project Files (.pmeprj (Python Molecular Editor Project File))

  * **New (Ctrl+N):** Clears all current work and starts a new session. A confirmation dialog will appear if there are unsaved changes.
  * **Open Project... (Ctrl+O):** Opens a previously saved project file (.pmeprj or .pmeraw). A .pmeraw file is a Python pickle; MoleditPy reads it with a restricted loader that rejects any code embedded in the file, but because it is a legacy format opening one always asks for confirmation first (`Cancel` is the default button) — from the menu, from a drag-and-drop, and from the command line alike. Only open .pmeraw files you created yourself or received from a source you trust.
  * **Save Project (Ctrl+S):** Overwrites the current project file with the current work (2D structure, generated 3D structure, etc.). If no file name is set, the "Save As" dialog will open. **.pmeprj (JSON format) is the recommended format.** A file opened from .pmeraw is treated as read-only: `Ctrl+S` never writes the legacy pickle back, and opens "Save As" (which only writes .pmeprj) instead.
  * **Save Project As... (Ctrl+Shift+S):** Saves the current work as a project file (.pmeprj) with a new name or location.

### 6.2. Import

  * **Import \> MOL/SDF File...:** Loads a MOL or SDF file and displays it as a 2D structure. Even if the file contains 3D coordinates, 2D coordinates will be recalculated (stereochemistry is preserved). The imported molecule is automatically appended to the current canvas without overwriting existing structures. If an SDF file holds more than one molecule, a **Select Molecule** window lists them (number, name and formula) so you can choose which one to load; records that cannot be read are shown greyed out.
  * **Import \> SMILES...:** Opens a dialog to input a SMILES string and displays the input molecule as a 2D structure. The imported molecule is automatically appended to the current canvas, to the right of anything already drawn. Stereocenters the string specifies are drawn with wedges and given their R/S labels, so their configuration is fixed. Pseudo-asymmetric (r/s) centers keep their wedges but get no label. Dative bonds (`->` and `<-` in SMILES, bond type 9 in MOL files) are drawn as arrows.
  * **Import \> InChI...:** Opens a dialog to input an InChI string and displays the input molecule as a 2D structure. The imported molecule is automatically appended to the current canvas, to the right of anything already drawn. Stereocenters the string specifies are drawn with wedges and given their R/S labels, so their configuration is fixed. Pseudo-asymmetric (r/s) centers keep their wedges but get no label.
  * **Import \> 3D MOL/SDF (3D View Only)...:** Loads a MOL/SDF file with 3D coordinates and displays it **in the 3D view only** (the 2D editor is cleared). This enters 3D viewer mode. A multi-molecule SDF asks which molecule to open, as above.
  * **Import \> 3D XYZ (3D View Only)...:** Loads an XYZ file and displays it **in the 3D view only** (the 2D editor is cleared). Bonds are estimated based on interatomic distances. This enters 3D viewer mode. A charge in the comment line as MoleditPy writes it (`chrg = -2`) is used; without one, 0 is tried. If that charge does not fit, you are asked for it. The status bar says if the file holds another number of atoms than it declares, or several frames, of which the first is shown.

After a MOL/SDF, SMILES or InChI import, the status bar names the atoms where the 2D editor cannot keep the original: the number of hydrogens can change on metals, and bonds other than single, double, triple and dative are drawn as single bonds.

In 3D viewer mode the 2D editor is hidden, and `Convert 2D to 3D` and `Paste` do nothing. Importing SMILES, InChI or a MOL/SDF file into the 2D editor ends the mode and keeps the 3D structure.

### 6.3. Export

  * **Export \> PME Raw Format...:** Saves a copy of the project data in the legacy binary format (.pmeraw), without plugin data. The open project and its unsaved changes stay as they are.
  * **Export \> 2D Formats \> MOL File...:** Saves the current 2D structure as a MOL file. The file is in V2000 format, or in V3000 format if the structure has a dative bond to a metal, which V2000 cannot hold. The format has no field for E/Z: if a label differs from the drawn double bond, the file gets a new 2D layout that shows the labelled configuration.
  * **Export \> 2D Formats \> PNG Image...:** Saves the current 2D Edit View content as a PNG image file. You can choose whether to make the background transparent.
  * **Export \> 2D Formats \> SVG Image...:** Saves the current 2D Edit View content as an SVG vector image file. You can choose whether to make the background transparent.
  * **Export \> 3D Formats \> MOL File...:** Saves the currently displayed 3D structure as a MOL file with 3D coordinates.
  * **Export \> 3D Formats \> XYZ File...:** Saves the currently displayed 3D structure as an XYZ file. The comment line gives the charge and the multiplicity as far as they are known; after **Skip chemistry**, for example, the charge is written only if you or the file stated it.
  * **Export \> 3D Formats \> PNG Image...:** Saves the current 3D View content as a PNG image file. You can choose whether to make the background transparent.
  * **Export \> 3D Formats \> STL File...:** Saves the current 3D model as an STL file (no color, e.g., for 3D printing).
  * **Export \> 3D Formats \> OBJ/MTL (with colors)...:** Saves the current 3D model as an OBJ file and an MTL file (with color information).

-----

## 7\. Molecular Analysis

Selecting `Analysis` \> `Show Analysis...` from the menu will open a dialog that calculates and displays the basic properties of the molecule currently displayed in the 3D view (excluding those from XYZ files).

Example of displayed information:

  * SMILES String
  * InChI String / InChIKey
  * Molecular Formula
  * Molecular Weight
  * Exact Mass
  * Heavy Atom Count
  * Number of Rings
  * LogP (Octanol-water partition coefficient)
  * TPSA (Topological Polar Surface Area)
  * Number of Hydrogen Bond Donors/Acceptors

You can copy each value to the clipboard using the **Copy** button next to it.

  ![](img/analysis.png)

-----

## 8. Settings

You can configure various 2D and 3D display settings via `Settings` > `Settings...` in the menu.

**Configurable items:**

* **2D Settings Tab:**
    * **View Appearance:** 2D canvas background color
    * **Bond Settings:**
        * Bond Color
        * Bond Width
        * Double/Triple Bond Spacing
        * Bond Cap Style (Round/Flat/Square)
        * Wedge Bond Width
        * Dash Count
    * **Atom Settings:**
        * Atom label font family
        * Atom label font size
        * Atom label style (bold, italic, underline)
        * Use Bond Color for Atoms (unified color)
    * **Atom Hit / Snap Settings:**
        * Atom Hit / Snap Distance (px) (was "Bond Snapping Distance"): Zoom-independent screen distance for bond snapping, hover highlight, click hit areas, and keyboard instant edit.
    * **Template Settings:**
        * Snapping Distance (px): The distance within which a template will snap to existing atoms or bonds.
        * Enable Atom Fusing: Toggles whether templates connect to existing atoms when placed nearby.
        * Fusing Distance (px): The distance within which a template atom will be fused with an existing atom.

* **2D Cleanup Tab:**

    Controls how `Clean Up 2D` (see 4.6) regenerates the 2D layout.

    * **Prefer CoordGen for Cleanup:** Uses RDKit's CoordGen algorithm, which usually gives nicer ring layouts than the default generator. While this is enabled, the three options marked below are ignored by CoordGen and are greyed out.
    * **Canonical Orientation:** Rotates the result into RDKit's canonical orientation. Note that cleanup always regenerates coordinates from scratch, so turning this off keeps the generator's raw orientation — it does **not** preserve the orientation the structure had before cleanup. *(Ignored when Prefer CoordGen is on.)*
    * **Use Ring Templates:** Uses RDKit's built-in template shapes for strained polycyclic ring systems. Only a small set of ring systems has a template, so most structures are unaffected. *(Ignored when Prefer CoordGen is on.)*
    * **Straighten Bonds:** Rotates the result so that most bonds sit at 30°/90° angles. This one applies with either generator.
    * **Avoid Clashes:** Samples extra candidate layouts to reduce atom and bond overlap. Mainly affects flexible acyclic chains, and can be slower on large molecules. *(Ignored when Prefer CoordGen is on.)*

* **3D Scene Tab:**
    * Background color
    * Show/Hide 3D axes
    * Enable/Disable lighting
    * Light intensity
    * Surface shininess (Specular) and its intensity (Specular Power)
    * Camera projection mode (Perspective / Orthographic)
    * Mouse rotation sensitivity (speed multiplier for 3D view rotation)
    * Real-time 3D Drag (update the structure continuously while dragging an atom or group; turn it off to only apply the move on mouse release). Structures larger than 300 atoms always use release-only updates, since redrawing them every frame would be slower than the drag itself.
    * Rotate Groups: Follow Mouse (when on, right-drag rotation must start on an atom of the group and that atom follows the cursor; when off — the default — right-dragging anywhere rotates the group)
    * **Stereo Check (R/S, E/Z):** Check After 3D Conversion (see 5.1; on by default) and Check After 3D Optimization (off by default)
* **3D Labels Tab:**
    * **Label Colors:** a color for each kind of 3D label, in three groups:
        * Atom Info — Index, Original ID, XYZ Index, Element Symbol, Coordinates (the `View` \> `3D Atom Info Display` labels)
        * Stereo — Chiral (R/S), E/Z
        * Tool — Selection (atoms picked in the measurement, alignment and editing dialogs), Measurement, Constraint
    * **Label Appearance** (shared by all labels): background color and opacity (opacity 0 makes the background transparent), font family (Arial / Courier / Times), font size (default 18 pt) and bold / italic
* **Display Style Tabs (Ball & Stick, CPK, Wireframe, Stick):**
    * Atom size/radius scale
    * Bond radius
    * Drawing quality (Resolution)
    * Multi-bond options (Offset, Thickness) per model
* **Other Tab:**
    * Whether to skip chemical validity checks when importing XYZ files
    * Whether to always ask for the molecular charge when importing XYZ files
    * Whether to use Kekulé structures (alternating double bonds) for aromatic systems (e.g. benzene)
    * Whether to display aromatic rings as circles (torus) in 3D
    * Aromatic torus thickness
    * Whether to save the log to a file (`~/.moleditpy/moleditpy.log`; applied after a restart)
    * Whether to enable DEBUG level logging (applied after a restart)

Click the **Apply** button to reflect changes immediately, or the **OK** button to apply changes and close the dialog. You can also revert settings to defaults using **Reset Current Tab** / **Reset All**. Settings are retained for the next launch.

You can also reset all settings to defaults via `Settings` \> `Reset All Settings` in the menu.

* You can change CPK colors via `CPK Colors...` in the `Settings` menu.

  ![](img/3d-setting.png)


-----

## 9\. Plugin System

MoleditPy supports extending its functionality through Python scripts.

### 9.1. Plugin Management
You can open the Plugin Manager via the menu Plugin \> Plugin Manager.... From here, you can view, search, reload, enable/disable, and remove installed plugins.

* **Search Box:** A search input above the table lets you quickly filter plugins in real time by name, author, location/path, status, or description.
* **Enabled Column Checkbox:** Each plugin row features an independent checkbox in the **Enabled** column. Uncheck a plugin's checkbox to disable it. Disabled plugins are shown with a gray **Disabled** status and are not loaded or executed. Preferences are automatically saved in `~/.moleditpy/disabled_plugins.json` and applied when the dialog is closed or upon next application launch. Plugins installed or removed in this dialog are likewise loaded or unloaded when it closes; the **Reload Plugins** button applies everything immediately.
* **Status Column:** Displays colored status information (such as green **Loaded**, gray **Disabled**, gray **No Entry Point**, gray **Pending**, or red **Error**). A plugin installed in this dialog is listed as **Pending** right away and is loaded when the dialog closes.

### 9.2. Installing Plugins
* **Drag & Drop:** Open the Plugin Manager and drag & drop a `.py` or `.zip` file into the window to install it easily. During installation, the Plugin Manager will calculate and display the **SHA-256 hash** of the file so you can compare it with the reviewed file's hash before confirming.
* **CLI (Command Line):** You can install plugins headlessly by running moleditpy --install-plugin [PATH] from your terminal.
* **Manual Install:** You can manually place custom scripts in the ~/.moleditpy/plugins directory.

### 9.3. Finding Plugins and Examples
You can explore and download official plugins from the **Plugin Explorer**: [https://hiroyokoyama.github.io/moleditpy-plugins/explorer/](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/)

> [!TIP]
> It is highly recommended to install and use the **Plugin Installer** plugin. This allows you to easily browse and install other plugins directly from within MoleditPy, and it automatically compares each download's SHA-256 hash with the official registry to confirm that the file is unchanged from the reviewed version. A mismatch blocks installation. Plugins run with the same user permissions as MoleditPy and are not sandboxed. See [security policy](../SECURITY.md).

**Updated Examples of Available Plugins:**
* **ORCA Input Generator Pro:** An advanced tool for generating ORCA inputs, featuring a Block Builder to assist in constructing complex input blocks.
* **PySCF Calculator:** A plugin that integrates PySCF for direct calculation capabilities.
* **ORCA Result Analyzer:** A powerful tool for parsing and visualizing ORCA calculation results.

## 10\. Keyboard Shortcuts

| Key | Function (Select Mode) | Function (Draw/Edit Mode) |
| :--- | :--- | :--- |
| `Space` | Switch to Select mode / Select All (if nothing selected) | Switch to Select mode |
| `C`, `H`, `N`, `O`, `S`, `P`, `F`, `I`, `B` | Switch to corresponding atom draw mode / Change atom under cursor to that element | Switch to corresponding atom draw mode |
| `Shift`+`C` | Cl draw mode / Change atom under cursor to Cl | Cl draw mode |
| `Shift`+`S` | Si draw mode / Change atom under cursor to Si | Si draw mode |
| `Shift`+`B` | Br draw mode / Change atom under cursor to Br | Br draw mode |
| `1` | Single bond draw mode / Change selected or hovered bond to single bond / Add atom to atom | Single bond draw mode |
| `2` | Double bond draw mode / Change selected or hovered bond to double bond | Double bond draw mode |
| `3` | Triple bond draw mode / Change selected or hovered bond to triple bond | Triple bond draw mode |
| `4` | (In empty space) Switch to Benzene mode / (On atom/bond) Place Benzene | Benzene mode |
| `A` | Dative bond draw mode / Change selected or hovered bond to a dative bond (press again to reverse) | Dative bond draw mode |
| `W` | Wedge bond draw mode / Change selected or hovered bond to Wedge (click to reverse) | Wedge bond draw mode |
| `D` | Dash bond draw mode / Change selected or hovered bond to Dash (click to reverse) | Dash bond draw mode |
| `Z` / `E` | (On hovered double bond) Set Z / E configuration | (On hovered double bond) Set Z / E configuration |
| `R` | (On hovered stereocenter) Cycle R/S label (R -\> S -\> none) | (On hovered stereocenter) Cycle R/S label (R -\> S -\> none) |
| `.` (Period) | Toggle radical on selected or hovered atom (0-\>1-\>2-\>0) | Toggle radical on selected or hovered atom (0-\>1-\>2-\>0) |
| `+` / `-` | Increase/Decrease charge on selected or hovered atom | Increase/Decrease charge on selected or hovered atom |
| `Alt` | (In 3D view) Hold to drag atoms (3D Drag shortcut) | (In 2D view) Hold during template placement to bypass atom fusing |
| `Delete` / `Backspace` | Delete selected or hovered item | Cancel operation (during drawing) / Delete selected or hovered item |


| Key | Function |
| :--- | :--- |
| `Ctrl`+`Z` | Undo | 
| `Ctrl`+`Y` / `Ctrl`+`Shift`+`Z` | Redo | 
| `Ctrl`+`C` | Copy Selection | 
| `Ctrl`+`X` | Cut Selection | 
| `Ctrl`+`V` | Paste | 
| `Ctrl`+`A` | Select All | 
| `Ctrl`+`E` | Adjust Charge |
| `Ctrl`+`R` | Rotate 2D Molecule | 
| `Ctrl`+`N` | New | 
| `Ctrl`+`O` | Open Project... | 
| `Ctrl`+`S` | Save Project |
| `Ctrl`+`Shift`+`S` | Save Project As... |
| `Ctrl`+`J` | Clean Up 2D | 
| `Ctrl`+`K` | Convert 2D to 3D | 
| `Ctrl`+`L` | Optimize 3D | 
| `Ctrl`+`+` | Zoom In (2D View) |
| `Ctrl`+`-` | Zoom Out (2D View) | 
| `Ctrl`+`0` | Reset Zoom (2D View) | 
| `Ctrl`+`9` | Fit to View (2D View) | 
| `Ctrl`+`Shift`+`R` | Reset 3D View |
| `Ctrl`+`1` | Panel Layout 50:50 |
| `Ctrl`+`2` | Panel Layout 70:30 (2D Focus) |
| `Ctrl`+`3` | Panel Layout 30:70 (3D Focus) |
| `Ctrl`+`H` | Toggle 2D Panel Visibility | 
| `Ctrl`+`Q` | Quit |

-----

## 11\. Version / License

  * **Version:** 5.5
  * **Author:** Hiromichi Yokoyama
  * **License:** LGPL-3.0-or-later
  * **Repository:** [https://github.com/HiroYokoyama/python\_molecular\_editor](https://github.com/HiroYokoyama/python_molecular_editor)
  * **DOI:** 10.5281/zenodo.17268532

You can check the version information from the `Help` \> `About` menu.

-----



Independently developed plugins may use any license, including proprietary licenses. Read each plugin's own license; historical releases retain their original terms. Copied core code and third-party dependencies keep their own license obligations. See [licensing policy](../LICENSING.md) and [binary library replacement instructions](../DISTRIBUTION.md).

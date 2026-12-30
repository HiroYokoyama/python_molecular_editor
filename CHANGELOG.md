# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [5.5.0] - 2026-12-30

### Added

- Dative (coordinate) bonds. The new arrow button between Triple Bond and Wedge, or the **A** key, draws a bond as an arrow from the donor to the acceptor; clicking the arrow again reverses it. The bond is not counted in the donor's valence, so the ligands keep their hydrogens (cisplatin is H₆Cl₂N₂Pt), and adducts such as BF₃·OEt₂ and H₃N→BH₃ are accepted and converted to 3D. Arrows to alkali and alkaline earth metals do not count as unpaired electrons there. Arrows are kept by undo, copy and paste, templates and project files, and are read from and written to SMILES and MOL files; a MOL file with a dative bond to a metal is written as V3000. Until now such a bond was imported as a plain single bond, which cost the donor a hydrogen. MoleditPy 5.4 and older open these projects with a plain single bond instead of the arrow, and mark the atoms of an adduct such as BF₃·OEt₂ as valence errors. For plugins, the bond record has an optional `"dative"` mark and `create_bond()` an optional `bond_dative` argument.
- Plugin API: `context.new_document()` offers to save unsaved work and clears the document as **File > New** does, returning `False` if the user cancels. The calling plugin's own document reset handlers are left out, so a window that is opening a file stays open. `context.finish_new_document(path)` then makes the structure just drawn the first undo state of a saved document named after the file. Plugins no longer need the internal `clear_all()` for this; it keeps working as before.
- Plugin API: `context.register_after_draw_handler(callback)` calls the plugin each time the 3D molecule was drawn, in any style, or the view was cleared. A redraw removes everything plugins added to the scene; a plugin can now add its overlay again right away instead of polling for it or replacing the draw method.
- Plugin API: `context.is_xyz_derived` reads and sets whether the bond orders of the 3D structure are unknown, which plugins so far set on the main window directly. That keeps working.
- Plugin API: `context.set_charge_and_multiplicity(charge, multiplicity)` records the charge and spin multiplicity of the 3D structure, for example from an output file, and `context.get_charge_and_multiplicity()` returns them, or an estimate if none were recorded. A record ends when atoms, charges or radicals change, and is kept when atoms move, through **Optimize 3D**, undo and project files. The XYZ export writes recorded values into its comment line.

### Changed

- The **Select**, charge and **Radical** buttons of the toolbar show an icon instead of text: a dashed square, a circled plus, a circled minus and C•.

### Fixed

- **Project data of plugins survives a plugin reload**: installing, removing, enabling or disabling any plugin, or **Reload Plugins**, emptied the data that plugins keep for the open project (project notes, embedded settings), and the next save wrote the loss into the file. The data is now handed to the reloaded plugins, and the data of a disabled or removed plugin stays in the project if the project already held data of it. Otherwise it is not written, so disabling Metadata Saver keeps your user and host name out of a project that did not have them.
- **Failing plugins no longer cost project data or saves**: data a plugin cannot read, for example from a newer version, is kept unchanged in the project. A plugin that fails while saving, or returns data that cannot be stored, no longer drops its entry or blocks every save: its last known data is written. A message names the plugin in both cases.
- **Unsaved plugin data without a molecule**: File > New, Open and the imports now ask before dropping it, as closing the window already did.
- Data of a missing or disabled plugin is no longer written into the next, unrelated project.
- **Installing plugins no longer removes others**: dropping a category folder or its ZIP adds to the folder of the same name instead of replacing it; an update keeps the plugin's `settings.json`; an update that fails (damaged ZIP, password, unreadable file) leaves the installed plugin as it was, and one refused because of other plugins in the folder changes nothing; and `--install-plugin MyTool/__init__.py` installs the package `MyTool` instead of hiding all other plugins.
- **`sys.exit()` in a plugin** no longer stops MoleditPy at every start, or ends it with unsaved work when it happens in a menu entry or an optimization method. The Plugin Manager shows the error.
- A plugin 3D style that fails, or whose plugin was removed, is drawn as Ball & Stick instead of atoms without bonds, and its entry leaves the 3D Style menu.
- **`settings.json` is written completely or not at all**: one value that JSON cannot store, or an interrupted write, no longer resets all settings. A write-protected file is left alone. `context.set_setting()` raises an error for such a value.
- Settings that were not saved: a plugin's list changed in place, a plugin setting stored while its window closes, and **Reset All** and the bond color of the CPK Colors dialog (these only at a normal exit).
- **Reset All Settings** unchecks **Show Chiral Labels** and reports a settings file that cannot be deleted.
- Plugin Manager: the plugins of a just installed category folder are listed one by one, so each can be disabled or removed before the reload.
- File > Import of a plugin says so when the plugin does not read the chosen file, and tries the plugin's openers in the order of their priority until one takes the file.
- Command line: the value of a Qt option (`-platform xcb`, `-style fusion`) is no longer taken as the file to open, and a file that does not exist is reported.
- Of several files dropped on the window, the first supported one is opened.
- Plugins are loaded in the order of their names on every system.
- The `icon` of `context.add_menu_action()` is shown, and `context.get_window()` no longer returns a closed window of the version before a plugin update.
- **Slider edits are known to Undo and to the "unsaved changes" question at once.** With Adjust Bond Length, Angle or Dihedral open, `New` or closing the window dropped a slider edit without asking, and Undo also removed the step before it. Each slider gesture is now one undo step. The same holds for `Align to` > `Plane` and for each change to the constraint list of Constrained Optimization, which is now also saved while the dialog is open.
- **Adjust Angle:** pressing `Apply` after a negative slider value no longer moves the arm to the mirror position; "Both arms rotate equally" no longer jumps at large negative angles; angles of 180°, below 0° or above 180° that were applied are no longer reported as "unchanged". A value of 180° stays 180° on `Apply`, here and in Adjust Dihedral; it became -180°, which could turn both ends by half a turn.
- Changing the movement option in Adjust Angle or Adjust Dihedral no longer takes back part of the last edit.
- `Align to` > `Axis` turns the molecule when the two atoms point exactly the wrong way, instead of only reporting success.
- **SMILES in Molecule Analysis and in the project file follow the 3D structure.** After a stereocenter or double bond was changed in 3D, or came out inverted from a Direct conversion, they still named the other isomer, unlike the InChI beside them. A stereocenter drawn without a wedge now also has its 3D configuration in the SMILES, as it already had in the InChI.
- **R/S labels in the 3D view show the 3D structure.** They kept the old letter after an edit, and used older CIP rules than the 2D labels, so a correct structure could read S in 2D and R in 3D. On cages such as cubane and dodecahedrane, for which RDKit takes long or does not finish with the newer rules, they use the older ones.
- **Stereochemistry Check:** the red labels in the 3D view show the current configuration and return to the usual color once it matches the drawing. The window closes when the molecule is replaced; before, its red marks passed on to the same atom numbers of the next molecule.
- **Clicks in the 3D view take the atom drawn under the cursor.** Depth was ignored, so in CPK style clicks in the middle of a visible atom often took a hidden neighbor for measurements, edit dialogs and 3D Drag.
- With several 3D edit dialogs open, only the one opened last takes clicks and drags. Before, a drag could do nothing or move the atoms of the other dialog.
- `Constrained Optimization` opens only once. A second window wrote its older copy of the constraint list over the changes of the first.
- Clicking the other mouse button while a group is dragged or rotated no longer leaves the group moved without an undo step; a rotation released where it started is taken back completely.
- STL, color STL and OBJ export no longer contain the yellow selection spheres of an open move dialog, nor hidden objects.
- With several 3D edit dialogs open, all of them show the new values when one of them, a drag or **Mirror** moves the atoms.
- A held arrow key or the mouse wheel on a slider of a 3D edit dialog is one undo step. It pushed all older work out of the undo history.
- Changing the movement option of **Adjust Bond Length** no longer takes back the last edit.
- The keys **W** and **D** select the wedge and hash tools on an empty place, as the tooltips say.
- Unsaved data of a plugin that no longer loads after an update is saved with the project. It was left out without a message.
- The yellow selection is visible in CPK style and with a larger ball-and-stick atom size.
- The measurement text disappears when the atoms are deselected.
- Aromatic circles are no longer drawn in rings that are not aromatic, such as the four-membered ring of biphenylene.
- Atom numbers of a removed molecule can no longer appear in the empty 3D view.
- **Convert 2D to 3D** and **Optimize 3D** with UFF destroyed metal complexes and reported success: cisplatin ended with both chlorines on one point, Pd(OAc)₂ with the metal 40 Å away. UFF has no parameters for many metals as they are drawn (Pt, Pd, Ni, Cu, Ru, Au and others). Such a metal and the atoms bonded to it now stay where they are, only the rest is optimized, and the status bar names the metal. The same holds for square-planar metals, which UFF bent out of shape, and in **Constrained Optimization**, where a ligand moves only to the distance or angle at the metal that a constraint asks for. **Settings > 3D Optimization Settings > Freeze Metals (UFF)**, on by default, turns this off. For a real geometry of the metal, use the PMEFF plugin.
- **Clean Up 2D** turned drawn cisplatin into transplatin, and **Convert 2D to 3D** did not tell cis from trans. The ligands of a four-coordinate metal now stay in their drawn order around it, also when a 3D MOL file is imported into the 2D editor, and that order decides which ligands stand opposite each other in the 3D structure of a square-planar metal: Pt(II), Pd(II), Ni(II) (except with four halides), Rh(I), Ir(I), Au(III) and Ag(III). If one to three bonds at the metal are wedges or hashes, it is not made square planar. A metal in a three-membered ring, as in an olefin complex, is left as it is. Complexes with chelate rings, such as platinum bis(glycinate), are no longer distorted, and complexes such as NiCl₄²⁻ no longer fail to convert in RDKit mode. A SMILES with a square-planar tag and two chelate rings is drawn as the isomer it names.
- The window no longer freezes while a force field runs (up to 10 s at a time with 470 atoms), **Halt** and closing the program react at once, and large molecules reach the minimum instead of stopping early. If a calculation does end before that, the status bar says "not converged".
- **Direct** conversion with UFF tore crowded drawings such as morphine apart and reported success: the force field got stuck where atoms lay on top of each other. It now takes small steps first, and the status bar says "not converged" if it still gets stuck.
- A running calculation could overwrite newer work. Undo and Redo now stop it, a new conversion or optimization replaces it, and an optimization is discarded if the 3D structure changed in the meantime. If the drawing was edited during a conversion, the status bar says so, also when a bond only became a dative bond.
- Halting a conversion, or a conversion that failed or was refused, lost the previous 3D structure, the constraints and the optimization method without an undo step. They now come back, and a project saved during a conversion contains them. After **Halt optimize**, 3D editing, Analysis and Export 3D are available again, and **3D Drag** no longer stays grey after a failed conversion.
- **Optimize 3D** dropped the data kept on the molecule: periodic cell, ghost-atom labels, XYZ charge and XYZ index. It now moves the atoms of the same molecule, so the 3D edit dialogs stay open and show the new values and the labels of the picked atoms, also **Constrained Optimization** with its constraints.
- Structures whose bonds were only guessed from an XYZ file could be optimized with **Ctrl+L**, or after an undo or after reopening the project, which turned benzene into cyclohexane. The protection now holds everywhere; methods of plugins can still be used. Undo steps and project files keep the mark as it was set, also by a plugin.
- **Ctrl+K** in 3D viewer mode deleted the loaded structure. It is refused there, and so is Paste. Importing SMILES, InChI or a MOL file ends viewer mode instead of drawing on a hidden canvas.
- **Constrained Optimization** refuses impossible values (distance or force constant of 0 or less, angle above 180°), offers UFF when MMFF has no parameters for the molecule, and names constraints that could not be reached.
- After the plugin of the default optimization method was removed, conversions named that method although MMFF94s had run. The default falls back to MMFF94s until the plugin is back.
- A plugin optimizer that failed left its changed coordinates in the molecule.
- Smaller ones: the formula of an invalid drawing now reads "Invalid structure" instead of keeping the old formula; Cut with only a bond selected no longer deletes it; Undo leaves a hidden 2D panel hidden; atoms drawn into a project saved without a 2D drawing no longer take the ids of its 3D atoms.
- **2D clicks**: a click that slips a few pixels no longer adds an extra, often invisible atom. Click and drag are told apart in screen pixels at every zoom, and a release on the starting atom is always a click.
- **Ring tools**: deleting the atom under the cursor and clicking without moving no longer creates bonds to the deleted atom, which made the saved project impossible to open; the same holds for a right-click on the starting atom during a drag.
- **Shortcut keys**: with the cursor over the 3D view or a toolbar, keys no longer change or delete atoms that are scrolled out of sight. Zoomed far out, hover, clicks and keys take the nearest atom. With a ring tool active, `Delete`, `1`–`3`, `W` and `D` work on the bond under the cursor. Key `4` points the new ring at the cursor.
- **Charges and radical dots** are drawn in the color of the atom symbol, so they are visible on a dark 2D background and in exported pictures. Three and four unpaired electrons are shown.
- **E/Z letter**: it is drawn on the bond instead of above it, so a click on the letter works.
- **Key `1`** pressed twice on an atom of a cyclopentane or smaller ring gives two substituents; the second press did nothing.
- **Benzene template**: placed on an atom that already has two bonds, it no longer gives a five-valent carbon where a valid ring is possible.
- **Mouse buttons**: a right-click with a ring or user template no longer draws it; two quick right-clicks leave a charge, radical or R/S label cleared; a double-click with a bond, ring or chain tool counts as two clicks instead of selecting or moving atoms.
- **User templates**: a second click at the same place no longer puts an exact copy on top of the first; a deleted or overwritten template can no longer be placed in its old form; saving a template updates the open window; closing the window keeps a tool chosen in the meantime; the overwrite question names the template that would be replaced; one damaged template file no longer disables the USER button.
- **Ctrl + sideways scrolling** no longer zooms out the 2D view.
- **Manual**: multiple selection is Ctrl + click, not Shift + click.
- On Linux, saving or exporting could replace an existing file without asking. The dialog proposed a name without extension, found no such file, and the extension was added afterwards: **Ctrl+S** and Enter on a second new drawing replaced the first `untitled.pmeprj`, and opening `aspirin.xyz` and exporting it as XYZ replaced the original. All dialogs now propose the full file name, and MoleditPy asks when a name it completed itself exists. This covers project, raw, MOL, XYZ, STL, OBJ, PNG and SVG files.
- The OBJ export replaced an existing `.mtl` of the same name without asking. It now asks, and writes the `.mtl` after the `.obj`, so a failed export leaves the old one.
- Bonds of type "any", hydrogen, quadruple or query were invisible after a 2D import, and the saved project could not be opened again. They are now drawn as single bonds and named in the status bar, and projects saved with such bonds open again.
- Importing SMILES, InChI or MOL/SDF into the 2D editor reported success even when the drawing could not keep the original. The status bar now names the atoms whose number of hydrogens changed, as in a metal hydride.
- A MOL/SDF file imported next to existing atoms could land on top of them. It is now placed to their right whatever its width, as for SMILES and InChI.
- Opening the XYZ file of a larger ion, such as a protonated peptide of ten residues, froze the window for half a minute or more. The search for bond orders is now limited, and the question for the charge appears after a few seconds at most.
- The charge in the comment line of MoleditPy's own XYZ files was ignored on reopening: the hydroquinone dianion came back as neutral quinone. Charge and multiplicity are now read, also for metal complexes, and you are asked if the charge does not fit. If MoleditPy is set to always ask, the question starts with the charge from the file.
- The XYZ export stated `chrg = 0  mult = 1` when the charge was not known, after **Skip chemistry** or for a metal complex. Unknown values, and a multiplicity that the number of electrons rules out, are now left out, and a charge typed before pressing **Skip chemistry** is kept.
- An empty or cut-off record in an SDF file hid all molecules after it, without a message. The later ones are now listed, and the damaged record is shown as unreadable.
- An XYZ file without a title line lost its first atom. Files that hold more or fewer atoms than declared, or several frames, now say so in the status bar, and a file that cannot be read names the line.
- **Export > PME Raw Format** marked the document as saved and made the raw file the current file, although it holds no plugin data. The open project and its unsaved changes now stay as they are.
- A write-protected `.pmeprj` was replaced without a message on Linux and macOS, and the STL export reported success when it could not replace a protected file. Both are now errors.
- A flat molecule exported as a 3D MOL file was read back as a 2D drawing, because the dimension code stood in the wrong columns of the header. The MoleditPy version is now in the comment line.
- 2D pictures (PNG, SVG) no longer show the selection, and the E/Z and R/S labels no longer get a black outline on a transparent background.
- `.pmeraw` files written by the old `moleditpy-linux` package open again.
- Clean Up 2D no longer turns stereocenters drawn with a wedge or hash into the other enantiomer. The wedges are redrawn for the new layout, and a wedge beside an R/S label shows what the label says.
- A stereocenter drawn as a T with the wedge or hash on its stem was read as the other enantiomer if the molecule also contained a sulfoxide, phosphate or similar group.
- Add Hydrogens and Remove Hydrogens keep every drawn stereocenter. A wedge drawn to a hydrogen moves to another bond when that hydrogen is removed, also when it is deleted by hand.
- Deleting, cutting or copying without one substituent of a stereocenter keeps its configuration, also when the wedge was drawn to that substituent: a hydrogen takes its place and another bond gets the wedge where needed. The same holds for fusing atoms, and for the `1`, `2` and `3` keys and a click with the C tool on a stereocenter, which could turn it into the other isomer. A copied part whose centers have only R/S labels gets the letters that fit it.
- R/S and E/Z labels follow an edit of elements or bonds. When a substituent is changed, deleted, fused, copied without the rest or attached with a template, a label that agreed with the drawing gets the new CIP letter, within the same undo step, and disappears when the atom is no longer a stereocenter. Before, L-alanine from SMILES extended to cysteine was built as the D isomer.
- A label on one double bond, or a wedge next to it, no longer makes the other double bonds lose their drawn cis/trans geometry in the 3D structure, in the MOL file or in Clean Up 2D. This includes double bonds whose two groups differ only in R/S, such as those of 3,5-dimethylcyclohexylidene compounds; they have no E or Z, so the drawing decides and a label there changes nothing.
- Imported double bonds are labelled with the same CIP rules that the 3D conversion uses, so for example `C/C=C(/C=C)C1CCCCC1` is no longer built as the other isomer. A project saved by an older version keeps its letters: if an E/Z letter does not fit the drawing, import the molecule again.
- The exported 2D MOL file shows an E/Z label that differs from the drawing.
- Importing a 3D MOL/SDF file into the 2D editor makes a new 2D layout, as the manual says, instead of a flat projection with atoms on top of each other.
- Importing a crowded 2D MOL file keeps the wedges of the file where newly chosen ones would lose a stereocenter (artemisinin).
- Direct mode keeps the drawn layout when a double bond has an E/Z label, uses the wedges of molecules with 100 or more atoms and bonds, and builds the drawn enantiomer far more often for a center with an implicit hydrogen.
- The second embedding attempt no longer fails for every molecule with an E double bond.
- Add Hydrogens no longer puts a new hydrogen exactly on one that is already drawn.
- **Molecule Analysis**: LogP and TPSA were wrong for some heteroaromatic molecules once the 3D structure had been optimized with MMFF. Caffeine showed 0.062 and 58.44 instead of −1.029 and 61.82. The number of hydrogen-bond acceptors no longer counts the OH of a carboxylic acid (aspirin 3, not 4).
- **Rotate 2D** takes angles of any size and up to three decimals. Before, digits were refused as soon as the number passed 360, also while the old angle was still in the field, and decimals were not possible. A typed number now replaces the angle shown, and so it does in the 3D edit dialogs (**Move**, **Translation**, **Adjust Bond Length** and others) and the charge question of an XYZ import, where a typed 2 became 0.02 and -1 became 0-1. The next number after Enter replaces the value too. **Rotate 2D** takes both a point and a comma as the decimal sign.
- Undoing a conversion left the picture of the molecule in the empty 3D view until it was touched.
- On Linux desktops that do not report a light or dark theme, a black 3D background made the toolbar icons white on a light toolbar at the next start. The icons now follow the color of the window.
- The **Toggle E/Z** tool and the `Z` and `E` keys no longer label double bonds that cannot be E or Z, such as those of ethylene and benzene, and the status bar gives the right order (Z, E, none). A label also goes when an edit leaves a bond that cannot be E or Z.
- An atom with too many bonds no longer removes the hydrogens from the labels of all other atoms (H₂O read O).
- "Ball & Stick" is no longer shown without its "&" in the 3D Style menu and the settings.
- Closing the periodic table of **Other** without a choice keeps the button of the current tool pressed, as does closing the **USER** templates, and Undo in 3D viewer mode no longer reports that a project was loaded.

### Documentation

- Plugin manual: corrected the undo example (4.2), what `get_setting()` reads (5) and when `autorun()` runs (7.2); described the order of the load handlers, failing save and load handlers, and what a plugin reload keeps (8.5).

## [5.4.0] - 2026-12-10

### Fixed

- Undo, redo and saving a project dropped the properties a plugin had recorded on the 3D molecule, such as the periodic cell (`moleditpy_cell`) that the Cell Editor, MD System Builder and the LAMMPS, GROMACS and OpenMM tools share. Any undo erased the cell, and a reopened project came back without it. The 3D molecule is now stored together with its molecule properties.
- Undo, redo and saving a project also dropped atom labels, which plugins keep on individual atoms: the ghost-atom labels (`Bq`, `H:`) placed by NICS Placer or XYZ Editor, and labels read from an input file. After an undo a ghost turned back into a plain dummy atom, and XYZ Editor's `H:` ghost into a real hydrogen. Atom and bond properties are now stored as well.

## [5.3.6] - 2026-12-08

### Changed

- Importing SMILES or InChI now gives every stereocenter the string specifies its R/S label in the 2D editor, alongside the wedges it already drew. The configuration is shown on the canvas and fixed: redrawing or flipping a wedge later no longer silently inverts it. Unspecified centers and pseudo-asymmetric (r/s) centers stay unlabelled.

### Fixed

- A molecule imported from SMILES or InChI next to existing atoms could land on top of them: it was centred a fixed 80 px right of the rightmost atom, so anything wider than about two bonds overlapped. Its left edge now starts 80 px right of the existing atoms, whatever its width.
- `moleditpy -r NAME ...` and `--list-plugins` send log records to stderr instead of stdout, from WARNING up unless debug logging is on, so a plugin's output stays readable when piped or redirected (for example `--json > out.json`). The GUI logs as before.

## [5.3.5] - 2026-12-02

### Added

- Python 3.15 support. On Python 3.15 the app installs PySide6-Essentials 6.12.1 or later (6.10 and 6.11 do not support it; 6.12.0 is excluded).

## [5.3.4] - 2026-12-02

### Fixed

- Converting a drawing to 3D could drop a stereocenter that its wedge clearly specified, when two of the center's other bonds were drawn almost on top of each other (e.g. the peroxide bridge of artemisinin in a crowded layout). The near-flat reading was taken as a request to clear the center; it now leaves the drawn wedge as it is.
- A stereocenter whose two plain bonds were drawn almost, but not exactly, in a straight line could be read inverted or dropped, depending on the installed RDKit version (e.g. tetrodotoxin and quinine laid out by RDKit 2025.9 and 2026.9). Such a center now reads by the side the line bends to, as RDKit draws and reads it; a line drawn exactly straight, as angle snapping draws it, still reads like the usual 120-degree layout.

## [5.3.3] - 2026-12-01

### Added

- **Ctrl+F** in the 2D editor fuses the two selected atoms into one. The atom with the larger atomic number survives — a carbon is removed in favour of a heteroatom heavier than carbon, a hydrogen in favour of anything heavier — with the atom drawn first winning ties, and the removed atom’s bonds are re-attached to the survivor, so fusing joins two fragments instead of leaving a duplicate atom behind.

### Changed

- The Plugin Manager now applies installs, removals and enable/disable changes when the dialog closes, like the Plugin Installer: the reload runs once on close, and only when something actually changed. Closing an unchanged dialog no longer re-runs every plugin’s `initialize()`, and a removed plugin stays loaded until the dialog closes. The **Reload Plugins** button still reloads immediately.

### Fixed

- Stereocenters could be inverted when a molecule drawn from an RDKit depiction was converted to 3D (e.g. tetrodotoxin): wedge and hash bonds pointing into a stereocenter, and stereocenters on a straight line of plain bonds, are now read the same way RDKit reads them, so the drawn isomer survives conversion.
- Wedge reading refinements: a stereocenter’s own wedge or hash now takes precedence over wedges pointing into it from neighbouring centers, and the four-neighbour fan check no longer depends on the drawing’s absolute orientation when the widest gaps tie.

## [5.3.2] - 2026-11-22

### Added

- `moleditpy --run-plugin NAME` can now run a single-file plugin, not only a package with a `__main__.py`. A single-file plugin opts in with a top-level `if __name__ == "__main__":` block and runs like `python NAME.py ARGS`: `sys.argv[0]` is the file's path and its folder is importable. The block is found by parsing the file, so `--list-plugins` runs no plugin code; it marks such plugins `[run]`.

## [5.3.1] - 2026-11-20

### Fixed

- Coordination (dative) bonds were missing from the 3D view. A MOL or SDF file opened in the 3D viewer kept its metal–ligand bonds in the molecule, but only single, aromatic, double and triple bonds were drawn; every other bond type, including dative, now draws as a single bond.
- An XYZ file containing a transition metal, lanthanide or actinide could only be loaded with **Skip chemistry**: RDKit cannot assign bond orders to those elements, so the **Import XYZ Charge** dialog failed for every charge entered. Such a file no longer asks for a charge, which would not change the result: an OK/Cancel message names the elements and says bonds will be estimated from interatomic distances, and OK loads the structure that way. The status bar notes that chemistry was skipped.
- Cancelling a dialog while opening an XYZ file reported "XYZ Load failed: Failed to create molecule from XYZ file." It now only says "Open cancelled."

## [5.3.0] - 2026-11-18

### Added

- `moleditpy --run-plugin NAME [ARGS]` (short `-r`) runs an installed plugin on its own, without opening the editor, and `moleditpy --list-plugins` lists every installed plugin, marking those that can be run this way. A package plugin opts in by shipping a `__main__.py`; it runs like `python -m NAME ARGS` with the plugin's parent folder on the import path (the working directory is unchanged), receives every argument after its name unchanged, and its exit status becomes the process's. `--safe` cannot be combined with `--run-plugin`. `--run-plugin` prints no startup banner, so a plugin's output can be piped to another program; `--list-plugins` prints it as usual.

## [5.2.3] - 2026-11-18

### Changed

- Save, Save As and the PME Project (`.pmeprj`) export no longer refuse an empty document with "Nothing to save". A project with no molecule is written with the data plugins store through their save handlers, so a plugin whose state does not depend on a molecule can be saved and reopened on its own. Saving the legacy `.pmeraw` format, which carries no plugin data, still requires a molecule.

## [5.2.2] - 2026-11-14

### Fixed

- On macOS 27 the main window never appeared with PySide6 6.10 or later: the process stayed busy repainting the 3D view. On Python 3.10 and later MoleditPy now requires pyvistaqt 0.13, which fixes the repaint loop, so a fresh `pip install -U moleditpy` gets a working combination ([#195](https://github.com/HiroYokoyama/python_molecular_editor/issues/195)).

## [5.2.1] - 2026-11-11

### Security

- Opening a legacy `.pmeraw` project no longer runs code embedded in the file. The pickle is read with a restricted unpickler that accepts only the plain containers, numbers, strings and the `PointTuple` position type a snapshot contains; any other reference is rejected with "Invalid project file format" before anything is executed. Pickle opcodes that call an object or fetch a cached `copyreg` extension are refused as well. The confirmation warning shown before opening a `.pmeraw` file remains.

## [5.2.0] - 2026-11-10

### Added

- A plugin file opener can return `False` to decline a file. The next opener for that extension, or the built-in loader, is then tried, and the file is not recorded as the open one. Until now the only way to pass a file on was to raise an exception, which logged a warning with a traceback for every file a plugin correctly left to another. Any other return value, including the `None` that existing plugins return, still means the file was handled.
- `PluginContext.moleditpy_version` gives a plugin the version of the running application.

### Fixed

- The Windows and macOS application bundles print the start-up banner in the terminal again, as does the `moleditpy` command. It was printed only by `python -m moleditpy`.
- **File > Import** with a plugin opener now shows a status bar message when the plugin fails or declines the file, instead of doing nothing.
- The start-up banner now appears immediately after argument parsing. `MainWindow` is imported lazily just before it is instantiated, so the banner is no longer delayed by the full UI import cost.

## [5.1.3] - 2026-11-05

### Fixed

- A file dragged onto the main window is always taken as a copy. Holding Shift during a drag from Windows Explorer proposes a move, and accepting that could make Explorer delete the original file. A drag that offers only a move is now refused.

## [5.1.2] - 2026-10-31

### Fixed

- Clear the recorded last optimization method when a different 3D structure replaces the current one (opening an XYZ or other file, a structure set by a plugin, or clearing the 3D view). It used to stay from the previous structure, so a project saved afterwards recorded the wrong method and plugins that check it, such as HOMA Analyzer, saw a force field that had never touched the loaded structure.
- Undo and redo now restore the optimization method together with the 3D structure, and projects keep the saved method when they are opened. An optimization that changes only the recorded method is a new undo step and marks the project as modified, and a 3D structure that cannot be restored no longer brings back its method.

## [5.1.1] - 2026-10-29

### Changed

- In Carbon (`C`) mode, clicking an existing carbon in the 2D editor now adds a new single-bonded carbon, the same as hovering over it and pressing `1`. Clicking an atom of another element still converts it to carbon.
- In atom drawing modes, a double-click now counts as two single clicks (double-clicking a carbon in C mode adds two carbons) instead of selecting the atom under the cursor.

## [5.1.0] - 2026-10-27

### Added

- Add **Edit > Adjust Charge** (Ctrl+E) below Remove Hydrogens to repair unambiguous invalid B/C/N/O formal charges using RDKit, with undo support. Preserve valid existing charges, radicals, and ambiguous cases without changing bonds or adding hydrogens.

### Tests & CI

- Give the fresh-process Qt binding integration test time to reach its own 60-second subprocess deadline and clean up, instead of interrupting cold macOS native-library imports at the runner's 30-second default.

### Documentation

- Clarify that Plugin Installer SHA-256 verification confirms each downloaded file is unchanged from the reviewed version recorded in the official registry, and blocks installation on a mismatch.

## [5.0.3] - 2026-10-24

### Changed

- Permit RDKit 2026.9 after validating the complete test suite and native rendering with PySide6 6.11.2. Retain the PySide6 6.12 exclusion and Python <3.15 requirement pending upstream Qt and VTK compatibility.

### Tests & CI

- Share identical headless rendering stubs and unit/integration Qt teardown fixtures, remove unused test imports, and document coverage-preserving test maintenance. Retain all existing test cases and assertions.
- Organize unit tests into component directories, replace vague historical filenames, and discover nested tests from all five tiers in the assertion catalog.
- Restore module state after the plugin import-fallback test so component ordering cannot affect later tests. Report ordinary test-runner failures immediately and include Full-GUI failures in the final exit status.
- Wait for the zoom coalescing signal instead of a fixed delay, and retain menu-test wrappers through explicit native teardown to avoid timing- and garbage-collection-sensitive checks.

### Fixed

- Validate project geometry before replacing the document, so malformed JSON and raw projects preserve the open molecule, history, and plugin state.
- Cancel active conversion workers and defer application close until their native threads finish, keeping the UI responsive during shutdown.
- Replace invalid built-in settings with safe defaults while retaining plugin preferences, and clamp extreme geometry inputs before converting slider values.

- Keep each actor's geometry separate when exporting meshes with mixed cell and point colors to OBJ/MTL.
- Preserve original XYZ pseudo-atom symbols in file and plugin exports instead of replacing them with a wildcard.

- Preserve R/S annotations when saving, previewing, and placing user templates, including replacement of the attachment atom.
- Invalidate molecule-bound tools when a plugin replaces the active molecule through its public context API.

- Reject non-finite XYZ coordinates and invalid, fractional, or overflowing import charges before they reach molecular calculations.
- Reject plugin-folder installations that would delete their own source or recursively copy a directory into itself.

- Close axis-alignment dialogs when undo, file import, or calculation replaces their molecule, preventing a missing-method crash and edits to a stale structure.

- Fall back to valid 3D label defaults when settings contain container-valued font families, non-finite or overflowing numbers, or malformed color strings, preventing rendering and settings-dialog crashes.

- Preserve native Zenodo draft metadata and resume failed archives by draft ID. Check published versions and asset checksums before creating a draft, and stop on release-asset download errors.

---

## [5.0.2] - 2026-10-21

### Fixed

- Release the objects behind a 2D-to-3D conversion or 3D optimization only after Qt has deleted them. The result receiver was dropped inside its own queued slot call, so PySide6 destroyed it while Qt was still delivering the event, which could corrupt the heap and crash the application.

### Documentation

- Document optional `PLUGIN_LICENSE`, registry license precedence and supported Python/OS metadata in the plugin development manual.

---

## [5.0.1] - 2026-10-20

### Fixed

- Retain the exclusive 3D style action group and synchronize its check marks when a style is selected from code or a plugin, including Python 3.9 / PySide6 6.9 environments.

### Tests & CI

- Exercise native Qt style selection and dynamically registered plugin styles across the existing Windows, Linux and macOS test matrix.

---

## [5.0.0] - 2026-10-19

### Changed

- Release the MoleditPy 5 migration as stable: PySide6-Essentials, LGPL-3.0-or-later, a unified package on Windows/macOS/Linux, Python 3.9–3.14 support, and no Open Babel core dependency. See the alpha entries below for the complete migration details.

### Documentation

- Align the bilingual manuals and Wiki with MoleditPy 5, clarify plugin trust and download-hash limits, and document current and historical plugin compatibility.

### Fixed

- Keep user-template preview scenes owned by their thumbnail widgets so PySide6 does not destroy them after creation, leaving saved molecular templates blank.

---

## [5.0.0a2] - 2026-10-19

### Fixed

- Parent the UI manager and its interactor watchdog timer to the application window so native window destruction also stops the timer, preventing callbacks into a deleted window and a Linux/Python 3.12 Qt event-loop crash.

### Documentation

- Keep standard PyPI installation commands in the README, website and manuals, without alpha-specific or temporary publication instructions. Correct standalone asset links, PySide6/LGPL website labels and CI/rendering descriptions; keep English/Japanese guidance consistent.
- Document manual plugin workflow selection of a MoleditPy branch, tag or full commit SHA through `moleditpy_ref`, separately from the main app's published-package version input.

### Tests

- Restore the PyQt6 entry in the core layer's forbidden-Qt-import guard after the binding migration duplicated PySide6.
- Verify that native window destruction also destroys its UI manager and active interactor watchdog timer. Derive the Windows executable smoke check's expected version from package metadata.

---

## [5.0.0a1] - 2026-10-18

### Changed
- Migrate the application, plugin examples and test/build tooling from PyQt6 to PySide6-Essentials, with GUI-thread delivery of calculation results.
- License the core under LGPL-3.0-or-later and explicitly permit independently developed plugins under any license; preserve existing plugin licenses.
- Keep replaceable Qt shared libraries and ship license notices, source/build manifests and replacement instructions with frozen bundles.
- Use the same `MoleditPy` package on Windows, macOS and Linux, with Python 3.9–3.14 support. Python 3.9 uses Qt 6.9; newer interpreters use Qt 6.10–6.11.
- When upgrading an existing environment, uninstall `moleditpy-linux` and `openbabel-wheel` before installing MoleditPy 5.

### Removed
- Remove Open Babel dependencies, bundled libraries, conversion fallback and built-in force fields from the core; Fallback now tries RDKit then Direct mode.
- Retire the separate `MoleditPy-linux` source tree and its build and publishing workflows.

### Fixed

- Deliver calculation callbacks on the GUI thread and retain worker threads until they finish.
- Destroy test widgets and deliver deferred deletions before Python shutdown, avoiding native Qt destruction after event filters have been released.
- Cancel deferred startup and import redraws when their window is destroyed, and give submenu widgets explicit native parents.
- Preserve Python 3.9 compatibility in molecular geometry and drawing operations by avoiding Python 3.10-only `zip` arguments.
- Exclude Qt 6.12 after reproducing native `QGraphicsScene` reference-count corruption on Linux/Python 3.10–3.11; Qt 6.11.2 passes the same standalone add/remove probe.

---

## [4.13.0] - 2026-10-15

### Added

- **R/S labels for stereocenters.** A new 'Toggle R/S' tool (R⇌S icon, between Dash and E/Z in the toolbar) sets the configuration of a stereocenter directly: click an atom to cycle R -> S -> unspecified, right-click to remove the label, or hover the atom and press `R` in any mode. The label is drawn next to the atom as "(R)"/"(S)".
- The label takes priority over the wedges and hashes at that atom, the same way E/Z labels take priority over the 2D geometry of a double bond. 3D conversion, the Stereochemistry Check and MOL export (`File` > `Export` > `2D Formats` > `MOL File...`) all use the labelled configuration; it is written out as wedges, so other programs read it too.
- Where the labelled atom already has wedges or hashes that read the other way, they are redrawn to match the label (swapped wedge <-> hash, or for an ambiguous drawing one redrawn and the rest made plain). An atom drawn with plain bonds keeps them; the label alone sets its configuration. Atoms that are not stereocenters cannot be labelled.
- Labels are kept by undo/redo, copy/paste and project files (`.pmeprj`). Only labelled atoms gain an `"rs"` field, so files without labels are written exactly as before; earlier versions open files with labels and ignore them.

---

## [4.12.1] - 2026-10-15

### Fixed

- The 3D orientation axes are drawn, and the console no longer logs `vtkOrientationMarkerWidget: The interactor must be set prior to enabling/disabling widget`. The axes widget was attached to the Qt widget rather than its VTK interactor, which current VTK rejects; the failure was swallowed, leaving a widget with no interactor that the next settings apply tried to disable.

---

## [4.12.0] - 2026-10-15

### Added

- The Stereochemistry Check after 3D conversion now also lists stereocenters whose wedges are drawn ambiguously (for example a wedge and a hash on opposite bonds), marked "ambiguous". RDKit ignores such wedges with only a console warning, so the 3D configuration was silently arbitrary.

### Fixed

- A stereocenter with an implicit H whose two plain bonds are drawn in a straight line (a T-shape, as angle snapping produces, e.g. a wedged Cl on the middle carbon of a straight C-C-C) no longer converts to the wrong isomer. RDKit read this drawing as "ambiguous stereochemistry" or inverted it, while the same drawing bent by a few degrees read correctly. Wedges and hashes are now read as a chemist reads them (plain bonds in the plane, a wedge toward the viewer, the implicit H opposite); when that reading is unambiguous and RDKit disagrees, the center is re-wedged for RDKit on the same coordinates. Drawings RDKit already reads correctly are unchanged.
- A deferred fit-to-view (scheduled after loading a file or project) that fires after the window has closed no longer raises `RuntimeError: wrapped C/C++ object ... has been deleted`; it is skipped.

---

## [4.11.5] - 2026-10-12

### Fixed

- Loading an XYZ file no longer shows the "unsaved changes" dialog twice. `load_xyz_file()` is a pure parser helper; the guard belongs only in its high-level callers (`load_xyz_for_3d_viewing`, `show_xyz_data`). The redundant check inside `load_xyz_file()` was introduced in PR #157 when the guard was promoted to the entry-point level.

---

## [4.11.4] - 2026-10-09

### Fixed

- Close molecule-bound geometry dialogs when undo, redo, import, or a calculation replaces their molecule, preventing obsolete geometry from being drawn or saved.
- Run constrained optimization on a private molecule copy; discard canceled or stale results, retain interrupted workers until they finish without blocking dialog close or undo, and record accepted coordinates in undo history. Application close waits asynchronously for pending minimization.
- Cancel deferred geometry label and rendering refreshes when their dialog closes.
- Fuse templates using the actual directional wedge/dash bond key and roll back partial template edits when insertion fails.
- Use RDKit's supported bounds-matrix embedding API when the initial 3D embedding fails.
- Honor unsaved-change cancellation for XYZ file and text imports; viewer-only XYZ and MOL/SDF imports now initialize undo history with the imported geometry.
- Rebuild atom connectivity when restoring undo states or projects, including isolated atoms.
- Release deleted 2D scene items and drag references when clearing or replacing a document.

### Tests & CI

- Add 42 regression cases for import cancellation and undo baselines, restored connectivity, scene reset, RDKit fallback embedding, stale geometry dialogs, constrained optimization cancellation and worker lifetime, and transactional template insertion. Include real deferred refresh callbacks, mirror invalidation, optimization restart, duplicate-start prevention, cancellation before and between minimization chunks, and responsive close/undo with a blocked worker, including dialog destruction and deferred application shutdown.

### Documentation

- Explain geometry dialog replacement and constrained optimization cancellation in the English and Japanese manuals and wiki.

---

## [4.11.3] - 2026-10-08

### Security

- Reject unsafe plugin ZIP member paths and symbolic links before cleanup or extraction, and confine installation paths to the selected plugin directory.

### Fixed

- Halt pending calculations when resetting or opening a document so old results cannot replace its 3D structure; stale errors no longer reset a newer calculation's controls.

- Preserve each submitted molecule's original atom IDs through 3D optimization, including reopened projects, without reusing a previous conversion's mapping.

- Preserve explicit wedge/dash stereochemistry adjacent to E/Z-labelled double bonds regardless of bond insertion order.

- Undo and redo now mark the document as modified and update its title, so changing history after a save cannot bypass the unsaved-changes warning.
- Project JSON saves now use an atomic replacement, preserving existing files if serialization, writing, or replacement fails. Saving through a symbolic link updates the linked project, and an overwritten project keeps its file permissions.
- The 2D rotation slider now supports the same ±360° range as the spinbox, preventing angles beyond ±180° from being clamped.

### Tests & CI

- Cover adjacent wedge/E/Z labels in both bond orders, atom ID restoration through the real calculation worker, and stale results after document reset or a new calculation.

- Add plugin archive security regressions, full-range rotation and saved-document undo/redo regressions, and verify GUI project saving against a real temporary file.

### Documentation

- Record GPT-6 Astra and GPT-6.1 Sol assistance in `docs/AI_USAGE.md`.

---

## [4.11.2] - 2026-10-07

### Changed

- Dependencies: allow pyvista 0.49 and pyvistaqt 0.13 (`pyvista < 0.50`, `pyvistaqt < 0.14`).

---

## [4.11.1] - 2026-10-01

### Added

- Plugin API: `Plugin3DController.set_atom_colors()` and `set_bond_colors()` apply many 3D color overrides with a single redraw. The per-item `set_atom_color()` / `set_bond_color()` redraw the whole molecule on every call, which made coloring a few hundred bonds take long enough to time out.

---

## [4.11.0] - 2026-09-23

### Added
* **Choose the structure in a multi-molecule SDF**: Import and Open of an SDF used to take its first record silently. A file with more than one record now opens a selector, like the Open Babel Conversion Tool plugin's: every record is listed as number, name and formula, the first readable one preselected. Records RDKit cannot read are listed greyed out, so the numbering matches the file. The chosen record keeps its data fields and the CP932/EUC-JP encoding fallbacks; Cancel loads nothing and shows no error.
* **Stereo check after 3D conversion**: every stereocenter drawn with a wedge or hash (R/S) and every E/Z-labelled double bond is compared with the 3D result. If any comes out inverted or lost, a non-modal, always-on-top **Stereochemistry Check** window lists each one (drawn vs 3D configuration) and asks the user to flip them manually; while it is open the 3D view shows chiral and E/Z labels, the wrong ones in red. Settings → 3D Scene → Stereo Check: *Check After 3D Conversion* (on by default) and *Check After 3D Optimization* (off by default). The comparison is CIP-based and lives in the UI-free `core/stereo_check.py`; it takes about 0.5 ms for tetrodotoxin (9 centers) and is skipped entirely when nothing is wedged or labelled.
* **3D Labels settings tab**: every 3D label can be styled — Atom Info (Index, Original ID, XYZ Index, Element Symbol, Coordinates), Stereo (Chiral R/S, E/Z) and Tool (Selection, Measurement, Constraint) labels each have their own color, and all share one font size, background color, background opacity (0 = transparent), font (Arial / Courier / Times) and bold/italic style. Default colors are the previous ones. The shared size defaults to 18 pt, which most labels already used; chiral labels (20 pt), measurement labels (16 pt) and the dialogs' selection and constraint labels (12 pt) now start at 18 pt too. malformed values in a hand-edited settings file fall back to the defaults.

### Fixed
* **E/Z labels came out inverted on tri- and tetrasubstituted alkenes**: a Z or E label was applied relative to the first heavy neighbor on each end of the double bond, not the CIP-higher one. Where they differ — CH₃C(Cl)=CHCH₃ picks the methyl over Cl — the 3D structure had the opposite configuration to the label. Labels are now checked against the CIP descriptor and flipped where needed, both in the 2D-to-3D pipeline and in the worker's `M  CFG` fallback.
* **An E/Z label inverted a wedged stereocenter in 3D**: When any double bond carried an explicit E/Z label, the 2D layout sent to 3D generation was rebuilt from scratch, but the wedge and hash bonds were carried over unchanged onto the new coordinates, where they could encode the opposite configuration. The same drawing converted to one enantiomer without the label and the other with it. Wedges are now read into chiral tags first and re-drawn on the new layout.
* **Settings save could raise on exit**: `save_settings` did not catch `OSError`, so a read-only, locked or full settings location raised out of the save instead of being logged.
* **A settings file that is not a JSON object stopped startup**: if `~/.moleditpy/settings.json` held valid JSON that is not an object (for example `[]` or `null`), the app exited before opening a window. It now starts with the default logging settings.
* **`--install-plugin` without a terminal**: when stdin is piped or closed, the confirmation prompt ended in a traceback. The install is now aborted cleanly.
* **Opening Settings lowered some 3D values**: slider-backed values such as a bond radius of 0.29 or a light intensity of 0.57 were read back one step lower (0.28, 0.56) each time the Settings dialog was opened and closed with OK or Apply. Values now round-trip unchanged.
* **About dialog easter egg ignored Cancel**: right-clicking the About icon asks about unsaved changes before loading its demo molecule, but choosing Cancel still added the molecule to the open drawing and converted it to 3D. Cancel now leaves the document alone.
* **Molecule Analysis formula for XYZ files**: for a structure loaded from XYZ, the formula used a fixed element order (C, H, N, O, P, S, F, Cl, Br, I), so chloroacetonitrile read C2H2NCl instead of the C2H2ClN shown for the same molecule from a MOL file. It now uses RDKit's order: C, then H, then the rest alphabetically.
* **CPK element colours were not saved**: a colour changed in *Settings → CPK Colors* applied at once but was lost on restart. The dialog marked the wrong object as having unsaved settings, so saving skipped it.
* **Bond Length, Angle and Dihedral undid moves made while they were open**: these dialogs build each change from positions saved when the atoms were picked or the slider was pressed. Because they stay open alongside the main window, an optimization, an undo or another geometry dialog could move atoms in the meantime, and the next Apply or slider change silently put those atoms back. The saved positions are now re-taken when the molecule was changed elsewhere.
* **Plugin Manager: failed removal was silent**: when a plugin file or folder could not be deleted (locked by another process, read-only), the error was only logged. The dialog now shows it.
* **Translate Atoms: Enter on the Absolute tab**: Enter was wired to the Delta tab's Apply button, so on the Absolute tab it did nothing, or ran a delta translation left enabled from before a tab switch. It now applies the tab that is showing.
* **`nan`/`inf` accepted as geometry values**: the 3D edit dialogs (Translation, Move Group, Move Selected Atoms, Bond Length, Angle, Dihedral, Constrained Optimization force constant and table cells) parsed input with `float()`, which accepts `nan` and `inf`, so typing one moved atoms to NaN or infinite coordinates. Such input is now rejected with the dialog's invalid-number message.
* **Clearing an E/Z label could fail after a wedge flip**: flipping a wedge or hash (clicking it again, or pressing W/D) or changing a stereo bond's order re-keyed the bond in the data model but left the old key in the scene's bond index; right-clicking to clear an E/Z label could then look the bond up by the stale key and fail. The scene index now follows every re-key, and the E/Z clear looks the bond up in the data model directly.
* **3D E/Z labels showed `?`**: a double bond whose 3D configuration differed from its 2D E/Z label was labelled `?` instead of its real configuration. E/Z labels are now read from the 3D coordinates with the same CIP labeller as the stereo check, so each shows the actual 3D E or Z (in red when it differs from the drawing); `?` remains only for a bond whose E/Z is lost entirely in 3D.
* **Plugin optimization failure ran the stereo check**: plugin optimizers now report success explicitly, and failed callbacks keep their failure status instead of immediately running the post-optimization stereochemistry check.
* **Malformed clipboard fragments could be pasted partially**: the entire atom and bond payload, including bond indexes, is now validated before any scene item is created.
* **Opening a corrupt project wiped the open document**: Open Project cleared the canvas before reading the file, so picking a corrupt `.pmeprj`/`.pmeraw` or a non-project file left an empty, untitled document behind the error. The file is now read and validated first; the document is cleared only once it is known to load.
* **Blank SMILES reported success**: Import SMILES with only spaces reported *Successfully loaded from SMILES.* and added an empty undo step, because RDKit parses an empty string as an empty molecule. It now reports that the string was empty.
* **Plugins that failed to import disappeared**: a plugin with a syntax error or a missing dependency was left out of the Plugin Manager altogether, so nothing showed why it was missing, and the Plugin Installer listed it as not installed. It is now listed with the status *Error (Load): …* (in red) and its metadata, and its half-imported module is removed from `sys.modules`.
* **Export to an unwritable location**: SVG export said *2D view exported to …* even when the file could not be created (the painter failed silently), and a permission or disk error during STL, color STL or 3D PNG export escaped as an unhandled exception. Both are now reported in the status bar.
* **User templates**: one unreadable template file (not UTF-8, or JSON that is not an object) stopped the Templates dialog from listing any file after it, or crashed it; such files are now skipped on their own. A template name containing `/`, `\`, `:` or other characters not allowed in file names failed to save, and `..` could write outside the templates folder; those characters are now replaced with `_`. Templates are listed in file-name order.
* **2D atom font rewritten by opening Settings**: when the saved atom label font (Arial by default) is not installed, as on many Linux systems, the font list shows a substitute, and pressing OK saved that substitute although nothing was changed. The saved font is now kept until the user explicitly activates a font, including re-selecting the displayed substitute.

### Changed
* **Plugin API type hints** (annotation only, no behavior change for plugins): `PluginContext.current_mol` / `current_molecule`, `draw_molecule_3d`, `show_xyz_data` and the `register_optimization_method` / `register_3d_style` callback signatures now name `rdkit.Chem.Mol` instead of `Any`. RDKit is imported for type checking only, so importing `plugin_interface` still does not require it.
* **Narrower exception handling in `PluginContext`**: `mark_project_modified` and `to_xyz_block` caught every `Exception`, which also hid programming errors inside the host; they now catch only the attribute/runtime/value errors those calls can raise.

---

## [4.10.3] - 2026-09-23

### Fixed
* **Disabled plugins lost their name**: A plugin that declares no `PLUGIN_NAME` was listed under its file name once disabled, so every disabled package plugin showed as `__init__.py` — indistinguishable from the others, and no longer findable through the search box that is the way back to re-enabling it. Fixed at its source, so the `--install-plugin` and drag-and-drop install confirmations name the folder too.
* **Remove Plugin acted on a hidden row**: Qt keeps a row current after the search box hides it, so Remove Plugin stayed enabled and aimed at a plugin the filtered list no longer showed. The selection is now cleared with the row.
* **Plugin re-discovery ran behind the open dialog**: `PluginManagerWindow` applied its preferences — re-running every plugin's `initialize()` — before closing, so a plugin raising its own dialog would be blocked behind the window that was closing.
* **SDF data fields were discarded on import**: Reading an SDF as a bare MOL block parsed the atoms and dropped every `> <TAG>` field. SDFs now go through a stream, which keeps both the data fields and the CP932/EUC-JP encoding fallbacks.
* **CP932 gaiji decoding**: Preserve F0-lead CP932 private-use gaiji characters instead of replacing them with a later CP1252 decoding.
* **Folder plugin install note**: The drag-and-drop confirmation overwrote its own "Folder Plugin / Category" note with the parsed metadata instead of extending it.

### Tests & CI
* Regression tests for each of the above, plus coverage for the MOL-to-scene bond stereo mapping (wedge, hash, E and Z) and the `load_xyz_block` / `show_xyz_data` entry points.
* Pinned lint toolchain bumped to ruff 0.16.8, mypy 2.3.1 and pylint 4.0.8. The previous ruff pin had drifted far enough that formatting locally produced a diff CI would reject.
* Ruff now runs clean over `scripts/` and `tests/` as well, which CI does not gate. That found four defects, including a backslash inside an f-string that is a `SyntaxError` on the 3.9 floor this project runs a CI leg against.

---

## [4.10.2] - 2026-09-21

### Added
* **Plugin Manager Search Box**: Added real-time search filtering in the Plugin Manager to filter plugins dynamically by name, author, location/path, status, or description.
* **Separated Enabled Column**: Separated the plugin enable/disable toggle from the Status column into a dedicated, cleanly centered "Enabled" column, restoring native OS checkbox styling (with a white checkmark inside) and distinct colored status labels.
* **AGENTS.md**: Added `AGENTS.md` at the repository root redirecting to `CLAUDE.md`.

---

## [4.10.1] - 2026-09-21

### Fixed
* **macOS Plugin Manager layout**: Rendered plugin status toggles as explicit checkbox widgets so they remain horizontally aligned instead of stacking at the top of the table cell.

---

## [4.10.0] - 2026-09-21

### Added
* **Plugin disabling**: Added Plugin Manager checkboxes with persistent disabled_plugins.json settings applied on dialog close and next launch.

---

## [4.9.3] - 2026-09-09

### Changed
* **Brand Color**: Standardized "MoleditPy Blue" as `#3577F7`. The nitrogen atom's default CPK color now uses this exact value (previously `#3377FF`). See `docs/BRAND_COLOR.md`.

---

## [4.9.2] - 2026-09-06

### Changed
* **UI Refinements**: Unified the 3D Scene and Ball & Stick color setting buttons to `60x24` to match the 2D Settings tab, added missing "2D Cleanup Settings" and "3D Scene Settings" title labels, and increased the initial height of the settings dialog.

### Fixed
* **macOS Menu Issues**: Disabled Qt's native macOS heuristic for "Settings...", "About", and "Quit" actions so they remain within the application's expected dropdown menus instead of being hijacked by the Apple menu.
* **macOS Layout Discrepancies**: Standardized `QFormLayout.FieldGrowthPolicy` globally to `AllNonFixedFieldsGrow` across all settings tabs, ensuring sliders and form fields correctly expand to the full dialog width on macOS.

---

## [4.9.1] - 2026-09-04

### Fixed
* **Non-UTF-8 XYZ/MOL/SDF Import**: XYZ, MOL, and SDF file imports now fall back through common non-UTF-8 encodings (UTF-8 BOM, Shift-JIS/CP932, EUC-JP) instead of failing outright with `UnicodeDecodeError`, or silently mangling text, on files containing Japanese (or other non-UTF-8) comment/title text ([#133](https://github.com/HiroYokoyama/python_molecular_editor/pull/133)).

### Changed
* **Lint Toolchain & Type Annotations**: Added a per-module mypy override for `moleditpy.ui.custom_qt_interactor` to allow untyped `pyvistaqt` interactor subclassing without local errors ([#130](https://github.com/HiroYokoyama/python_molecular_editor/pull/130)).

### Documentation
* **AI Usage Documentation**: Added Gemini 3.7 Flash to Google AI models list in `docs/AI_USAGE.md` ([#131](https://github.com/HiroYokoyama/python_molecular_editor/pull/131)).
* **Contributing & Logging Guidelines**: Clarified log and traceback submission channels (console output, Error Dialog details, and optional `~/.moleditpy/moleditpy.log`) in `CONTRIBUTING.md` ([#131](https://github.com/HiroYokoyama/python_molecular_editor/pull/131)).
* **Test Inventory**: Documented previously unlisted test files across `tests/unit/README.md`, `tests/integration/README.md`, and `tests/e2e/README.md` ([#131](https://github.com/HiroYokoyama/python_molecular_editor/pull/131)).

---

## [4.9.0] - 2026-08-30

### Added
* **2D Cleanup Settings Tab**: Introduced a dedicated "2D Cleanup" settings tab exposing RDKit depiction layout options for `Clean Up 2D` (`Ctrl+J`), including:
  * Prefer CoordGen algorithm
  * Canonical orientation
  * Use ring templates
  * Straighten bonds
  * Avoid clashes ([#129](https://github.com/HiroYokoyama/python_molecular_editor/pull/129)).
* **CI Codecov Integration**: Added coverage uploading to Codecov in the GitHub Actions workflow ([#129](https://github.com/HiroYokoyama/python_molecular_editor/pull/129)).

### Changed
* **2D Coordinate Normalization**: `optimize_2d_coords` now normalizes bond lengths to a consistent target across both CoordGen (~1.0 Å) and the default generator (~1.5 Å) ([#129](https://github.com/HiroYokoyama/python_molecular_editor/pull/129)).
* **Default 2D Style Tuning**: Updated default 2D rendering parameters to heavier, clearer defaults (bond width 2.0 pt, atom font size 10 pt) ([#129](https://github.com/HiroYokoyama/python_molecular_editor/pull/129)).

### Fixed
* **Atom Font Initialization**: Fixed default atom font application upon atom creation in the 2D canvas ([#129](https://github.com/HiroYokoyama/python_molecular_editor/pull/129)).
* **RDKit Type Annotations**: Silenced platform-specific RDKit overload type warnings ([#129](https://github.com/HiroYokoyama/python_molecular_editor/pull/129)).

---

## [4.8.3] - 2026-08-29

### Changed
* **Lint Toolchain Alignment**: Pinned exact toolchain versions in `requirements-lint.txt` (`mypy`, `ruff`, `pylint`) and targeted mypy at Python 3.13 ([#128](https://github.com/HiroYokoyama/python_molecular_editor/pull/128)).
* **CI Linting Workflows**: Standardized CI checks to run `ruff format --check`, `ruff check`, and multi-platform `mypy` (win32, linux, darwin) alongside pylint ([#128](https://github.com/HiroYokoyama/python_molecular_editor/pull/128)).

### Fixed
* **PyInstaller Frozen Packaging**: Bundled `rdkit.ForceField` in frozen application distributions to ensure energy minimization and conformation generation work in standalone binaries ([#128](https://github.com/HiroYokoyama/python_molecular_editor/pull/128)).
* **Type Safety Cleanups**: Resolved type errors across core modules, eliminated unneeded `# type: ignore` directives, and refreshed coverage and pylint reports ([#128](https://github.com/HiroYokoyama/python_molecular_editor/pull/128)).

---

## [4.8.2] - 2026-08-28

### Fixed
* **Direct 2D-to-3D Coordinate Conversion**: Centred, rescaled, and de-stretched direct 2D-to-3D conversion conformers. Previously, canvas pixel coordinates mapped directly to 3D space, causing structures drawn off-centre to appear far from the 3D origin ([#126](https://github.com/HiroYokoyama/python_molecular_editor/pull/126)).
* **3D Bounding Box Accuracy**: Bounding box calculations in direct conversion now accurately reflect actual conformer geometry ([#126](https://github.com/HiroYokoyama/python_molecular_editor/pull/126)).

### Documentation
* Regenerated test assertion catalog and coverage reports ([#126](https://github.com/HiroYokoyama/python_molecular_editor/pull/126)).

---

## [4.8.1] - 2026-08-22

### Added
* **Plugin Menu Header Slot**: Enabled plugins to request placement in the top-level Plugin menu header slot ([#125](https://github.com/HiroYokoyama/python_molecular_editor/pull/125)).

### Changed
* **Valence-Aware Template Fusion**: Planned fused template bond orders in a single valence-aware pass, preventing fused ring placements from violating atomic valence limits ([#125](https://github.com/HiroYokoyama/python_molecular_editor/pull/125)).
* **Plugin Menu Lifecycle**: Improved plugin menu tear-down to properly destroy menu objects and prevent menu bar leaking on uninstalls or reloads ([#125](https://github.com/HiroYokoyama/python_molecular_editor/pull/125)).

### Fixed
* **Template Ghost Parity**: Synchronized template ghost preview graphics with actual placement geometry, bond trimming, and Kekulé rotations ([#125](https://github.com/HiroYokoyama/python_molecular_editor/pull/125)).
* **Menu Dividers and Clear All Zoom**: Fixed plugin menu separators, ordering inconsistencies, and viewport zoom resets on "Clear All" ([#125](https://github.com/HiroYokoyama/python_molecular_editor/pull/125)).

---

## [4.8.0] - 2026-08-21

### Added
* **About Image 3D Build**: Added shortcut to construct the 2D molecule structure in 3D directly from the About dialog image ([#124](https://github.com/HiroYokoyama/python_molecular_editor/pull/124)).

### Changed
* **Template Atom Replacement**: Clicking an existing atom when placing a user template now replaces it with the template's first atom (preserving element, charge, and radical) instead of retaining the original element ([#124](https://github.com/HiroYokoyama/python_molecular_editor/pull/124)).
* **Toolbar Mode Clarity**: Highlighted active template buttons across multiple toolbars and allowed exiting template mode via `Escape` ([#124](https://github.com/HiroYokoyama/python_molecular_editor/pull/124)).

### Fixed
* **Ghost Rendering Parity**: Rendered 2D template ghost previews using native `AtomItem` and `BondItem` widgets, matching real placement font settings and implicit hydrogen labels ([#124](https://github.com/HiroYokoyama/python_molecular_editor/pull/124)).
* **Test Isolation**: Isolated test suite executions from user configurations in `~/.moleditpy` ([#124](https://github.com/HiroYokoyama/python_molecular_editor/pull/124)).

---

## [4.7.2] - 2026-08-21

### Added
* **macOS Application Packaging**: Added automated build and publishing of macOS `.app` bundles in the release workflow ([#123](https://github.com/HiroYokoyama/python_molecular_editor/pull/123)).

### Fixed
* **OBJ/MTL Export UTF-8 Encoding**: Explicitly specified UTF-8 encoding when writing OBJ and MTL text files, preventing broken material references on non-UTF8 system locales (e.g. cp932) ([#123](https://github.com/HiroYokoyama/python_molecular_editor/pull/123)).
* **Export Error Handling**: Surfaced OBJ/MTL file write errors (read-only directories, permissions) via status bar alerts instead of unhandled exceptions ([#123](https://github.com/HiroYokoyama/python_molecular_editor/pull/123)).
* **Release Tag Validation**: Guarded release CI workflow from building missing tags ([#123](https://github.com/HiroYokoyama/python_molecular_editor/pull/123)).

---

## [4.7.1] - 2026-08-15

### Added
* **Plugin File Context API**: Added `PluginContext.set_current_file()` allowing plugins to update the active document filename after open/save operations ([#122](https://github.com/HiroYokoyama/python_molecular_editor/pull/122)).
* **Plugin Metadata**: Documented `PLUGIN_OPTIONAL_DEPENDENCIES` convention for plugin authors ([#122](https://github.com/HiroYokoyama/python_molecular_editor/pull/122)).

### Changed
* **Release Guard**: Prevented release packaging workflows when version strings disagree with `main` ([#122](https://github.com/HiroYokoyama/python_molecular_editor/pull/122)).
* **Zenodo Metadata**: Normalized legacy license identifiers prior to Zenodo metadata submission ([#122](https://github.com/HiroYokoyama/python_molecular_editor/pull/122)).

### Fixed
* **Linux E2E Package Name**: Resolved e2e test failures where `moleditpy` package name was hardcoded on Linux ([#122](https://github.com/HiroYokoyama/python_molecular_editor/pull/122)).

---

## [4.7.0] - 2026-08-11

### Changed
* **Zoom Gesture Performance**: Coalesced zoom re-indexing to execute once per gesture, improving responsiveness during pinch and wheel operations ([#121](https://github.com/HiroYokoyama/python_molecular_editor/pull/121)).
* **Code Cleanups**: Cleaned all remaining MyPy type issues and pruned redundant `hasattr` checks ([#121](https://github.com/HiroYokoyama/python_molecular_editor/pull/121)).

### Fixed
* **Headless .pmeraw Warning**: Removed blocking confirmation dialog on `.pmeraw` file loads under `MOLEDITPY_HEADLESS` ([#121](https://github.com/HiroYokoyama/python_molecular_editor/pull/121)).
* **Zoomed Hit Detection**: Tightened atom and bond hit-detection boxes at high zoom levels ([#121](https://github.com/HiroYokoyama/python_molecular_editor/pull/121)).

---

## [4.6.1] - 2026-08-08

### Changed
* **Chain Tool Refinements**: Refactored chain drawing logic for tighter endpoint snapping using `find_atom_near` ([#120](https://github.com/HiroYokoyama/python_molecular_editor/pull/120)).

### Fixed
* **Test Teardown Race**: Ensured full-GUI VTK plotter guard cleanup outranks `pytest-qt` teardown hooks ([#120](https://github.com/HiroYokoyama/python_molecular_editor/pull/120)).

---

## [4.6.0] - 2026-08-07

### Added
* **Interactive Chain Drawing Tool**: Added interactive continuous aliphatic chain tool with real-time cursor preview and automatic joining to hovered atoms ([#118](https://github.com/HiroYokoyama/python_molecular_editor/pull/118)).
* **Live Atom Count Badge**: Added real-time floating badge displaying the number of atoms currently being drawn by the chain tool ([#118](https://github.com/HiroYokoyama/python_molecular_editor/pull/118)).

---

## [4.5.2] - 2026-08-05

### Added
* **Full-GUI Test Tier**: Introduced `tests/gui/` full-GUI test suite executing real VTK/PyVista rendering and end-to-end benzene synthesis pipelines in headless CI ([#116](https://github.com/HiroYokoyama/python_molecular_editor/pull/116)).

### Changed
* **OS Theme Query Caching**: Cached system theme detection queries to avoid repetitive IPC latency ([#117](https://github.com/HiroYokoyama/python_molecular_editor/pull/117)).

### Fixed
* **First Heteroatom UI Stutter**: Resolved initial UI freeze when placing the first N/O heteroatom by warming up `QFontMetricsF` during startup rather than on the first canvas click ([#117](https://github.com/HiroYokoyama/python_molecular_editor/pull/117)).
* **CI Dev Branch Triggers**: Configured GitHub Actions CI workflows to run across all `dev-*` branch pushes ([#117](https://github.com/HiroYokoyama/python_molecular_editor/pull/117)).

---

## [4.5.1] - 2026-07-30

### Changed
* **Move Selected Atoms Dialog**: Improved atom transformation handling and expanded unit test coverage ([#113](https://github.com/HiroYokoyama/python_molecular_editor/pull/113)).

---

## [4.5.0] - 2026-07-28

### Added
* **Real-Time 2D Atom Dragging**: Atoms and connected bonds now update dynamically in real time during drag operations ([#112](https://github.com/HiroYokoyama/python_molecular_editor/pull/112)).
* **Large Molecule Drag Optimization**: Implemented automatic frame-skipping during real-time dragging for molecules exceeding 300 atoms ([#112](https://github.com/HiroYokoyama/python_molecular_editor/pull/112)).

### Fixed
* **Move Group Dialog Crash**: Resolved crash when opening Move Group dialog with preselected atoms ([#112](https://github.com/HiroYokoyama/python_molecular_editor/pull/112)).
* **Orphaned Drag Gestures**: Fixed dangling mouse drag states on abrupt focus losses ([#112](https://github.com/HiroYokoyama/python_molecular_editor/pull/112)).

---

## [4.4.1] - 2026-07-24

### Added
* **Mouse Sensitivity Setting**: Added configurable 3D mouse sensitivity slider in user settings ([#111](https://github.com/HiroYokoyama/python_molecular_editor/pull/111)).

### Documentation
* Removed deprecated measure mode references and updated user manual to version 4.4 ([#111](https://github.com/HiroYokoyama/python_molecular_editor/pull/111)).

---

## [4.4.0] - 2026-07-21

### Added
* **Interactor Style Watchdog**: Added 2-second background watchdog (`UIManager._check_interactor_style`) ensuring `CustomInteractorStyle` remains active throughout complex view operations ([#110](https://github.com/HiroYokoyama/python_molecular_editor/pull/110)).
* **Mouse State Self-Healing**: Automatically force-reset stuck rotation/pan flags when `QApplication.mouseButtons()` detects no buttons held ([#110](https://github.com/HiroYokoyama/python_molecular_editor/pull/110)).

### Changed
* **Rapid Click Handling**: Replaced click-swallowing filter with synthetic single-press redispatching, making rapid atom selection responsive and precise ([#110](https://github.com/HiroYokoyama/python_molecular_editor/pull/110)).

---

## [4.3.2] - 2026-07-17

### Added
* **Multi-Resolution Icons**: Added smaller application and document file icons for crisp taskbar and file manager display ([#108](https://github.com/HiroYokoyama/python_molecular_editor/pull/108), [#109](https://github.com/HiroYokoyama/python_molecular_editor/pull/109)).

---

## [4.3.1] - 2026-07-15

### Added
* **Corrupted-File Robustness Battery**: Added a 34-case automated test suite for empty, malformed, or truncated project and geometry files ([#107](https://github.com/HiroYokoyama/python_molecular_editor/pull/107)).

### Changed
* **Constrained Optimization Dialog**: Closing the dialog now cleanly cancels in-flight calculations; synchronized 3D constraints before undo stack pushes ([#107](https://github.com/HiroYokoyama/python_molecular_editor/pull/107)).

### Fixed
* **Extended Element Radii**: Fixed covalent-radius fallback dropping bonds for elements beyond vanadium (I, Br, Fe, etc.) during XYZ connectivity estimation ([#107](https://github.com/HiroYokoyama/python_molecular_editor/pull/107)).
* **OBJ Material Matching**: Fixed case-sensitive `.OBJ` extension causing MTL material references to be lost ([#107](https://github.com/HiroYokoyama/python_molecular_editor/pull/107)).
* **Stereo Undo Checkpoint**: Added missing undo state checkpoint on stereo wedge/hash direction flips (`W`/`D`) ([#107](https://github.com/HiroYokoyama/python_molecular_editor/pull/107)).
* **Startup File Exception Deferral**: Deferred startup file loading out of the `MainWindow` constructor so corrupted initial files do not crash the app window ([#107](https://github.com/HiroYokoyama/python_molecular_editor/pull/107)).

---

## [4.3.0] - 2026-07-12

### Added
* **Centralized Error & Exception Dialogs**: Introduced thread-safe error handler presenting unhandled exceptions and critical log events in a GUI details dialog ([#106](https://github.com/HiroYokoyama/python_molecular_editor/pull/106)).

### Changed
* **Camera Zoom Preservation**: Undo and redo actions now retain the user's active camera zoom instead of resetting the 3D viewport ([#106](https://github.com/HiroYokoyama/python_molecular_editor/pull/106)).

### Fixed
* **Plugin Action Group Leaks**: Tagged plugin actions to detach properly from `QActionGroup` parent containers on menu rebuild ([#106](https://github.com/HiroYokoyama/python_molecular_editor/pull/106)).

---

## [4.2.4] - 2026-07-11

### Fixed
* **Plugin Menu Cleanup**: Fixed `rebuild_plugin_menus` failing to clear stale plugin actions from standalone toolbars ([#105](https://github.com/HiroYokoyama/python_molecular_editor/pull/105)).
* **Menu Iteration Refactoring**: Extracted reusable menu iteration logic into `_get_plugin_target_menus()` ([#105](https://github.com/HiroYokoyama/python_molecular_editor/pull/105)).

---

## [4.2.3] - 2026-07-04

### Changed
* **PluginContext API Naming**: Renamed `PluginContext.fit_3d_view()` to `fit_2d_view()` to accurately represent 2D scene fitting, updating manual and unit tests ([#104](https://github.com/HiroYokoyama/python_molecular_editor/pull/104)).

---

## [4.2.2] - 2026-07-04

### Added
* **Plugin Optimizer Integration**: Allowed plugin-registered 3D optimizers to participate in 2D→3D conversion via background MMFF pre-optimization followed by plugin refinement ([#103](https://github.com/HiroYokoyama/python_molecular_editor/pull/103)).

### Fixed
* **Persisted Optimization Defaults**: Restored persisted plugin optimization methods at startup ([#103](https://github.com/HiroYokoyama/python_molecular_editor/pull/103)).
* **Menu Rebuild Idempotency**: Fixed plugin optimization actions disappearing from menus after plugin reload or uninstall ([#103](https://github.com/HiroYokoyama/python_molecular_editor/pull/103)).

---

## [4.2.1] - 2026-07-03

### Added
* **Dynamic Plugin Optimization UI**: Integrated plugin 3D optimization methods dynamically into both the top-level Optimization menu and right-click context menus ([#102](https://github.com/HiroYokoyama/python_molecular_editor/pull/102)).

---

## [4.2.0] - 2026-07-02

### Changed
* **Python 3.9 Compatibility**: Pinned `pyqt6 < 6.10` on Python 3.9 platforms ([#101](https://github.com/HiroYokoyama/python_molecular_editor/pull/101)).

### Fixed
* **macOS Dark Mode Support**: Improved OS dark-mode detection and theme synchronization on macOS ([#101](https://github.com/HiroYokoyama/python_molecular_editor/pull/101)).
* **Charge Validation & IO Robustness**: Resolved charge calculation anomalies and edge cases in `IOManager` ([#101](https://github.com/HiroYokoyama/python_molecular_editor/pull/101)).

---

## [4.1.4] - 2026-06-30

### Added
* **Headless E2E Test Suite**: Added comprehensive `tests/e2e/` test suite validating the complete 2D→3D pipeline with real RDKit (no mock chemistry) ([#96](https://github.com/HiroYokoyama/python_molecular_editor/pull/96)).
* **Windows Installer Upgrades**: Added automatic uninstall of previous installations and prompt to close running instances during setup ([#96](https://github.com/HiroYokoyama/python_molecular_editor/pull/96)).

### Fixed
* **Plugin Hot Reloading**: Plugin hot-reload now updates toolbars and menus immediately and purges stale `sys.modules` cache entries ([#96](https://github.com/HiroYokoyama/python_molecular_editor/pull/96)).

---

## [4.1.3] - 2026-06-29

### Added
* **Box Selection in Move Group**: Added rectangle box selection mode to `MoveSelectedAtomsDialog` via PyVista picking ([#95](https://github.com/HiroYokoyama/python_molecular_editor/pull/95)).

### Changed
* **Single-Click Reset**: Single clicks in Box Selection mode now clear active atom selections ([#95](https://github.com/HiroYokoyama/python_molecular_editor/pull/95)).

---

## [4.1.2] - 2026-06-26

### Fixed
* Addressed UI event handling issues and stabilized 3D interactor state transitions ([#94](https://github.com/HiroYokoyama/python_molecular_editor/pull/94)).

---

## [4.1.1] - 2026-06-24

### Fixed
* Fixed plugin manager dialog initialization and 3D viewport update synchronization ([#93](https://github.com/HiroYokoyama/python_molecular_editor/pull/93)).

---

## [4.1.0] - 2026-06-24

### Added
* **PluginContext Extension**: Added canvas, viewport, and structure helper methods to `PluginContext` ([#92](https://github.com/HiroYokoyama/python_molecular_editor/pull/92)).

---

## [4.0.2] - 2026-06-21

### Fixed
* Resolved runtime exception handling in template preview rendering loop.

---

## [4.0.1] - 2026-06-20

### Fixed
* Fixed Python 3.9 compatibility issues in plugin menu manager ([#90](https://github.com/HiroYokoyama/python_molecular_editor/pull/90)).

---

## [4.0.0] - 2026-06-20

### Added
* **Plugin Architecture V4**: Major release upgrading the plugin interface to V4 (`PluginContext` V4 API):
  * `load_from_smiles()`
  * `to_xyz_block()`
  * Dynamic canvas and view manipulation helpers
  * Full type annotations across plugin contracts ([#89](https://github.com/HiroYokoyama/python_molecular_editor/pull/89)).
* **Plugin Documentation V4**: Published `docs/PLUGIN_DEVELOPMENT_MANUAL_V4.md` and archived V3 documentation ([#89](https://github.com/HiroYokoyama/python_molecular_editor/pull/89)).

### Changed
* **Code Quality & Linting**: Eliminated all unused imports and flake8 warnings across `moleditpy/src/` ([#89](https://github.com/HiroYokoyama/python_molecular_editor/pull/89)).

---

## [3.6.6] - 2026-06-11

### Changed
* **XYZ Coordinate Formatting**: Standardized exported XYZ coordinates into aligned columns with 8 decimal places (`symbol:<5` and `coords:>15.8f`) ([#84](https://github.com/HiroYokoyama/python_molecular_editor/pull/84), [#85](https://github.com/HiroYokoyama/python_molecular_editor/pull/85)).

---

## [3.6.4] - 2026-06-02

### Added
* **Plugin Metadata Specifications**: Documented `PLUGIN_TAGS`, `PLUGIN_SUPPORTED_MOLEDITPY_VERSION`, and optional dependencies in plugin manuals ([#83](https://github.com/HiroYokoyama/python_molecular_editor/pull/83), [#82](https://github.com/HiroYokoyama/python_molecular_editor/pull/82)).

---

## [3.6.0] - 2026-05-30

### Added
* **Modeless Dialog Architecture**: Enhanced non-blocking dialog management across UI components ([#75](https://github.com/HiroYokoyama/python_molecular_editor/pull/75)).
* **Manual CI Dispatch**: Added `workflow_dispatch` trigger to GitHub Actions tests workflow ([#75](https://github.com/HiroYokoyama/python_molecular_editor/pull/75)).

### Fixed
* **Windows Taskbar Icon**: Forced window icon refresh after initialization on Windows ([#75](https://github.com/HiroYokoyama/python_molecular_editor/pull/75)).
* **PyInstaller Asset Bundling**: Corrected asset bundling path for Linux packaging ([#75](https://github.com/HiroYokoyama/python_molecular_editor/pull/75)).
* **Thread Flakiness in Tests**: Mocked `QThread.start` in dummy compute tests to eliminate background segfaults ([#75](https://github.com/HiroYokoyama/python_molecular_editor/pull/75)).

---

## [3.5.0] - 2026-05-29

### Fixed
* **3D Export Keys and Colors**: Resolved `KeyError` during 3D scene exports and corrected atom color mapping ([#72](https://github.com/HiroYokoyama/python_molecular_editor/pull/72)).

---

## [3.4.0] - 2026-05-10

### Changed
* **Dependency Upgrades**: Updated RDKit dependency constraints to `<2026.4` across Linux and Windows configurations ([#68](https://github.com/HiroYokoyama/python_molecular_editor/pull/68), [#69](https://github.com/HiroYokoyama/python_molecular_editor/pull/69), [#70](https://github.com/HiroYokoyama/python_molecular_editor/pull/70)).

---

## [3.3.0] - 2026-05-05

### Fixed
* **3D Atom Picking Deadlock**: Avoided VTK cell picking during atom clicks to prevent deadlocks and interactor freezing ([#65](https://github.com/HiroYokoyama/python_molecular_editor/pull/65)).
* **3D Export Coloring**: Fixed missing color attributes when exporting 3D geometries ([#65](https://github.com/HiroYokoyama/python_molecular_editor/pull/65)).

---

## [3.2.0] - 2026-04-25

### Added
* **Plugin Manual V3**: Added comprehensive Plugin Development Manual V3 and expanded test suites ([#58](https://github.com/HiroYokoyama/python_molecular_editor/pull/58), [#60](https://github.com/HiroYokoyama/python_molecular_editor/pull/60), [#61](https://github.com/HiroYokoyama/python_molecular_editor/pull/61), [#63](https://github.com/HiroYokoyama/python_molecular_editor/pull/63)).

---

## [3.1.0] - 2026-04-14

### Added
* **Non-Destructive 2D Imports**: SMILES, InChI, and MOL/SDF 2D imports now append structures alongside existing molecules (placed with an 80 px offset) rather than overwriting the canvas ([#57](https://github.com/HiroYokoyama/python_molecular_editor/pull/57)).
* **Import Undo Support**: Pushed 2D structure imports to the undo stack and marked unsaved state ([#57](https://github.com/HiroYokoyama/python_molecular_editor/pull/57)).

### Changed
* **String Importer Refactoring**: Extracted shared placement helpers in `StringImporterManager` to unify SMILES and InChI code paths ([#57](https://github.com/HiroYokoyama/python_molecular_editor/pull/57)).

### Fixed
* **Close Unsaved Changes Crash**: Fixed `AttributeError` crash when exiting with unsaved changes ([#57](https://github.com/HiroYokoyama/python_molecular_editor/pull/57)).
* **3D Projection Mode Setting**: Fixed perspective/orthographic setting defaulting incorrectly to perspective on reload ([#57](https://github.com/HiroYokoyama/python_molecular_editor/pull/57)).
* **Template Unsaved Flag**: Fixed saving user templates (`.pmetmplt`) inadvertently clearing project dirty flags ([#57](https://github.com/HiroYokoyama/python_molecular_editor/pull/57)).

---

## [3.0.6] - 2026-04-13

### Added
* **Headless Plugin Installation**: Added command-line option for unattended plugin installation ([#56](https://github.com/HiroYokoyama/python_molecular_editor/pull/56)).

### Fixed
* Fixed 3D viewport zoom resetting unexpectedly during 3D edit tool operations ([#56](https://github.com/HiroYokoyama/python_molecular_editor/pull/56)).

---

## [3.0.5] - 2026-04-11

### Added
* **CLI Version Argument**: Added `--version` CLI flag to output application version ([#55](https://github.com/HiroYokoyama/python_molecular_editor/pull/55)).

### Fixed
* Fixed file launching crashes when operating in safe mode ([#55](https://github.com/HiroYokoyama/python_molecular_editor/pull/55)).

---

## [3.0.4] - 2026-04-09

### Fixed
* Fixed camera orientation resetting after loading `.pemprj` projects or changing initial display styles ([#54](https://github.com/HiroYokoyama/python_molecular_editor/pull/54)).

---

## [3.0.3] - 2026-04-09

### Fixed
* Fixed translate and move dialog coordinate transformation logic ([#53](https://github.com/HiroYokoyama/python_molecular_editor/pull/53)).

---

## [3.0.0] - 2026-04-02

### Added
* **Plugin Architecture V3**: Major architectural overhaul introducing the V3 plugin system with decoupled UI menus and life-cycle handlers ([#49](https://github.com/HiroYokoyama/python_molecular_editor/pull/49)).
* **Automated CI Workflows**: Established unified unit and integration testing pipelines on GitHub Actions ([#49](https://github.com/HiroYokoyama/python_molecular_editor/pull/49)).

---

## [2.8.0] - 2026-03-03

### Added
* **Interactive Angle & Bond Length Sliders**: Added real-time slider controls with automatic angle range wrapping (`[-180°, 180°]`) and stable rotation axes during slider drags in geometry transformation dialogs.
* **Folder Comparison Tooling**: Added PowerShell comparison tooling for Linux/Windows package syncing.

### Changed
* **Windows Installer Build**: Updated InnoSetup script and distribution packaging.

---

## [2.7.0] - 2026-02-26

### Added
* **Developer Documentation Suite**: Published comprehensive architecture documentation across `docs/`:
  * `docs/ARCHITECTURE.md`
  * `docs/CORE_DATA_STRUCTURES.md`
  * `docs/DIALOGS_AND_UI.md`
  * `docs/ANALYSIS_AND_CALCULATIONS.md`
* **Static Analysis Tooling**: Integrated `.pylintrc` and code quality enforcement.

### Fixed
* Resolved multi-fragment calculation crashes and calculation worker thread synchronization ([#37](https://github.com/HiroYokoyama/python_molecular_editor/pull/37)).

---

## [2.6.3] - 2026-02-22

### Changed
* **Python 3.14 Compatibility**: Updated dependency versions and package build requirements to support Python 3.14 ([#33](https://github.com/HiroYokoyama/python_molecular_editor/pull/33)).

---

## [2.6.2] - 2026-02-22

### Changed
* **Calculation Engine Refactoring**: Refactored calculation worker and compute logic for background thread safety ([#32](https://github.com/HiroYokoyama/python_molecular_editor/pull/32)).
* **Chiral Tests**: Enabled chiral stereochemistry validation tests on Python 3.14 ([#32](https://github.com/HiroYokoyama/python_molecular_editor/pull/32)).

---

## [2.6.0] - 2026-02-15

### Added
* **Dedicated Geometry & Alignment Dialogs**:
  * `AlignmentDialog` / `AlignPlaneDialog`: Align structures to specific coordinate axes or planes.
  * `AngleDialog` & `BondLengthDialog`: Modify bond lengths, angles, and dihedrals with numerical precision.
  * `ColorSettingsDialog`: Interactive CPK color customizer.
* **Stereochemistry and Geometry Tests**: Added comprehensive unit tests for E/Z stereochemistry, MOL block parsing priorities, and atom item implicit hydrogen rendering ([#28](https://github.com/HiroYokoyama/python_molecular_editor/pull/28), [#29](https://github.com/HiroYokoyama/python_molecular_editor/pull/29), [#30](https://github.com/HiroYokoyama/python_molecular_editor/pull/30)).
* **Test Utility Suite**: Added `tests/utils/generate_assertion_catalog.py` and coverage report generator `tests/utils/print_cov.py`.

### Changed
* **Package Structure**: Moved application assets to the package root for uniform wheel and frozen distribution packaging.

### Fixed
* **Windows Taskbar Icon**: Set explicit application-level `.ico` icon for Windows taskbar consistency.

---

## [2.5.0] - 2026-02-01

### Added
* **Dynamic 2D Atom Styling**: Added support for dynamic font family and font size adjustments on 2D `AtomItem` and `BondItem` widgets.
* **CPK / Bond Color Toggles**: Added settings to render 2D atom text in uniform bond colors or CPK element colors.

---

## [2.4.0] - 2026-01-16

### Added
* **Plugin Document Reset Handlers**: Allowed plugins to register callbacks for document reset and file opening events.
* **Plugin File Openers**: Added priority-sorted plugin file opening registrations with custom keyboard shortcuts.

---

## [2.2.0] - 2025-12-25

### Added
* **Design Principles**: Published core architectural principles and guidelines in `DESIGN_PRINCIPLES.md` ([#23](https://github.com/HiroYokoyama/python_molecular_editor/pull/23)).
* **Modularization**: Expanded modular component separation between 2D canvas, 3D viewport, and calculation backends.

---

## [2.1.0] - 2025-12-14

### Added
* **Installer Documentation**: Added comprehensive Windows installer documentation in English and Japanese.
* **Icon Assets**: Added high-resolution `.ico` and `.icns` icons and icon generator scripts.

---

## [2.0.0] - 2025-12-12

### Added
* **Major Version 2.0.0 Release**:
  * **Aromatic Ring Display Styles**: Added support for displaying aromatic rings as single bonds, toroids (rings), or alternating Kekulé structures.
  * **3D View Settings Dialog**: Configurable atom sphere radii, bond cylinder thickness, rendering quality, and multiple-bond spacing.
  * **Customizable CPK Colors**: Interactive CPK color customizer.
  * **Plugin System V1**: Initial plugin system supporting external tools (such as MS spectrum simulation and Hello World demo).
  * **Interactive 3D Dragging**: Comprehensive geometric manipulation directly in the 3D PyVista viewport.
  * **Constrained Force Field Optimization**: MMFF94 and UFF optimization under fixed distance, angle, and dihedral constraints.

---

## [1.18.0] - 2025-11-22

### Added
* **GPL-v3 Licensing**: Officially transitioned to the GNU General Public License v3.0 (GPL-v3).
* **Installer CLI**: Introduced `moleditpy-installer` CLI command to create desktop and start menu shortcuts across Windows, macOS, and Linux.

---

## [1.16.0] - 2025-11-18

### Changed
* **Package Modularization**: Major refactoring transitioning the monolithic source code into the modular `moleditpy/` subpackage structure ([#22](https://github.com/HiroYokoyama/python_molecular_editor/pull/22)).

---

## [1.14.0] - 2025-11-15

### Added
* **3D Geometric Tools Suite**:
  * **Translation**: Move molecules or selected atom subsets to exact coordinates.
  * **Planarization**: Flatten selections onto XY, XZ, YZ, or best-fit planes.
  * **Mirror Reflection**: Invert molecular geometry across principal planes.
  * **Numerical Geometry Control**: Set exact bond lengths, bond angles, and torsional dihedral angles.
* **Native Project File Format (`.pmeprj`)**: Save and load complete sessions including 2D sketch, 3D conformers, and active geometric constraints.
* **Linux Specific Package (`moleditpy-linux`)**: Created standalone Linux package configuration to resolve Open Babel library collisions.

---

## [1.9.0] - 2025-10-14

### Added
* **Ring Template System**: Instant placement of 3- to 9-membered rings and benzene with live preview and automatic valence-aware Kekulé adjustment upon ring fusion.
* **Formal Charges & Radicals**: Added support for setting atomic formal charges (`+`/`-`) and radical states (`.`) via toolbar and keyboard shortcuts.
* **Periodic Table Dialog**: Full periodic table element selector.
* **Clipboard Support**: Full `Cut` (`Ctrl+X`), `Copy` (`Ctrl+C`), and `Paste` (`Ctrl+V`) for molecular fragments.

---

## [1.2.0] - 2025-10-08

### Added
* **Cross-Platform Installation Guides**: Added Linux installation notes with `conda-forge` environment instructions and dependency pinning.

---

## [1.0.0] - 2025-10-07

### Added
* **Initial Stable Release (v1.0.0)**:
  * 2D molecular drawing on interactive `QGraphicsScene` canvas with `AtomItem` and `BondItem`.
  * 3D molecular visualization using PyVista and VTK.
  * RDKit conformer generation and 2D-to-3D structure conversion.
  * File import and export for standard chemical formats (MOL, SDF, XYZ).
  * State serialization with full Undo/Redo history.

---

## [0.3.0] - 2025-10-04

### Added
* Early prototype 2D chemical drawing canvas, preliminary 3D viewer integration, and initial project README.

---

## [0.1.0] - 2025-10-01

### Added
* Initial repository creation and proof-of-concept molecular editor.

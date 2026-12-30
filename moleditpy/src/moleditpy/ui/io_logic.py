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
import math
import os
import json
import pickle
import re
import stat
import tempfile
import unicodedata
from itertools import takewhile
from ..utils.suppress_log import suppress_log
from typing import Any, Callable, List, Optional, Tuple

from PySide6.QtCore import QPointF, QTimer
from PySide6.QtWidgets import (
    QDialog,
    QVBoxLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QDialogButtonBox,
    QPushButton,
    QFileDialog,
    QMessageBox,
    QWidget,
)


from rdkit import Chem
from rdkit.Chem import (
    Descriptors,
    rdDepictor,
    rdDistGeom,
    rdGeometry,
    rdMolTransforms,
    rdmolops,
)

from ..utils.sdf_records import read_sdf_records
from ..utils.finite_float import finite_float
from ..core.molecular_data import cip_ez_stereo
from ..core.project_validation import (
    load_raw_project,
    repair_bond_orders,
    validate_project_data,
    validate_raw_project_data,
)
from ..core.dative_bond import (
    drawn_charge,
    is_arrow,
    parse_with_dative,
)
from ..core.spin_state import (
    estimate_charge_and_multiplicity,
    record_charge_and_multiplicity,
    recorded_charge_and_multiplicity,
)
from ..core.metal_arrangement import lay_out_keeping_arrangements
from ..core.stereo_edit import ez_labels_match_drawing, wedge_for_import
from .save_path import check_writable, complete_save_path
from .sdf_record_dialog import SdfRecordDialog
from .string_importers import (
    IMPORT_GAP,
    StringImporterManager,
    drawn_bond_order,
    import_changes,
)
from ..utils.constants import (
    COVALENT_RADII,
    DUMMY_XYZ_SYMBOLS,
    VALID_ELEMENT_SYMBOLS,
    VERSION,
)


# Bond orders RDKit may try for one XYZ file (1 to 3 s for a large molecule). An
# ion takes millions at a wrong charge; HMX, with four nitro groups, needs 30,000.
MAX_BOND_ORDER_TRIES = 50000


class SdfSelectionCancelled(Exception):
    """The user closed the SDF record selector without choosing a molecule."""


class XyzLoadCancelled(Exception):
    """The user cancelled a dialog while an XYZ structure was being loaded."""


class IOManager:
    """Independent manager for IO actions (Load/Save), ported from Mixins."""

    # Why the last load_xyz_file returned None.
    _xyz_error = ""
    # What prompt_for_charge starts with.
    _proposed_charge = 0

    def __init__(self, host: Any = None) -> None:
        """Initialize IOManager handling molecular file loading and saving."""
        if host is not None:
            self.host = host

    def _get_default_basename(self) -> str:
        """Helper to get a default filename base from the current file path."""
        try:
            if self.host.init_manager.current_file_path:
                base = os.path.basename(self.host.init_manager.current_file_path)
                name = os.path.splitext(base)[0]
                if name:
                    return str(name)
        except (AttributeError, RuntimeError, ValueError, TypeError):
            # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
            logging.debug("Suppressed non-critical error", exc_info=True)
        return "untitled"

    def _get_default_path(self, suffix: str = "") -> str:
        """Get the full default path (dir + basename + suffix) based on the current file."""
        basename = self._get_default_basename() + suffix
        try:
            cur_path = self.host.init_manager.current_file_path
            if cur_path:
                return os.path.join(os.path.dirname(cur_path), basename)
        except (AttributeError, RuntimeError, ValueError, TypeError):
            # Safe defensive fallback catching AttributeError, RuntimeError, ValueError, TypeError
            logging.debug("Suppressed non-critical error", exc_info=True)
        return basename

    def _plotter_view_isometric(self) -> None:
        """Deferred camera reset (plotter may be gone when this fires)."""
        plotter = self.host.view_3d_manager.plotter
        if plotter:
            plotter.view_isometric()

    def _plotter_render(self) -> None:
        """Deferred render (plotter may be gone when this fires)."""
        plotter = self.host.view_3d_manager.plotter
        if plotter:
            plotter.render()

    def fix_mol_counts_line(self, line: str) -> str:
        """Ensure the MOL file counts line ends with a valid V2000 tag."""
        if "V3000" in line or "V2000" in line:
            return line
        prefix = line.rstrip().ljust(33)[0:33]
        return prefix + " V2000"

    def fix_mol_block(self, mol_block: str) -> str:
        """Patch the counts line of an MDL MOL block to comply with V2000 format."""
        lines = mol_block.splitlines()
        if len(lines) < 4:
            return mol_block
        lines[3] = self.fix_mol_counts_line(lines[3])
        return "\n".join(lines)

    @staticmethod
    def _first_sdf_record(sdf_text: str) -> str:
        """Return the MOL block of the first record in SDF text.

        Chem.SDMolSupplier(file_path) reads the file itself and cannot be
        given pre-decoded text, so it never sees the encoding fallbacks in
        _read_text_lines_flexible and mishandles CP932/Shift-JIS SDF files.
        Extracting the first record's MOL block (everything before the first
        "$$$$" separator) lets the already-decoded text go through
        MolFromMolBlock instead, matching the .mol import path. Trailing SDF
        property tags after "M  END" are harmless — MolFromMolBlock stops
        reading once it hits the end of the connection table.
        """
        record_lines = []
        for line in sdf_text.splitlines():
            if line.strip() == "$$$$":
                break
            record_lines.append(line)
        return "\n".join(record_lines)

    def _load_mol_block_text(self, file_path: str) -> str:
        """Read a .mol/.sdf file flexibly-encoded and return a MolFromMolBlock-ready block.

        Shared by load_mol_file and load_mol_file_for_3d_viewing so the
        flexible-encoding read, .sdf first-record extraction, and V2000
        counts-line fix live in one place.
        """
        raw = "".join(self._read_text_lines_flexible(file_path))
        if file_path.lower().endswith(".sdf"):
            raw = self._first_sdf_record(raw)
        return self.fix_mol_block(raw)

    def _read_mol_or_sdf(self, file_path: str) -> Optional[Chem.Mol]:
        """Read the molecule from a .mol or .sdf file, whatever its encoding.

        The SDF goes through a stream, not a path, so both the encoding
        fallbacks and the record's data fields survive. An SDF with more than
        one record asks which to load; raises SdfSelectionCancelled if the
        user declines.
        """
        if file_path.lower().endswith(".sdf"):
            raw = "".join(self._read_text_lines_flexible(file_path))
            records = read_sdf_records(self.fix_mol_block(raw))
            if len(records) > 1 and any(r.readable for r in records):
                parent = self.host if isinstance(self.host, QWidget) else None
                dialog = SdfRecordDialog(records, parent)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    raise SdfSelectionCancelled()
                chosen = dialog.selected_record()
                if chosen is None:
                    raise SdfSelectionCancelled()
                return chosen.mol
            if records and records[0].mol is not None:
                return records[0].mol
        mol_block = self._load_mol_block_text(file_path)
        return parse_with_dative(
            lambda sanitize: Chem.MolFromMolBlock(
                mol_block, sanitize=sanitize, removeHs=False
            )
        )

    @staticmethod
    def _read_text_lines_flexible(file_path: str) -> list[str]:
        """Read a text file's lines, tolerating non-UTF-8 encodings.

        XYZ comment lines are free-form and files authored on Japanese
        (or other non-UTF-8) locales are commonly saved as Shift-JIS/CP932
        rather than UTF-8, which raises UnicodeDecodeError under a strict
        utf-8 open(). Fall back through the encodings Windows/macOS/Linux
        editors actually produce before giving up and replacing the
        undecodable bytes, so a mojibake comment never blocks the atoms
        themselves from loading.
        """
        # euc_jp must be tried before cp932/shift_jis: cp932 silently accepts
        # some genuinely EUC-JP byte sequences and decodes them to the wrong
        # (mojibake) characters instead of raising, so trying cp932 first
        # would never let euc_jp text reach its correct decoding.
        mojibake: Optional[List[str]] = None
        cp932_gaiji: Optional[List[str]] = None
        for encoding in ("utf-8-sig", "euc_jp", "cp932", "shift_jis", "cp1252"):
            try:
                with open(file_path, "r", encoding=encoding) as f:
                    lines = f.readlines()
            except UnicodeDecodeError:
                continue
            # A wrong codec can land bytes in the private-use area. Keep looking,
            # but preserve CP932's F0-lead gaiji range: CP1252 can otherwise
            # decode bytes such as F0 40 cleanly while losing U+E000.
            if any(unicodedata.category(ch) == "Co" for line in lines for ch in line):
                if encoding == "cp932" and any(
                    "\ue000" <= ch <= "\ue0bb" for line in lines for ch in line
                ):
                    cp932_gaiji = lines
                mojibake = mojibake if mojibake is not None else lines
                continue
            if encoding == "cp1252" and cp932_gaiji is not None:
                return cp932_gaiji
            return lines
        if mojibake is not None:
            return mojibake
        with open(file_path, "r", encoding="utf-8", errors="replace") as f:
            return f.readlines()

    @staticmethod
    def _is_numeric_token(token: str) -> bool:
        """True if *token* parses as a float."""
        try:
            float(token)
            return True
        except ValueError:
            return False

    @staticmethod
    def _extract_xyz_coords(tokens: list[str]) -> Optional[Tuple[float, float, float]]:
        """Return the first three float-parseable tokens as (x, y, z).

        Skips non-numeric separator/label columns so ghost-atom rows like
        ``XX : x y z`` (a colon in the second column) parse the same as a
        standard ``symbol x y z`` row. Returns None if fewer than three numbers
        are present.
        """
        nums: list[float] = []
        for tok in tokens:
            try:
                value = float(tok)
            except ValueError:
                if nums:
                    break  # trailing non-numeric column after the coordinates
                continue  # leading label/separator column before the coordinates
            if not math.isfinite(value):
                return None
            nums.append(value)
            if len(nums) == 3:
                break
        if len(nums) == 3:
            return (nums[0], nums[1], nums[2])
        return None

    def _normalize_xyz_symbol(self, raw_symbol: str) -> Tuple[str, bool]:
        """Return the RDKit symbol for an XYZ atom and whether it is a dummy."""
        stripped = raw_symbol.strip()
        if ":" in stripped:
            return "*", True
        if stripped.upper() in DUMMY_XYZ_SYMBOLS:
            return "*", True
        symbol = stripped.capitalize()
        # Membership test rather than GetAtomicNumber(symbol): the latter makes
        # RDKit's C++ layer print an "Element 'Xx' not found" violation to
        # stderr for any dummy/pseudo label even though we catch the exception,
        # which users read as a failed load.
        if symbol not in VALID_ELEMENT_SYMBOLS:
            return "*", True
        return symbol, False

    def _is_xyz_atom_row(self, line: str) -> bool:
        """Whether *line* is an element symbol followed by three numbers."""
        parts = line.split()
        return (
            len(parts) >= 4
            and not self._normalize_xyz_symbol(parts[0])[1]
            and all(self._is_numeric_token(token) for token in parts[1:4])
        )

    def _xyz_rest_note(self, rest: List[str], num_atoms: int) -> str:
        """Describe further frames or atoms after the first structure, if any."""
        frames = 1
        pos = 0
        while pos + 2 < len(rest) and (not rest[pos] or rest[pos].isdecimal()):
            if rest[pos]:
                frames += 1
                pos += int(rest[pos]) + 1
            pos += 1
        if frames > 1:
            return f"frame 1 of {frames}"
        extra = len(list(takewhile(self._is_xyz_atom_row, rest)))
        if extra:
            return (
                f"file declares {num_atoms} atoms but lists {num_atoms + extra}; "
                f"{num_atoms} read"
            )
        return ""

    @staticmethod
    def _stated_charge(
        title: str, atomic_numbers: List[int]
    ) -> Tuple[Optional[int], Optional[int]]:
        """Charge and multiplicity in a comment line written by save_as_xyz."""
        found = re.search(
            r"\bchrg = ([+-]?\d{1,3})\b(?:\s+mult = ([1-9]\d?)\b)?", title
        )
        if found is None:
            return None, None
        charge = int(found[1])
        if found[2] is None:
            return charge, None
        multiplicity = int(found[2])
        if (sum(atomic_numbers) - charge + multiplicity) % 2:
            return charge, multiplicity
        # Impossible for this number of electrons. Before 5.5.0 "chrg = 0
        # mult = 1" was also written when neither was known.
        return charge or None, None

    def _mol_from_xyz_lines(self, raw_lines: list[str]) -> Any:
        """Create an RDKit molecule from XYZ text lines.

        Raises XyzLoadCancelled if the user cancels a dialog it opens.
        """
        lines = [ln.strip() for ln in raw_lines]
        # Only leading comments are metadata. In a headed XYZ the second line is
        # the title and may itself begin with '#', so discarding every '#' line
        # would shift the atom rows up one and silently drop the first atom.
        while lines and (not lines[0] or lines[0].startswith("#")):
            lines.pop(0)
        skipped_lines = len(raw_lines) - len(lines)
        while lines and not lines[-1]:
            lines.pop()

        if not lines:
            raise ValueError("XYZ file format error: too few lines")

        atom_start = 2
        try:
            if len(lines) < 2:
                raise ValueError("XYZ file format error: too few lines")
            num_atoms = int(lines[0])
            if num_atoms == 0:
                raise ValueError("XYZ file has zero atoms")
        except ValueError as exc:
            # Not a standard headed XYZ — treat all lines as atom rows. There is
            # no title line here, so interleaved comments are safe to drop.
            if "zero atoms" in str(exc) or "too few" in str(exc):
                raise
            lines = [ln for ln in lines if ln and not ln.startswith("#")]
            num_atoms = len(lines)
            atom_start = 0

        title = lines[1] if atom_start else ""
        if len(lines) == num_atoms + 1 and self._is_xyz_atom_row(title):
            # The title line is missing, so what stands there is the first atom.
            atom_start = 1

        atoms_data = []
        has_dummy_atoms = False
        nonstandard_rows = 0
        atom_end = atom_start + num_atoms
        atom_lines = lines[atom_start:atom_end]
        row_note = self._xyz_rest_note(lines[atom_end:], num_atoms)
        if len(atom_lines) < num_atoms:
            # Header count exceeds the rows present (truncated / miscounted file).
            # Load the atoms that are actually there rather than refusing the
            # whole file, so any parseable XYZ still opens.
            logging.warning(
                "XYZ declares %d atoms but only %d rows present; loading %d.",
                num_atoms,
                len(atom_lines),
                len(atom_lines),
            )
            row_note = f"file declares {num_atoms} atoms, {len(atom_lines)} read"

        for i, line in enumerate(atom_lines):
            parts = line.split()
            if len(parts) < 4:
                raise ValueError(
                    f"Invalid atom data at line {skipped_lines + atom_start + i + 1}"
                )
            raw_symbol = parts[0]
            symbol, is_dummy = self._normalize_xyz_symbol(raw_symbol)
            has_dummy_atoms = has_dummy_atoms or is_dummy
            coords = self._extract_xyz_coords(parts[1:])
            if coords is None:
                raise ValueError(
                    f"Invalid atom data at line {skipped_lines + atom_start + i + 1}"
                )
            # Standard rows put coordinates in the first three columns after the
            # symbol; a non-numeric first column means an extra separator/label
            # (e.g. the ':' in "XX : x y z") was skipped — flag it for the user.
            if not self._is_numeric_token(parts[1]):
                nonstandard_rows += 1
            atoms_data.append((symbol, *coords))

        if not atoms_data:
            raise ValueError("No valid atoms found in XYZ file")

        mol = Chem.RWMol()
        conf = Chem.Conformer(len(atoms_data))
        for i, (symbol, x, y, z) in enumerate(atoms_data):
            atom = Chem.Atom(symbol)
            atom.SetIntProp("xyz_unique_id", i)
            if atom.GetAtomicNum() == 0:
                # Ghost/dummy rows (e.g. "XX : x y z") load as the wildcard "*";
                # stash the real label token so it is kept for round-tripping.
                atom.SetProp("xyz_original_symbol", atom_lines[i].split()[0])
            mol.AddAtom(atom)
            conf.SetAtomPosition(i, rdGeometry.Point3D(x, y, z))
        mol.AddConformer(conf)

        settings = self.host.init_manager.settings
        skip_checks = bool(settings.get("skip_chemistry_checks", False))

        def _set_prop(m: Chem.Mol, key: str, val: Any) -> None:
            """Assign property to RDKit molecule or atom."""
            try:
                if isinstance(val, int):
                    m.SetIntProp(key, val)
                elif isinstance(val, float):
                    m.SetDoubleProp(key, val)
            except (RuntimeError, TypeError, ValueError):
                # Safe defensive fallback catching RuntimeError, TypeError, ValueError
                logging.debug("Suppressed non-critical error", exc_info=True)

        def _process(charge_val: Optional[int], use_rd_determine: bool = True) -> Any:
            """Assign the bonds; a charge of None is unknown and not stored."""
            if use_rd_determine:
                from rdkit.Chem import rdDetermineBonds

                mol_copy = Chem.RWMol(mol)
                try:
                    rdDetermineBonds.DetermineBonds(
                        mol_copy, charge=charge_val, maxIterations=MAX_BOND_ORDER_TRIES
                    )
                except TypeError:
                    # An older RDKit has no limit to set
                    rdDetermineBonds.DetermineBonds(mol_copy, charge=charge_val)
                candidate = mol_copy.GetMol()
                _set_prop(candidate, "_xyz_charge", charge_val)
                return candidate
            else:
                # Distance-based bonding is best-effort: a failure here must not
                # lose the molecule. The skip/dummy path only needs atoms and
                # coordinates, so fall back to a bond-free structure so that any
                # parseable XYZ still loads.
                try:
                    self.estimate_bonds_from_distances(mol)
                except (RuntimeError, ValueError, TypeError, AttributeError) as e:
                    logging.warning(
                        "Bond estimation failed; loading atoms without bonds: %s", e
                    )
                candidate = mol.GetMol()
                _set_prop(candidate, "_xyz_charge", charge_val)
                return candidate

        # RDKit's DetermineBonds has no valence table for d- and f-block metals,
        # so it fails for them at every charge.
        periodic_table = Chem.GetPeriodicTable()
        no_valence_symbols = sorted(
            {
                atom.GetSymbol()
                for atom in mol.GetAtoms()
                if atom.GetAtomicNum() > 0
                and list(periodic_table.GetValenceList(atom.GetAtomicNum())) == [-1]
            }
        )

        charge, multiplicity = self._stated_charge(
            title, [atom.GetAtomicNum() for atom in mol.GetAtoms()]
        )

        if skip_checks or has_dummy_atoms:
            final_mol = _process(charge, use_rd_determine=False)
            _set_prop(final_mol, "_xyz_skip_checks", 1)
        elif no_valence_symbols:
            # A charge would not change distance-based bonds, so only confirm.
            elements = ", ".join(no_valence_symbols)
            if not self.confirm_distance_bonds(elements):
                raise XyzLoadCancelled()
            final_mol = _process(charge, use_rd_determine=False)
            _set_prop(final_mol, "_xyz_skip_checks", 1)
            final_mol.SetProp("_xyz_no_valence_elements", elements)
        else:
            final_mol = None
            # First try with the charge the file states, or else 0 (per user's
            # 'first try with 0 then ask' requirement), but only if "Always ask"
            # is not explicitly enabled in settings.
            always_ask = settings.get("always_ask_charge", False)
            if not always_ask:
                try:
                    final_mol = _process(charge or 0, use_rd_determine=True)
                except (RuntimeError, ValueError, TypeError):
                    final_mol = None

            # If still no final_mol (because always_ask is True, or charge 0 failed)
            if final_mol is None:
                while True:
                    prompt_fn = getattr(self, "prompt_for_charge", None)
                    if callable(prompt_fn):
                        # A charge that did not work is not proposed again.
                        self._proposed_charge = (charge or 0) if always_ask else 0
                        always_ask = False
                        try:
                            result = prompt_fn()
                        finally:
                            self._proposed_charge = 0
                        if isinstance(result, tuple) and len(result) == 3:
                            charge_val, ok, skip_flag = result
                        else:
                            charge_val, ok, skip_flag = 0, True, False
                    else:
                        charge_val, ok, skip_flag = 0, True, False

                    if not ok:
                        raise XyzLoadCancelled()
                    if skip_flag:
                        final_mol = _process(
                            charge if charge_val is None else charge_val,
                            use_rd_determine=False,
                        )
                        _set_prop(final_mol, "_xyz_skip_checks", 1)
                        break
                    try:
                        final_mol = _process(charge_val, use_rd_determine=True)
                        break
                    except (RuntimeError, ValueError, TypeError) as e:
                        if self.host.statusBar():
                            self.host.statusBar().showMessage(
                                f"Chemistry failed for charge {charge_val}: {e}. Try a different charge or skip."
                            )
                        if not callable(prompt_fn):
                            raise e

        if final_mol:
            final_mol.xyz_atom_data = atoms_data
            if nonstandard_rows:
                _set_prop(final_mol, "_xyz_nonstandard_rows", nonstandard_rows)
            if row_note:
                final_mol.SetProp("_xyz_row_note", row_note)
            if (
                charge is not None
                and multiplicity is not None
                and final_mol.HasProp("_xyz_charge")
                and final_mol.GetIntProp("_xyz_charge") == charge
            ):
                record_charge_and_multiplicity(final_mol, charge, multiplicity)
        return final_mol

    def _report_load_error(self, title: str, message: str) -> None:
        """Report a load failure on the status bar and, in GUI mode, a dialog."""
        status_bar = self.host.statusBar()
        if status_bar is not None:
            status_bar.showMessage(message)
        if not os.environ.get("MOLEDITPY_HEADLESS"):
            parent = self.host if isinstance(self.host, QWidget) else None
            QMessageBox.warning(parent, title, message)

    @staticmethod
    def _xyz_load_note(mol: Chem.Mol) -> str:
        """Status-bar suffix: rows not read, chemistry skipped automatically."""
        note = ""
        if mol.HasProp("_xyz_row_note"):
            note = f" ({mol.GetProp('_xyz_row_note')})"
        if not mol.HasProp("_xyz_no_valence_elements"):
            return note
        elements = mol.GetProp("_xyz_no_valence_elements")
        return (
            f"{note} (chemistry skipped: RDKit has no bond orders for {elements}; "
            "bonds estimated from distances)"
        )

    def load_xyz_file(self, file_path: str) -> Optional[Any]:
        """Load XYZ file and create RDKit Mol with charge prompt and bond determination.

        Returns None if the file cannot be parsed; raises XyzLoadCancelled if
        the user cancels a dialog.
        """
        self._xyz_error = ""
        try:
            return self._mol_from_xyz_lines(self._read_text_lines_flexible(file_path))
        except (RuntimeError, TypeError, ValueError, UnicodeDecodeError) as e:
            self._xyz_error = str(e)
            self.host.statusBar().showMessage(f"Error parsing XYZ file: {e}")
            return None

    def load_xyz_block(self, xyz_text: str) -> Optional[Any]:
        """Load XYZ text and create an RDKit Mol without opening a file dialog.

        Returns None if the text cannot be parsed or the user cancels a dialog.
        """
        try:
            return self._mol_from_xyz_lines(xyz_text.splitlines())
        except XyzLoadCancelled:
            self.host.statusBar().showMessage("XYZ load cancelled.")
            return None
        except (RuntimeError, TypeError, ValueError, UnicodeDecodeError) as e:
            self.host.statusBar().showMessage(f"Error parsing XYZ data: {e}")
            return None

    def show_xyz_data(
        self, xyz_text: str, source_name: str = "XYZ data"
    ) -> Optional[Any]:
        """Load XYZ text, set it as the current molecule, and draw it in 3D."""
        if not self.host.state_manager.check_unsaved_changes():
            return None
        try:
            mol = self.load_xyz_block(xyz_text)
            if mol is None:
                return None

            self.host.edit_actions_manager.clear_all(skip_check=True)
            self.host.set_current_molecule(mol)
            self.host.set_atom_id_to_rdkit_idx_map({})

            skip_flag = False
            if mol.HasProp("_xyz_skip_checks"):
                skip_flag = bool(mol.GetIntProp("_xyz_skip_checks"))
            self.host.is_xyz_derived = skip_flag or (mol.GetNumBonds() == 0)

            self.host.view_3d_manager.draw_molecule_3d(mol)
            self.host.ui_manager.enter_3d_viewer_mode()
            self.host.ui_manager.enable_3d_features(True)
            self.host.view_3d_manager.update_atom_id_menu_text()
            self.host.view_3d_manager.update_atom_id_menu_state()

            if self.host.statusBar():
                self.host.statusBar().showMessage(
                    f"3D Viewer Mode: Loaded {source_name}" + self._xyz_load_note(mol)
                )
            self.host.edit_actions_manager.reset_history()
            self.host.set_has_unsaved_changes(False)
            self.host.state_manager.update_window_title()
            return mol
        except (RuntimeError, TypeError, ValueError, AttributeError) as e:
            if self.host.statusBar():
                self.host.statusBar().showMessage(f"XYZ display failed: {e}")
            return None

    def confirm_distance_bonds(self, elements: str) -> bool:
        """Ask whether to load with distance-based bonds; False cancels the load.

        Used for elements RDKit cannot assign bond orders to at any charge.
        Without a display there is nobody to ask, so the load goes ahead.
        """
        if os.environ.get("MOLEDITPY_HEADLESS"):
            return True
        parent = self.host if isinstance(self.host, QWidget) else None
        answer = QMessageBox.information(
            parent,
            "Import XYZ",
            f"RDKit cannot assign bond orders to {elements}, so bonds will be "
            "estimated from interatomic distances.",
            QMessageBox.StandardButton.Ok | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Ok,
        )
        return answer == QMessageBox.StandardButton.Ok

    def prompt_for_charge(self) -> Tuple[Optional[int], bool, bool]:
        """Show dialog to prompt user for molecular charge when loading XYZ files.

        Returns (charge, ok, skip). With skip the charge is what the user typed
        before, or None.
        """
        dialog = QDialog(self.host)
        dialog.setWindowTitle("Import XYZ Charge")
        layout = QVBoxLayout(dialog)
        line_edit = QLineEdit(dialog)
        line_edit.setText(str(self._proposed_charge))
        line_edit.selectAll()  # typing has to replace the value
        error_label = QLabel("", dialog)
        error_label.setStyleSheet("color: red;")
        btn_box = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            parent=dialog,
        )
        skip_btn = QPushButton("Skip chemistry", dialog)
        hl = QHBoxLayout()
        hl.addWidget(btn_box)
        hl.addWidget(skip_btn)
        layout.addWidget(QLabel("Enter total molecular charge:"))
        layout.addWidget(line_edit)
        layout.addWidget(error_label)
        layout.addLayout(hl)
        result = {"accepted": False, "skip": False}

        def _charge_value() -> int:
            value = finite_float(line_edit.text().strip() or "0")
            if not value.is_integer() or not -(2**31) <= value < 2**31:
                raise ValueError("Charge must be a supported integer")
            return int(value)

        def _accept_if_valid() -> None:
            """Validate charge input and accept the dialog if valid."""
            # Invalid input: show inline error and keep the dialog open
            try:
                _charge_value()
            except ValueError:
                error_label.setText("Invalid charge: enter an integer (e.g. 0, -1, 2).")
                dialog.adjustSize()
                line_edit.selectAll()
                line_edit.setFocus()
                return
            dialog.accept()

        btn_box.accepted.connect(_accept_if_valid)
        btn_box.rejected.connect(dialog.reject)
        skip_btn.clicked.connect(
            lambda: (result.update({"skip": True}), dialog.accept())  # type: ignore[func-returns-value]
        )
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return None, False, False
        if result["skip"]:
            typed = None
            if line_edit.isModified():
                with suppress_log(ValueError):
                    typed = _charge_value()
            return typed, True, True
        try:
            val = _charge_value()
            return val, True, False
        except ValueError:
            # Unreachable via OK (validated inline)
            return 0, True, False

    @staticmethod
    def _covalent_radius(symbol: str, atomic_num: int) -> float:
        """Covalent radius from the local table, RDKit's periodic table for
        elements the table lacks (it stops at V), or 1.0 as a last resort."""
        radius = COVALENT_RADII.get(symbol)
        if radius:
            return radius
        try:
            radius = Chem.GetPeriodicTable().GetRcovalent(atomic_num)
        except (ValueError, RuntimeError):
            radius = 0.0
        return radius if radius > 0.0 else 1.0

    def estimate_bonds_from_distances(self, mol: Chem.RWMol) -> int:
        """Estimate bonds based on interatomic distances using covalent radii."""
        conf = mol.GetConformer()
        num_atoms = mol.GetNumAtoms()
        bonds_added = []

        candidates = []
        for i in range(num_atoms):
            for j in range(i + 1, num_atoms):
                atom_i = mol.GetAtomWithIdx(i)
                atom_j = mol.GetAtomWithIdx(j)
                if atom_i.GetAtomicNum() == 0 or atom_j.GetAtomicNum() == 0:
                    continue
                distance = rdMolTransforms.GetBondLength(conf, i, j)
                symbol_i = atom_i.GetSymbol()
                symbol_j = atom_j.GetSymbol()
                radius_i = self._covalent_radius(symbol_i, atom_i.GetAtomicNum())
                radius_j = self._covalent_radius(symbol_j, atom_j.GetAtomicNum())
                expected = radius_i + radius_j
                tolerance = 1.2 if (symbol_i == "H" or symbol_j == "H") else 1.3
                if expected * 0.5 <= distance <= expected * tolerance:
                    candidates.append((distance, i, j, symbol_i, symbol_j))

        # Nearest pairs first. The monovalent-H rule below accepts whichever
        # partner it sees first, so index order would otherwise decide the
        # connectivity and the same geometry could bond an H differently
        # depending only on how the file happened to list its atoms.
        candidates.sort(key=lambda c: c[0])

        for distance, i, j, symbol_i, symbol_j in candidates:
            if mol.GetBondBetweenAtoms(i, j) is not None:
                continue
            if (symbol_i == "H" and mol.GetAtomWithIdx(i).GetDegree() >= 1) or (
                symbol_j == "H" and mol.GetAtomWithIdx(j).GetDegree() >= 1
            ):
                continue
            try:
                mol.AddBond(i, j, Chem.BondType.SINGLE)
                bonds_added.append((i, j, distance))
            except (RuntimeError, ValueError, TypeError):
                # Safe defensive fallback catching RuntimeError, ValueError, TypeError
                logging.debug("Suppressed non-critical error", exc_info=True)

        return len(bonds_added)

    @staticmethod
    def _write_project_json(file_path: str, data: dict[str, Any]) -> None:
        """Replace a project only after its complete JSON has been written."""
        # Resolve symlinks so os.replace updates the linked project rather
        # than swapping the link itself for a regular file.
        destination = os.path.realpath(file_path)
        try:
            existing_mode = stat.S_IMODE(os.stat(destination).st_mode)
        except FileNotFoundError:
            existing_mode = None
        # os.replace needs only a writable folder and ignores a protected file.
        check_writable(destination)
        temporary_path = None
        try:
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                dir=os.path.dirname(destination),
                prefix=f".{os.path.basename(destination)}.",
                suffix=".tmp",
                delete=False,
            ) as stream:
                temporary_path = stream.name
                json.dump(data, stream, indent=2, ensure_ascii=False)
                stream.flush()
                os.fsync(stream.fileno())
            if existing_mode is not None:
                # NamedTemporaryFile is owner-only; keep the project's access.
                os.chmod(temporary_path, existing_mode)
            os.replace(temporary_path, destination)
            temporary_path = None
        finally:
            if temporary_path is not None:
                try:
                    os.unlink(temporary_path)
                except OSError:
                    logging.exception("Failed to remove temporary project file")

    def save_project(self) -> None:
        """Save (Ctrl+S) - Defaults to PMEPRJ format."""
        current_path = self.host.init_manager.current_file_path
        if current_path and current_path.lower().endswith(".pmeraw"):
            # Never write the legacy pickle back; Save As only emits .pmeprj.
            self.host.update_status_message(
                "Raw (.pmeraw) files are read-only — saving as .pmeprj instead."
            )
            self.save_project_as()
            return

        if current_path and current_path.lower().endswith(".pmeprj"):
            try:
                json_data = self.host.state_manager.create_json_data()
                self._write_project_json(current_path, json_data)
                self.host.state_manager.project_written(json_data)

                self.host.set_has_unsaved_changes(False)
                self.host.state_manager.update_window_title()
                self.host.save_state_snapshot()
                self.host.update_status_message(
                    f"Project saved to {self.host.get_current_file_path()}"
                )
            except (OSError, IOError) as e:
                self.host.update_status_message(f"File I/O error: {e}")
            except (json.JSONDecodeError, TypeError, ValueError, RuntimeError) as e:
                self.host.update_status_message(f"Error saving project: {e}")
        else:
            self.save_project_as()

    def save_project_as(self) -> None:
        """Save As (Ctrl+Shift+S) — always saves in PMEPRJ format."""
        default_path = self._get_default_path(suffix=".pmeprj")

        file_path, _ = QFileDialog.getSaveFileName(
            self.host,
            "Save Project As",
            default_path,
            "PME Project Files (*.pmeprj);;All Files (*)",
        )
        file_path = complete_save_path(self.host, file_path, ".pmeprj")
        if not file_path:
            return

        try:
            json_data = self.host.state_manager.create_json_data()
            self._write_project_json(file_path, json_data)
            self.host.state_manager.project_written(json_data)

            self.host.set_has_unsaved_changes(False)
            self.host.set_current_file_path(file_path)
            self.host.update_window_title()
            self.host.save_state_snapshot()
            self.host.update_status_message(f"Project saved to {file_path}")
        except (OSError, IOError) as e:
            self.host.statusBar().showMessage(f"File I/O error: {e}")
        except (json.JSONDecodeError, TypeError, ValueError, RuntimeError) as e:
            self.host.statusBar().showMessage(f"Error saving project: {e}")

    def open_project(self) -> None:
        """Open an existing project file (legacy name — delegates to open_project_file)."""
        self.open_project_file()

    def open_project_file(self, file_path: Optional[str] = None) -> None:
        """Open project file (.pmeprj or .pmeraw).

        Unsaved-changes check is done in load_json_data / load_raw_data."""
        if not file_path:
            default_dir = (
                os.path.dirname(self.host.init_manager.current_file_path)
                if self.host.init_manager.current_file_path
                else ""
            )
            file_path, _ = QFileDialog.getOpenFileName(
                self.host,
                "Open Project File",
                default_dir,
                "PME Project Files (*.pmeprj);;PME Raw Files (*.pmeraw);;All Files (*)",
            )
            if not file_path:
                return

        if file_path.lower().endswith(".pmeprj"):
            self.load_json_data(file_path)
        elif file_path.lower().endswith(".pmeraw"):
            self.load_raw_data(file_path)
        else:
            self._report_load_error(
                "Project Load Error",
                "Error: Unable to determine file format or file corrupted.",
            )

    def save_as_json(self) -> None:
        """Save as PME Project (JSON) format."""
        default_path = self._get_default_path(suffix=".pmeprj")

        try:
            file_path, _ = QFileDialog.getSaveFileName(
                self.host,
                "Save as PME Project",
                default_path,
                "PME Project Files (*.pmeprj);;All Files (*)",
            )
            file_path = complete_save_path(self.host, file_path, ".pmeprj")
            if not file_path:
                return

            json_data = self.host.state_manager.create_json_data()
            self._write_project_json(file_path, json_data)
            self.host.state_manager.project_written(json_data)

            self.host.set_has_unsaved_changes(False)
            self.host.set_current_file_path(file_path)
            self.host.state_manager.update_window_title()
            self.host.update_status_message(f"PME Project saved to {file_path}")
        except (OSError, IOError) as e:
            self.host.update_status_message(f"File I/O error: {e}")
        except (json.JSONDecodeError, TypeError, ValueError, RuntimeError) as e:
            self.host.update_status_message(f"Error saving PME Project file: {e}")

    @staticmethod
    def _repair_note(count: int) -> str:
        """Status-bar suffix naming bonds that repair_bond_orders made single."""
        if not count:
            return ""
        return f" ({count} bond(s) of unsupported type now drawn as single)"

    def load_json_data(self, file_path: Optional[str] = None) -> None:
        """Load PME Project (.pmeprj) file."""
        if not self.host.state_manager.check_unsaved_changes():
            return

        if not file_path:
            default_dir = (
                os.path.dirname(self.host.init_manager.current_file_path)
                if self.host.init_manager.current_file_path
                else ""
            )
            file_path, _ = QFileDialog.getOpenFileName(
                self.host,
                "Open PME Project File",
                default_dir,
                "PME Project Files (*.pmeprj);;All Files (*)",
            )
            if not file_path:
                return

        try:
            # Read and validate before clearing, so a corrupt or foreign file
            # leaves the current document in place.
            with open(file_path, "r", encoding="utf-8") as f:
                json_data = json.load(f)

            if (
                not isinstance(json_data, dict)
                or json_data.get("format") != "PME Project"
            ):
                QMessageBox.warning(
                    self.host,
                    "Invalid Format",
                    "This file is not a valid PME Project format.",
                )
                return

            repaired = repair_bond_orders(json_data)
            validate_project_data(json_data)
            if not self.host.edit_actions_manager.clear_all(skip_check=True):
                return

            file_version = json_data.get("version", "1.0")
            if file_version != "1.0":
                QMessageBox.information(
                    self.host,
                    "Version Notice",
                    f"This file was created with PME Project version {file_version}.\n"
                    "Loading will be attempted but some features may not work correctly.",
                )

            self.host.ui_manager.restore_ui_for_editing()
            self.host.state_manager.load_from_json_data(json_data)
            self.host.state_manager.reset_undo_stack()
            self.host.set_has_unsaved_changes(False)
            self.host.set_current_file_path(file_path)
            self.host.update_window_title()
            self.host.statusBar().showMessage(
                f"PME Project loaded from {file_path}" + self._repair_note(repaired)
            )

            # Reset camera/zoom after drawing
            QTimer.singleShot(50, self.host, self._plotter_view_isometric)
            QTimer.singleShot(100, self.host, self._plotter_render)
            QTimer.singleShot(100, self.host, self.host.view_3d_manager.fit_to_view)

        except FileNotFoundError:
            self._report_load_error(
                "Project Load Error", f"File not found: {file_path}"
            )
        except json.JSONDecodeError as e:
            self._report_load_error("Project Load Error", f"Invalid JSON format: {e}")
        except (OSError, IOError) as e:
            self._report_load_error("Project Load Error", f"File I/O error: {e}")
        except (
            TypeError,
            ValueError,
            RuntimeError,
            AttributeError,
            KeyError,
            IndexError,
        ) as e:
            self._report_load_error(
                "Project Load Error", f"Data corruption in PME Project file: {e}"
            )

    def save_raw_data(self) -> None:
        """Save as PME Raw (pickle) format."""

        if (
            not self.host.state_manager.data.atoms
            and not self.host.view_3d_manager.current_mol
        ):
            self.host.statusBar().showMessage("Error: Nothing to save.")
            return

        default_path = self._get_default_path(suffix=".pmeraw")

        try:
            file_path, _ = QFileDialog.getSaveFileName(
                self.host,
                "Save Project File",
                default_path,
                "Project Files (*.pmeraw);;All Files (*)",
            )
            file_path = complete_save_path(self.host, file_path, ".pmeraw")
            if not file_path:
                return

            with self.host.compute_manager.structure_before_conversion():
                save_data = self.host.state_manager.get_current_state()
            with open(file_path, "wb") as f:
                pickle.dump(save_data, f)

            # An export: the document and its unsaved changes stay as they are.
            self.host.statusBar().showMessage(f"Project saved to {file_path}")
        except (OSError, IOError) as e:
            self.host.update_status_message(f"File I/O error: {e}")
        except (pickle.PicklingError, TypeError, ValueError, RuntimeError) as e:
            self.host.statusBar().showMessage(f"Export error: {e}")

    def load_mol_file(self, file_path: Optional[str] = None) -> None:
        """Import a MOL/SDF file and add its contents to the 2D editor."""
        if not file_path:
            default_dir = (
                os.path.dirname(self.host.init_manager.current_file_path)
                if self.host.init_manager.current_file_path
                else ""
            )
            file_path, _ = QFileDialog.getOpenFileName(
                self.host,
                "Import MOL File",
                default_dir,
                "Chemical Files (*.mol *.sdf);;All Files (*)",
            )
            if not file_path:
                return

        if not os.path.exists(file_path):
            self.host.statusBar().showMessage(f"File not found: {file_path}")
            return

        try:
            # Both readers can come back empty on a malformed file; the stubs
            # do not say so, hence the explicit declaration. The None check
            # below covers that.
            mol: Optional[Chem.Mol] = self._read_mol_or_sdf(file_path)

            if mol is None:
                raise ValueError("Failed to read molecule from file.")

            Chem.Kekulize(mol)

            if mol.GetNumConformers() == 0 or mol.GetConformer().Is3D():
                lay_out_keeping_arrangements(mol, rdDepictor.Compute2DCoords)

            rdmolops.AssignStereochemistry(mol, cleanIt=True, force=True)
            mol = wedge_for_import(mol)
            conf = mol.GetConformer()
            ez_stereo = cip_ez_stereo(mol)

            self.host.ui_manager.ensure_2d_editable()
            SCALE_FACTOR = 50.0
            existing_atoms = self.host.state_manager.data.atoms
            if existing_atoms:
                max_x = max(
                    v["pos"].x() if hasattr(v["pos"], "x") else v["pos"][0]
                    for v in existing_atoms.values()
                )
                avg_y = sum(
                    v["pos"].y() if hasattr(v["pos"], "y") else v["pos"][1]
                    for v in existing_atoms.values()
                ) / len(existing_atoms)
                left_extent = StringImporterManager.left_extent(mol)
                place_center = QPointF(max_x + IMPORT_GAP + left_extent, avg_y)
            else:
                place_center = self.host.init_manager.view_2d.mapToScene(
                    self.host.init_manager.view_2d.viewport().rect().center()
                )

            positions = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
            mol_center_x = (
                sum(p.x for p in positions) / len(positions) if positions else 0.0
            )
            mol_center_y = (
                sum(p.y for p in positions) / len(positions) if positions else 0.0
            )

            changes = import_changes(mol)
            rdkit_idx_to_my_id = {}
            for i in range(mol.GetNumAtoms()):
                atom = mol.GetAtomWithIdx(i)
                pos = conf.GetAtomPosition(i)
                scene_x = ((pos.x - mol_center_x) * SCALE_FACTOR) + place_center.x()
                scene_y = (-(pos.y - mol_center_y) * SCALE_FACTOR) + place_center.y()
                atom_id = self.host.init_manager.scene.create_atom(
                    atom.GetSymbol(),
                    QPointF(scene_x, scene_y),
                    charge=drawn_charge(atom),
                    radical=atom.GetNumRadicalElectrons(),
                )
                rdkit_idx_to_my_id[i] = atom_id

            for bond in mol.GetBonds():
                stereo = 0
                b_dir = bond.GetBondDir()
                if b_dir == Chem.BondDir.BEGINWEDGE:
                    stereo = 1
                elif b_dir == Chem.BondDir.BEGINDASH:
                    stereo = 2
                stereo = ez_stereo.get(bond.GetIdx(), stereo)
                self.host.init_manager.scene.create_bond(
                    self.host.init_manager.scene.atom_items[
                        rdkit_idx_to_my_id[bond.GetBeginAtomIdx()]
                    ],
                    self.host.init_manager.scene.atom_items[
                        rdkit_idx_to_my_id[bond.GetEndAtomIdx()]
                    ],
                    bond_order=drawn_bond_order(bond),
                    bond_stereo=stereo,
                    bond_dative=is_arrow(bond),
                )

            self.host.statusBar().showMessage(
                f"Imported {os.path.basename(file_path)} with changes: {changes}"
                if changes
                else f"Successfully imported {file_path}"
            )
            self.host.init_manager.scene.update_all_items()
            self.host.edit_actions_manager.push_undo_state()
            QTimer.singleShot(100, self.host, self.host.view_3d_manager.fit_to_view)
        except SdfSelectionCancelled:
            self.host.statusBar().showMessage("Import cancelled.")
        except (
            OSError,
            IOError,
            ValueError,
            RuntimeError,
            AttributeError,
            KeyError,
        ) as e:
            self._report_load_error("MOL Import Error", f"Error loading file: {e}")

    @staticmethod
    def _stamp_mol_header(lines: List[str], dimension: str) -> None:
        """Name MoleditPy in place of RDKit in the header of a MOL block.

        Readers expect the dimension code in columns 21-22 of the second line,
        which leaves no room for the version: it goes to the comment line.
        """
        if len(lines) > 2 and "RDKit" in lines[1]:
            lines[1] = f" {'MoleditPy':<19}{dimension}"
            lines[2] = lines[2] or f"MoleditPy Ver. {VERSION}"

    def save_as_mol(self) -> None:
        """Save current 2D structure as MOL file."""
        try:
            # The file has no field for E/Z: a label that differs from the
            # drawing needs a layout that shows it.
            data = self.host.state_manager.data
            mol_block = None
            if not ez_labels_match_drawing(data):
                mol_block = self.host.compute_manager.ez_consistent_mol_block()
            if not mol_block:
                mol_block = data.to_mol_block()
            if not mol_block:
                self.host.statusBar().showMessage("Error: No 2D data to save.")
                return
            lines = mol_block.split("\n")
            self._stamp_mol_header(lines, "2D")

            default_path = self._get_default_path(suffix="-2d.mol")

            file_path, _ = QFileDialog.getSaveFileName(
                self.host,
                "Save 2D MOL File",
                default_path,
                "MOL Files (*.mol);;All Files (*)",
            )
            file_path = complete_save_path(self.host, file_path, ".mol")
            if file_path:
                with open(file_path, "w", encoding="utf-8") as f:
                    f.write("\n".join(lines))
                self.host.statusBar().showMessage(f"2D data saved to {file_path}")
        except (OSError, IOError, ValueError, RuntimeError, AttributeError) as e:
            self.host.statusBar().showMessage(f"Error saving MOL: {e}")

    def load_xyz_for_3d_viewing(self, file_path: Optional[str] = None) -> None:
        """Load XYZ file and display in 3D viewer."""
        if not self.host.state_manager.check_unsaved_changes():
            return
        if not file_path:
            default_dir = (
                os.path.dirname(self.host.init_manager.current_file_path)
                if self.host.init_manager.current_file_path
                else ""
            )
            file_path, _ = QFileDialog.getOpenFileName(
                self.host,
                "Load 3D XYZ (View Only)",
                default_dir,
                "XYZ Files (*.xyz);;All Files (*)",
            )
            if not file_path:
                return

        try:
            mol = self.load_xyz_file(file_path)
            if mol is None:
                raise ValueError(
                    self._xyz_error or "Failed to create molecule from XYZ file."
                )

            self.host.edit_actions_manager.clear_all(skip_check=True)
            self.host.set_current_molecule(mol)
            self.host.set_atom_id_to_rdkit_idx_map({})

            # Determine is_xyz_derived: True only when bond estimation was skipped

            skip_flag = False
            with suppress_log(AttributeError, KeyError, RuntimeError, TypeError):
                if mol.HasProp("_xyz_skip_checks"):
                    skip_flag = bool(mol.GetIntProp("_xyz_skip_checks"))
            self.host.is_xyz_derived = skip_flag or (mol.GetNumBonds() == 0)

            self.host.view_3d_manager.draw_molecule_3d(mol)

            # Reset camera/zoom after drawing
            QTimer.singleShot(50, self.host, self._plotter_view_isometric)
            QTimer.singleShot(100, self.host, self._plotter_render)

            self.host.ui_manager.enter_3d_viewer_mode()

            self.host.ui_manager.enable_3d_features(True)

            self.host.view_3d_manager.update_atom_id_menu_text()
            self.host.view_3d_manager.update_atom_id_menu_state()

            if self.host.statusBar():
                message = f"3D Viewer Mode: Loaded {os.path.basename(file_path)}"
                message += self._xyz_load_note(mol)
                nonstandard = 0
                with suppress_log(AttributeError, KeyError, RuntimeError, TypeError):
                    if mol.HasProp("_xyz_nonstandard_rows"):
                        nonstandard = mol.GetIntProp("_xyz_nonstandard_rows")
                if nonstandard:
                    message += (
                        f" (non-standard columns in {nonstandard} row(s); "
                        "coordinates read from the numeric columns)"
                    )
                self.host.statusBar().showMessage(message)
            self.host.set_current_file_path(file_path)
            self.host.edit_actions_manager.reset_history()
            self.host.set_has_unsaved_changes(False)
            self.host.state_manager.update_window_title()
        except XyzLoadCancelled:
            self.host.statusBar().showMessage("Open cancelled.")
        except (OSError, IOError, ValueError, RuntimeError, AttributeError) as e:
            self._report_load_error("XYZ Load Error", f"XYZ Load failed: {e}")

    def load_mol_file_for_3d_viewing(self, file_path: Optional[str] = None) -> None:
        """Open MOL/SDF file in 3D viewer."""
        if not self.host.state_manager.check_unsaved_changes():
            return
        if not file_path:
            default_dir = (
                os.path.dirname(self.host.init_manager.current_file_path)
                if self.host.init_manager.current_file_path
                else ""
            )
            file_path, _ = QFileDialog.getOpenFileName(
                self.host,
                "Open MOL/SDF File",
                default_dir,
                "MOL/SDF Files (*.mol *.sdf);;All Files (*)",
            )
            if not file_path:
                return
        try:
            mol = self._read_mol_or_sdf(file_path)

            if mol is None:
                raise ValueError("Failed to load molecule.")
            if mol.GetNumConformers() == 0:
                rdDistGeom.EmbedMolecule(mol)

            self.host.edit_actions_manager.clear_all(skip_check=True)
            self.host.set_current_molecule(mol)
            self.host.set_atom_id_to_rdkit_idx_map({})
            self.host.is_xyz_derived = False
            self.host.view_3d_manager.draw_molecule_3d(mol)

            # Reset camera/zoom after drawing
            QTimer.singleShot(50, self.host, self._plotter_view_isometric)
            QTimer.singleShot(100, self.host, self._plotter_render)

            self.host.ui_manager.enter_3d_viewer_mode()
            self.host.ui_manager.enable_3d_features(True)
            self.host.view_3d_manager.update_atom_id_menu_text()
            self.host.view_3d_manager.update_atom_id_menu_state()
            self.host.update_status_message(f"Loaded {file_path} in 3D viewer")
            self.host.set_current_file_path(file_path)
            self.host.edit_actions_manager.reset_history()
            self.host.set_has_unsaved_changes(False)
            self.host.state_manager.update_window_title()
        except SdfSelectionCancelled:
            self.host.statusBar().showMessage("Open cancelled.")
        except (OSError, IOError, ValueError, RuntimeError, AttributeError) as e:
            self._report_load_error("3D MOL Load Error", f"3D MOL Load failed: {e}")

    def save_3d_as_mol(self) -> None:
        """Save current 3D structure as MOL file."""
        if not self.host.view_3d_manager.current_mol:
            self.host.statusBar().showMessage("Error: No 3D structure to save.")
            return
        default_path = self._get_default_path(suffix=".mol")
        file_path, _ = QFileDialog.getSaveFileName(
            self.host,
            "Save 3D MOL File",
            default_path,
            "MOL Files (*.mol);;All Files (*)",
        )
        file_path = complete_save_path(self.host, file_path, ".mol")
        if file_path:
            try:
                mol_block = Chem.MolToMolBlock(
                    self.host.view_3d_manager.current_mol, includeStereo=True
                )
                lines = mol_block.split("\n")
                self._stamp_mol_header(lines, "3D")
                with open(file_path, "w", encoding="utf-8") as f:
                    f.write("\n".join(lines))
                self.host.statusBar().showMessage(f"3D data saved to {file_path}")
            except (OSError, IOError, ValueError, RuntimeError, AttributeError) as e:
                self.host.statusBar().showMessage(f"Error saving 3D MOL: {e}")

    def _xyz_comment_line(self, mol: Chem.Mol) -> str:
        """Comment line of an XYZ export: charge and multiplicity where known.

        Without assigned bond orders the charge is known only if the file or the
        user stated it. A multiplicity is left out if the number of electrons
        rules out what the structure shows, as for most drawn metal complexes.
        """
        generated = f"Generated by MoleditPy Ver. {VERSION}"
        recorded = recorded_charge_and_multiplicity(mol)
        if recorded is not None:
            return f"chrg = {recorded[0]}  mult = {recorded[1]} | {generated}"
        charge_stated = bool(mol.HasProp("_xyz_charge"))
        bonds_guessed = mol.HasProp("_xyz_skip_checks") or (
            self.host.is_xyz_derived is True and not charge_stated
        )
        charge, multiplicity = estimate_charge_and_multiplicity(
            mol, bonds_known=not bonds_guessed
        )
        if bonds_guessed:
            if charge or charge_stated:
                return f"chrg = {charge} | {generated}"
            return generated
        if multiplicity != Descriptors.NumRadicalElectrons(mol) + 1:
            return f"chrg = {charge} | {generated}"
        return f"chrg = {charge}  mult = {multiplicity} | {generated}"

    def save_as_xyz(self) -> None:
        """Save current 3D structure as XYZ file."""
        if not self.host.view_3d_manager.current_mol:
            self.host.statusBar().showMessage(
                "Error: Please generate a 3D structure first."
            )
            return

        default_path = self._get_default_path(suffix=".xyz")
        file_path, _ = QFileDialog.getSaveFileName(
            self.host,
            "Save 3D XYZ File",
            default_path,
            "XYZ Files (*.xyz);;All Files (*)",
        )
        file_path = complete_save_path(self.host, file_path, ".xyz")
        if file_path:
            try:
                conf = self.host.view_3d_manager.current_mol.GetConformer()
                num_atoms = self.host.view_3d_manager.current_mol.GetNumAtoms()
                xyz_lines = [str(num_atoms)]
                xyz_lines.append(
                    self._xyz_comment_line(self.host.view_3d_manager.current_mol)
                )
                for i in range(num_atoms):
                    pos = conf.GetAtomPosition(i)
                    atom = self.host.view_3d_manager.current_mol.GetAtomWithIdx(i)
                    symbol = atom.GetSymbol()
                    if atom.GetAtomicNum() == 0 and atom.HasProp("xyz_original_symbol"):
                        symbol = atom.GetProp("xyz_original_symbol")
                    xyz_lines.append(
                        f"  {symbol:<5}{pos.x:>15.8f}{pos.y:>15.8f}{pos.z:>15.8f}"
                    )

                with open(file_path, "w", encoding="utf-8") as f:
                    f.write("\n".join(xyz_lines) + "\n")
                self.host.statusBar().showMessage(f"Successfully saved to {file_path}")
            except (OSError, IOError, ValueError, RuntimeError, AttributeError) as e:
                self.host.statusBar().showMessage(f"Error saving XYZ: {e}")

    def _confirm_pickle_load(self, file_path: str) -> bool:
        """Ask before unpickling a .pmeraw file, which can run arbitrary code."""
        box = QMessageBox(self.host)
        box.setIcon(QMessageBox.Icon.Warning)
        box.setWindowTitle("Open Raw Project File?")
        box.setText("This file is in the legacy raw (pickle) format.")
        box.setInformativeText(
            f"{os.path.basename(file_path)}\n\n"
            "Raw project files are a legacy binary format. MoleditPy refuses "
            "any code embedded in them, but only open .pmeraw files that you "
            "created yourself or received from a source you trust.\n\n"
            "The .pmeprj format is safe and is recommended instead."
        )
        open_button = box.addButton("Open", QMessageBox.ButtonRole.AcceptRole)
        cancel_button = box.addButton(QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(cancel_button)
        box.exec()
        return box.clickedButton() is open_button

    def load_raw_data(self, file_path: Optional[str] = None) -> None:
        """Open a .pmeraw pickle project file."""
        if not self.host.state_manager.check_unsaved_changes():
            return

        if not file_path:
            default_dir = (
                os.path.dirname(self.host.init_manager.current_file_path)
                if self.host.init_manager.current_file_path
                else ""
            )
            file_path, _ = QFileDialog.getOpenFileName(
                self.host,
                "Open Project File",
                default_dir,
                "Project Files (*.pmeraw);;All Files (*)",
            )
            if not file_path:
                return

        if not self._confirm_pickle_load(file_path):
            self.host.update_status_message("Opening raw project file cancelled.")
            return

        try:
            # Unpickle before clearing, so an unreadable file keeps the document.
            with open(file_path, "rb") as f:
                loaded_data = load_raw_project(f)
            repaired = repair_bond_orders(loaded_data)
            validate_raw_project_data(loaded_data)
            if not self.host.edit_actions_manager.clear_all(skip_check=True):
                return
            self.host.ui_manager.restore_ui_for_editing()
            self.host.state_manager.set_state_from_data(loaded_data)
            self.host.state_manager.reset_undo_stack()
            self.host.set_has_unsaved_changes(False)
            self.host.set_current_file_path(file_path)
            self.host.update_window_title()
            self.host.statusBar().showMessage(
                f"Project loaded from {file_path}" + self._repair_note(repaired)
            )

            # Reset camera/zoom after drawing
            QTimer.singleShot(50, self.host, self._plotter_view_isometric)
            QTimer.singleShot(100, self.host, self._plotter_render)

        except FileNotFoundError:
            self._report_load_error(
                "Project Load Error", f"File not found: {file_path}"
            )
        except (OSError, IOError) as e:
            self._report_load_error("Project Load Error", f"File I/O error: {e}")
        except (pickle.UnpicklingError, EOFError, ImportError) as e:
            self._report_load_error(
                "Project Load Error", f"Invalid project file format: {e}"
            )
        except (
            TypeError,
            ValueError,
            RuntimeError,
            AttributeError,
            KeyError,
            IndexError,
        ) as e:
            self._report_load_error(
                "Project Load Error", f"Error loading project file: {e}"
            )

    def _set_mol_prop(self, mol: Chem.Mol, prop_name: str, value: Any) -> None:
        """Set an RDKit molecule property safely."""
        try:
            if isinstance(value, int):
                mol.SetIntProp(prop_name, value)
            elif isinstance(value, float):
                mol.SetDoubleProp(prop_name, value)
            else:
                mol.SetProp(prop_name, str(value))
        except (RuntimeError, ValueError, AttributeError, TypeError):
            logging.debug("Suppressed non-critical error", exc_info=True)

    def _get_mol_prop(self, mol: Chem.Mol, prop_name: str, default: Any = None) -> Any:
        """Get an RDKit molecule property safely, trying int/float/str in order."""
        try:
            if not mol.HasProp(prop_name):
                return default
            # The three getters have different return types, so the list
            # element type collapses to object unless it is spelled out.
            getters: List[Callable[[str], Any]] = [
                mol.GetIntProp,
                mol.GetDoubleProp,
                mol.GetProp,
            ]
            for getter in getters:
                try:
                    return getter(prop_name)
                except (RuntimeError, ValueError, AttributeError, TypeError):
                    continue
            return default
        except (RuntimeError, ValueError, AttributeError, TypeError):
            return default


def _set_mol_prop_safe(mol: Chem.Mol, key: str, val: Any) -> None:
    """Module-level helper: set an int or float property on an RDKit mol silently."""

    with suppress_log(RuntimeError, TypeError, ValueError, AttributeError):
        if isinstance(val, int):
            mol.SetIntProp(key, val)
        elif isinstance(val, float):
            mol.SetDoubleProp(key, val)

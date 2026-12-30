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
from typing import Any, Dict, List, Set

# RDKit imports (explicit to satisfy flake8 and used features)
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdmolops

# PySide6 Modules
from PySide6.QtCore import QPointF, QTimer
from PySide6.QtWidgets import QInputDialog

from ..core.dative_bond import (
    drawn_charge,
    is_arrow,
    parse_with_dative,
    separate_dative_charges,
    wedge_beside_arrows,
)
from ..core.metal_arrangement import follow_square_planar_tags
from ..core.molecular_data import RS_LABELS, assign_cip_labels, cip_ez_stereo

# Scene pixels per RDKit 2D-depiction unit (one bond length is ~1.5 units).
SCALE_FACTOR = 50.0
# Horizontal gap between an imported molecule and the atoms already drawn.
IMPORT_GAP = 80.0


# Atoms or bonds named in one import message.
MAX_NAMED = 8


def _name_list(names: List[str]) -> str:
    """Join names, shortened to MAX_NAMED."""
    rest = len(names) - MAX_NAMED
    more = f" and {rest} more" if rest > 0 else ""
    return ", ".join(names[:MAX_NAMED]) + more


def drawn_bond_order(bond: Any) -> int:
    """Order to draw *bond* with; a type the editor lacks becomes a single bond."""
    return {Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(bond.GetBondType(), 1)


def import_changes(mol: Any) -> str:
    """What the 2D editor cannot keep of a kekulized *mol*, or "".

    It stores element, charge, radicals, dative bonds and bonds of order 1 to 3. Hydrogen
    counts are derived again, which goes wrong for metal hydrides. Atoms are
    numbered from 1 in the source's order.
    """

    def _name(atom: Any) -> str:
        """Element and number of an atom."""
        return f"{atom.GetSymbol()}{atom.GetIdx() + 1}"

    drawn = Chem.RWMol()
    for atom in mol.GetAtoms():
        copy = Chem.Atom(atom.GetAtomicNum())
        copy.SetFormalCharge(atom.GetFormalCharge())
        copy.SetNumRadicalElectrons(atom.GetNumRadicalElectrons())
        drawn.AddAtom(copy)
    single = []
    atoms_at_single: Set[int] = set()
    for bond in mol.GetBonds():
        begin, end = bond.GetBeginAtom(), bond.GetEndAtom()
        order = drawn_bond_order(bond)
        is_dative = bond.GetBondType() == Chem.BondType.DATIVE
        drawn_type = Chem.BondType.DATIVE if is_dative else Chem.BondType.values[order]
        drawn.AddBond(begin.GetIdx(), end.GetIdx(), drawn_type)
        if order == 1 and bond.GetBondTypeAsDouble() != 1.0:
            single.append(f"{_name(begin)}-{_name(end)}")
            atoms_at_single.update((begin.GetIdx(), end.GetIdx()))
    separate_dative_charges(drawn)
    try:
        Chem.SanitizeMol(drawn)
    except (RuntimeError, ValueError):
        logging.debug("The imported molecule is invalid as drawn", exc_info=True)
        drawn.UpdatePropertyCache(strict=False)

    hydrogens = [
        f"{_name(a)} ({a.GetTotalNumHs()} to {b.GetTotalNumHs()})"
        for a, b in zip(mol.GetAtoms(), drawn.GetAtoms())
        if a.GetTotalNumHs() != b.GetTotalNumHs() and a.GetIdx() not in atoms_at_single
    ]
    notes = [
        f"{text} {_name_list(names)}"
        for text, names in (
            ("hydrogen count changed at", hydrogens),
            ("drawn as single bond:", single),
        )
        if names
    ]
    return "; ".join(notes)


# --- Classes ---
class StringImporterManager:
    """Mixin for string-based molecular input (SMILES, InChI)."""

    def __init__(self, host: Any) -> None:
        """Initialize StringImporterManager for SMILES and InChI text inputs."""
        self.host = host

    def import_smiles_dialog(self) -> None:
        """Dialog for SMILES input."""
        smiles, ok = QInputDialog.getText(
            self.host, "Import SMILES", "Enter SMILES string:"
        )
        if ok and smiles:
            self.load_from_smiles(smiles)

    def import_inchi_dialog(self) -> None:
        """Dialog for InChI input."""
        inchi, ok = QInputDialog.getText(
            self.host, "Import InChI", "Enter InChI string:"
        )
        if ok and inchi:
            self.load_from_inchi(inchi)

    def _placement_center(self, left_extent: float = 0.0) -> QPointF:
        """Return the scene point where the next imported molecule should be centered.

        If the editor already contains atoms, the new molecule's left edge is
        put IMPORT_GAP to the right of the rightmost atom, so its center goes
        *left_extent* (its center-to-left-edge width) further right and the two
        do not overlap. Otherwise use the current viewport center.
        """
        existing = self.host.state_manager.data.atoms
        if existing:

            def _x(v: Any) -> float:
                """Extract x-coordinate from point."""
                return float(v["pos"].x() if hasattr(v["pos"], "x") else v["pos"][0])

            def _y(v: Any) -> float:
                """Extract y-coordinate from point."""
                return float(v["pos"].y() if hasattr(v["pos"], "y") else v["pos"][1])

            max_x = max(_x(v) for v in existing.values())
            avg_y = sum(_y(v) for v in existing.values()) / len(existing)
            return QPointF(max_x + IMPORT_GAP + left_extent, avg_y)

        return self.host.init_manager.view_2d.mapToScene(  # type: ignore[no-any-return]
            self.host.init_manager.view_2d.viewport().rect().center()
        )

    def _place_mol_bonds(self, mol: Any, rdkit_idx_to_my_id: Dict[int, int]) -> None:
        """Create bonds in the 2D scene from an RDKit molecule."""
        ez_stereo = cip_ez_stereo(mol)
        for bond in mol.GetBonds():
            b_idx, e_idx = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            b_dir = bond.GetBondDir()
            stereo = 0
            if b_dir == Chem.BondDir.BEGINWEDGE:
                stereo = 1
            elif b_dir == Chem.BondDir.BEGINDASH:
                stereo = 2
            stereo = ez_stereo.get(bond.GetIdx(), stereo)

            if b_idx in rdkit_idx_to_my_id and e_idx in rdkit_idx_to_my_id:
                a1_id = rdkit_idx_to_my_id[b_idx]
                a2_id = rdkit_idx_to_my_id[e_idx]
                a1_item = self.host.init_manager.scene.atom_items[a1_id]
                a2_item = self.host.init_manager.scene.atom_items[a2_id]
                self.host.init_manager.scene.create_bond(
                    a1_item,
                    a2_item,
                    bond_order=drawn_bond_order(bond),
                    bond_stereo=stereo,
                    bond_dative=is_arrow(bond),
                )

    def _label_stereocenters(
        self, mol: Any, rdkit_idx_to_my_id: Dict[int, int]
    ) -> None:
        """Give each specified stereocenter its CIP R/S label in the editor.

        The label fixes the configuration the string specified, so later
        edits to the wedges cannot silently invert it, and shows it on the
        2D canvas.
        """
        try:
            probe = Chem.Mol(mol)
            assign_cip_labels(probe)
        except (RuntimeError, ValueError) as e:
            logging.warning("CIP labelling of the imported molecule failed: %s", e)
            return
        scene = self.host.init_manager.scene
        for atom in probe.GetAtoms():
            if not atom.HasProp("_CIPCode"):
                continue
            label = atom.GetProp("_CIPCode")
            atom_id = rdkit_idx_to_my_id.get(atom.GetIdx())
            if label in RS_LABELS and atom_id is not None:
                scene.set_atom_rs_label(scene.atom_items[atom_id], label)

    @staticmethod
    def left_extent(mol: Any) -> float:
        """Scene width from the molecule's placement center to its leftmost atom."""
        if mol.GetNumAtoms() == 0:
            return 0.0
        conf = mol.GetConformer()
        xs: List[float] = [conf.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
        return (sum(xs) / len(xs) - min(xs)) * SCALE_FACTOR

    _left_extent = left_extent  # former name, for plugins

    def _place_mol_atoms(
        self, mol: Any, conf: Any, place_center: QPointF
    ) -> Dict[int, int]:
        """Create atoms in the 2D scene and return rdkit_idx → atom_id mapping."""
        positions = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
        mol_center_x = (
            sum(p.x for p in positions) / len(positions) if positions else 0.0
        )
        mol_center_y = (
            sum(p.y for p in positions) / len(positions) if positions else 0.0
        )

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
        return rdkit_idx_to_my_id

    @staticmethod
    def _prepare_2d(mol: Any) -> None:
        """Lay *mol* out in 2D, kekulized, with wedges for its stereocenters."""
        rdDepictor.Compute2DCoords(mol)
        follow_square_planar_tags(mol)
        Chem.Kekulize(mol)
        rdmolops.AssignStereochemistry(mol, cleanIt=True, force=True)
        wedge_beside_arrows(mol)

    def _add_to_scene(self, mol: Any, source: str) -> None:
        """Draw a prepared *mol* right of any existing atoms; *source* names the format."""
        try:
            self.host.ui_manager.ensure_2d_editable()
            changes = import_changes(mol)
            place_center = self._placement_center(self.left_extent(mol))
            rdkit_idx_to_my_id = self._place_mol_atoms(
                mol, mol.GetConformer(), place_center
            )
            self._place_mol_bonds(mol, rdkit_idx_to_my_id)
            self._label_stereocenters(mol, rdkit_idx_to_my_id)

            self.host.statusBar().showMessage(
                f"Loaded from {source} with changes: {changes}"
                if changes
                else f"Successfully loaded from {source}."
            )
            self.host.init_manager.scene.update_all_items()
            self.host.edit_actions_manager.push_undo_state()
            QTimer.singleShot(0, self.host.view_3d_manager.fit_to_view)

        except (AttributeError, RuntimeError, ValueError, TypeError) as e:
            self.host.statusBar().showMessage(f"Error loading from {source}: {e}")

    def load_from_smiles(self, smiles_string: str) -> None:
        """Add a molecule from a SMILES string to the 2D editor."""
        cleaned_smiles = smiles_string.strip()

        try:
            # RDKit parses "" as an empty molecule, not None.
            if not cleaned_smiles:
                raise ValueError("SMILES string was empty.")
            mol = parse_with_dative(
                lambda sanitize: Chem.MolFromSmiles(cleaned_smiles, sanitize=sanitize),
                from_smiles=True,
            )
            if mol is None:
                raise ValueError("Invalid SMILES string.")
            self._prepare_2d(mol)
        except ValueError as e:
            self.host.statusBar().showMessage(f"Invalid SMILES: {e}")
            return
        except (RuntimeError, TypeError, AttributeError) as e:
            self.host.statusBar().showMessage(f"Error parsing SMILES: {e}")
            return

        self._add_to_scene(mol, "SMILES")

    def load_from_inchi(self, inchi_string: str) -> None:
        """Add a molecule from an InChI string to the 2D editor."""
        cleaned_inchi = inchi_string.strip()

        try:
            mol = Chem.MolFromInchi(cleaned_inchi)
            if mol is None:
                if not cleaned_inchi:
                    raise ValueError("InChI string was empty.")
                raise ValueError("Invalid InChI string.")
            self._prepare_2d(mol)
        except ValueError as e:
            self.host.statusBar().showMessage(f"Invalid InChI: {e}")
            return
        except (RuntimeError, TypeError, AttributeError) as e:
            self.host.statusBar().showMessage(f"Error parsing InChI: {e}")
            return

        self._add_to_scene(mol, "InChI")

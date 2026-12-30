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
from typing import Dict, List, Optional

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QGridLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem import inchi as rd_inchi

from ..core.stereo_check import with_stereo_from_3d
from ..core.dative_bond import without_dative_bonds


class AnalysisWindow(QDialog):
    """Dialog displaying molecular formula, weight, and other computed properties."""

    def __init__(
        self,
        mol: Chem.Mol,
        parent: Optional[QWidget] = None,
        is_xyz_derived: bool = False,
    ) -> None:
        """Initialize analysis window for molecular properties."""
        super().__init__(parent)
        self.mol = mol
        self.is_xyz_derived = is_xyz_derived  # Flag indicating if derived from XYZ
        self.setWindowTitle("Molecule Analysis")
        self.setMinimumWidth(400)
        self.init_ui()

    def init_ui(self) -> None:
        """Build the analysis layout with computed molecular properties."""
        main_layout = QVBoxLayout(self)
        grid_layout = QGridLayout()

        # --- Calculate molecular properties ---
        try:
            # Import RDKit modules

            if self.is_xyz_derived:
                # XYZ-derived: Calculate directly from original atomic information
                # (Avoids inaccuracies from bond estimation)

                # Retrieve original atomic data from XYZ file
                if hasattr(self.mol, "xyz_atom_data"):
                    xyz_atoms = self.mol.xyz_atom_data
                else:
                    # Fallback: Retrieve from RDKit object
                    xyz_atoms = [
                        (atom.GetSymbol(), 0, 0, 0) for atom in self.mol.GetAtoms()
                    ]

                # Summarize atom counts and element types
                atom_counts: Dict[str, int] = {}
                total_atoms = len(xyz_atoms)
                num_heavy_atoms = 0

                for symbol, _x, _y, _z in xyz_atoms:
                    atom_counts[symbol] = atom_counts.get(symbol, 0) + 1
                    if symbol != "H":  # Non-hydrogen
                        num_heavy_atoms += 1

                # RDKit's CalcMolFormula order, so XYZ and MOL sources agree:
                # C, then H, then the rest alphabetically.
                ordered: List[str] = [e for e in ("C", "H") if e in atom_counts]
                ordered += sorted(e for e in atom_counts if e not in ("C", "H"))
                formula_parts = [
                    e if atom_counts[e] == 1 else f"{e}{atom_counts[e]}"
                    for e in ordered
                ]

                mol_formula = "".join(formula_parts)

                # Get molecular weight and exact mass from RDKit

                mol_wt = 0.0
                exact_mw = 0.0
                pt = Chem.GetPeriodicTable()

                for symbol, count in atom_counts.items():
                    try:
                        # Get atomic weights and isotope masses from RDKit Periodic Table
                        atomic_num = pt.GetAtomicNumber(symbol)
                        atomic_weight = pt.GetAtomicWeight(atomic_num)
                        exact_mass = pt.GetMostCommonIsotopeMass(atomic_num)

                        mol_wt += atomic_weight * count
                        exact_mw += exact_mass * count
                    except (ValueError, RuntimeError):
                        # Skip unrecognized elements
                        logging.warning(
                            "Unknown element %s, skipping in mass calculation",
                            symbol,
                        )
                        continue

                # Compile properties for display (derived from XYZ data)
                properties = {
                    "Molecular Formula:": mol_formula,
                    "Molecular Weight:": f"{mol_wt:.4f}",
                    "Exact Mass:": f"{exact_mw:.4f}",
                    "Heavy Atoms:": str(num_heavy_atoms),
                    "Total Atoms:": str(total_atoms),
                }

                # Add a note about XYZ limitations
                note_label = QLabel(
                    "<i>Note: SMILES and structure-dependent properties are not available for XYZ-derived structures due to potential bond estimation inaccuracies.</i>"
                )
                note_label.setWordWrap(True)
                main_layout.addWidget(note_label)

            else:
                # Regular molecule (from MOL file or 2D editor): Calculate all properties

                # Create temporary H-depleted molecule for SMILES generation
                # (stereo from the coordinates, which InChI reads as well)
                mol_for_smiles = Chem.RemoveHs(with_stereo_from_3d(self.mol))
                # Generate canonical SMILES from H-depleted molecule
                smiles = Chem.MolToSmiles(mol_for_smiles, isomericSmiles=True)

                # Calculate various properties
                mol_formula = rdMolDescriptors.CalcMolFormula(self.mol)
                # Descriptors.MolWt is generated at import time from rdkit's
                # descriptor table, so no stub can declare it; the rest have
                # direct rdMolDescriptors equivalents used elsewhere here.
                mol_wt = Descriptors.MolWt(self.mol)  # type: ignore[attr-defined]
                exact_mw = rdMolDescriptors.CalcExactMolWt(self.mol)
                num_heavy_atoms = self.mol.GetNumHeavyAtoms()
                num_rings = rdMolDescriptors.CalcNumRings(self.mol)
                # Not from self.mol: an MMFF optimization leaves MMFF's own
                # aromaticity on it, in which the six-membered ring of caffeine
                # is not aromatic, and hydrogens that are atoms of their own
                # make RDKit count the OH of an acid as an acceptor. RemoveHs()
                # above has set RDKit's aromaticity again.
                log_p = rdMolDescriptors.CalcCrippenDescriptors(mol_for_smiles)[0]
                tpsa = rdMolDescriptors.CalcTPSA(mol_for_smiles)
                num_h_donors = rdMolDescriptors.CalcNumHBD(mol_for_smiles)
                num_h_acceptors = rdMolDescriptors.CalcNumHBA(mol_for_smiles)

                # Generate InChI
                inchi_mol = without_dative_bonds(self.mol)
                try:
                    inchi = Chem.MolToInchi(inchi_mol)
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    inchi = "N/A"

                # Generate InChIKey (with fallback)
                try:
                    # Prefer Chem.MolToInchiKey when available
                    inchi_key = None
                    try:
                        inchi_key = Chem.MolToInchiKey(inchi_mol)
                    except (AttributeError, RuntimeError, ValueError, TypeError):
                        # Fallback to rdkit.Chem.inchi if present
                        try:
                            inchi_key = rd_inchi.MolToInchiKey(inchi_mol)
                        except (AttributeError, RuntimeError, ValueError, TypeError):
                            inchi_key = None

                    if not inchi_key:
                        inchi_key = "N/A"
                except (AttributeError, RuntimeError, ValueError, TypeError):
                    inchi_key = "N/A"

                # Compile properties for display
                properties = {
                    "SMILES:": smiles,
                    "InChI:": inchi,
                    "InChIKey:": inchi_key,
                    "Molecular Formula:": mol_formula,
                    "Molecular Weight:": f"{mol_wt:.4f}",
                    "Exact Mass:": f"{exact_mw:.4f}",
                    "Heavy Atoms:": str(num_heavy_atoms),
                    "Ring Count:": str(num_rings),
                    "LogP (o/w):": f"{log_p:.3f}",
                    "TPSA (Å²):": f"{tpsa:.2f}",
                    "H-Bond Donors:": str(num_h_donors),
                    "H-Bond Acceptors:": str(num_h_acceptors),
                }
        except (AttributeError, RuntimeError, ValueError) as e:
            main_layout.addWidget(QLabel(f"Error calculating properties: {e}"))
            return

        # --- Display results in UI ---
        row = 0
        for label_text, value_text in properties.items():
            label = QLabel(f"<b>{label_text}</b>")
            value = QLineEdit(value_text)
            value.setReadOnly(True)

            copy_btn = QPushButton("Copy")
            copy_btn.clicked.connect(
                lambda _, v=value: self.copy_to_clipboard(v.text())
            )

            grid_layout.addWidget(label, row, 0)
            grid_layout.addWidget(value, row, 1)
            grid_layout.addWidget(copy_btn, row, 2)
            row += 1

        main_layout.addLayout(grid_layout)

        # --- OK Button ---
        ok_button = QPushButton("OK")
        ok_button.clicked.connect(self.accept)
        main_layout.addWidget(ok_button, 0, Qt.AlignmentFlag.AlignCenter)

        self.setLayout(main_layout)

    def copy_to_clipboard(self, text: str) -> None:
        """Copy text to the system clipboard and show a status bar message."""
        clipboard = QApplication.clipboard()
        if clipboard is not None:
            clipboard.setText(text)
        parent = self.parent()
        if parent is not None and hasattr(parent, "statusBar"):
            parent.statusBar().showMessage(f"Copied '{text}' to clipboard.", 2000)

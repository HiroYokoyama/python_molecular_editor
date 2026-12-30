"""Unit tests for molecular property calculations via AnalysisWindow."""

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors, rdMolTransforms
from moleditpy.ui.analysis_window import AnalysisWindow
from unittest.mock import MagicMock
from PySide6.QtWidgets import QGridLayout, QWidget


def test_analysis_window_regular_mol(qtbot):
    """Verify AnalysisWindow calculates and displays properties for regular molecules."""
    # Simple Ethanol
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)

    # Mock parent using a real QWidget to satisfy PySide6 type check
    parent = QWidget()
    # We can still add attributes to it if needed
    parent.statusBar = MagicMock()
    parent.statusBar.return_value = MagicMock()

    try:
        window = AnalysisWindow(mol, parent=parent)
    except Exception as e:
        print(f"DEBUG: AnalysisWindow init failed with: {e}")
        raise e

    qtbot.addWidget(window)

    # Extract values from QLineEdit widgets
    # Formula should be C2H6O
    formula_found = False
    for i in range(window.layout().count()):
        item = window.layout().itemAt(i)
        if hasattr(item, "layout") and item.layout():
            grid = item.layout()
            for r in range(grid.rowCount()):
                label_item = grid.itemAtPosition(r, 0)
                if label_item and label_item.widget():
                    label = label_item.widget().text()
                    if "Formula" in label:
                        value = grid.itemAtPosition(r, 1).widget().text()
                        assert "C2H6O" in value
                        formula_found = True
                        break
    assert formula_found


def test_analysis_window_xyz_derived(qtbot):
    """Verify AnalysisWindow uses manual logic for XYZ-derived structures."""
    mol = Chem.MolFromSmiles("CCO")  # Placeholder
    # Manually attach XYZ metadata
    mol.xyz_atom_data = [
        ("C", 0, 0, 0),
        ("C", 1.5, 0, 0),
        ("O", 2.0, 1.0, 0),
        ("H", 1.5, -0.5, 0),  # Partial hydrogen
    ]

    parent = QWidget()
    window = AnalysisWindow(mol, parent=parent, is_xyz_derived=True)
    qtbot.addWidget(window)

    # Formula should be C2HO (based on manual atom counts, not RDKit)
    formula_val = ""
    smiles_present = False
    for i in range(window.layout().count()):
        item = window.layout().itemAt(i)
        if hasattr(item, "layout") and item.layout():
            grid = item.layout()
            for r in range(grid.rowCount()):
                label_item = grid.itemAtPosition(r, 0)
                if label_item and label_item.widget():
                    label = label_item.widget().text()
                    if "Formula" in label:
                        formula_val = grid.itemAtPosition(r, 1).widget().text()
                    if "SMILES" in label:
                        smiles_present = True
        elif item.widget() and "SMILES and structure-dependent" in item.widget().text():
            # Check for the warning message
            pass

    assert "C2HO" in formula_val
    assert not smiles_present  # SMILES should be withheld for XYZ


def _formula_shown(window):
    for i in range(window.layout().count()):
        item = window.layout().itemAt(i)
        grid = item.layout() if hasattr(item, "layout") else None
        if not grid:
            continue
        for r in range(grid.rowCount()):
            label_item = grid.itemAtPosition(r, 0)
            if label_item and "Formula" in label_item.widget().text():
                return grid.itemAtPosition(r, 1).widget().text()
    return ""


@pytest.mark.parametrize(
    "smiles",
    ["ClCC#N", "OS(=O)(=O)O", "Cl", "N", "C[Si](C)(C)Br", "c1ccncc1"],
)
def test_xyz_formula_matches_rdkit_order(qtbot, smiles):
    """An XYZ-loaded molecule shows the same formula as the MOL-loaded one.

    The XYZ path used a fixed C, H, N, O, P, S, F, Cl, Br, I order, so
    chloroacetonitrile read C2H2NCl here but C2H2ClN from a MOL file.
    """
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    mol.xyz_atom_data = [(a.GetSymbol(), 0.0, 0.0, 0.0) for a in mol.GetAtoms()]

    parent = QWidget()  # kept alive: the window dies with its parent
    qtbot.addWidget(parent)
    window = AnalysisWindow(mol, parent=parent, is_xyz_derived=True)

    assert _formula_shown(window) == rdMolDescriptors.CalcMolFormula(mol)


def _shown(window, label):
    """Text of the read-only field next to *label*."""
    grid = window.findChild(QGridLayout)
    for row in range(grid.rowCount()):
        if label in grid.itemAtPosition(row, 0).widget().text():
            return grid.itemAtPosition(row, 1).widget().text()
    return None


def test_analysis_smiles_follows_the_3d_coordinates(qtbot):
    """After an edit in 3D the SMILES names the same isomer as the InChI."""
    mol = Chem.AddHs(Chem.MolFromSmiles("C/C=C/C"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    rdMolTransforms.SetDihedralDeg(mol.GetConformer(), 0, 1, 2, 3, 0.0)
    window = AnalysisWindow(mol)
    qtbot.addWidget(window)
    assert _shown(window, "SMILES") == r"C/C=C\C"
    assert _shown(window, "InChI:").endswith("/b4-3-")
    # The shown molecule itself keeps its tags.
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == "C/C=C/C"


def test_analysis_smiles_of_a_flat_structure_keeps_its_wedges(qtbot):
    """Without 3D coordinates the stored tags are all there is."""
    mol = Chem.MolFromSmiles("C[C@H](O)F")
    AllChem.Compute2DCoords(mol)
    window = AnalysisWindow(mol)
    qtbot.addWidget(window)
    assert _shown(window, "SMILES") == Chem.MolToSmiles(mol)
    assert "@" in _shown(window, "SMILES")


def _values(window):
    """The rows of the window as {label: value}."""
    rows = {}
    for i in range(window.layout().count()):
        grid = window.layout().itemAt(i).layout()
        if isinstance(grid, QGridLayout):
            for r in range(grid.rowCount()):
                label, value = grid.itemAtPosition(r, 0), grid.itemAtPosition(r, 1)
                if label and value:
                    rows[label.widget().text()[3:-4]] = value.widget().text()
    return rows


@pytest.mark.parametrize(
    "smiles",
    [
        "Cn1c(=O)c2c(ncn2C)n(C)c1=O",  # caffeine: LogP read 0.062, not -1.029
        "O=c1cc[nH]c(=O)[nH]1",  # uracil
        "CC(=O)Oc1ccccc1C(=O)O",  # aspirin: 4 acceptors, not 3
        "c1ccc2cccc2cc1",  # azulene
        "[H][H]",
    ],
)
def test_descriptors_do_not_depend_on_the_optimization(qtbot, smiles):
    """MMFF leaves its own aromaticity, and drawn hydrogens count as acceptors' OH."""
    plain = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(plain)
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    window = AnalysisWindow(mol)
    qtbot.addWidget(window)
    rows = _values(window)
    assert (
        rows["LogP (o/w):"]
        == f"{rdMolDescriptors.CalcCrippenDescriptors(plain)[0]:.3f}"
    )
    assert rows["TPSA (Å²):"] == f"{rdMolDescriptors.CalcTPSA(plain):.2f}"
    assert rows["H-Bond Donors:"] == str(rdMolDescriptors.CalcNumHBD(plain))
    assert rows["H-Bond Acceptors:"] == str(rdMolDescriptors.CalcNumHBA(plain))

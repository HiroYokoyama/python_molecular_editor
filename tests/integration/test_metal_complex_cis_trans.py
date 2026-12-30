"""Cis stays cis: the drawn arrangement of a four-coordinate metal.

The complexes are drawn with the scene calls the mouse uses. Which ligands
stand opposite each other is measured on the coordinates, not taken from the
code under test.
"""

import itertools
import math
import random
from unittest.mock import patch

import numpy as np
import pytest
from PySide6.QtCore import QPointF
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdDistGeom

from moleditpy.core.metal_arrangement import opposite_ligands
from moleditpy.ui.calculation_worker import CalculationWorker

ARM = 75.0
# symbol, charge and bond (1 plain, "<" arrow to the metal) of the four
# ligands, in the order in which they are drawn around the metal
CISPLATIN = (("Pt", 0), [("N", 0, "<"), ("N", 0, "<"), ("Cl", 0, 1), ("Cl", 0, 1)])
TRANSPLATIN = (("Pt", 0), [("N", 0, "<"), ("Cl", 0, 1), ("N", 0, "<"), ("Cl", 0, 1)])
CIS_PLAIN_BONDS = (("Pt", 0), [("N", 0, 1), ("N", 0, 1), ("Cl", 0, 1), ("Cl", 0, 1)])
CIS_PALLADIUM = (("Pd", 0), CISPLATIN[1])
CIS_NICKEL = (("Ni", 0), CISPLATIN[1])
FOUR_KINDS = (("Pt", 0), [("N", 0, "<"), ("P", 0, "<"), ("Cl", 0, 1), ("Br", 0, 1)])
ZINC = (("Zn", 0), CISPLATIN[1])
COMPLEXES = [
    CISPLATIN,
    TRANSPLATIN,
    CIS_PLAIN_BONDS,
    CIS_PALLADIUM,
    CIS_NICKEL,
    FOUR_KINDS,
]


def _draw(window, complex_, slots=(0, 1, 2, 3)):
    """Draw *complex_* with ligand i at quarter turn slots[i]; return the IDs."""
    scene = window.init_manager.scene
    (symbol, charge), ligands = complex_
    metal = scene.create_atom(symbol, QPointF(0, 0), charge=charge)
    ids = []
    for slot, (name, q, bond) in zip(slots, ligands):
        angle = math.radians(20 + 90 * slot)
        place = QPointF(ARM * math.cos(angle), ARM * math.sin(angle))
        ids.append(scene.create_atom(name, place, charge=q))
        pair = [scene.atom_items[metal], scene.atom_items[ids[-1]]]
        if bond == "<":
            scene.create_bond(pair[1], pair[0], bond_dative=True)
        else:
            scene.create_bond(*pair, bond_order=bond)
    window.edit_actions_manager.push_undo_state()
    return metal, ids


def _opposite(points, metal, ligands):
    """The pairing of *ligands* whose members point away from each other most."""
    arms = {i: np.subtract(points[i], points[metal]) for i in ligands}
    units = {i: arm / np.linalg.norm(arm) for i, arm in arms.items()}
    a, b, c, d = ligands
    pairings = [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))]
    best = min(pairings, key=lambda p: sum(units[i] @ units[j] for i, j in p))
    return {frozenset(pair) for pair in best}


def _on_canvas(window):
    return {i: atom["pos"] for i, atom in window.state_manager.data.atoms.items()}


def _convert(qtbot, window, mode):
    """The worker's 3D structure of the drawing, by the block the window sends."""
    mol = window.state_manager.data.to_rdkit_mol()
    block = window.compute_manager._setup_mol_block_for_worker(mol)
    worker = CalculationWorker()
    options = {"conversion_mode": mode, "optimization_method": "UFF_RDKIT"}
    with qtbot.waitSignal(worker.finished, timeout=10000) as done:
        worker.run_calculation(block, options)
    result = done.args[0]
    return result[1] if isinstance(result, tuple) else result


def _angles(mol, metal):
    """Angles at *metal*, largest first, and its ligands."""
    ligands = [n.GetIdx() for n in mol.GetAtomWithIdx(metal).GetNeighbors()]
    points = mol.GetConformer().GetPositions()
    angles = []
    for i, j in itertools.combinations(ligands, 2):
        a, b = points[i] - points[metal], points[j] - points[metal]
        cos = a @ b / np.linalg.norm(a) / np.linalg.norm(b)
        angles.append(math.degrees(math.acos(max(-1.0, min(1.0, cos)))))
    return sorted(angles, reverse=True)


@pytest.mark.parametrize("coordgen", [False, True])
@pytest.mark.parametrize("slots", [(0, 1, 2, 3), (2, 0, 3, 1), (0, 2, 1, 3)])
@pytest.mark.parametrize("complex_", [*COMPLEXES, ZINC])
def test_clean_up_keeps_the_drawn_arrangement(window, complex_, slots, coordgen):
    metal, ligands = _draw(window, complex_, slots)
    drawn = _opposite(_on_canvas(window), metal, ligands)

    window.init_manager.settings["prefer_coordgen_2d"] = coordgen
    window.edit_actions_manager.clean_up_2d_structure()

    laid_out = _on_canvas(window)
    assert _opposite(laid_out, metal, ligands) == drawn
    lengths = [math.dist(laid_out[metal], laid_out[i]) for i in ligands]
    assert max(lengths) < 1.2 * min(lengths)
    window.edit_actions_manager.clean_up_2d_structure()
    assert _opposite(_on_canvas(window), metal, ligands) == drawn


@pytest.mark.parametrize("mode", ["rdkit", "fallback", "direct"])
@pytest.mark.parametrize("complex_", COMPLEXES)
def test_conversion_builds_the_drawn_arrangement(qtbot, window, complex_, mode):
    for slots in [(0, 1, 2, 3), (0, 2, 1, 3)]:
        window.edit_actions_manager.clear_all(skip_check=True)
        metal, ligands = _draw(window, complex_, slots)
        drawn = _opposite(_on_canvas(window), metal, ligands)

        mol = _convert(qtbot, window, mode)

        points = dict(enumerate(mol.GetConformer().GetPositions()))
        order = list(window.state_manager.data.atoms)
        built = _opposite(points, order.index(metal), [order.index(i) for i in ligands])
        assert {frozenset(order[i] for i in pair) for pair in built} == drawn
        angles = _angles(mol, order.index(metal))
        # RDKit's embedding bends it, and the force field leaves it so.
        assert min(angles[:2]) > (175 if mode == "direct" else 145)
        assert max(angles[2:]) < 100
        # The tag only steers the conversion; it is not part of the result.
        tag = mol.GetAtomWithIdx(order.index(metal)).GetChiralTag()
        assert tag == Chem.ChiralType.CHI_UNSPECIFIED


@pytest.mark.parametrize(
    "complex_",
    [
        ZINC,
        (("Pd", 0), [("P", 0, "<")] * 4),
        (("Ni", -2), [("Cl", 0, 1)] * 4),
        (("Ti", 0), [("Cl", 0, 1)] * 4),
    ],
    ids=["zinc", "palladium(0)", "tetrachloronickelate", "titanium"],
)
def test_other_metals_are_not_made_flat(qtbot, window, complex_):
    metal, _ligands = _draw(window, complex_)
    mol = _convert(qtbot, window, "rdkit")
    order = list(window.state_manager.data.atoms)
    assert _angles(mol, order.index(metal))[1] < 165


def test_a_metal_drawn_with_a_wedge_and_a_hash_is_not_made_flat(qtbot, window):
    metal, ligands = _draw(window, CIS_NICKEL)
    scene = window.init_manager.scene
    bonds = window.state_manager.data.bonds
    for ligand, stereo in zip(ligands[2:], (1, 2)):
        scene.bond_items[(metal, ligand)].set_stereo(stereo)
        bonds[(metal, ligand)]["stereo"] = stereo
    mol = _convert(qtbot, window, "rdkit")
    order = list(window.state_manager.data.atoms)
    assert _angles(mol, order.index(metal))[1] < 165


def test_an_ez_label_against_the_drawing_leaves_the_metal_alone(qtbot, window):
    """Such a label makes the program lay out the block for the worker anew."""
    metal, ligands = _draw(window, CISPLATIN)
    drawn = _opposite(_on_canvas(window), metal, ligands)
    scene = window.init_manager.scene
    x, y = _on_canvas(window)[ligands[0]]
    chain = [ligands[0]]
    for step in ((60, 40), (120, 0), (180, 40)):  # drawn E
        chain.append(scene.create_atom("C", QPointF(x + step[0], y + step[1])))
    atoms = [scene.atom_items[i] for i in chain]
    scene.create_bond(atoms[0], atoms[1])
    scene.create_bond(atoms[1], atoms[2], bond_order=2, bond_stereo=3)  # label Z
    scene.create_bond(atoms[2], atoms[3])
    assert window.compute_manager.ez_consistent_mol_block()

    mol = _convert(qtbot, window, "rdkit")

    order = list(window.state_manager.data.atoms)
    points = dict(enumerate(mol.GetConformer().GetPositions()))
    built = _opposite(points, order.index(metal), [order.index(i) for i in ligands])
    assert {frozenset(order[i] for i in pair) for pair in built} == drawn


def test_import_of_a_3d_file_keeps_cis(qtbot, window, tmp_path):
    for slots in [(0, 1, 2, 3), (0, 2, 1, 3)]:
        window.edit_actions_manager.clear_all(skip_check=True)
        metal, ligands = _draw(window, FOUR_KINDS, slots)
        data = window.state_manager.data
        pairs = _opposite(_on_canvas(window), metal, ligands)
        drawn = {frozenset(data.atoms[i]["symbol"] for i in pair) for pair in pairs}
        path = tmp_path / "complex.mol"
        path.write_text(
            Chem.MolToMolBlock(_convert(qtbot, window, "rdkit"), forceV3000=True)
        )

        window.edit_actions_manager.clear_all(skip_check=True)
        with patch("moleditpy.ui.io_logic.QTimer"):
            window.io_manager.load_mol_file(str(path))

        data = window.state_manager.data
        metal = next(i for i, a in data.atoms.items() if a["symbol"] == "Pt")
        ligands = [a if b == metal else b for a, b in data.bonds if metal in (a, b)]
        pairs = _opposite(_on_canvas(window), metal, ligands)
        assert {
            frozenset(data.atoms[i]["symbol"] for i in pair) for pair in pairs
        } == drawn


@pytest.mark.parametrize("seed", range(3))
def test_bulky_neighbors_stay_neighbors(qtbot, seed):
    """RDKit put the phosphines of cis Ir(CO)Cl(PPh3)2 opposite, unnoticed."""
    ph3p = "P(c1ccccc1)(c1ccccc1)c1ccccc1"
    mol = Chem.MolFromSmiles(f"Cl[Ir](<-{ph3p})(<-{ph3p})<-[C-]#[O+]")
    order = list(range(mol.GetNumAtoms()))
    random.Random(seed).shuffle(order)
    mol = Chem.RenumberAtoms(mol, order)
    rdDepictor.Compute2DCoords(mol)
    metal = next(a for a in mol.GetAtoms() if a.GetSymbol() == "Ir")
    ligands = [a.GetIdx() for a in metal.GetNeighbors()]
    conf = mol.GetConformer()
    worker = CalculationWorker()
    messages = []
    worker.status_update.connect(messages.append)
    with qtbot.waitSignal(worker.finished, timeout=60000) as done:
        worker.run_calculation(
            Chem.MolToMolBlock(mol),
            {"conversion_mode": "rdkit", "optimization_method": "UFF_RDKIT"},
        )
    drawn = _opposite(conf.GetPositions(), metal.GetIdx(), ligands)
    built = done.args[0][1].GetConformer().GetPositions()
    assert _opposite(built, metal.GetIdx(), ligands) == drawn
    assert "not as drawn" not in messages[-1]


def test_an_arrangement_that_cannot_be_built_is_named(qtbot, monkeypatch):
    monkeypatch.setattr(
        "moleditpy.ui.calculation_worker.tagged_arrangement_margin", lambda mol: -1.0
    )
    mol = Chem.MolFromSmiles("N->[Pt](<-N)(Cl)Cl")
    rdDepictor.Compute2DCoords(mol)
    worker = CalculationWorker()
    messages = []
    worker.status_update.connect(messages.append)
    with qtbot.waitSignal(worker.finished, timeout=60000):
        worker.run_calculation(Chem.MolToMolBlock(mol), {"conversion_mode": "rdkit"})
    assert "ligands at Pt not as drawn" in messages[-1]


@pytest.mark.parametrize("permutation", [1, 2, 3])
def test_smiles_with_two_chelates_is_drawn_as_tagged(window, permutation):
    """RDKit's layout of Pt(glycinate)2 takes no account of the tag."""
    smiles = f"O=C1C[NH2]->[Pt@SP{permutation}]2(O1)<-[NH2]CC(=O)O2"
    mol = Chem.MolFromSmiles(smiles)
    tagged = opposite_ligands(mol.GetAtomWithIdx(4))
    window.string_importer_manager.load_from_smiles(smiles)
    ids = list(window.state_manager.data.atoms)
    wanted = {frozenset(ids[i] for i in pair) for pair in tagged}
    ligands = [i for pair in wanted for i in pair]
    if {frozenset((ids[3], ids[5])), frozenset((ids[6], ids[10]))} & wanted:
        return  # the two donors of one chelate cannot stand opposite each other
    assert _opposite(_on_canvas(window), ids[4], ligands) == wanted


@pytest.mark.parametrize(
    "smiles, atoms",
    [
        ("[Pt@SP1H](Cl)(<-P(C)(C)C)<-P(C)(C)C", 10),  # the fourth is a hydrogen
        ("[Pt@SP1](Cl)(<-N)<-N", 4),
        ("[Pt@SP](Cl)(Cl)(<-N)<-N", 5),  # without the number of the arrangement
    ],
)
def test_a_tag_that_names_no_pairs_is_ignored(window, smiles, atoms):
    metal = Chem.MolFromSmiles(smiles).GetAtomWithIdx(0)
    assert opposite_ligands(metal) == []
    window.string_importer_manager.load_from_smiles(smiles)
    assert len(window.state_manager.data.atoms) == atoms


def test_a_ligand_too_rigid_for_the_drawing_gets_more_tries(qtbot, monkeypatch):
    """Ni(salen) with O opposite O embeds as something else once in 30 tries."""
    embed, tries = rdDistGeom.EmbedMolecule, []

    def impossible_as_drawn(mol, params):
        if any(
            a.GetChiralTag() == Chem.ChiralType.CHI_SQUAREPLANAR for a in mol.GetAtoms()
        ):
            return -1
        tries.append(params.maxIterations)
        return embed(mol, params)

    monkeypatch.setattr(rdDistGeom, "EmbedMolecule", impossible_as_drawn)
    mol = Chem.MolFromSmiles("N->[Pt](<-N)(Cl)Cl")
    rdDepictor.Compute2DCoords(mol)
    worker = CalculationWorker()
    messages = []
    worker.status_update.connect(messages.append)
    with qtbot.waitSignal(worker.finished, timeout=60000):
        worker.run_calculation(Chem.MolToMolBlock(mol), {"conversion_mode": "rdkit"})
    assert tries == [100]
    assert "ligands at Pt not as drawn" in messages[-1]

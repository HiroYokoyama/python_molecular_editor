"""The drawn stereochemistry survives edits, import and export of the real 2D scene.

Every check reads the drawing with RDKit alone (wedges and coordinates, labels
left out) or reads back an exported file, so it does not depend on the code
under test.
"""

import copy
import json
import math
from unittest.mock import MagicMock, patch

import pytest
from PySide6.QtCore import QPointF, QTimer
from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler, rdDepictor
from rdkit.Geometry import Point3D

from moleditpy.core.dative_bond import is_dative
from moleditpy.core.stereo_edit import drawn_handedness
from moleditpy.ui.calculation_worker import (
    _apply_explicit_stereo,
    _parse_explicit_stereo,
)
from moleditpy.utils.constants import CLIPBOARD_MIME_TYPE

SCALE = 50.0
L_ALANINE = "C[C@H](N)C(=O)O"
L_CYSTEINE = "N[C@@H](CS)C(=O)O"
MENTHOL = "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O"
GLUCOSE = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"


def _canonical(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def _layout(smiles, seed=0, mirror=False, rotate=0.0):
    """2D molecule with wedges on a layout a person could have drawn."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(
        mol, canonOrient=False, nFlipsPerSample=3, nSample=1, sampleSeed=100 + seed
    )
    conf = mol.GetConformer()
    cos, sin = math.cos(math.radians(rotate)), math.sin(math.radians(rotate))
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        x = -p.x if mirror else p.x
        conf.SetAtomPosition(i, Point3D(x * cos - p.y * sin, x * sin + p.y * cos, 0.0))
    Chem.Kekulize(mol, clearAromaticFlags=True)
    Chem.WedgeMolBonds(mol, conf)
    return mol


def _draw(window, mol):
    """Draw *mol* with the scene calls the mouse uses; returns the atom IDs."""
    scene = window.init_manager.scene
    wedge = {Chem.BondDir.BEGINWEDGE: 1, Chem.BondDir.BEGINDASH: 2}
    ids = []
    for atom in mol.GetAtoms():
        p = mol.GetConformer().GetAtomPosition(atom.GetIdx())
        ids.append(
            scene.create_atom(
                atom.GetSymbol(),
                QPointF(p.x * SCALE, -p.y * SCALE),
                charge=atom.GetFormalCharge(),
            )
        )
    for bond in mol.GetBonds():
        scene.create_bond(
            scene.atom_items[ids[bond.GetBeginAtomIdx()]],
            scene.atom_items[ids[bond.GetEndAtomIdx()]],
            bond_order=int(bond.GetBondTypeAsDouble()),
            bond_stereo=wedge.get(bond.GetBondDir(), 0),
        )
    window.edit_actions_manager.push_undo_state()
    return ids


def _drawn(window):
    """SMILES of the drawing alone: its wedges and coordinates, no labels."""
    data = window.state_manager.data
    index = {atom_id: n for n, atom_id in enumerate(data.atoms, start=1)}
    lines = ["", "  test", "", f"{len(index):3d}{len(data.bonds):3d}  0  0  1  0"]
    lines[-1] += "            999 V2000"
    for atom in data.atoms.values():
        x, y = atom["pos"]
        lines.append(
            f"{x / SCALE:10.4f}{-y / SCALE:10.4f}{0:10.4f} {atom['symbol']:<3s}"
            " 0" + "  0" * 11
        )
    for (id1, id2), bond in data.bonds.items():
        wedge = {1: 1, 2: 6}.get(bond["stereo"], 0)
        lines.append(f"{index[id1]:3d}{index[id2]:3d}{bond['order']:3d}{wedge:3d}")
    mol = Chem.MolFromMolBlock("\n".join([*lines, "M  END"]))
    return Chem.MolToSmiles(mol)


def _items_match_data(window):
    """Every bond item is filed, directed and drawn as the data says."""
    scene = window.init_manager.scene
    bonds = window.state_manager.data.bonds
    assert set(scene.bond_items) == set(bonds)
    for key, bond in bonds.items():
        item = scene.bond_items[key]
        assert item.stereo == bond.get("stereo", 0)
        if item.stereo in (1, 2):
            assert (item.atom1.atom_id, item.atom2.atom_id) == key


def _exported(window, tmp_path):
    path = tmp_path / "out.mol"
    with patch(
        "moleditpy.ui.io_logic.QFileDialog.getSaveFileName",
        return_value=(str(path), ""),
    ):
        window.io_manager.save_as_mol()
    return Chem.MolToSmiles(Chem.MolFromMolFile(str(path)))


def _import_smiles(window, smiles):
    with patch.object(QTimer, "singleShot"):
        window.string_importer_manager.load_from_smiles(smiles)


def _import_mol(window, tmp_path, block):
    path = tmp_path / "in.mol"
    path.write_text(block, encoding="utf-8")
    with patch("moleditpy.ui.io_logic.QTimer"):
        window.io_manager.load_mol_file(str(path))


def _labels(window):
    data = window.state_manager.data
    rs = {i: atom["rs"] for i, atom in data.atoms.items() if atom.get("rs")}
    ez = {
        frozenset(k): b["stereo"]
        for k, b in data.bonds.items()
        if b.get("stereo") in (3, 4)
    }
    return rs, ez


def _atom(window, symbol, degree):
    data = window.state_manager.data
    return next(
        i
        for i, atom in data.atoms.items()
        if atom["symbol"] == symbol and len(data.adjacency_list[i]) == degree
    )


def _grow(window, atom_id, symbol, offset=(23.0, 71.0)):
    """Bond a new atom to *atom_id* and finish the undo step."""
    scene = window.init_manager.scene
    parent = scene.atom_items[atom_id]
    new_id = scene.create_atom(symbol, parent.pos() + QPointF(*offset))
    scene.create_bond(parent, scene.atom_items[new_id], bond_order=1, bond_stereo=0)
    window.edit_actions_manager.push_undo_state()
    return new_id


# --- Clean Up 2D -------------------------------------------------------------


@pytest.mark.parametrize("smiles", [L_ALANINE, MENTHOL, GLUCOSE, "CC[C@](C)(O)Cl"])
@pytest.mark.parametrize("mirror", [False, True])
def test_clean_up_keeps_wedge_drawn_stereocenters(window, tmp_path, smiles, mirror):
    """The new layout gets wedges of its own; the mirrored drawing was inverted."""
    _draw(window, _layout(smiles, seed=1, mirror=mirror, rotate=30))
    assert _drawn(window) == _canonical(smiles)

    window.edit_actions_manager.clean_up_2d_structure()

    assert _drawn(window) == _canonical(smiles)
    assert _exported(window, tmp_path) == _canonical(smiles)
    _items_match_data(window)


@pytest.mark.parametrize("mirror", [False, True])
def test_clean_up_redraws_wedges_that_contradict_the_label(window, mirror):
    """After Clean Up the wedge shows what the label beside it says."""
    ids = _draw(window, _layout(L_ALANINE, mirror=mirror))
    scene = window.init_manager.scene
    scene.set_atom_rs_label(scene.atom_items[ids[1]], "R")  # drawn S

    window.edit_actions_manager.clean_up_2d_structure()

    assert _labels(window)[0] == {ids[1]: "R"}
    assert _drawn(window) == _canonical("C[C@@H](N)C(=O)O")


def test_clean_up_leaves_a_labelled_center_without_wedges_plain(window):
    """A center that has only a label gets no wedge."""
    mol = _layout(L_ALANINE)
    for bond in mol.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
    ids = _draw(window, mol)
    scene = window.init_manager.scene
    scene.set_atom_rs_label(scene.atom_items[ids[1]], "S")

    window.edit_actions_manager.clean_up_2d_structure()

    assert not any(b["stereo"] for b in window.state_manager.data.bonds.values())
    assert _labels(window)[0] == {ids[1]: "S"}


def test_clean_up_is_undone_with_its_wedges(window):
    """Undo brings back the old layout together with the old wedges."""
    _draw(window, _layout(L_ALANINE, seed=1, mirror=True))
    before = {k: b["stereo"] for k, b in window.state_manager.data.bonds.items()}
    window.edit_actions_manager.clean_up_2d_structure()
    window.edit_actions_manager.undo()

    after = {k: b["stereo"] for k, b in window.state_manager.data.bonds.items()}
    assert after == before
    assert _drawn(window) == _canonical(L_ALANINE)


def test_clean_up_keeps_an_alkene_beside_a_wedge_cis(window, tmp_path):
    """The wedge on the bond to the alkene carbon hid the drawn cis geometry."""
    scene = window.init_manager.scene
    points = [("C", 0, 0), ("C", 50, 0), ("C", 75, 43), ("C", -25, 43), ("O", -50, 0)]
    points.append(("C", -5, 88))
    ids = [scene.create_atom(s, QPointF(x, y)) for s, x, y in points]
    for a, b, order, stereo in (
        (0, 1, 2, 0),
        (1, 2, 1, 0),
        (3, 0, 1, 1),
        (3, 4, 1, 0),
        (3, 5, 1, 0),
    ):
        scene.create_bond(
            scene.atom_items[ids[a]],
            scene.atom_items[ids[b]],
            bond_order=order,
            bond_stereo=stereo,
        )
    window.edit_actions_manager.push_undo_state()
    drawn = _drawn(window)
    assert drawn in (r"C/C=C\[C@H](C)O", r"C/C=C\[C@@H](C)O")

    window.edit_actions_manager.clean_up_2d_structure()

    assert _drawn(window) == drawn
    assert _exported(window, tmp_path) == drawn


# --- Add / Remove Hydrogens --------------------------------------------------


@pytest.mark.parametrize("smiles", ["CC[C@@H](C)O", "F[C@H](Cl)Br", MENTHOL, GLUCOSE])
@pytest.mark.parametrize("mirror", [False, True])
def test_add_hydrogens_keeps_wedge_drawn_stereocenters(window, smiles, mirror):
    """The new C-H bond opposite a wedge made the center read as its mirror."""
    _draw(window, _layout(smiles, mirror=mirror))

    window.edit_actions_manager.add_hydrogen_atoms()

    assert "H" in {a["symbol"] for a in window.state_manager.data.atoms.values()}
    assert _drawn(window) == _canonical(smiles)
    _items_match_data(window)


def test_add_hydrogens_avoids_an_hydrogen_already_drawn(window):
    """The free direction is searched among all neighbours, H included."""
    scene = window.init_manager.scene
    carbon = scene.create_atom("C", QPointF(0, 0))
    for symbol, x, y in (("C", -65, -37), ("O", 65, -37), ("H", 0, 75)):
        other = scene.create_atom(symbol, QPointF(x, y))
        scene.create_bond(scene.atom_items[carbon], scene.atom_items[other])
    window.edit_actions_manager.push_undo_state()

    window.edit_actions_manager.add_hydrogen_atoms()

    points = [a["pos"] for a in window.state_manager.data.atoms.values()]
    nearest = min(math.dist(p, q) for p in points for q in points if p is not q)
    assert nearest > 20.0


@pytest.mark.parametrize("smiles", [L_ALANINE, "C[C@@H](N)C(=O)O", MENTHOL, GLUCOSE])
def test_remove_hydrogens_keeps_imported_stereocenters(window, tmp_path, smiles):
    """The import wedges the C-H bonds; another bond takes over from them."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    _import_mol(window, tmp_path, Chem.MolToMolBlock(mol))
    assert _drawn(window) == _canonical(smiles)

    window.edit_actions_manager.remove_hydrogen_atoms()

    assert "H" not in {a["symbol"] for a in window.state_manager.data.atoms.values()}
    assert _drawn(window) == _canonical(smiles)
    assert _exported(window, tmp_path) == _canonical(smiles)
    _items_match_data(window)

    window.edit_actions_manager.undo()
    assert _drawn(window) == _canonical(smiles)


def test_deleting_one_drawn_hydrogen_keeps_the_stereocenter(window, tmp_path):
    """Deleting the H by hand is the same edit as Remove Hydrogens."""
    mol = Chem.AddHs(Chem.MolFromSmiles(L_ALANINE))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    _import_mol(window, tmp_path, Chem.MolToMolBlock(mol))
    data, scene = window.state_manager.data, window.init_manager.scene
    center = next(
        i
        for i, n in data.adjacency_list.items()
        if data.atoms[i]["symbol"] == "C"
        and sum(data.atoms[j]["symbol"] == "H" for j in n) == 1
    )
    hydrogen = next(
        j for j in data.adjacency_list[center] if data.atoms[j]["symbol"] == "H"
    )
    scene.delete_items({scene.atom_items[hydrogen]})

    assert hydrogen not in data.atoms
    assert _drawn(window) == _canonical(L_ALANINE)
    _items_match_data(window)


def test_wedge_moved_to_a_bond_drawn_toward_the_center_points_the_right_way(window):
    """A plain bond's item may run against its key; its new wedge must not."""
    scene = window.init_manager.scene
    center = scene.create_atom("C", QPointF(0, 0))
    others = [("O", 75, 0), ("N", 0, 75), ("C", -75, 0), ("H", 0, -75)]
    for symbol, x, y in others:
        atom_id = scene.create_atom(symbol, QPointF(x, y))
        ends = [scene.atom_items[atom_id], scene.atom_items[center]]
        if symbol == "H":
            scene.create_bond(*reversed(ends), bond_stereo=1)
        else:
            scene.create_bond(*ends)
    window.edit_actions_manager.push_undo_state()

    scene.delete_items({scene.atom_items[atom_id]})

    bonds = window.state_manager.data.bonds
    assert any(bond["stereo"] in (1, 2) for bond in bonds.values())
    _items_match_data(window)


def test_remove_hydrogens_after_a_substituent_was_drawn_onto_a_full_atom(window):
    """While one carbon has five bonds, the other centers still keep theirs."""
    ids = _draw(window, _layout(MENTHOL, seed=1, mirror=True))
    window.edit_actions_manager.add_hydrogen_atoms()
    _grow(window, ids[0], "O")  # a methyl that still has its three H

    window.edit_actions_manager.remove_hydrogen_atoms()

    assert _drawn(window) == _canonical("OCC(C)[C@@H]1CC[C@@H](C)C[C@H]1O")


# --- Labels after an edit of elements or bonds -------------------------------


def test_label_is_renewed_when_a_substituent_changes_its_rank(window, tmp_path):
    """L-alanine (S) extended to L-cysteine: same drawing, now (R)."""
    _import_smiles(window, L_ALANINE)
    center = _atom(window, "C", 3)
    manager = window.edit_actions_manager
    depth = len(manager.undo_stack)
    methyl = _atom(window, "C", 1)

    _grow(window, methyl, "S")

    assert len(manager.undo_stack) == depth + 1
    assert _labels(window)[0] == {center: "R"}
    assert window.init_manager.scene.atom_items[center].rs_label == "R"
    assert _drawn(window) == _canonical(L_CYSTEINE)
    assert _exported(window, tmp_path) == _canonical(L_CYSTEINE)

    manager.undo()
    assert _labels(window)[0] == {center: "S"}
    manager.redo()
    assert _labels(window)[0] == {center: "R"}


def test_label_is_renewed_after_an_invalid_state_in_between(window):
    """A structure that cannot be read for one step does not freeze the label."""
    _import_smiles(window, L_ALANINE)
    center = _atom(window, "C", 3)
    sulfur = _grow(window, _atom(window, "C", 1), "F")
    fluorine = _grow(window, sulfur, "C", offset=(60.0, 0.0))  # F with two bonds
    assert _labels(window)[0] == {center: "R"}
    scene = window.init_manager.scene
    scene.atom_items[sulfur].symbol = "C"
    window.state_manager.data.atoms[sulfur]["symbol"] = "C"
    scene.delete_items({scene.atom_items[fluorine]})
    window.edit_actions_manager.push_undo_state()

    assert _labels(window)[0] == {center: "S"}


def test_label_is_renewed_when_atoms_are_deleted(window, tmp_path):
    """L-cysteine (R) without its S is L-alanine (S)."""
    _import_smiles(window, L_CYSTEINE)
    scene = window.init_manager.scene
    scene.delete_items({scene.atom_items[_atom(window, "S", 1)]})
    window.edit_actions_manager.push_undo_state()

    assert list(_labels(window)[0].values()) == ["S"]
    assert _exported(window, tmp_path) == _canonical(L_ALANINE)


def test_label_goes_with_the_stereocenter(window):
    """Without its N the carbon is no stereocenter; a label would wait there."""
    _import_smiles(window, L_ALANINE)
    scene = window.init_manager.scene
    scene.delete_items({scene.atom_items[_atom(window, "N", 1)]})
    window.edit_actions_manager.push_undo_state()

    assert _labels(window)[0] == {}


def test_label_is_renewed_when_atoms_are_fused(window, tmp_path):
    """Fusing a drawn C-S onto the methyl makes L-cysteine."""
    _import_smiles(window, L_ALANINE)
    scene = window.init_manager.scene
    methyl = scene.atom_items[_atom(window, "C", 1)]
    carbon = scene.create_atom("C", methyl.pos() + QPointF(-30, 0))
    _grow(window, carbon, "S", offset=(-30.0, 60.0))
    scene.clearSelection()
    methyl.setSelected(True)
    scene.atom_items[carbon].setSelected(True)
    window.edit_actions_manager.fuse_selected_atoms()

    assert list(_labels(window)[0].values()) == ["R"]
    assert _exported(window, tmp_path) == _canonical(L_CYSTEINE)


@pytest.mark.parametrize(
    "without,expected", [(None, "R"), ("S", "S")], ids=["whole", "part"]
)
def test_copied_part_carries_the_letter_of_the_part(window, without, expected):
    """Copying L-cysteine without its S copies L-alanine."""
    _import_smiles(window, L_CYSTEINE)
    scene = window.init_manager.scene
    scene.clearSelection()
    for atom_id, atom in window.state_manager.data.atoms.items():
        scene.atom_items[atom_id].setSelected(atom["symbol"] != without)
    clipboard = MagicMock()
    with patch(
        "moleditpy.ui.edit_actions_logic.QApplication.clipboard",
        return_value=clipboard,
    ):
        window.edit_actions_manager.copy_selection()

    mime = clipboard.setMimeData.call_args.args[0]
    copied = json.loads(bytes(mime.data(CLIPBOARD_MIME_TYPE).data()).decode("utf-8"))
    assert [a["rs"] for a in copied["atoms"] if "rs" in a] == [expected]
    assert _labels(window)[0] == {_atom(window, "C", 3): "R"}  # original untouched


def test_template_label_is_renewed_where_it_is_attached(window):
    """L-alanine as a template, placed with its methyl on the C of a C-S."""
    _import_smiles(window, L_ALANINE)
    data = window.state_manager.data
    methyl = _atom(window, "C", 1)
    template = data.to_template_dict("Ala")
    template["atoms"].sort(key=lambda atom: atom["id"] != methyl)
    window.edit_actions_manager.clear_all(skip_check=True)
    scene = window.init_manager.scene
    carbon = scene.create_atom("C", QPointF(200, 200))
    _grow(window, carbon, "S", offset=(-30.0, 60.0))

    scene.user_template_data = template
    scene.update_user_template_preview(QPointF(200, 200))
    scene.add_user_template_fragment(scene.template_context)
    window.edit_actions_manager.push_undo_state()

    assert _drawn(window) == _canonical(L_CYSTEINE)
    assert list(_labels(window)[0].values()) == ["R"]


def test_label_against_the_wedge_is_left_alone(window):
    """A label that the user set against the drawing keeps winning."""
    ids = _draw(window, _layout(L_ALANINE))
    scene = window.init_manager.scene
    scene.set_atom_rs_label(scene.atom_items[ids[1]], "R")  # drawn S
    window.edit_actions_manager.push_undo_state()

    _grow(window, ids[0], "S")

    assert _labels(window)[0] == {ids[1]: "R"}


def test_label_without_wedges_is_left_alone(window):
    """With plain bonds the label is the only statement; it is not touched."""
    mol = _layout(L_ALANINE)
    for bond in mol.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
    ids = _draw(window, mol)
    scene = window.init_manager.scene
    scene.set_atom_rs_label(scene.atom_items[ids[1]], "S")
    window.edit_actions_manager.push_undo_state()

    _grow(window, ids[0], "S")

    assert _labels(window)[0] == {ids[1]: "S"}


def test_label_wins_when_only_the_wedge_changes(window):
    """Flipping the wedges is no edit of the structure: the label stays."""
    _import_smiles(window, L_ALANINE)
    before = _labels(window)[0]
    for bond in window.state_manager.data.bonds.values():
        if bond["stereo"] in (1, 2):
            bond["stereo"] = 3 - bond["stereo"]
    window.edit_actions_manager.push_undo_state()

    assert _labels(window)[0] == before


def test_ez_label_is_renewed_when_a_substituent_changes(window):
    """Tiglic acid (E), CH3 on C2 to Cl: the same drawing is now Z."""
    _import_smiles(window, r"C/C=C(\C)C(=O)O")
    data = window.state_manager.data
    assert list(_labels(window)[1].values()) == [4]
    branch = next(
        i
        for i, n in data.adjacency_list.items()
        if len(n) == 3
        and any(
            data.atoms[j]["symbol"] == "C" and len(data.adjacency_list[j]) == 1
            for j in n
        )
    )
    methyl = next(
        j for j in data.adjacency_list[branch] if len(data.adjacency_list[j]) == 1
    )
    item = window.init_manager.scene.atom_items[methyl]
    item.symbol = data.atoms[methyl]["symbol"] = "Cl"
    window.edit_actions_manager.push_undo_state()

    assert list(_labels(window)[1].values()) == [3]
    _items_match_data(window)


# --- A substituent lost or added by the program ------------------------------


def _to_3d(window):
    """SMILES of the MOL block that the 3D conversion starts from."""
    mol = window.state_manager.data.to_rdkit_mol()
    block = window.compute_manager._setup_mol_block_for_worker(mol)
    return Chem.MolToSmiles(Chem.MolFromMolBlock(block))


def _wide_end(window):
    """The atom at the wide end of the only wedge or hash."""
    bonds = window.state_manager.data.bonds
    [(_center, end)] = [k for k, b in bonds.items() if b["stereo"] in (1, 2)]
    return end


DELETED_BESIDE_THE_WEDGE = [
    ("C[C@]1(N)CCCC1=O", "N[C@H]1CCCC1=O"),
    ("C[C@@]1(N)CCCC1=O", "N[C@@H]1CCCC1=O"),
    ("C[C@](N)(Cc1ccccc1)C(=O)O", "[H][C@](N)(Cc1ccccc1)C(=O)O"),
    ("C[C@@](N)(Cc1ccccc1)C(=O)O", "[H][C@@](N)(Cc1ccccc1)C(=O)O"),
    ("CC[P@](C)(=O)OC(C)C", "CC[P@]([H])(=O)OC(C)C"),
    ("CC[N@@+](C)(CC=C)C(C)C", "CC[N@@+]([H])(CC=C)C(C)C"),
]


@pytest.mark.parametrize("what", ["atom", "bond"])
@pytest.mark.parametrize("labelled", [True, False])
@pytest.mark.parametrize("smiles,left", DELETED_BESIDE_THE_WEDGE)
def test_center_keeps_its_hand_without_the_wedged_substituent(
    window, smiles, left, labelled, what
):
    """An H takes the place of the methyl: another bond gets the wedge."""
    _import_smiles(window, smiles)
    scene, data = window.init_manager.scene, window.state_manager.data
    end = _wide_end(window)
    [(center, _)] = [k for k, b in data.bonds.items() if b["stereo"] in (1, 2)]
    assert len(data.adjacency_list[end]) == 1
    if not labelled:
        scene.set_atom_rs_label(scene.atom_items[center], None)
        window.edit_actions_manager.push_undo_state()
    before = copy.deepcopy((data.atoms, data.bonds))
    items = scene.atom_items if what == "atom" else scene.bond_items
    scene.delete_items({items[end if what == "atom" else (center, end)]})
    window.edit_actions_manager.push_undo_state()

    if what == "bond":  # the methyl stays beside it, as methane
        left += ".C"
    expected = Chem.MolFromSmiles(left)
    if "+" not in smiles:  # _drawn() writes no charges
        assert _drawn(window) == _canonical(left)
    assert _to_3d(window) == _canonical(left)
    rdCIPLabeler.AssignCIPLabels(expected)
    letters = [
        a.GetProp("_CIPCode") for a in expected.GetAtoms() if a.HasProp("_CIPCode")
    ]
    assert _labels(window)[0] == ({center: letters[0]} if labelled else {})
    _items_match_data(window)

    window.edit_actions_manager.undo()
    data = window.state_manager.data
    assert (data.atoms, data.bonds) == before
    window.edit_actions_manager.redo()
    assert _to_3d(window) == _canonical(left)


def _cross(window, *symbols):
    """Carbon with *symbols* up (on a wedge), right, down and left; atom IDs."""
    scene = window.init_manager.scene
    ids = [scene.create_atom("C", QPointF(0, 0))]
    for symbol, (x, y) in zip(symbols, ((0, -75), (75, 0), (0, 75), (-75, 0))):
        if symbol is None:
            continue
        ids.append(scene.create_atom(symbol, QPointF(x, y)))
        ends = (scene.atom_items[ids[0]], scene.atom_items[ids[-1]])
        scene.create_bond(*ends, bond_order=1, bond_stereo=int(len(ids) == 2))
    window.edit_actions_manager.push_undo_state()
    return ids


def test_center_keeps_its_hand_without_the_bond_opposite_the_wedge(window):
    """The wedge stays, but reads the other way once that bond is gone."""
    ids = _cross(window, "F", "Cl", "Br", "I")
    assert _drawn(window) == _canonical("F[C@@](Cl)(Br)I")
    scene = window.init_manager.scene
    scene.delete_items({scene.atom_items[ids[3]]})

    assert _to_3d(window) == _canonical("F[C@@](Cl)([H])I")
    _items_match_data(window)


def test_center_keeps_its_hand_when_its_ring_is_opened(window):
    """The deleted ring bond lies opposite the wedge."""
    ids = _cross(window, "F", "Cl", "C", "O")
    scene = window.init_manager.scene
    down, left = (scene.atom_items[i] for i in ids[3:])
    corner = scene.atom_items[scene.create_atom("C", QPointF(-75, 75))]
    scene.create_bond(down, corner, 1, 0)
    scene.create_bond(corner, left, 1, 0)
    window.edit_actions_manager.push_undo_state()
    assert _drawn(window) == _canonical("F[C@@](Cl)(C1)OC1")

    scene.delete_items({scene.find_bond_between(scene.atom_items[ids[0]], down)})

    assert _to_3d(window) == _canonical("F[C@@](Cl)([H])OCC")
    _items_match_data(window)


@pytest.mark.parametrize("hands", [("@", "@"), ("@", "@@"), ("@@", "@"), ("@@", "@@")])
def test_opened_ring_keeps_both_ends(window, hands):
    """Both ends of the deleted bond get an H in its place."""
    _import_smiles(window, "F[C%s]1(O)CCC[C%s]1(C)N" % hands)
    scene = window.init_manager.scene
    ends = (scene.atom_items[1], scene.atom_items[6])
    scene.delete_items({scene.find_bond_between(*ends)})
    window.edit_actions_manager.push_undo_state()

    assert _to_3d(window) == _canonical("F[C%s]([H])(O)CCC[C%s]([H])(C)N" % hands)
    _items_match_data(window)


@pytest.mark.parametrize("others", [("Cl", "Br"), ("C", "O", "C")])
def test_no_wedge_is_drawn_where_no_stereocenter_is_left(window, others):
    """Without the wedged F the carbon has two hydrogens or two methyls."""
    ids = _cross(window, "F", *others)
    scene = window.init_manager.scene
    scene.delete_items({scene.atom_items[ids[1]]})

    assert not any(b["stereo"] for b in window.state_manager.data.bonds.values())


def test_label_without_wedges_follows_a_deleted_substituent(window):
    """The label alone gives the hand; its letter is another one without the Cl."""
    smiles, left = "Cl[C@](F)(C)CO", "[H][C@](F)(C)CO"
    mol = _layout(smiles)
    letters = []
    for each in (mol, Chem.MolFromSmiles(left)):
        rdCIPLabeler.AssignCIPLabels(each)
        letters += [
            a.GetProp("_CIPCode") for a in each.GetAtoms() if a.HasProp("_CIPCode")
        ]
    for bond in mol.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
    ids = _draw(window, mol)
    scene = window.init_manager.scene
    scene.set_atom_rs_label(scene.atom_items[ids[1]], letters[0])
    window.edit_actions_manager.push_undo_state()
    scene.delete_items({scene.atom_items[ids[0]]})
    window.edit_actions_manager.push_undo_state()

    assert letters[0] != letters[1]
    assert _labels(window)[0] == {ids[1]: letters[1]}
    assert not any(b["stereo"] for b in window.state_manager.data.bonds.values())
    assert _to_3d(window) == _canonical(left)

    scene.delete_items({scene.atom_items[ids[2]]})  # the F: CH2 now
    window.edit_actions_manager.push_undo_state()
    assert _labels(window)[0] == {}


@pytest.mark.parametrize("smiles,left", DELETED_BESIDE_THE_WEDGE[:4])
@pytest.mark.parametrize("cut", [False, True])
def test_copied_part_keeps_its_hand_without_the_wedged_substituent(
    window, smiles, left, cut
):
    """Copy or cut all but the wedged methyl, and paste."""
    _import_smiles(window, smiles)
    scene, end = window.init_manager.scene, _wide_end(window)
    scene.clearSelection()
    for atom_id, item in scene.atom_items.items():
        item.setSelected(atom_id != end)
    clipboard = MagicMock()
    manager = window.edit_actions_manager
    with patch(
        "moleditpy.ui.edit_actions_logic.QApplication.clipboard",
        return_value=clipboard,
    ):
        (manager.cut_selection if cut else manager.copy_selection)()
        clipboard.mimeData.return_value = clipboard.setMimeData.call_args.args[0]
        if not cut:
            assert _drawn(window) == _canonical(smiles)  # the original is untouched
            scene.delete_items(set(scene.atom_items.values()))
        manager.paste_from_clipboard()

    expected = _canonical(left + ".C" if cut else left)
    assert _drawn(window) == expected
    assert _to_3d(window) == expected
    assert len(_labels(window)[0]) == 1
    _items_match_data(window)


@pytest.mark.parametrize(
    "smiles,center,grown",
    [
        ("CO[C@@H](O)F", 2, "CO[C@@](C)(O)F"),
        ("CO[C@H](N)S", 2, "CO[C@](C)(N)S"),
        (GLUCOSE, 6, "OC[C@H]1O[C@@H](O)[C@](C)(O)[C@@H](O)[C@@H]1O"),
        (GLUCOSE, 8, "OC[C@H]1O[C@@H](O)[C@H](O)[C@@](C)(O)[C@@H]1O"),
    ],
)
def test_grown_carbon_takes_the_place_of_the_hydrogen(window, smiles, center, grown):
    """The program chooses the place of the new bond, so it turns no center."""
    ids = _draw(window, _layout(smiles))
    scene = window.init_manager.scene
    scene.grow_carbon_from_atom(scene.atom_items[ids[center]])
    window.edit_actions_manager.push_undo_state()

    assert _to_3d(window) == _canonical(grown)
    _items_match_data(window)


@pytest.mark.parametrize(
    "smiles,center,grown",
    [
        (
            "F[C@H]1[C@H](F)[C@@H](F)[C@H]1F",
            4,
            "F[C@H]1[C@H](F)[C@](F)(C)[C@H]1F",
        ),
        (
            "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@H]1O",
            6,
            "O[C@H]1[C@H](O)[C@@H](O)[C@](C)(O)[C@@H](O)[C@H]1O",
        ),
    ],
)
def test_letter_beside_centers_whose_own_letters_change(window, smiles, center, grown):
    """Four and six labelled centers that differ only through each other."""
    for seed in range(6):
        window.edit_actions_manager.clear_all(skip_check=True)
        ids = _draw(window, _layout(smiles, seed=seed))
        scene = window.init_manager.scene
        mol = Chem.MolFromSmiles(smiles)
        rdCIPLabeler.AssignCIPLabels(mol)
        for atom in mol.GetAtoms():
            code = atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else ""
            if code in ("R", "S"):
                scene.set_atom_rs_label(scene.atom_items[ids[atom.GetIdx()]], code)
        window.edit_actions_manager.push_undo_state()
        assert _to_3d(window) == _canonical(smiles)

        scene.grow_carbon_from_atom(scene.atom_items[ids[center]])
        window.edit_actions_manager.push_undo_state()
        assert _drawn(window) == _canonical(grown)
        assert _to_3d(window) == _canonical(grown)


def test_grown_carbon_takes_the_place_of_a_drawn_hydrogen(window):
    """The carbon has five bonds until the H is removed."""
    ids = _cross(window, "F", "Cl", None, "Br")
    scene = window.init_manager.scene
    hydrogen = scene.create_atom("H", QPointF(-40, -60))
    scene.create_bond(scene.atom_items[ids[0]], scene.atom_items[hydrogen], 1, 0)
    window.edit_actions_manager.push_undo_state()
    before = _drawn(window)
    assert before in ("F[C@H](Cl)Br", "F[C@@H](Cl)Br")

    scene.grow_carbon_from_atom(scene.atom_items[ids[0]])
    window.edit_actions_manager.push_undo_state()
    window.edit_actions_manager.remove_hydrogen_atoms()

    hand = before.split("[")[1].split("H")[0]
    assert _to_3d(window) == _canonical(f"F[{hand}](C)(Cl)Br")
    _items_match_data(window)


def test_substituent_fused_into_the_center_gives_its_place_to_an_h(window):
    """The wedge was on the bond that the fusion takes away."""
    ids = _cross(window, "C", "N", "O", "S")
    before = _drawn(window)
    hand = before.split("[")[1].split("]")[0]
    assert before == _canonical(f"C[{hand}](N)(O)S")
    scene = window.init_manager.scene

    assert scene.fuse_atoms(scene.atom_items[ids[0]], scene.atom_items[ids[1]])

    assert _to_3d(window) == _canonical(f"[H][{hand}](N)(O)S")
    _items_match_data(window)


def test_fused_substituent_is_replaced_in_its_place(window):
    """The methyl becomes the S of another fragment."""
    smiles = "C[C@](N)(O)CCl"
    ids = _draw(window, _layout(smiles))
    scene = window.init_manager.scene
    methyl = scene.atom_items[ids[0]]
    sulfur = scene.atom_items[scene.create_atom("S", methyl.pos() + QPointF(9, 5))]

    assert scene.fuse_atoms(methyl, sulfur)

    assert _to_3d(window) == _canonical("S[C@](N)(O)CCl")
    _items_match_data(window)


# --- Import and export -------------------------------------------------------


@pytest.mark.parametrize("smiles", [r"C/C=C(/C=C)C1CCCCC1", r"C/C=C(\C#C)c1ccccc1"])
@pytest.mark.parametrize("source", ["smiles", "mol"])
def test_import_labels_double_bonds_with_the_cip_letter(
    window, tmp_path, smiles, source
):
    """RDKit's older ranking gives the other letter for these pairs."""
    if source == "smiles":
        _import_smiles(window, smiles)
    else:
        mol = Chem.MolFromSmiles(smiles)
        rdDepictor.Compute2DCoords(mol)
        _import_mol(window, tmp_path, Chem.MolToMolBlock(mol))

    block = window.compute_manager._setup_mol_block_for_worker(
        window.state_manager.data.to_rdkit_mol()
    )
    assert Chem.MolToSmiles(Chem.MolFromMolBlock(block)) == _canonical(smiles)
    assert _drawn(window) == _canonical(smiles)


def test_import_of_a_3d_file_makes_a_new_layout(window, tmp_path):
    """The projection of the 3D coordinates put atoms on top of each other."""
    smiles = "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=0)
    _import_mol(window, tmp_path, Chem.MolToMolBlock(Chem.RemoveHs(mol)))

    data = window.state_manager.data
    lengths = [
        math.dist(data.atoms[a]["pos"], data.atoms[b]["pos"]) for a, b in data.bonds
    ]
    assert min(lengths) > 60.0
    assert _drawn(window) == _canonical(smiles)


def test_import_of_a_2d_file_keeps_its_layout(window, tmp_path):
    """Only a 3D file is laid out anew."""
    mol = _layout(MENTHOL, seed=3, rotate=50)
    _import_mol(window, tmp_path, Chem.MolToMolBlock(mol))
    data = window.state_manager.data
    drawn = [data.atoms[i]["pos"] for i in sorted(data.atoms)]
    conf = mol.GetConformer()
    for i in range(1, mol.GetNumAtoms()):
        p, q = conf.GetAtomPosition(i), conf.GetAtomPosition(0)
        assert drawn[i][0] - drawn[0][0] == pytest.approx((p.x - q.x) * SCALE, abs=0.1)
        assert drawn[i][1] - drawn[0][1] == pytest.approx((q.y - p.y) * SCALE, abs=0.1)


def test_import_keeps_the_wedges_of_a_crowded_file(window, tmp_path):
    """RDKit's own choice of wedges reads as nothing at one artemisinin center."""
    smiles = "C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1[C@@]23OO4"
    _import_smiles(window, smiles)
    assert _exported(window, tmp_path) == _canonical(smiles)
    block = (tmp_path / "out.mol").read_text(encoding="utf-8")
    window.edit_actions_manager.clear_all(skip_check=True)

    _import_mol(window, tmp_path, block)

    assert _drawn(window) == _canonical(smiles)
    assert _exported(window, tmp_path) == _canonical(smiles)


def test_export_writes_an_ez_label_that_differs_from_the_drawing(window, tmp_path):
    """Trans but-2-ene labelled Z is exported as Z; the canvas is not changed."""
    ids = _draw(window, _layout("C/C=C/C"))
    scene = window.init_manager.scene
    scene.update_bond_stereo(scene.bond_items[(ids[1], ids[2])], 3)
    before = {i: a["pos"] for i, a in window.state_manager.data.atoms.items()}

    assert _exported(window, tmp_path) == _canonical(r"C/C=C\C")
    assert {i: a["pos"] for i, a in window.state_manager.data.atoms.items()} == before


def test_export_keeps_the_layout_when_the_ez_label_agrees(window, tmp_path):
    """An agreeing label is no reason to write other coordinates."""
    ids = _draw(window, _layout("C/C=C/C", rotate=20))
    scene = window.init_manager.scene
    scene.update_bond_stereo(scene.bond_items[(ids[1], ids[2])], 4)
    _exported(window, tmp_path)

    conf = Chem.MolFromMolFile(str(tmp_path / "out.mol")).GetConformer()
    for i, atom_id in enumerate(ids):
        x, y = window.state_manager.data.atoms[atom_id]["pos"]
        p = conf.GetAtomPosition(i)
        assert (p.x * SCALE, -p.y * SCALE) == pytest.approx((x, y), abs=0.1)


ARROW_LIGANDS = [
    "CC[P@](C)(F)->[Pt](Cl)Cl",
    "CC[C@@H](C)N->[Pt](Cl)Cl",
    "CC[C@@H](C)N->B(F)(F)F",
    "CC[P@](C)(F)->B(C)C",
]


@pytest.mark.parametrize("smiles", ARROW_LIGANDS)
@pytest.mark.parametrize("mirror", [False, True])
def test_edits_beside_an_arrow_keep_it_and_the_stereocenter(window, smiles, mirror):
    """No wedge is put on a dative bond, which would turn it into a single one."""
    _import_smiles(window, smiles)
    data = window.state_manager.data
    for atom in data.atoms.values():
        atom["rs"] = None
    arrow = [key for key, bond in data.bonds.items() if is_dative(bond)]
    if mirror:
        for atom_id, item in window.init_manager.scene.atom_items.items():
            item.setPos(-item.pos().x(), item.pos().y())
            data.set_atom_pos(atom_id, (item.pos().x(), item.pos().y()))
    before = drawn_handedness(data)
    assert len(arrow) == 1 and len(before) == 1

    edit = window.edit_actions_manager
    for step in (
        edit.clean_up_2d_structure,
        edit.add_hydrogen_atoms,
        edit.clean_up_2d_structure,
        edit.remove_hydrogen_atoms,
        edit.clean_up_2d_structure,
    ):
        step()
        assert [k for k, b in data.bonds.items() if is_dative(b)] == arrow
        assert drawn_handedness(data) == before
        _items_match_data(window)


# --- Double bonds whose substituents differ only in R/S (CIP e/z) -------------

PSEUDO_EZ = [
    "C/C=C(/[C@H](C)O)[C@@H](C)O",
    "C/C=C(\\[C@H](C)O)[C@@H](C)O",
    "C[C@H]1C/C(=C/C)C[C@@H](C)C1",
    "C/C=C1/C[C@H](C)C[C@H](C)C1",
    "O/N=C1/C[C@H](C)C[C@H](C)C1",
    "OC(=O)/C=C(/[C@H](C)N)[C@@H](C)N",
]


@pytest.mark.parametrize("smiles", PSEUDO_EZ)
def test_clean_up_keeps_a_double_bond_between_mirror_image_groups(
    window, tmp_path, smiles
):
    _import_smiles(window, smiles)
    actions = window.edit_actions_manager
    for step in (
        actions.clean_up_2d_structure,
        actions.add_hydrogen_atoms,
        actions.clean_up_2d_structure,
        actions.remove_hydrogen_atoms,
        actions.clean_up_2d_structure,
    ):
        step()
        assert _exported(window, tmp_path) == _canonical(smiles)


@pytest.mark.parametrize("label", [3, 4])
@pytest.mark.parametrize("smiles", PSEUDO_EZ)
def test_a_label_does_not_turn_such_a_bond_round(window, tmp_path, smiles, label):
    """It has no E or Z, so the drawing says which isomer it is."""
    _draw(window, _layout(smiles, seed=4))
    data = window.state_manager.data
    [key] = [
        k
        for k, b in data.bonds.items()
        if b["order"] == 2 and "O" not in {data.atoms[i]["symbol"] for i in k}
    ]
    window.init_manager.scene.update_bond_stereo(
        window.init_manager.scene.bond_items[key], label
    )
    assert data.bonds[key]["stereo"] == label
    block = window.compute_manager._setup_mol_block_for_worker(data.to_rdkit_mol())
    mol = Chem.MolFromMolBlock(block, removeHs=False)
    _apply_explicit_stereo(mol, _parse_explicit_stereo(block))
    assert Chem.MolToSmiles(mol) == _canonical(smiles)
    window.edit_actions_manager.clean_up_2d_structure()
    assert _exported(window, tmp_path) == _canonical(smiles)


def test_cis_trans_is_not_made_up_beside_a_label(window):
    """Only double bonds that can be cis or trans are read from the drawing."""
    smiles = "CC(C)=CC/C=C/CC=C1CCCCC1"
    _import_smiles(window, smiles)
    mol = window.state_manager.data.to_rdkit_mol()
    assert Chem.MolToSmiles(mol) == _canonical(smiles)

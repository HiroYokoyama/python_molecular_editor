"""Unit tests for core.stereo_edit: stereochemistry kept through edits."""

import copy
from unittest.mock import patch

import pytest
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdDepictor

from moleditpy.core import stereo_edit
from moleditpy.core.molecular_data import MolecularData
from moleditpy.core.stereo_check import drawn_chirality, possible_stereocenters
from moleditpy.core.stereo_edit import (
    copied_part,
    drawn_handedness,
    ez_labels_match_drawing,
    kept_stereo,
    renewed_labels,
    snapshot,
    wedge_for_import,
    wedges_for_handedness,
)


def _smiles(data):
    """What the exported MOL file says."""
    return Chem.MolToSmiles(Chem.MolFromMolBlock(data.to_mol_block()))


def _alanine(third="C", label=None):
    """L-alanine: N on a wedge, *third* bonded to the methyl (ID 4 on ID 1)."""
    data = MolecularData()
    center = data.add_atom("C", (0, 0))
    methyl = data.add_atom("C", (-65, 37))
    nitrogen = data.add_atom("N", (0, -75))
    acid = data.add_atom("C", (65, 37))
    end = data.add_atom(third, (-130, 0))
    data.add_bond(center, nitrogen, stereo=1)
    data.add_bond(center, methyl)
    data.add_bond(center, acid)
    data.add_bond(methyl, end)
    for x, order in ((65, 2), (130, 1)):
        data.add_bond(acid, data.add_atom("O", (x, 112)), order=order)
    if label:
        data.atoms[center]["rs"] = label
    return data


def _state(data):
    return copy.deepcopy(data.atoms), copy.deepcopy(data.bonds)


def _apply(data, changes):
    for (begin, end), stereo in changes.items():
        bond = data.bonds.pop((begin, end), None) or data.bonds.pop((end, begin))
        data.bonds[(begin, end)] = dict(bond, stereo=stereo)


def test_handedness_does_not_depend_on_the_order_of_the_bonds():
    data = _alanine()
    before = drawn_handedness(data)
    assert list(before) == [0]
    data.bonds = dict(reversed(list(data.bonds.items())))
    assert drawn_handedness(data) == before


def test_mirrored_layout_swaps_wedge_and_hash():
    data = _alanine()
    letter = drawn_chirality(data)
    wanted = drawn_handedness(data)
    for atom in data.atoms.values():
        atom["pos"] = (-atom["pos"][0], atom["pos"][1])
    assert drawn_chirality(data) != letter

    changes = wedges_for_handedness(data, wanted)

    assert changes == {(0, 2): 2}
    _apply(data, changes)
    assert drawn_chirality(data) == letter


def test_another_bond_is_wedged_when_the_wedged_h_is_gone():
    data = _alanine()
    data.bonds[(0, 2)]["stereo"] = 0
    hydrogen = data.add_atom("H", (40, -60))
    data.add_bond(0, hydrogen, stereo=1)
    letter = drawn_chirality(data)
    assert letter
    wanted = drawn_handedness(data)
    data.remove_atom(hydrogen)
    assert drawn_chirality(data) == {}

    _apply(data, wedges_for_handedness(data, wanted))

    assert drawn_chirality(data) == letter


def test_nothing_changes_while_the_drawing_reads_right():
    data = _alanine()
    assert wedges_for_handedness(data, drawn_handedness(data)) == {}
    assert wedges_for_handedness(data, {}) == {}


def test_drawing_without_wedges_or_structure_has_no_handedness():
    plain = _alanine()
    plain.bonds[(0, 2)]["stereo"] = 0
    assert drawn_handedness(plain) == {}
    broken = _alanine()
    broken.atoms[1]["symbol"] = "F"  # two bonds, and no H to leave out
    assert drawn_handedness(broken) == {}


def test_label_decides_the_handedness_of_a_wedged_center():
    drawn = drawn_handedness(_alanine())
    agrees = drawn_chirality(_alanine())[0]
    against = "R" if agrees == "S" else "S"
    assert drawn_handedness(_alanine(label=agrees)) == drawn
    assert drawn_handedness(_alanine(label=against)) == {0: not drawn[0]}


def test_failing_layout_is_reported_and_changes_nothing(caplog):
    data = _alanine()
    wanted = {0: not drawn_handedness(data)[0]}
    with patch.object(stereo_edit, "_rdkit_tags", side_effect=RuntimeError("no")):
        assert wedges_for_handedness(data, wanted) == {}
    assert "Keeping the drawn stereochemistry failed" in caplog.text


def _relabelled(third="S"):
    """L-alanine-like start with its own letter, and its edited successor."""
    letter = drawn_chirality(_alanine())[0]
    return _alanine(label=letter), _alanine(third, label=letter), letter


def test_label_is_renewed_only_when_the_ranking_changes():
    before, after, letter = _relabelled("S")
    other = "R" if letter == "S" else "S"
    assert renewed_labels([_state(before)], *_state(after)) == {0: other}
    before, after, _letter = _relabelled("O")
    after.atoms[4]["symbol"] = "C"
    after.atoms[4]["charge"] = 0
    assert renewed_labels([_state(before)], *_state(after)) == {}


def test_states_without_a_structure_are_skipped():
    before, after, letter = _relabelled("S")
    broken = _alanine("S", label=letter)
    broken.atoms[1]["symbol"] = "F"
    history = [_state(broken), _state(before)]
    assert set(renewed_labels(history, *_state(after))) == {0}
    assert renewed_labels([_state(before)], *_state(broken)) == {}


def test_earlier_document_is_not_the_state_before():
    """After New the atom IDs start at 0 again and mean other atoms."""
    before, after, _letter = _relabelled("S")
    assert renewed_labels([({}, {}), _state(before)], *_state(after)) == {}


def test_drawing_an_h_renews_nothing():
    before, _after, letter = _relabelled()
    after = _alanine(label=letter)
    after.add_bond(0, after.add_atom("H", (0, 75)))
    assert renewed_labels([_state(before)], *_state(after)) == {}


def test_unlabelled_drawing_needs_no_history():
    def history():
        raise AssertionError("read without need")
        yield

    data = _alanine("S")
    assert renewed_labels(history(), data.atoms, data.bonds) == {}


@pytest.mark.parametrize("label,matches", [(3, False), (4, True), (0, True)])
def test_ez_labels_match_drawing(label, matches):
    data = MolecularData()
    for i in range(4):
        data.add_atom("C", (i * 50.0, -50.0 if i % 2 else 0.0))
    data.add_bond(0, 1)
    data.add_bond(1, 2, order=2, stereo=label)
    data.add_bond(2, 3)
    assert ez_labels_match_drawing(data) is matches


def test_wedge_for_import_wedges_a_plain_layout():
    mol = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    rdDepictor.Compute2DCoords(mol)
    wedged = wedge_for_import(mol)
    dirs = [b.GetBondDir() for b in wedged.GetBonds()]
    assert sum(d != Chem.BondDir.NONE for d in dirs) == 1


def test_copy_of_everything_reads_no_stereo():
    """Copying a DNA dodecamer took 0.5 s, with 100 labels up to 8 s."""
    data = _from_smiles("C[C@H](N)C(=O)O")
    data.atoms[2]["rs"] = "S"
    with patch.object(stereo_edit, "kept_stereo") as kept:
        part = copied_part(data, set(data.atoms))
    kept.assert_not_called()
    assert (part.atoms, part.bonds) == (data.atoms, data.bonds)


def test_center_whose_letter_goes_in_a_copy_gets_a_wedge():
    """Without the last carbon the middle one is r/s, which no label can say."""
    data = _from_smiles("C[C@H](O)[C@H](O)[C@@H](O)CC")
    hands = drawn_handedness(data)
    letters = drawn_chirality(data)
    assert len(letters) == 3
    for atom_id, letter in letters.items():
        data.atoms[atom_id]["rs"] = letter
    for bond in data.bonds.values():
        bond["stereo"] = 0
    middle = sorted(letters)[1]
    last = max(i for i, atom in data.atoms.items() if atom["symbol"] == "C")
    part = copied_part(data, set(data.atoms) - {last})
    assert "rs" not in part.atoms[middle]
    assert drawn_handedness(part, label_only=True)[middle] == hands[middle]


@pytest.mark.parametrize("label", [3, 4])
def test_ez_label_goes_when_the_bond_cannot_be_ez_any_more(label):
    """2-butene drawn E, one methyl deleted; a Z against the drawing stayed."""
    data = MolecularData()
    for x, y in ((0, 0), (40, -25), (80, 0), (120, -25)):
        data.add_atom("C", (x, y))
    data.add_bond(0, 1)
    data.add_bond(1, 2, order=2, stereo=label)
    data.add_bond(2, 3)
    before = _state(data)
    data.atoms[3]["symbol"] = "N"
    assert None not in renewed_labels([before], *_state(data)).values()
    del data.atoms[3], data.bonds[(2, 3)]
    assert renewed_labels([before], *_state(data)) == {frozenset((1, 2)): None}


def _read(data):
    """Canonical SMILES of the drawing, labels left out."""
    mol = data.to_rdkit_mol(use_rs_labels=False)
    return Chem.MolToSmiles(Chem.MolFromMolBlock(Chem.MolToMolBlock(mol)))


def _from_smiles(smiles, first=()):
    """Drawing of *smiles*; the atoms *first* get the lowest atom IDs."""
    mol = Chem.MolFromSmiles(smiles)
    rest = [i for i in range(mol.GetNumAtoms()) if i not in first]
    mol = Chem.RenumberAtoms(mol, [*first, *rest])
    mol.RemoveAllConformers()
    rdDepictor.Compute2DCoords(mol)
    Chem.WedgeMolBonds(mol, mol.GetConformer())
    data = MolecularData()
    for atom in mol.GetAtoms():
        p = mol.GetConformer().GetAtomPosition(atom.GetIdx())
        data.add_atom(atom.GetSymbol(), (p.x * 50, -p.y * 50))
    stereo = {Chem.BondDir.BEGINWEDGE: 1, Chem.BondDir.BEGINDASH: 2}
    for bond in mol.GetBonds():
        data.add_bond(
            bond.GetBeginAtomIdx(),
            bond.GetEndAtomIdx(),
            int(bond.GetBondTypeAsDouble()),
            stereo.get(bond.GetBondDir(), 0),
        )
    return data


def _canonical(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


@pytest.mark.parametrize("lost", range(4))
@pytest.mark.parametrize("hand", ["@", "@@"])
def test_any_lost_substituent_gives_its_place_to_an_h(lost, hand):
    symbols = ["F", "Cl", "Br", "I"]
    smiles = "{}[C%s]({})({}){}" % hand
    data = _from_smiles(smiles.format(*symbols))
    before = snapshot(data)
    data.remove_atom((0, 2, 3, 4)[lost])
    wedges, letters = kept_stereo(before, data)
    _apply(data, wedges)

    symbols[lost] = "[H]"
    assert _read(data) == _canonical(smiles.format(*symbols))
    assert letters == {}  # no label is invented


@pytest.mark.parametrize("first", [(), (4, 5), (2,), (5, 0)])
@pytest.mark.parametrize("hand", ["@", "@@"])
def test_ring_closed_onto_an_atom_drawn_before_keeps_the_hand(first, hand):
    """The new neighbor is counted elsewhere than the H it replaces."""
    data = _from_smiles(f"[H][C{hand}](F)(O)CCC", first)
    [center] = [i for i, n in data.adjacency_list.items() if len(n) == 3]
    [end] = [
        i
        for i, n in data.adjacency_list.items()
        if len(n) == 1 and data.atoms[i]["symbol"] == "C"
    ]
    before = snapshot(data)
    data.add_bond(center, end)
    _apply(data, kept_stereo(before, data)[0])

    assert _read(data) == _canonical(f"C1[C{hand}](F)(O)CC1")


def test_only_the_edited_center_is_redrawn():
    data = _alanine()
    before = snapshot(data)
    data.add_bond(4, data.add_atom("C", (-195, 37)))
    assert kept_stereo(before, data) == ({}, {})
    assert kept_stereo(before, before) == ({}, {})


def test_two_lost_substituents_leave_nothing_to_keep():
    data = _alanine(label="S")
    before = snapshot(data)
    data.remove_atom(1)
    data.remove_atom(2)
    assert kept_stereo(before, data) == ({}, {})


def test_copied_part_leaves_the_drawing_alone():
    data = _from_smiles("F[C@](Cl)(Br)CO")
    before = _state(data)
    part = copied_part(data, {1, 2, 3, 4, 5})
    assert _read(part) == _canonical("[H][C@](Cl)(Br)CO")
    assert _state(data) == before


@pytest.mark.parametrize("label", ["R", "S"])
def test_label_goes_when_the_atom_cannot_be_rs_any_more(label):
    """Also a label that the drawing does not show."""
    data = _alanine(label=label)
    data.bonds[(0, 2)]["stereo"] = 0
    before = _state(data)
    data.remove_atom(2)
    assert renewed_labels([before], *_state(data)) == {0: None}


@pytest.mark.parametrize(
    "smiles,centers",
    [
        ("C[C@H](N)C(=O)O", {1}),
        ("CC1CC(C)C1", {1, 3}),
        ("C[SiH2]F", set()),
        ("CC[PH2]=O", set()),
        ("CCOP=O", set()),
        ("CS(=O)CC", {1}),
        ("CC(C)O", set()),
    ],
)
def test_possible_stereocenters(smiles, centers):
    assert possible_stereocenters(_from_smiles(smiles)) == centers


def test_all_atoms_are_possible_stereocenters_when_rdkit_cannot_tell():
    data = _alanine()
    data.atoms[4]["symbol"] = "Xx"
    assert possible_stereocenters(data) == set(data.atoms)


@pytest.mark.parametrize("stem", [1, 2])
@pytest.mark.parametrize("group", ["SOC", "POOO"])
def test_sulfur_or_phosphorus_elsewhere_does_not_turn_a_t_shape(group, stem):
    """RDKit alone reads a T-shape with the wedge on its stem the other way."""

    def hands(symbols):
        data = MolecularData()
        for symbol, x, y in [("C", 0, 0), ("C", -50, 0), ("O", 0, -50), ("C", 50, 0)]:
            data.add_atom(symbol, (x, y))
        data.add_bond(0, 1)
        data.add_bond(0, 2, stereo=stem)
        data.add_bond(0, 3)
        places = [(75, 43), (125, 43), (50, 86), (100, 86)]
        for n, (symbol, place) in enumerate(zip(symbols, places)):
            data.add_atom(symbol, place)
            data.add_bond(4 if n else 3, 4 + n, order=2 if n == 1 else 1)
        return drawn_handedness(data)

    assert hands(group) == hands("CO") == {0: hands("CO")[0]}


@pytest.mark.parametrize("remove", ["delete", "copy"])
def test_center_where_the_wedge_of_a_neighbor_ends(remove):
    """RDKit wedges no other bond there; the configuration was lost."""
    data = MolecularData()
    for symbol, x, y in (
        ("C", 0, 0),
        ("C", -25, -90),
        ("F", -60, -10),
        ("Cl", 0, 45),
        ("Br", 90, 15),
    ):
        data.add_atom(symbol, (x, y))
    data.add_bond(0, 1)
    data.add_bond(2, 0, stereo=1)
    data.add_bond(0, 3, stereo=1)
    data.add_bond(0, 4)
    assert _smiles(data) == Chem.CanonSmiles("C[C@](F)(Cl)Br")
    if remove == "copy":
        part = copied_part(data, {0, 1, 2, 4})
    else:
        before = snapshot(data)
        part = snapshot(data)
        del part.atoms[3], part.bonds[(0, 3)]
        wedges, _letters = kept_stereo(before, part)
        part.bonds = stereo_edit._wedged_bonds(part.bonds, wedges)
    assert _smiles(part) == Chem.CanonSmiles("C[C@@H](F)Br")


def test_copied_center_without_wedges_gets_the_letter_of_the_part():
    """Its neighbors stay, but without the rest their rank is another one."""
    data = MolecularData()
    smiles = "C[C@H](O)[C@H](O)[C@@H](O)[C@@H](C)O"
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    rdCIPLabeler.AssignCIPLabels(mol)
    for atom, (x, y, _z) in zip(mol.GetAtoms(), mol.GetConformer().GetPositions()):
        data.add_atom(atom.GetSymbol(), (50 * x, -50 * y))
        if atom.HasProp("_CIPCode"):
            data.atoms[atom.GetIdx()]["rs"] = atom.GetProp("_CIPCode")
    for bond in mol.GetBonds():
        data.add_bond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    assert _smiles(data) == Chem.CanonSmiles(smiles)
    part = copied_part(data, set(data.atoms) - {7, 8, 9})
    assert _smiles(part) == Chem.CanonSmiles("C[C@H](O)[C@H](O)CO")


@pytest.mark.parametrize("smiles", ["C[C@H](F)[CH2]", "C[C@@H](F)[CH2]"])
def test_label_is_renewed_beside_a_radical(smiles):
    """RDKit takes CH2 with an unpaired electron for CH3: no stereocenter."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    Chem.WedgeMolBonds(mol, mol.GetConformer())
    data = MolecularData()
    for atom, (x, y, _z) in zip(mol.GetAtoms(), mol.GetConformer().GetPositions()):
        radical = atom.GetNumRadicalElectrons()
        data.add_atom(atom.GetSymbol(), (50 * x, -50 * y), radical=radical)
    wedge = {Chem.BondDir.BEGINWEDGE: 1, Chem.BondDir.BEGINDASH: 2}
    for bond in mol.GetBonds():
        stereo = wedge.get(bond.GetBondDir(), 0)
        data.add_bond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), stereo=stereo)
    data.atoms[1]["rs"] = letter = drawn_chirality(data)[1]
    before = _state(data)
    data.add_atom("O", (200, 0), radical=1)  # now the CH2 ranks higher
    data.atoms[3]["radical"] = 0
    data.add_bond(3, 4)
    after = _state(data)
    del data.atoms[1]["rs"]
    new = drawn_chirality(data)[1]
    changes = renewed_labels([before], *after)
    assert (changes or {1: letter}) == {1: new}

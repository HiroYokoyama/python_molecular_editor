"""Unit tests for core.stereo_edit: stereochemistry kept through edits."""

import copy
from unittest.mock import patch

import pytest
from rdkit import Chem
from rdkit.Chem import rdDepictor

from moleditpy.core import stereo_edit
from moleditpy.core.molecular_data import MolecularData
from moleditpy.core.stereo_check import drawn_chirality
from moleditpy.core.stereo_edit import (
    drawn_handedness,
    ez_labels_match_drawing,
    renewed_labels,
    wedge_for_import,
    wedges_for_handedness,
)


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

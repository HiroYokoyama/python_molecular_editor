"""SMILES/InChI import on the real 2D scene: R/S labels and placement."""

import pytest
from PySide6.QtCore import QTimer
from unittest.mock import patch

from moleditpy.core.stereo_check import drawn_chirality

L_THREONINE = "N[C@@H]([C@H](O)C)C(=O)O"
L_ALANINE_INCHI = "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1"


def _labels(window):
    return {
        aid: atom["rs"]
        for aid, atom in window.state_manager.data.atoms.items()
        if "rs" in atom
    }


@pytest.mark.parametrize(
    "method,text,expected",
    [
        ("load_from_smiles", L_THREONINE, ["R", "S"]),
        ("load_from_inchi", L_ALANINE_INCHI, ["S"]),
    ],
)
def test_import_labels_scene_items(window, method, text, expected):
    """Labels reach data and the drawn AtomItems, and match the wedges."""
    with patch.object(QTimer, "singleShot"):
        getattr(window.string_importer_manager, method)(text)

    labels = _labels(window)
    assert sorted(labels.values()) == expected
    items = window.init_manager.scene.atom_items
    assert {aid: items[aid].rs_label for aid in labels} == labels
    assert drawn_chirality(window.state_manager.data, use_rs_labels=False) == labels


def test_import_labels_survive_undo_redo(window):
    """The import's undo step holds the labels; undo removes, redo restores."""
    with patch.object(QTimer, "singleShot"):
        window.string_importer_manager.load_from_smiles(L_THREONINE)
    labels = _labels(window)

    window.edit_actions_manager.undo()
    assert _labels(window) == {}
    window.edit_actions_manager.redo()
    assert _labels(window) == labels


def test_imported_labels_hold_configuration_when_wedges_flip(window):
    """Inverting every wedge does not change the configuration the labels fix."""
    with patch.object(QTimer, "singleShot"):
        window.string_importer_manager.load_from_smiles(L_THREONINE)
    data = window.state_manager.data
    labels = _labels(window)

    for bond in data.bonds.values():
        if bond.get("stereo") in (1, 2):
            bond["stereo"] = 3 - bond["stereo"]

    mirror = {aid: "S" if rs == "R" else "R" for aid, rs in labels.items()}
    assert drawn_chirality(data, use_rs_labels=False) == mirror
    assert drawn_chirality(data) == labels


def test_sequential_imports_do_not_overlap_on_scene(window):
    """Drawn atom items of consecutive imports occupy separate x ranges."""
    items = window.init_manager.scene.atom_items
    importer = window.string_importer_manager
    with patch.object(QTimer, "singleShot"):
        importer.load_from_smiles(L_THREONINE)
        first = set(items)
        importer.load_from_smiles("C[C@@H]1CCCC[C@@H]1C")
        importer.load_from_inchi(L_ALANINE_INCHI)
    second = set(items) - first

    assert max(items[i].pos().x() for i in first) < min(
        items[i].pos().x() for i in second
    )

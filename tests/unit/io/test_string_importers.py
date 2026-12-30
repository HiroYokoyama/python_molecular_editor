"""Tests for SMILES/InChI import — verifying atom counts, bonds, and properties against RDKit reference."""

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem import rdDepictor
from moleditpy.ui.string_importers import (
    IMPORT_GAP,
    SCALE_FACTOR,
    StringImporterManager,
)
from PySide6.QtCore import QPointF, QTimer
from unittest.mock import patch


class DummyImporter(StringImporterManager):
    """Thin wrapper to call importer methods with a mocked host."""

    def __init__(self, host):
        self._host = host
        self.host = host  # required by StringImporterManager (manager architecture)
        self.data = host.state_manager.data
        self.scene = host.init_manager.scene

    def __getattr__(self, name):
        return getattr(self._host, name)

    def check_unsaved_changes(self):
        return True  # Always proceed

    def clear_2d_editor(self, push_to_undo=True):
        pass

    def statusBar(self):
        return self._host.statusBar()


# =============================================================================
# SMILES import tests — compare scene atoms against RDKit reference
# =============================================================================


def _load_and_get_data(mock_parser_host, importer_method, input_str):
    """Helper: run an importer, return the final MolecularData state."""
    importer = DummyImporter(mock_parser_host)
    importer.view_2d.viewport().rect().center.return_value = QPointF(0, 0)
    importer.view_2d.mapToScene.return_value = QPointF(0, 0)

    with patch.object(QTimer, "singleShot"):
        getattr(importer, importer_method)(input_str)

    return importer.data


def test_smiles_ethanol_atom_count(mock_parser_host):
    """Ethanol SMILES should produce 3 heavy atoms matching RDKit reference."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", "CCO")

    ref_mol = Chem.MolFromSmiles("CCO")
    assert len(data.atoms) == ref_mol.GetNumAtoms()


def test_smiles_ethanol_bond_count(mock_parser_host):
    """Ethanol SMILES should produce correct bond count."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", "CCO")

    ref_mol = Chem.MolFromSmiles("CCO")
    assert len(data.bonds) == ref_mol.GetNumBonds()


def test_smiles_benzene(mock_parser_host):
    """Benzene SMILES should produce 6C atoms and 6 bonds."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", "c1ccccc1")

    assert len(data.atoms) == 6
    assert len(data.bonds) == 6
    assert all(a["symbol"] == "C" for a in data.atoms.values())


def test_smiles_preserves_formal_charge(mock_parser_host):
    """Ammonium NH4+ should carry charge +1 on nitrogen."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", "[NH4+]")

    n_atoms = [a for a in data.atoms.values() if a["symbol"] == "N"]
    assert len(n_atoms) == 1
    assert n_atoms[0]["charge"] == 1


def test_smiles_aspirin_formula(mock_parser_host):
    """Aspirin SMILES should produce correct molecular formula vs RDKit."""
    data = _load_and_get_data(
        mock_parser_host, "load_from_smiles", "CC(=O)Oc1ccccc1C(=O)O"
    )

    # Build RDKit mol from the imported data for formula comparison
    mol = data.to_rdkit_mol()
    ref = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    assert rdMolDescriptors.CalcMolFormula(mol) == rdMolDescriptors.CalcMolFormula(ref)


def test_smiles_stereocenter_wedge(mock_parser_host):
    """Chiral SMILES should produce at least one wedge or dash bond."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", "[C@@H](F)(Cl)Br")

    stereo_bonds = [b for b in data.bonds.values() if b.get("stereo", 0) in [1, 2]]
    assert len(stereo_bonds) >= 1


def test_smiles_invalid_shows_error(mock_parser_host):
    """Invalid SMILES should trigger status bar error, not crash."""
    importer = DummyImporter(mock_parser_host)
    importer.view_2d.viewport().rect().center.return_value = QPointF(0, 0)
    importer.view_2d.mapToScene.return_value = QPointF(0, 0)

    with patch.object(QTimer, "singleShot"):
        importer.load_from_smiles("INVALID_SMILES_XYZ")

    # Should call statusBar with specific SMILES error prefix
    mock_parser_host.statusBar().showMessage.assert_called()
    last_msg = mock_parser_host.statusBar().showMessage.call_args[0][0]
    assert last_msg.startswith("Invalid SMILES:"), (
        f"Expected 'Invalid SMILES:' prefix, got: {last_msg}"
    )


def test_smiles_empty_shows_error(mock_parser_host):
    """Empty SMILES should trigger error message."""
    importer = DummyImporter(mock_parser_host)
    with patch.object(QTimer, "singleShot"):
        importer.load_from_smiles("")

    # Real RDKit parses "" as an empty mol (not None); this used to report
    # "Successfully loaded from SMILES." with nothing added.
    msg = mock_parser_host.statusBar().showMessage.call_args.args[0]
    assert msg == "Invalid SMILES: SMILES string was empty."
    mock_parser_host.edit_actions_manager.push_undo_state.assert_not_called()


# =============================================================================
# InChI import tests
# =============================================================================


def test_inchi_ethanol(mock_parser_host):
    """InChI import should match RDKit reference atom/bond count."""
    inchi = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    data = _load_and_get_data(mock_parser_host, "load_from_inchi", inchi)

    ref = Chem.MolFromInchi(inchi)
    assert len(data.atoms) == ref.GetNumAtoms()
    assert len(data.bonds) == ref.GetNumBonds()


def test_inchi_caffeine_formula(mock_parser_host):
    """Caffeine InChI should produce correct molecular formula."""
    inchi = "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3"
    data = _load_and_get_data(mock_parser_host, "load_from_inchi", inchi)

    mol = data.to_rdkit_mol()
    ref = Chem.MolFromInchi(inchi)
    assert rdMolDescriptors.CalcMolFormula(mol) == rdMolDescriptors.CalcMolFormula(ref)


def test_inchi_invalid_shows_error(mock_parser_host):
    """Invalid InChI should show error, not crash."""
    importer = DummyImporter(mock_parser_host)
    with patch.object(QTimer, "singleShot"):
        importer.load_from_inchi("InChI=INVALID")

    mock_parser_host.statusBar().showMessage.assert_called()
    last_msg = mock_parser_host.statusBar().showMessage.call_args[0][0]
    assert last_msg.startswith("Invalid InChI:"), (
        f"Expected 'Invalid InChI:' prefix, got: {last_msg}"
    )


# =============================================================================
# Input dialogs, placement, stereo mapping, and error paths
# =============================================================================

from unittest.mock import MagicMock


def test_smiles_dialog_ok_loads(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer.load_from_smiles = MagicMock()
    with patch(
        "moleditpy.ui.string_importers.QInputDialog.getText",
        return_value=("CCO", True),
    ):
        importer.import_smiles_dialog()
    importer.load_from_smiles.assert_called_once_with("CCO")


def test_smiles_dialog_cancel_does_not_load(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer.load_from_smiles = MagicMock()
    with patch(
        "moleditpy.ui.string_importers.QInputDialog.getText",
        return_value=("CCO", False),
    ):
        importer.import_smiles_dialog()
    importer.load_from_smiles.assert_not_called()


def test_smiles_dialog_empty_text_does_not_load(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer.load_from_smiles = MagicMock()
    with patch(
        "moleditpy.ui.string_importers.QInputDialog.getText",
        return_value=("", True),
    ):
        importer.import_smiles_dialog()
    importer.load_from_smiles.assert_not_called()


def test_inchi_dialog_ok_loads(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer.load_from_inchi = MagicMock()
    with patch(
        "moleditpy.ui.string_importers.QInputDialog.getText",
        return_value=("InChI=1S/CH4/h1H4", True),
    ):
        importer.import_inchi_dialog()
    importer.load_from_inchi.assert_called_once_with("InChI=1S/CH4/h1H4")


def test_inchi_dialog_cancel_does_not_load(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer.load_from_inchi = MagicMock()
    with patch(
        "moleditpy.ui.string_importers.QInputDialog.getText",
        return_value=("x", False),
    ):
        importer.import_inchi_dialog()
    importer.load_from_inchi.assert_not_called()


def test_placement_center_offsets_right_of_existing_atoms(mock_parser_host):
    """Second import must land 80px right of the rightmost atom at mean y."""
    importer = DummyImporter(mock_parser_host)
    importer.data.atoms = {
        1: {"pos": QPointF(10.0, 20.0)},
        2: {"pos": QPointF(110.0, 40.0)},
    }
    center = importer._placement_center()
    assert center.x() == 190.0  # 110 + 80
    assert center.y() == 30.0  # mean of 20 and 40


def test_placement_center_supports_tuple_positions(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer.data.atoms = {1: {"pos": (50.0, 10.0)}}
    center = importer._placement_center()
    assert center.x() == 130.0
    assert center.y() == 10.0


def test_placement_center_adds_left_extent(mock_parser_host):
    """The new molecule's center moves right by its own left half-width."""
    importer = DummyImporter(mock_parser_host)
    importer.data.atoms = {1: {"pos": QPointF(100.0, 0.0)}}
    center = importer._placement_center(left_extent=35.0)
    assert center.x() == 100.0 + IMPORT_GAP + 35.0


def test_left_extent_is_center_to_leftmost_atom():
    """Mean x minus min x, in scene pixels."""
    mol = Chem.MolFromSmiles("CCCCCC")
    rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    xs = [conf.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
    expected = (sum(xs) / len(xs) - min(xs)) * SCALE_FACTOR
    assert StringImporterManager._left_extent(mol) == pytest.approx(expected)
    assert expected > IMPORT_GAP  # wide enough that centering alone overlapped


def test_left_extent_of_empty_molecule_is_zero():
    """An atom-less molecule has no conformer; the guard must come first."""
    assert StringImporterManager._left_extent(Chem.Mol()) == 0.0


def _x_range(data, ids):
    xs = [
        data.atoms[i]["pos"].x()
        if hasattr(data.atoms[i]["pos"], "x")
        else data.atoms[i]["pos"][0]
        for i in ids
    ]
    return min(xs), max(xs)


@pytest.mark.parametrize(
    "first,second",
    [
        ("CCCCCCCCCC", "CCCCCCCCCC"),
        ("N[C@@H]([C@H](O)C)C(=O)O", "C[C@@H]1CCCC[C@@H]1C"),
        ("c1ccc2ccccc2c1", "CCO"),
    ],
)
def test_sequential_imports_do_not_overlap(mock_parser_host, first, second):
    """A second import starts IMPORT_GAP right of the first one's rightmost atom."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", first)
    first_ids = set(data.atoms)
    _load_and_get_data(mock_parser_host, "load_from_smiles", second)
    second_ids = set(data.atoms) - first_ids

    _, first_right = _x_range(data, first_ids)
    second_left, _ = _x_range(data, second_ids)
    assert second_left == pytest.approx(first_right + IMPORT_GAP)


def test_placement_center_uses_viewport_when_empty(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer.data.atoms = {}
    importer.view_2d.mapToScene.return_value = QPointF(7.0, 8.0)
    center = importer._placement_center()
    assert center == QPointF(7.0, 8.0)


def _double_bond_stereo_values(mock_parser_host, smiles):
    importer = DummyImporter(mock_parser_host)
    importer.view_2d.viewport().rect().center.return_value = QPointF(0, 0)
    importer.view_2d.mapToScene.return_value = QPointF(0, 0)
    with patch.object(QTimer, "singleShot"):
        importer.load_from_smiles(smiles)
    return [
        c.kwargs.get("bond_stereo")
        for c in mock_parser_host.init_manager.scene.create_bond.call_args_list
    ]


def test_smiles_e_double_bond_maps_stereo_4(mock_parser_host):
    stereos = _double_bond_stereo_values(mock_parser_host, "C/C=C/C")
    assert 4 in stereos


def test_smiles_z_double_bond_maps_stereo_3(mock_parser_host):
    stereos = _double_bond_stereo_values(mock_parser_host, r"C/C=C\C")
    assert 3 in stereos


def _last_status(mock_parser_host):
    return str(mock_parser_host.statusBar().showMessage.call_args.args[0])


def test_smiles_truly_empty_after_strip_reports_empty(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    # No MolFromSmiles mock: the real parser returns an empty mol for "".
    importer.load_from_smiles("   ")
    assert "SMILES string was empty." in _last_status(mock_parser_host)


def test_smiles_parse_runtime_error_reported(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    with patch(
        "moleditpy.ui.string_importers.rdDepictor.Compute2DCoords",
        side_effect=RuntimeError("rdkit exploded"),
    ):
        importer.load_from_smiles("CCO")
    assert "Error parsing SMILES: rdkit exploded" in _last_status(mock_parser_host)


def test_smiles_placement_error_reported(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer._placement_center = MagicMock(side_effect=RuntimeError("view gone"))
    with patch.object(QTimer, "singleShot"):
        importer.load_from_smiles("CCO")
    assert "Error loading from SMILES: view gone" in _last_status(mock_parser_host)


def test_inchi_truly_empty_after_strip_reports_empty(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    with patch("moleditpy.ui.string_importers.Chem.MolFromInchi", return_value=None):
        importer.load_from_inchi("   ")
    assert "InChI string was empty." in _last_status(mock_parser_host)


def test_inchi_parse_runtime_error_reported(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    with patch(
        "moleditpy.ui.string_importers.rdDepictor.Compute2DCoords",
        side_effect=RuntimeError("rdkit exploded"),
    ):
        importer.load_from_inchi("InChI=1S/CH4/h1H4")
    assert "Error parsing InChI: rdkit exploded" in _last_status(mock_parser_host)


def test_inchi_placement_error_reported(mock_parser_host):
    importer = DummyImporter(mock_parser_host)
    importer._placement_center = MagicMock(side_effect=RuntimeError("view gone"))
    with patch.object(QTimer, "singleShot"):
        importer.load_from_inchi("InChI=1S/CH4/h1H4")
    assert "Error loading from InChI: view gone" in _last_status(mock_parser_host)


# =============================================================================
# Radical preservation on import
# =============================================================================


@pytest.mark.parametrize(
    "smiles,symbol,electrons",
    [
        ("[CH3]", "C", 1),
        ("C[CH2]", "C", 1),
        ("[CH2]", "C", 2),
        ("[O]O", "O", 1),
    ],
)
def test_smiles_preserves_radical_electrons(
    mock_parser_host, smiles, symbol, electrons
):
    """Radicals must survive SMILES import; the count was previously dropped."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", smiles)

    radicals = [a for a in data.atoms.values() if a.get("radical", 0)]
    assert len(radicals) == 1
    assert radicals[0]["symbol"] == symbol
    assert radicals[0]["radical"] == electrons


def test_smiles_without_radical_stays_unpaired_free(mock_parser_host):
    """A closed-shell molecule must not gain phantom radicals."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", "CCO")

    assert all(a.get("radical", 0) == 0 for a in data.atoms.values())


# =============================================================================
# R/S labels on import
# =============================================================================


def _import_with_rs_labels(mock_parser_host, method, text):
    """Import *text* with label storage wired to data; return the data."""
    data = mock_parser_host.state_manager.data

    def _set_label(item, label):
        data.atoms[item.atom_id]["rs"] = label

    mock_parser_host.init_manager.scene.set_atom_rs_label.side_effect = _set_label
    return _load_and_get_data(mock_parser_host, method, text)


def _rs_labels(data):
    return {aid: a["rs"] for aid, a in data.atoms.items() if "rs" in a}


def _symbol_labels(data):
    return sorted(
        (data.atoms[aid]["symbol"], rs) for aid, rs in _rs_labels(data).items()
    )


@pytest.mark.parametrize(
    "smiles,expected",
    [
        ("F[C@H](Cl)Br", [("C", "R")]),
        ("F[C@@H](Cl)Br", [("C", "S")]),
        ("C[C@H](N)C(=O)O", [("C", "S")]),  # L-alanine
        ("N[C@@H]([C@H](O)C)C(=O)O", [("C", "R"), ("C", "S")]),  # L-threonine
        ("C[C@@H]1CCCC[C@H]1C", [("C", "R"), ("C", "R")]),  # trans
        ("C[C@@H]1CCCC[C@@H]1C", [("C", "R"), ("C", "S")]),  # cis, meso
    ],
)
def test_smiles_stereocenters_get_cip_labels(mock_parser_host, smiles, expected):
    """Every specified stereocenter is labelled with RDKit's CIP R/S."""
    data = _import_with_rs_labels(mock_parser_host, "load_from_smiles", smiles)
    assert _symbol_labels(data) == expected


@pytest.mark.parametrize(
    "smiles",
    [
        "C[C@H](N)C(=O)O",
        "N[C@@H]([C@H](O)C)C(=O)O",
        "C[C@@H]1CCCC[C@@H]1C",
        "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",  # beta-D-glucose
    ],
)
def test_smiles_rs_labels_agree_with_wedges(mock_parser_host, smiles):
    """The wedges alone already read as the labels: both say the same thing."""
    from moleditpy.core.stereo_check import drawn_chirality

    data = _import_with_rs_labels(mock_parser_host, "load_from_smiles", smiles)
    labels = _rs_labels(data)
    assert labels
    assert drawn_chirality(data, use_rs_labels=False) == labels


@pytest.mark.parametrize("smiles", ["CC(O)CC", "CCO", "C[C@H](C)O", "C/C=C/C"])
def test_smiles_without_rs_center_sets_no_labels(mock_parser_host, smiles):
    """Unspecified centers, achiral atoms and E/Z bonds get no R/S label."""
    data = _import_with_rs_labels(mock_parser_host, "load_from_smiles", smiles)
    assert _rs_labels(data) == {}
    mock_parser_host.init_manager.scene.set_atom_rs_label.assert_not_called()


@pytest.mark.parametrize(
    "smiles",
    [
        "C[C@@H]1CC[C@H](O)CC1",  # cis/trans ring: CIP r/s, not R/S
        "O[C@@H]1[C@@H](O)[C@H](O)[C@@H](O)[C@H](O)[C@H]1O",  # myo-inositol
    ],
)
def test_smiles_pseudoasymmetric_centers_are_not_labelled(mock_parser_host, smiles):
    """Lowercase r/s centers get no R/S label; the label editor only takes R/S."""
    data = _import_with_rs_labels(mock_parser_host, "load_from_smiles", smiles)
    assert _rs_labels(data) == {}


def test_second_import_labels_only_new_atoms(mock_parser_host):
    """Labels land on the second molecule's own atoms, not the first's."""
    data = _import_with_rs_labels(mock_parser_host, "load_from_smiles", "CCO")
    first_ids = set(data.atoms)
    _import_with_rs_labels(mock_parser_host, "load_from_smiles", "F[C@H](Cl)Br")
    labelled = set(_rs_labels(data))
    assert labelled and not labelled & first_ids


def test_rs_labels_set_before_undo_snapshot(mock_parser_host):
    """The undo snapshot must already contain the labels."""
    seen = []
    mock_parser_host.edit_actions_manager.push_undo_state.side_effect = lambda: (
        seen.append(dict(_rs_labels(mock_parser_host.state_manager.data)))
    )
    _import_with_rs_labels(mock_parser_host, "load_from_smiles", "F[C@H](Cl)Br")
    assert [list(s.values()) for s in seen] == [["R"]]


@pytest.mark.parametrize(
    "inchi,expected",
    [
        ("InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1", ["S"]),
        ("InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m1/s1", ["R"]),
        ("InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)", []),
    ],
)
def test_inchi_stereo_layer_becomes_rs_labels(mock_parser_host, inchi, expected):
    """InChI /t /m stereo layers carry over as R/S labels; none without them."""
    data = _import_with_rs_labels(mock_parser_host, "load_from_inchi", inchi)
    assert list(_rs_labels(data).values()) == expected


def test_rs_labelling_failure_still_loads(mock_parser_host, caplog):
    """A CIP labeller failure is logged and the molecule still loads."""
    with patch(
        "moleditpy.ui.string_importers.rdCIPLabeler.AssignCIPLabels",
        side_effect=RuntimeError("cip"),
    ):
        data = _import_with_rs_labels(
            mock_parser_host, "load_from_smiles", "F[C@H](Cl)Br"
        )
    assert len(data.atoms) == 4
    assert _rs_labels(data) == {}
    assert _last_status(mock_parser_host) == "Successfully loaded from SMILES."
    assert "CIP labelling of the imported molecule failed" in caplog.text


@pytest.mark.parametrize(
    "smiles,changes",
    [
        ("CO~[Fe]", "drawn as single bond: O2-Fe3"),
        ("[Re]$[Re]", "drawn as single bond: Re1-Re2"),
        (
            "[NH3]->[Pt](Cl)(Cl)<-[NH3]",
            "hydrogen count changed at N1 (3 to 2), N5 (3 to 2)",
        ),
        ("[H][Rh]Cl", "hydrogen count changed at Rh1 (1 to 0)"),
    ],
)
def test_smiles_import_names_what_the_drawing_cannot_keep(
    mock_parser_host, smiles, changes
):
    """The atoms concerned are in the final message; every bond is drawable."""
    data = _load_and_get_data(mock_parser_host, "load_from_smiles", smiles)
    assert (
        _last_status(mock_parser_host) == f"Loaded from SMILES with changes: {changes}"
    )
    assert {bond["order"] for bond in data.bonds.values()} <= {1, 2, 3}


@pytest.mark.parametrize(
    "smiles",
    [
        "C1=CC=N(->[Cu+2])C=C1",
        "CN(C)(C)->[Zn+2]",
        "[C-]#[O+]->[Fe]",
        "[NH3+][B-](F)(F)F",
        "c1ccc2[nH]ccc2c1",
        "C[CH2]",
        "C[Mg]Br",
        "[H][H]",
    ],
)
def test_smiles_import_of_what_can_be_drawn_reports_no_change(mock_parser_host, smiles):
    _load_and_get_data(mock_parser_host, "load_from_smiles", smiles)
    assert _last_status(mock_parser_host) == "Successfully loaded from SMILES."

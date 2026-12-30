"""R/S atom labels: core priority over wedges, wedge alignment, scene tool."""

from unittest.mock import MagicMock, patch

import pytest
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QPainter, QTransform
from PySide6.QtWidgets import QStyleOptionGraphicsItem
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdDepictor

from moleditpy.core import molecular_data as md
from moleditpy.core import stereo_check as sc
from moleditpy.core.molecular_data import (
    MolecularData,
    apply_rs_labels,
    rs_entry,
)
from moleditpy.core.stereo_check import (
    align_wedges_to_label,
    drawn_chirality,
    wedge_for_label,
)
from moleditpy.ui.atom_item import AtomItem
from moleditpy.ui.molecular_scene_handler import next_rs_label
from moleditpy.ui.molecule_scene import MoleculeScene

# C0 with F1 (right), Cl2 (lower left), Br3 (upper left), O4 (down): one
# stereocenter, drawn in scene pixels (y down).
_CENTER_ATOMS = [
    ("C", (0, 0)),
    ("F", (50, 0)),
    ("Cl", (-25, 43)),
    ("Br", (-25, -43)),
    ("O", (0, 60)),
]


def _center_data():
    """MolecularData of the single-stereocenter test molecule, plain bonds only."""
    data = MolecularData()
    ids = [data.add_atom(sym, pos) for sym, pos in _CENTER_ATOMS]
    for other in ids[1:]:
        data.add_bond(ids[0], other)
    return data


def _cip_of_mol_block(block, idx=0):
    """CIP label of atom *idx* after reading *block* back as a MOL file."""
    mol = Chem.MolFromMolBlock(block)
    rdCIPLabeler.AssignCIPLabels(mol)
    atom = mol.GetAtomWithIdx(idx)
    return atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None


# ---------------------------------------------------------------------------
# core: labels override wedges
# ---------------------------------------------------------------------------


def test_rs_entry_only_for_valid_labels():
    """rs_entry yields the field only for R or S."""
    assert rs_entry({"rs": "R"}) == {"rs": "R"}
    assert rs_entry({"rs": "S"}) == {"rs": "S"}
    assert rs_entry({"rs": "x"}) == {}
    assert rs_entry({}) == {}


@pytest.mark.parametrize("label", ["R", "S"])
def test_label_alone_sets_configuration(label):
    """A label on a center drawn with plain bonds sets its configuration."""
    data = _center_data()
    assert drawn_chirality(data) == {}
    data.atoms[0]["rs"] = label
    assert drawn_chirality(data) == {0: label}
    assert drawn_chirality(data, use_rs_labels=False) == {}
    # Written as wedges, so a MOL block (export, 3D conversion) carries it.
    assert _cip_of_mol_block(data.to_mol_block()) == label


def test_label_overrides_a_contradicting_wedge():
    """A label wins over a wedge that reads the other way."""
    data = _center_data()
    data.bonds[(0, 1)]["stereo"] = 1
    drawn = drawn_chirality(data)[0]
    wanted = "R" if drawn == "S" else "S"
    data.atoms[0]["rs"] = wanted
    assert drawn_chirality(data) == {0: wanted}
    assert drawn_chirality(data, use_rs_labels=False) == {0: drawn}
    assert _cip_of_mol_block(data.to_mol_block()) == wanted
    mol = data.to_rdkit_mol(use_2d_stereo=False, use_rs_labels=False)
    assert mol is not None


def test_label_that_agrees_with_the_wedge_changes_nothing():
    """A label matching the drawn wedge triggers no re-wedging."""
    data = _center_data()
    data.bonds[(0, 1)]["stereo"] = 1
    drawn = drawn_chirality(data)[0]
    data.atoms[0]["rs"] = drawn
    with patch.object(md, "_rdkit_rewedge") as rewedge:
        assert drawn_chirality(data) == {0: drawn}
    rewedge.assert_not_called()


def test_label_on_a_non_stereocenter_is_ignored():
    """A label on an atom that is not a stereocenter has no effect."""
    data = _center_data()
    data.atoms[1]["rs"] = "R"  # fluorine
    assert drawn_chirality(data) == {}


def test_apply_rs_labels_skips_empty_and_conformerless():
    """No labels, or no 2D conformer, leaves the molecule untouched."""
    mol = Chem.MolFromSmiles("FC(Cl)(Br)O")
    apply_rs_labels(mol, {})
    apply_rs_labels(mol, {1: "R"})  # no conformer: nothing to wedge against
    assert all(b.GetBondDir() == Chem.BondDir.NONE for b in mol.GetBonds())


def test_tag_for_label_none_without_cip_code():
    """Without a CIP code the center gets no tag for a label."""
    mol = _center_data().to_rdkit_mol(use_rs_labels=False)
    tags = md._rdkit_tags(mol)
    with (
        patch.object(md.Chem, "AssignStereochemistry"),
        patch.object(md.rdCIPLabeler, "AssignCIPLabels"),
    ):
        assert md._tag_for_label(mol, 0, "R", tags) is None


def test_labels_that_fit_the_wedges_are_read_in_one_go(monkeypatch):
    """One CIP run per label made drawings with many labels slow."""
    mol = Chem.MolFromSmiles("C[C@H](N)C(=O)N[C@@H](C)C(=O)O")
    rdDepictor.Compute2DCoords(mol)
    Chem.WedgeMolBonds(mol, mol.GetConformer())
    rdCIPLabeler.AssignCIPLabels(mol)
    wanted = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in mol.GetAtoms()
        if a.HasProp("_CIPCode")
    }
    assert len(wanted) == 2
    asked = []
    monkeypatch.setattr(
        md,
        "_tag_for_label",
        lambda _mol, center, _label, tags: asked.append(center) or tags[center],
    )
    apply_rs_labels(mol, wanted)
    assert asked == []
    first = min(wanted)
    apply_rs_labels(mol, {**wanted, first: "R" if wanted[first] == "S" else "S"})
    assert asked == [first]


def test_apply_rs_labels_falls_back_to_picking_wedges():
    """If RDKit's re-wedge fails, a free bond is wedged instead."""
    data = _center_data()
    data.atoms[0]["rs"] = "R"
    with patch.object(md, "_rdkit_rewedge"):  # first strategy does nothing
        assert drawn_chirality(data) == {0: "R"}


def test_apply_rs_labels_warns_when_no_drawing_holds(caplog):
    """A warning is logged when no wedge drawing gives the label."""
    data = _center_data()
    data.atoms[0]["rs"] = "R"
    with (
        patch.object(md, "_rdkit_rewedge"),
        patch.object(md, "_clear_and_pick_wedges"),
        caplog.at_level("WARNING"),
    ):
        data.to_rdkit_mol()
    assert "Could not draw R/S labels" in caplog.text


def test_apply_rs_labels_logs_rdkit_errors(caplog):
    """RDKit errors while applying labels are logged, not raised."""
    data = _center_data()
    data.atoms[0]["rs"] = "R"
    with (
        patch.object(md, "_rdkit_tags", side_effect=RuntimeError("boom")),
        caplog.at_level("WARNING"),
    ):
        data.to_rdkit_mol()
    assert "Applying R/S labels failed" in caplog.text


# ---------------------------------------------------------------------------
# core: aligning existing wedges with a label
# ---------------------------------------------------------------------------


def test_align_without_wedges_keeps_plain_bonds():
    """A center drawn without wedges keeps its plain bonds."""
    assert align_wedges_to_label(_center_data(), 0, "R") == {}


def test_align_rejects_unknown_label():
    """Only R and S are accepted for alignment."""
    data = _center_data()
    data.bonds[(0, 1)]["stereo"] = 1
    assert align_wedges_to_label(data, 0, "X") == {}


def test_align_when_drawing_already_agrees():
    """Wedges that already read as the label are left alone."""
    data = _center_data()
    data.bonds[(0, 1)]["stereo"] = 1
    assert align_wedges_to_label(data, 0, drawn_chirality(data)[0]) == {}


def test_align_swaps_wedges_to_hashes():
    """Wedges reading the other way are swapped to hashes; data stays unchanged."""
    data = _center_data()
    data.bonds[(0, 1)]["stereo"] = 1
    data.bonds[(0, 2)]["stereo"] = 1
    drawn = drawn_chirality(data)[0]
    wanted = "R" if drawn == "S" else "S"
    before = {k: dict(v) for k, v in data.bonds.items()}
    changes = align_wedges_to_label(data, 0, wanted)
    assert changes == {(0, 1): 2, (0, 2): 2}
    assert data.bonds == before  # data left unchanged
    for key, stereo in changes.items():
        data.bonds[key]["stereo"] = stereo
    assert drawn_chirality(data, use_rs_labels=False) == {0: wanted}


def test_align_redraws_one_bond_when_swapping_does_not_help():
    """When swapping fails, one bond is redrawn and the others made plain."""
    data = _center_data()
    data.bonds[(0, 1)]["stereo"] = 1
    data.bonds[(0, 2)]["stereo"] = 2
    found = sc.WedgeForLabel((0, 1), 2, ((0, 2),))
    with (
        patch.object(sc, "drawn_chirality", return_value={}),
        patch.object(sc, "wedge_for_label", return_value=found) as search,
    ):
        changes = align_wedges_to_label(data, 0, "R")
    assert changes == {(0, 2): 0, (0, 1): 2}
    search.assert_called_once_with(data, (0, 1), "R", centers=[0])
    assert data.bonds[(0, 1)]["stereo"] == 1  # data restored after the swap


def test_align_gives_up_when_nothing_reads_as_label():
    """No change is proposed when no drawing gives the label."""
    data = _center_data()
    data.bonds[(0, 1)]["stereo"] = 1
    with (
        patch.object(sc, "drawn_chirality", return_value={}),
        patch.object(sc, "wedge_for_label", return_value=None),
    ):
        assert align_wedges_to_label(data, 0, "R") == {}


def test_wedge_for_label_guards():
    """Unknown bonds, labels and ends give no wedge."""
    data = _center_data()
    assert wedge_for_label(data, (9, 9), "R") is None
    assert wedge_for_label(data, (0, 1), "X") is None
    # An end that is not part of the bond is skipped.
    assert wedge_for_label(data, (0, 1), "R", centers=[7]) is None


def test_wedge_for_label_clears_conflicting_hashes():
    """Hashes that fight the requested label are listed for clearing."""
    data = _center_data()
    data.bonds[(0, 2)]["stereo"] = 2
    data.bonds[(0, 3)]["stereo"] = 2
    drawn = drawn_chirality(data, use_rs_labels=False)[0]
    wanted = "R" if drawn == "S" else "S"
    found = wedge_for_label(data, (0, 1), wanted)
    assert found is not None and found.key == (0, 1)
    assert found.cleared  # the hashes that fought the label


def test_wedge_for_label_logs_and_restores_on_error(caplog):
    """An error mid-search is logged and the bonds are restored."""
    data = _center_data()
    before = list(data.bonds.items())
    with (
        patch.object(sc, "drawn_chirality", side_effect=ValueError("bad")),
        caplog.at_level("WARNING"),
    ):
        assert wedge_for_label(data, (0, 1), "R") is None
    assert list(data.bonds.items()) == before
    assert "R/S wedge search failed" in caplog.text


# ---------------------------------------------------------------------------
# scene: the R/S tool
# ---------------------------------------------------------------------------


_LIVE_SCENES = []


@pytest.fixture(autouse=True)
def _release_scenes():
    """Keep each test's scenes alive until Qt has processed their events.

    A scene freed while its index still holds pending geometry changes makes
    Qt call boundingRect() on already-deleted items, which aborts PyQt.
    """
    yield
    from PySide6.QtWidgets import QApplication

    for scene in _LIVE_SCENES:
        scene.clear()
    QApplication.processEvents()
    _LIVE_SCENES.clear()


def _scene(host):
    """Real MoleculeScene on *host* with a mocked view, kept alive until teardown."""
    scene = MoleculeScene(host.data, host)
    _LIVE_SCENES.append(scene)
    view = MagicMock()
    view.transform.return_value = QTransform()
    view.mapToScene.return_value = QPointF(0, 0)
    view.mapFromGlobal.return_value = QPointF(0, 0)
    scene.views = MagicMock(return_value=[view])
    return scene


def _center_scene(host):
    """Scene holding the single-stereocenter test molecule; returns (scene, atom items)."""
    scene = _scene(host)
    items = [
        scene.atom_items[scene.create_atom(sym, QPointF(*pos))]
        for sym, pos in _CENTER_ATOMS
    ]
    for other in items[1:]:
        scene.create_bond(items[0], other, bond_order=1, bond_stereo=0)
    return scene, items


def _event(pos, button=Qt.MouseButton.LeftButton):
    """Mock mouse event at *pos* with *button*."""
    event = MagicMock()
    event.scenePos.return_value = pos
    event.button.return_value = button
    event.modifiers.return_value = Qt.KeyboardModifier.NoModifier
    return event


def test_next_rs_label_cycle():
    """The click cycle is none -> R -> S -> none."""
    assert next_rs_label(None) == "R"
    assert next_rs_label("R") == "S"
    assert next_rs_label("S") is None


def test_apply_rs_label_sets_and_clears(mock_parser_host):
    """Labels are set, changed and cleared on data and item together."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    assert scene.apply_rs_label(center, "R") is True
    assert scene.data.atoms[center.atom_id]["rs"] == "R"
    assert center.rs_label == "R"
    assert scene.apply_rs_label(center, "R") is False  # unchanged
    assert scene.apply_rs_label(center, "S") is True
    assert scene.data.atoms[center.atom_id]["rs"] == "S"
    assert scene.apply_rs_label(center, None) is True
    assert "rs" not in scene.data.atoms[center.atom_id]
    assert center.rs_label is None


def test_apply_rs_label_refuses_non_stereocenter(mock_parser_host):
    """A non-stereocenter gets no label and a status-bar note."""
    scene, items = _center_scene(mock_parser_host)
    fluorine = items[1]
    assert scene.apply_rs_label(fluorine, "R") is False
    assert "rs" not in scene.data.atoms[fluorine.atom_id]
    mock_parser_host.statusBar().showMessage.assert_called()


def test_apply_rs_label_refusal_keeps_previous_label(mock_parser_host):
    """A refused change keeps the label the atom already had."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    scene.apply_rs_label(center, "R")
    with patch("moleditpy.ui.molecular_scene_handler.drawn_chirality", return_value={}):
        assert scene.apply_rs_label(center, "S") is False
    assert scene.data.atoms[center.atom_id]["rs"] == "R"


def test_apply_rs_label_ignores_unknown_atoms(mock_parser_host):
    """Atoms missing from the data model are ignored."""
    scene = _scene(mock_parser_host)
    stray = MagicMock(atom_id=999)
    assert scene.apply_rs_label(stray, "R") is False
    assert scene.apply_rs_label(None, "R") is False
    scene.set_atom_rs_label(stray, "R")  # no record: nothing to do


def test_apply_rs_label_redraws_existing_wedges(mock_parser_host):
    """Existing wedges that disagree are redrawn on the canvas."""
    scene, items = _center_scene(mock_parser_host)
    center, fluorine = items[0], items[1]
    key = (center.atom_id, fluorine.atom_id)
    scene.data.bonds[key]["stereo"] = 1
    scene.find_bond_between(center, fluorine).set_stereo(1)
    drawn = drawn_chirality(scene.data)[center.atom_id]
    wanted = "R" if drawn == "S" else "S"

    assert scene.apply_rs_label(center, wanted)

    assert scene.data.bonds[key]["stereo"] == 2
    assert scene.find_bond_between(center, fluorine).stereo == 2
    assert drawn_chirality(scene.data, use_rs_labels=False) == {center.atom_id: wanted}


def test_set_bond_stereo_by_key_rekeys_plain_bonds(mock_parser_host):
    """A bond made plain is re-keyed in sorted order, item included."""
    scene = _scene(mock_parser_host)
    a = scene.atom_items[scene.create_atom("C", QPointF(0, 0))]
    b = scene.atom_items[scene.create_atom("C", QPointF(50, 0))]
    scene.create_bond(b, a, bond_order=1, bond_stereo=1)  # key (b, a), b > a
    bond = scene.find_bond_between(a, b)
    key = (b.atom_id, a.atom_id)
    assert key in scene.data.bonds

    scene._set_bond_stereo_by_key(key, 0)

    sorted_key = (a.atom_id, b.atom_id)
    assert sorted_key in scene.data.bonds and key not in scene.data.bonds
    assert scene.bond_items[sorted_key] is bond
    assert bond.atom1 is a and bond.stereo == 0


def test_set_bond_stereo_by_key_without_item_or_data(mock_parser_host):
    """Missing bonds and bonds without a scene item are handled."""
    scene = _scene(mock_parser_host)
    scene._set_bond_stereo_by_key((1, 2), 1)  # no such bond
    scene.data.bonds[(5, 3)] = {"order": 1, "stereo": 1}
    scene._set_bond_stereo_by_key((5, 3), 0)
    assert scene.data.bonds[(3, 5)]["stereo"] == 0


@patch("PySide6.QtWidgets.QGraphicsScene.mousePressEvent")
@patch("PySide6.QtWidgets.QGraphicsScene.mouseReleaseEvent")
@patch("moleditpy.ui.molecule_scene.QApplication.startDragDistance", return_value=1000)
def test_click_cycles_label(mock_drag, mock_release, mock_press, mock_parser_host):
    """Clicks in R/S mode cycle the label, one undo step each."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    scene.mode = "rs_label"
    push = mock_parser_host.edit_actions_manager.push_undo_state
    push.reset_mock()
    seen = []
    with (
        patch.object(MoleculeScene, "itemAt", return_value=center),
        patch.object(MoleculeScene, "find_atom_near", return_value=center),
    ):
        for _ in range(3):
            event = _event(QPointF(0, 0))
            scene.mousePressEvent(event)
            scene.mouseReleaseEvent(event)
            seen.append(center.rs_label)
    assert seen == ["R", "S", None]
    assert push.call_count == 3


@patch("PySide6.QtWidgets.QGraphicsScene.mousePressEvent")
@patch("PySide6.QtWidgets.QGraphicsScene.mouseReleaseEvent")
@patch("moleditpy.ui.molecule_scene.QApplication.startDragDistance", return_value=1000)
def test_click_on_non_stereocenter_pushes_no_undo(
    mock_drag, mock_release, mock_press, mock_parser_host
):
    """Clicking a non-stereocenter changes nothing and adds no undo step."""
    scene, items = _center_scene(mock_parser_host)
    scene.mode = "rs_label"
    push = mock_parser_host.edit_actions_manager.push_undo_state
    push.reset_mock()
    with (
        patch.object(MoleculeScene, "itemAt", return_value=items[1]),
        patch.object(MoleculeScene, "find_atom_near", return_value=items[1]),
    ):
        event = _event(QPointF(50, 0))
        scene.mousePressEvent(event)
        scene.mouseReleaseEvent(event)
    assert items[1].rs_label is None
    push.assert_not_called()


def test_double_click_advances_label(mock_parser_host):
    """A double-click advances the cycle once more."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    scene.mode = "rs_label"
    with patch.object(MoleculeScene, "itemAt", return_value=center):
        scene.mouseDoubleClickEvent(_event(QPointF(0, 0)))
        assert center.rs_label == "R"
        with patch.object(scene, "apply_rs_label", return_value=False):
            scene.mouseDoubleClickEvent(_event(QPointF(0, 0)))
    assert center.rs_label == "R"


@patch("moleditpy.ui.molecule_scene.QApplication.startDragDistance", return_value=1000)
def test_right_click_clears_label_without_deleting(mock_drag, mock_parser_host):
    """Right-click in R/S mode clears the label and never deletes the atom."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    scene.apply_rs_label(center, "S")
    scene.mode = "rs_label"
    with patch.object(MoleculeScene, "itemAt", return_value=center):
        scene.mousePressEvent(_event(QPointF(0, 0), Qt.MouseButton.RightButton))
    assert center.rs_label is None
    assert center.atom_id in scene.data.atoms
    # Right-click on an unlabelled atom in R/S mode does not delete it either.
    with patch.object(MoleculeScene, "itemAt", return_value=items[1]):
        scene.mousePressEvent(_event(QPointF(50, 0), Qt.MouseButton.RightButton))
    assert items[1].atom_id in scene.data.atoms


def _key_event(key, modifiers=Qt.KeyboardModifier.NoModifier):
    """Mock key event for *key* with *modifiers*."""
    event = MagicMock()
    event.key.return_value = key
    event.modifiers.return_value = modifiers
    return event


def test_r_key_cycles_hovered_atom(mock_parser_host):
    """R on a hovered atom cycles its label without changing its element."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    with (
        patch.object(MoleculeScene, "find_atom_near", return_value=center),
        patch.object(MoleculeScene, "itemAt", return_value=center),
    ):
        scene.keyPressEvent(_key_event(Qt.Key.Key_R))
        assert center.rs_label == "R"
        scene.keyPressEvent(_key_event(Qt.Key.Key_R))
        assert center.rs_label == "S"
        # Non-stereocenter: event consumed, nothing changes.
        with patch.object(scene, "apply_rs_label", return_value=False):
            event = _key_event(Qt.Key.Key_R)
            scene.keyPressEvent(event)
            event.accept.assert_called_once()
    assert center.symbol == "C"


# ---------------------------------------------------------------------------
# AtomItem drawing
# ---------------------------------------------------------------------------


def test_atom_item_label_geometry_and_paint(mock_parser_host):
    """The label widens the bounding rect and paints outline and text."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    assert center._rs_label_rect() is None
    plain_rect = center.boundingRect()
    scene.apply_rs_label(center, "R")
    rect = center._rs_label_rect()
    assert rect is not None
    assert center.boundingRect().contains(rect)
    assert center.boundingRect() != plain_rect

    painter = MagicMock(spec=QPainter)
    center.paint(painter, QStyleOptionGraphicsItem(), None)
    assert painter.drawPath.call_count >= 2  # outline + text

    # Outline color falls back to white when the background is unreadable.
    fake_scene = MagicMock()
    fake_scene.get_setting.side_effect = lambda key, default=None: default
    fake_scene.backgroundBrush.side_effect = RuntimeError("gone")
    lone = AtomItem(99, "C", QPointF(0, 0))  # never added to a scene
    lone.rs_label = "R"
    with patch.object(lone, "scene", return_value=fake_scene):
        lone._paint_rs_label(MagicMock(spec=QPainter))


def test_atom_item_label_without_bonds_sits_upper_right(mock_parser_host):
    """An atom without bonds puts its label upper right."""
    scene = _scene(mock_parser_host)
    lone = scene.atom_items[scene.create_atom("C", QPointF(0, 0))]
    lone.rs_label = "S"
    rect = lone._rs_label_rect()
    assert rect.center().x() > 0 and rect.center().y() < 0


def test_atom_item_label_skips_bad_partners(mock_parser_host):
    """Broken or missing bond partners do not break label placement."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    center.rs_label = "R"
    broken = MagicMock()
    broken.atom1 = center
    broken.atom2.pos.side_effect = RuntimeError("deleted")
    missing = MagicMock(atom1=center, atom2=None)
    stacked = MagicMock(atom1=center)
    stacked.atom2.pos.return_value = center.pos()
    center.bonds = [broken, missing, stacked]
    assert center._rs_label_rect() is not None


# ---------------------------------------------------------------------------
# persistence and compatibility with files from earlier versions
# ---------------------------------------------------------------------------


def _state_manager(host):
    """StateManager sharing *host*'s data model."""
    from moleditpy.ui.app_state import StateManager

    sm = StateManager(host)
    sm.data = host.state_manager.data
    return sm


def test_project_roundtrip_keeps_labels(mock_parser_host):
    """Labels survive a project save and load; unlabelled atoms gain no field."""
    sm = _state_manager(mock_parser_host)
    labelled = sm.data.add_atom("C", QPointF(0, 0))
    plain = sm.data.add_atom("O", QPointF(50, 0))
    sm.data.atoms[labelled]["rs"] = "S"

    json_data = sm.create_json_data()
    atoms = {a["id"]: a for a in json_data["2d_structure"]["atoms"]}
    assert atoms[labelled]["rs"] == "S"
    assert "rs" not in atoms[plain]  # unlabelled atoms written as before

    # Load through the real scene restore (the fixture's stub predates labels).
    scene = MoleculeScene(sm.data, mock_parser_host)
    _LIVE_SCENES.append(scene)
    mock_parser_host.scene.restore_atoms_and_bonds_from_json.side_effect = (
        scene.restore_atoms_and_bonds_from_json
    )
    sm.data.atoms.clear()
    sm.data.bonds.clear()
    sm.load_from_json_data(json_data)
    assert sm.data.atoms[labelled]["rs"] == "S"
    assert "rs" not in sm.data.atoms[plain]
    assert scene.atom_items[labelled].rs_label == "S"


def test_project_from_an_earlier_version_loads(mock_parser_host):
    """A project written by 4.12 (no labels) loads unchanged."""
    sm = _state_manager(mock_parser_host)
    legacy = {
        "format": "PME Project",
        "version": "1.0",
        "application_version": "4.12.1",
        "2d_structure": {
            "atoms": [
                {"id": 0, "symbol": "C", "x": 0.0, "y": 0.0, "charge": 0, "radical": 0}
            ],
            "bonds": [],
            "next_atom_id": 1,
        },
    }
    sm.load_from_json_data(legacy)
    assert sm.data.atoms[0]["symbol"] == "C"
    assert "rs" not in sm.data.atoms[0]


def test_undo_state_keeps_labels(mock_parser_host):
    """Undo snapshots carry the labels."""
    sm = _state_manager(mock_parser_host)
    aid = sm.data.add_atom("C", QPointF(0, 0))
    sm.data.atoms[aid]["rs"] = "R"
    state = sm.get_current_state()
    assert state["atoms"][aid]["rs"] == "R"


def test_scene_restore_sets_item_labels(mock_parser_host):
    """Restoring an undo state puts labels on data and items."""
    scene = _scene(mock_parser_host)
    scene.restore_atoms_and_bonds(
        {
            0: {"symbol": "C", "pos": (0.0, 0.0), "rs": "R"},
            1: {"symbol": "O", "pos": (50.0, 0.0)},
        },
        {},
    )
    assert scene.atom_items[0].rs_label == "R"
    assert scene.data.atoms[0]["rs"] == "R"
    assert scene.atom_items[1].rs_label is None
    assert "rs" not in scene.data.atoms[1]


def test_scene_restore_from_json_sets_item_labels(mock_parser_host):
    """Loading a project restores labels and drops invalid ones."""
    scene = _scene(mock_parser_host)
    scene.restore_atoms_and_bonds_from_json(
        [
            {"id": 0, "symbol": "C", "x": 0.0, "y": 0.0, "rs": "S"},
            {"id": 1, "symbol": "O", "x": 50.0, "y": 0.0, "rs": "bogus"},
        ],
        [],
    )
    assert scene.atom_items[0].rs_label == "S"
    assert scene.atom_items[1].rs_label is None
    assert "rs" not in scene.data.atoms[1]


def test_label_only_change_is_its_own_undo_step(monkeypatch):
    """Changing only a label is not deduplicated away from undo."""
    from moleditpy.ui.edit_actions_logic import EditActionsManager

    host = MagicMock()
    host.is_restoring_state = False
    host.view_3d_manager.current_mol = None
    host.state_manager.data.bonds = {}
    host.state_manager.data.next_atom_id = 1
    host.edit_3d_manager.constraints_3d = []
    atom = {"symbol": "C", "pos": (0.0, 0.0), "charge": 0, "radical": 0}
    host.state_manager.data.atoms = {0: atom}
    mgr = EditActionsManager(host)
    monkeypatch.setattr(mgr, "update_implicit_hydrogens", lambda: None)
    monkeypatch.setattr(mgr, "update_undo_redo_actions", lambda: None)
    host.state_manager.get_current_state.side_effect = lambda: {
        "atoms": {0: dict(atom)},
        "bonds": {},
        "_next_atom_id": 1,
        "constraints_3d": [],
    }

    mgr.push_undo_state()
    atom["rs"] = "R"
    mgr.push_undo_state()
    assert len(mgr.undo_stack) == 2


def test_copy_writes_label_from_data_model(mock_parser_host):
    """Copy writes each atom's label from the data model."""
    from moleditpy.ui.edit_actions_logic import EditActionsManager

    scene, items = _center_scene(mock_parser_host)
    scene.apply_rs_label(items[0], "R")
    mock_parser_host.state_manager.data = scene.data
    mock_parser_host.init_manager.scene.selectedItems.return_value = items
    mgr = EditActionsManager(mock_parser_host)
    clipboard = MagicMock()
    with patch(
        "moleditpy.ui.edit_actions_logic.QApplication.clipboard",
        return_value=clipboard,
    ):
        mgr.copy_selection()
    mime = clipboard.setMimeData.call_args.args[0]
    import json

    payload = json.loads(bytes(mime.data(mime.formats()[0])).decode("utf-8"))
    assert [a.get("rs") for a in payload["atoms"]] == ["R"] + [None] * len(items[1:])


# ---------------------------------------------------------------------------
# real 2D -> 3D conversion follows the labels
# ---------------------------------------------------------------------------

_TETRODOTOXIN = (
    "C([C@@]1([C@H]2[C@@H]3[C@H](N=C(N[C@@]34[C@@H]([C@@H]1O[C@]"
    "([C@H]4O)(O2)O)O)N)O)O)O"
)


def _draw(smiles):
    """Lay out *smiles* in 2D with wedges, as a user would draw it."""
    from rdkit.Chem import rdDepictor

    from moleditpy.utils.constants import ANGSTROM_PER_PIXEL

    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    Chem.WedgeMolBonds(mol, mol.GetConformer())
    data = MolecularData()
    ids = []
    for atom in mol.GetAtoms():
        p = mol.GetConformer().GetAtomPosition(atom.GetIdx())
        ids.append(
            data.add_atom(
                atom.GetSymbol(), (p.x / ANGSTROM_PER_PIXEL, -p.y / ANGSTROM_PER_PIXEL)
            )
        )
    wedge = {Chem.BondDir.BEGINWEDGE: 1, Chem.BondDir.BEGINDASH: 2}
    for bond in mol.GetBonds():
        data.add_bond(
            ids[bond.GetBeginAtomIdx()],
            ids[bond.GetEndAtomIdx()],
            int(bond.GetBondTypeAsDouble()),
            wedge.get(bond.GetBondDir(), 0),
        )
    return data


def _convert(data):
    """Run the real 2D->3D pipeline and restore editor atom IDs, as the app does."""
    from types import SimpleNamespace

    from moleditpy.ui.calculation_worker import CalculationWorker
    from moleditpy.ui.compute_logic import ComputeManager

    compute = ComputeManager.__new__(ComputeManager)
    compute.host = SimpleNamespace(state_manager=SimpleNamespace(data=data))
    block = ComputeManager._setup_mol_block_for_worker(
        compute, data.to_rdkit_mol(use_2d_stereo=False)
    )
    worker = CalculationWorker()
    results = []
    worker.finished.connect(results.append)
    worker.error.connect(lambda e: results.append(("error", e)))
    worker.run_calculation(
        block,
        {
            "conversion_mode": "rdkit",
            "worker_id": 1,
            "optimization_method": "MMFF_RDKIT",
        },
    )
    _, mol = results[-1]
    assert isinstance(mol, Chem.Mol), results[-1]
    for idx, atom_id in enumerate(data.atoms):
        mol.GetAtomWithIdx(idx).SetIntProp("_original_atom_id", atom_id)
    return mol


@pytest.mark.parametrize("label", ["R", "S"])
def test_conversion_follows_a_label_on_plain_bonds(app, label):
    """3D conversion gives the labelled configuration on plain bonds."""
    data = _center_data()
    data.atoms[0]["rs"] = label
    assert sc.actual_chirality(_convert(data)) == {0: label}


def test_conversion_follows_labels_over_every_drawn_wedge(app):
    """Labels flipping all nine tetrodotoxin centers win in 3D."""
    data = _draw(_TETRODOTOXIN)
    drawn = drawn_chirality(data)
    assert len(drawn) == 9
    flipped = {aid: "R" if lab == "S" else "S" for aid, lab in drawn.items()}
    for aid, lab in flipped.items():
        data.atoms[aid]["rs"] = lab

    mol = _convert(data)

    assert sc.actual_chirality(mol) == flipped
    assert sc.find_chirality_mismatches(data, mol) == []


def test_conversion_follows_label_alongside_an_ez_label(app):
    """An R/S label and an E/Z label on one molecule both hold in 3D."""
    data = _draw("C/C=C/[C@H](F)Cl")
    center = next(aid for aid in drawn_chirality(data))
    wanted = "R" if drawn_chirality(data)[center] == "S" else "S"
    data.atoms[center]["rs"] = wanted
    double = next(k for k, b in data.bonds.items() if b["order"] == 2)
    data.bonds[double]["stereo"] = 3  # Z label, against the drawn E

    mol = _convert(data)

    assert sc.actual_chirality(mol) == {center: wanted}
    assert sc.find_ez_mismatches(data, mol) == []


def test_moving_atoms_relayouts_labels(mock_parser_host):
    """Moving an atom or its neighbor re-places the label."""
    scene, items = _center_scene(mock_parser_host)
    center, fluorine = items[0], items[1]
    scene.apply_rs_label(center, "R")
    # A neighbor moving shifts the label of the labelled center.
    with patch.object(center, "prepareGeometryChange") as prepare:
        fluorine.setPos(QPointF(60, 10))
    prepare.assert_called()
    # The labelled atom moving shifts its own label.
    with patch.object(center, "prepareGeometryChange") as prepare:
        center.setPos(QPointF(5, 5))
    prepare.assert_called()


def test_relayout_skips_missing_partners(mock_parser_host):
    """Re-placing labels skips bonds without a partner."""
    scene, items = _center_scene(mock_parser_host)
    center = items[0]
    center.bonds = [MagicMock(atom1=center, atom2=None)] + center.bonds
    center._relayout_rs_labels()  # no label, no crash on the empty partner

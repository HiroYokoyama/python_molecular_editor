"""Dative bonds on the real 2D scene: drawing, editing, saving and importing."""

import json
from unittest.mock import patch

import pytest
from PySide6.QtCore import QPointF, Qt, QTimer
from PySide6.QtGui import QCursor
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

CISPLATIN = "N->[Pt](Cl)(Cl)<-N"


def _import(window, smiles):
    with patch.object(QTimer, "singleShot"):
        window.string_importer_manager.load_from_smiles(smiles)


def _atom(scene, symbol, x, y):
    return scene.atom_items[scene.create_atom(symbol, QPointF(x, y))]


def _arrows(window):
    """(donor, acceptor) symbols of the arrows, the same in data and on scene."""
    data = window.state_manager.data
    recorded = [key for key, bond in data.bonds.items() if bond.get("dative")]
    items = window.init_manager.scene.bond_items
    drawn = [k for k, i in items.items() if i.dative]
    assert sorted(recorded) == sorted(drawn)
    for key in drawn:
        assert (items[key].atom1.atom_id, items[key].atom2.atom_id) == key
    return [tuple(data.atoms[i]["symbol"] for i in key) for key in recorded]


def _formula(window):
    return CalcMolFormula(window.state_manager.data.to_rdkit_mol())


def _view(window):
    window.resize(1200, 800)
    window.show()
    QTest.qWaitForWindowExposed(window)
    return window.init_manager.view_2d


def _drag(view, start, end):
    port = view.viewport()
    a, b = view.mapFromScene(start), view.mapFromScene(end)
    QTest.mousePress(port, Qt.MouseButton.LeftButton, pos=a)
    QTest.mouseMove(port, (a + b) / 2)
    QTest.mouseMove(port, b)
    QTest.mouseRelease(port, Qt.MouseButton.LeftButton, pos=b)


def _click(view, at):
    QTest.mouseClick(
        view.viewport(), Qt.MouseButton.LeftButton, pos=view.mapFromScene(at)
    )


def _press_key(window, key, at):
    """Press *key* with the cursor at scene position *at*."""
    view = window.init_manager.view_2d
    where = view.viewport().mapToGlobal(view.mapFromScene(at))
    with patch.object(QCursor, "pos", return_value=where):
        QTest.keyClick(view.viewport(), key)


def _pair(window, first="N", second="Pt"):
    """Two unbonded atoms in the middle of the visible 2D view."""
    scene = window.init_manager.scene
    view = _view(window)
    c = view.mapToScene(view.viewport().rect().center())
    return (
        view,
        _atom(scene, first, c.x() - 40, c.y()),
        _atom(scene, second, c.x() + 40, c.y()),
    )


def _middle(a, b):
    return (a.pos() + b.pos()) / 2


# --- tool -------------------------------------------------------------------


def test_button_sits_between_triple_and_wedge(window):
    actions = window.init_manager.mode_actions
    order = [k for k in actions if k.startswith("bond_")]
    assert order.index("bond_dative") == order.index("bond_3_0") + 1
    assert order.index("bond_dative") == order.index("bond_1_1") - 1
    assert not actions["bond_dative"].icon().isNull()


def test_drag_draws_an_arrow_from_donor_to_acceptor(window):
    view, nitrogen, platinum = _pair(window)
    window.init_manager.mode_actions["bond_dative"].trigger()

    _drag(view, nitrogen.pos(), platinum.pos())

    assert _arrows(window) == [("N", "Pt")]
    assert _formula(window) == "H3NPt"


def test_clicking_the_arrow_again_reverses_it_and_undo_restores_it(window):
    view, nitrogen, platinum = _pair(window)
    window.init_manager.scene.create_bond(nitrogen, platinum, 1, 0, bond_dative=True)
    window.edit_actions_manager.push_undo_state()
    window.ui_manager.set_mode_and_update_toolbar("bond_dative")

    _click(view, _middle(nitrogen, platinum))
    assert _arrows(window) == [("Pt", "N")]

    window.edit_actions_manager.undo()
    assert _arrows(window) == [("N", "Pt")]
    window.edit_actions_manager.redo()
    assert _arrows(window) == [("Pt", "N")]


def test_clicking_a_plain_bond_points_the_arrow_to_the_metal(window):
    """The bond was drawn from the metal; the arrow still ends there."""
    view, nitrogen, platinum = _pair(window)
    window.init_manager.scene.create_bond(platinum, nitrogen, 1, 0)
    window.ui_manager.set_mode_and_update_toolbar("bond_dative")

    _click(view, _middle(nitrogen, platinum))

    assert _arrows(window) == [("N", "Pt")]


@pytest.mark.parametrize("mode", ["bond_1_0", "bond_2_0", "bond_1_1"])
def test_other_bond_tools_replace_the_arrow(window, mode):
    view, nitrogen, platinum = _pair(window)
    scene = window.init_manager.scene
    scene.create_bond(nitrogen, platinum, 1, 0, bond_dative=True)
    window.ui_manager.set_mode_and_update_toolbar(mode)

    _click(view, _middle(nitrogen, platinum))

    assert _arrows(window) == []
    (bond,) = window.state_manager.data.bonds.values()
    assert "dative" not in bond
    assert mode == f"bond_{bond['order']}_{bond['stereo']}"


def test_leaving_the_tool_ends_the_arrows(window):
    view, nitrogen, platinum = _pair(window, "C", "C")
    window.ui_manager.set_mode_and_update_toolbar("bond_dative")
    window.ui_manager.set_mode_and_update_toolbar("atom_C")

    _drag(view, nitrogen.pos(), platinum.pos())

    assert list(window.state_manager.data.bonds.values()) == [{"order": 1, "stereo": 0}]


def test_key_a_makes_reverses_and_key_1_removes_the_arrow(window):
    view, nitrogen, platinum = _pair(window)
    window.init_manager.scene.create_bond(platinum, nitrogen, 1, 0)
    at = _middle(nitrogen, platinum)

    _press_key(window, Qt.Key.Key_A, at)
    assert _arrows(window) == [("N", "Pt")]
    _press_key(window, Qt.Key.Key_A, at)
    assert _arrows(window) == [("Pt", "N")]
    _press_key(window, Qt.Key.Key_1, at)
    assert _arrows(window) == []
    assert list(window.state_manager.data.bonds) == [
        tuple(sorted((nitrogen.atom_id, platinum.atom_id)))
    ]
    _press_key(window, Qt.Key.Key_A, at)
    _press_key(window, Qt.Key.Key_W, at)
    assert _arrows(window) == []


def test_key_a_on_empty_canvas_selects_the_tool(window):
    view = _view(window)
    _press_key(window, Qt.Key.Key_A, view.mapToScene(20, 20))
    assert window.init_manager.scene.mode == "bond_dative"
    assert window.init_manager.mode_actions["bond_dative"].isChecked()


# --- editing ----------------------------------------------------------------


def test_marking_a_bond_dative_is_a_change_of_its_own(window):
    """Same key, order and stereo: only the mark differs, and undo sees it."""
    scene = window.init_manager.scene
    nitrogen, platinum = _atom(scene, "N", 0, 0), _atom(scene, "Pt", 75, 0)
    scene.create_bond(nitrogen, platinum, 1, 0)
    window.edit_actions_manager.push_undo_state()
    depth = len(window.edit_actions_manager.undo_stack)
    window.state_manager.data.add_bond(0, 1, dative=True)

    window.edit_actions_manager.push_undo_state()

    assert len(window.edit_actions_manager.undo_stack) == depth + 1


def test_copy_and_paste_keeps_arrows(window):
    _import(window, CISPLATIN)
    window.edit_actions_manager.select_all()
    window.edit_actions_manager.copy_selection()

    window.edit_actions_manager.paste_from_clipboard()
    # Qt's offscreen clipboard crashes at exit if it still owns our data.
    QApplication.clipboard().clear()

    assert _arrows(window) == [("N", "Pt")] * 4
    assert _formula(window) == "H12Cl4N4Pt2"


def test_add_hydrogens_adds_those_of_the_free_ligand(window):
    _import(window, "N->B")
    window.edit_actions_manager.add_hydrogen_atoms()
    symbols = [a["symbol"] for a in window.state_manager.data.atoms.values()]
    assert symbols.count("H") == 6
    assert _formula(window) == "H6BN"


def test_clean_up_2d_keeps_arrows(window):
    _import(window, CISPLATIN)
    window.edit_actions_manager.clean_up_2d_structure()
    assert _arrows(window) == [("N", "Pt")] * 2


def test_fusing_the_donor_moves_its_arrow(window):
    scene = window.init_manager.scene
    carbon, platinum = _atom(scene, "C", 0, 0), _atom(scene, "Pt", 75, 0)
    nitrogen = _atom(scene, "N", 5, 0)
    scene.create_bond(carbon, platinum, 1, 0, bond_dative=True)

    assert scene.fuse_atoms(carbon, nitrogen)

    assert _arrows(window) == [("N", "Pt")]


def _fuse_benzene(scene, first, second):
    points = scene._calculate_polygon_from_edge(
        first.pos(), second.pos(), 6, use_existing_length=True
    )
    ring = [(i, (i + 1) % 6, 2 if i % 2 == 0 else 1) for i in range(6)]
    scene.add_molecule_fragment(points, ring, existing_items=[first, second])


def test_benzene_template_keeps_the_arrow_it_is_fused_to(window):
    """Any other plain single bond may become one of the ring's double bonds."""
    scene = window.init_manager.scene
    nitrogen, platinum = _atom(scene, "N", 0, 0), _atom(scene, "Pt", 75, 0)
    scene.create_bond(nitrogen, platinum, 1, 0, bond_dative=True)
    assert not scene._should_overwrite_benzene_bond(nitrogen.bonds[0])

    _fuse_benzene(scene, nitrogen, platinum)

    assert _arrows(window) == [("N", "Pt")]


def test_benzene_template_ignores_the_arrow_in_the_donors_valence(window):
    """Fusing onto C-N of a coordinated nitrogen gives pyridine, not less."""
    scene = window.init_manager.scene
    nitrogen, carbon = _atom(scene, "N", 0, 0), _atom(scene, "C", 75, 0)
    platinum = _atom(scene, "Pt", -75, 0)
    scene.create_bond(nitrogen, carbon, 1, 0)
    scene.create_bond(nitrogen, platinum, 1, 0, bond_dative=True)

    _fuse_benzene(scene, nitrogen, carbon)

    assert _formula(window) == "C5H5NPt"


@pytest.mark.parametrize(
    "smiles,arrows,hydrogens",
    [(CISPLATIN, [("N", "Pt")] * 2, [0, 0, 0, 3, 3]), ("N->B", [("N", "B")], [3, 3])],
)
def test_user_template_places_and_previews_arrows(window, smiles, arrows, hydrogens):
    _import(window, smiles)
    template = window.state_manager.data.to_template_dict("cis")
    window.edit_actions_manager.clear_2d_editor(push_to_undo=False)
    scene = window.init_manager.scene
    scene.user_template_data = template
    scene.mode = "template_user_cis"

    scene.update_user_template_preview(QPointF(0, 0))
    ghosts = scene.template_preview.ghost_bonds
    assert [g.dative for g in ghosts].count(True) == len(arrows)
    previewed = [a.implicit_h_count for a in scene.template_preview.ghost_atoms]
    assert sorted(previewed) == hydrogens

    scene.add_user_template_fragment(scene.template_context)
    assert _arrows(window) == arrows


# --- files ------------------------------------------------------------------


def test_project_file_round_trip(window, tmp_path):
    _import(window, CISPLATIN)
    saved = json.loads(json.dumps(window.state_manager.create_json_data()))
    bonds = saved["2d_structure"]["bonds"]
    # What 5.4.0 and older read: an ordinary single bond.
    assert all(b["order"] == 1 and b["stereo"] == 0 for b in bonds)
    assert [b.get("dative") for b in bonds].count(True) == 2

    window.edit_actions_manager.clear_2d_editor(push_to_undo=False)
    window.state_manager.load_from_json_data(saved)

    assert _arrows(window) == [("N", "Pt")] * 2
    assert _formula(window) == "H6Cl2N2Pt"


@pytest.mark.parametrize(
    "smiles,arrows,formula",
    [
        ("[NH3]->[Pt](Cl)(Cl)<-[NH3]", [("N", "Pt")] * 2, "H6Cl2N2Pt"),
        ("[NH3]->[BH3]", [("N", "B")], "H6BN"),
        ("F[B](F)(F)<-O(CC)CC", [("O", "B")], "C4H10BF3O"),
        ("CS(C)->O", [("S", "O")], "C2H6OS"),
        ("C[N+](C)(C)C", [], "C4H12N+"),
    ],
)
def test_smiles_import(window, smiles, arrows, formula):
    _import(window, smiles)
    assert _arrows(window) == arrows
    assert _formula(window) == formula


@pytest.mark.parametrize(
    "smiles,arrows",
    [(CISPLATIN, [("N", "Pt")] * 2), ("C[P@](c1ccccc1)(CC)->[Pd]", [("P", "Pd")])],
)
def test_mol_export_and_import(window, tmp_path, smiles, arrows):
    _import(window, smiles)
    expected = Chem.MolToSmiles(window.state_manager.data.to_rdkit_mol())
    path = tmp_path / "complex.mol"
    path.write_text(window.state_manager.data.to_mol_block(), encoding="utf-8")
    window.edit_actions_manager.clear_2d_editor(push_to_undo=False)

    with patch.object(QTimer, "singleShot"):
        window.io_manager.load_mol_file(str(path))

    assert _arrows(window) == arrows
    mol = window.state_manager.data.to_rdkit_mol()
    assert Chem.MolToSmiles(mol) == expected


def test_import_message_of_barium_names_no_hydrogens(window):
    """RDKit gives Ba2+ a hydrogen for its arrow; the drawing has none."""
    _import(window, "[OH2]->[Ba+2]")
    assert _formula(window) == "H2BaO+2"
    assert "changes" not in window.statusBar().currentMessage()


def test_mol_import_of_an_arrow_to_boron(window, tmp_path):
    """RDKit cannot sanitize this file; other editors write it for BF3 adducts."""
    lines = ["", "  other", "", "  0  0  0     0  0            999 V3000"]
    lines += ["M  V30 BEGIN CTAB", "M  V30 COUNTS 5 4 0 0 0", "M  V30 BEGIN ATOM"]
    atoms = (("B", 0, 0), ("F", 1.5, 0), ("F", 0, 1.5), ("F", 0, -1.5), ("N", -1.5, 0))
    lines += [f"M  V30 {i} {s} {x} {y} 0 0" for i, (s, x, y) in enumerate(atoms, 1)]
    lines += ["M  V30 END ATOM", "M  V30 BEGIN BOND"]
    lines += ["M  V30 1 1 1 2", "M  V30 2 1 1 3", "M  V30 3 1 1 4", "M  V30 4 9 5 1"]
    lines += ["M  V30 END BOND", "M  V30 END CTAB", "M  END", ""]
    path = tmp_path / "adduct.mol"
    path.write_text("\n".join(lines), encoding="utf-8")

    with patch.object(QTimer, "singleShot"):
        window.io_manager.load_mol_file(str(path))

    assert _arrows(window) == [("N", "B")]
    assert _formula(window) == "H3BF3N"
    charges = [a["charge"] for a in window.state_manager.data.atoms.values()]
    assert charges == [0] * 5


def test_analysis_and_project_give_the_inchi_of_a_complex(window):
    """RDKit alone gives an empty InChI for a molecule with a dative bond."""
    from PySide6.QtWidgets import QLineEdit

    from moleditpy.ui.analysis_window import AnalysisWindow

    _import(window, CISPLATIN)
    mol = window.state_manager.data.to_rdkit_mol()
    window.view_3d_manager.current_mol = mol

    dialog = AnalysisWindow(mol, window)
    shown = [field.text() for field in dialog.findChildren(QLineEdit)]
    dialog.close()
    assert "LXZZYRPGZAFOLE-UHFFFAOYSA-L" in shown
    saved = window.state_manager.create_json_data()["identifiers"]
    assert saved["inchi_key"] == "LXZZYRPGZAFOLE-UHFFFAOYSA-L"
    assert saved["inchi"].startswith("InChI=1S/2ClH.2H3N.Pt")


# --- drawing ----------------------------------------------------------------


def _ink(bond):
    """Dark pixels in the first and the last third of the painted bond."""
    from PySide6.QtGui import QImage, QPainter
    from PySide6.QtWidgets import QStyleOptionGraphicsItem

    image = QImage(200, 60, QImage.Format.Format_RGB32)
    image.fill(Qt.GlobalColor.white)
    painter = QPainter(image)
    painter.translate(50, 30)
    bond.paint(painter, QStyleOptionGraphicsItem())
    painter.end()
    line = bond.get_line_in_local_coords()
    left, right = 50 + line.x1(), 50 + line.x2()
    third = (right - left) / 3

    def dark(x_from, x_to):
        return sum(
            image.pixelColor(x, y).lightness() < 128
            for x in range(int(x_from), int(x_to))
            for y in range(60)
        )

    return dark(left, left + third), dark(right - third, right)


def test_arrowhead_is_painted_at_the_acceptor(window):
    scene = window.init_manager.scene
    nitrogen, platinum = _atom(scene, "N", 0, 0), _atom(scene, "Pt", 100, 0)
    scene.create_bond(nitrogen, platinum, 1, 0, bond_dative=True)
    (bond,) = scene.bond_items.values()

    donor_end, acceptor_end = _ink(bond)
    assert acceptor_end > donor_end * 1.4

    bond.dative = False
    donor_end, acceptor_end = _ink(bond)
    assert acceptor_end < donor_end * 1.2

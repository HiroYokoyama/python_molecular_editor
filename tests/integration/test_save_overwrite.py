"""No save or export replaces a file that nobody was asked about."""

import pytest
from PySide6.QtCore import QPointF
from PySide6.QtWidgets import QFileDialog, QMessageBox
from rdkit import Chem
from rdkit.Chem import AllChem

YES = QMessageBox.StandardButton.Yes
NO = QMessageBox.StandardButton.No

WRITERS = [
    ("io_manager", "save_project_as", ".pmeprj"),
    ("io_manager", "save_as_json", ".pmeprj"),
    ("io_manager", "save_raw_data", ".pmeraw"),
    ("io_manager", "save_as_mol", "-2d.mol"),
    ("io_manager", "save_3d_as_mol", ".mol"),
    ("io_manager", "save_as_xyz", ".xyz"),
    ("export_manager", "export_stl", ".stl"),
    ("export_manager", "export_color_stl", ".stl"),
    ("export_manager", "export_obj_mtl", ".obj"),
    ("export_manager", "export_2d_png", "-2d.png"),
    ("export_manager", "export_2d_svg", "-2d.svg"),
    ("export_manager", "export_3d_png", ".png"),
]


@pytest.fixture
def dialogs(window, monkeypatch, tmp_path):
    """Methanol in 2D and 3D; answers for the file and the message dialogs."""
    window.string_importer_manager.load_from_smiles("CO")
    mol = Chem.AddHs(Chem.MolFromSmiles("CO"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    window.set_current_molecule(mol)
    window.set_current_file_path(str(tmp_path / "methanol.pmeprj"))
    state = {"path": "", "replace": NO, "proposed": [], "asked": []}

    def _file_dialog(_parent, _title, proposed, _filter):
        state["proposed"].append(proposed)
        return state["path"], ""

    def _question(_parent, title, text, *_args):
        if title == "Replace File?":
            state["asked"].append(text.split()[0])
            return state["replace"]
        return YES

    monkeypatch.setattr(QFileDialog, "getSaveFileName", _file_dialog)
    monkeypatch.setattr(QMessageBox, "question", _question)
    return state


@pytest.mark.parametrize("manager,method,ending", WRITERS)
def test_a_name_completed_by_the_program_is_asked_about(
    window, dialogs, tmp_path, manager, method, ending
):
    """The dialog proposes the full name; a name it did not check is checked."""
    extension = ending[ending.index(".") :]
    target = tmp_path / f"aspirin.v2{extension}"
    target.write_text("OLD", encoding="utf-8")
    dialogs["path"] = str(tmp_path / "aspirin.v2")

    getattr(getattr(window, manager), method)()

    assert dialogs["proposed"] == [str(tmp_path / f"methanol{ending}")]
    assert dialogs["asked"] == [target.name]
    assert target.read_text(encoding="utf-8") == "OLD"


@pytest.mark.parametrize(
    "method", ["save_project_as", "save_raw_data", "save_as_mol", "save_as_xyz"]
)
def test_the_user_can_agree_and_is_not_asked_twice(window, dialogs, tmp_path, method):
    extension = {m: e[e.index(".") :] for _, m, e in WRITERS}[method]
    target = tmp_path / f"aspirin{extension}"
    target.write_text("OLD", encoding="utf-8")
    dialogs["path"] = str(tmp_path / "aspirin")
    dialogs["replace"] = YES
    getattr(window.io_manager, method)()
    assert dialogs["asked"] == [target.name]
    assert target.read_bytes() != b"OLD"

    # The full name: the dialog itself has asked.
    target.write_text("OLD", encoding="utf-8")
    dialogs["path"] = str(target)
    getattr(window.io_manager, method)()
    assert dialogs["asked"] == [target.name]
    assert target.read_bytes() != b"OLD"


def test_obj_export_asks_about_the_material_file(
    window, dialogs, monkeypatch, tmp_path
):
    """The dialog knows only the .obj; an agreed .obj includes its .mtl."""
    export = window.export_manager
    monkeypatch.setattr(export, "export_from_3d_view_with_colors", lambda: [object()])
    written = []
    monkeypatch.setattr(
        export, "create_multi_material_obj", lambda *args: written.append(args[1:])
    )
    obj, mtl = tmp_path / "model.obj", tmp_path / "model.mtl"
    mtl.write_text("OTHER", encoding="utf-8")
    dialogs["path"] = str(obj)
    export.export_obj_mtl()
    assert dialogs["asked"] == ["model.mtl"]
    assert written == []

    dialogs["replace"] = YES
    export.export_obj_mtl()
    assert written == [(str(obj), str(mtl))]

    obj.write_text("OLD", encoding="utf-8")
    export.export_obj_mtl()
    assert dialogs["asked"] == ["model.mtl"] * 2
    assert len(written) == 2


def test_raw_export_leaves_the_document_alone(window, dialogs, tmp_path):
    """A .pmeraw holds no plugin data, so exporting one does not save."""
    window.set_has_unsaved_changes(True)
    dialogs["path"] = str(tmp_path / "copy.pmeraw")
    window.io_manager.save_raw_data()
    assert (tmp_path / "copy.pmeraw").exists()
    assert window.state_manager.has_unsaved_changes
    assert window.init_manager.current_file_path == str(tmp_path / "methanol.pmeprj")


def test_a_flat_3d_mol_file_is_read_back_as_3d(window, dialogs, tmp_path):
    """Readers take the dimension code from columns 21-22 of line 2."""
    mol = Chem.Mol(window.view_3d_manager.current_mol)
    conf = mol.GetConformer()
    for idx in range(mol.GetNumAtoms()):
        pos = conf.GetAtomPosition(idx)
        conf.SetAtomPosition(idx, (pos.x, pos.y, 0.0))
    window.set_current_molecule(mol)
    path = tmp_path / "flat.mol"
    dialogs["path"] = str(path)
    window.io_manager.save_3d_as_mol()
    assert Chem.MolFromMolFile(str(path), removeHs=False).GetConformer().Is3D()
    dialogs["path"] = str(tmp_path / "drawing.mol")
    window.io_manager.save_as_mol()
    assert not Chem.MolFromMolFile(dialogs["path"]).GetConformer().Is3D()


def test_mol_import_stands_clear_and_names_changes(window, dialogs, tmp_path):
    """The new molecule starts right of the drawn atoms, however wide it is."""
    data = window.state_manager.data
    before = set(data.atoms)
    right = max(atom["pos"][0] for atom in data.atoms.values())
    mol = Chem.MolFromSmiles("CCCCCCCCCCCCN~[Fe]")
    AllChem.Compute2DCoords(mol)
    path = tmp_path / "wide.mol"
    path.write_text(Chem.MolToMolBlock(mol), encoding="utf-8")
    window.io_manager.load_mol_file(str(path))
    new = [atom["pos"][0] for i, atom in data.atoms.items() if i not in before]
    assert len(new) == 14
    assert min(new) == pytest.approx(right + 80.0, abs=0.1)
    assert window.statusBar().currentMessage() == (
        "Imported wide.mol with changes: drawn as single bond: N13-Fe14"
    )
    assert {bond["order"] for bond in data.bonds.values()} == {1}


@pytest.mark.parametrize(
    "method,ending", [("export_2d_png", "png"), ("export_2d_svg", "svg")]
)
def test_the_selection_is_not_in_the_picture_and_stays(
    window, dialogs, tmp_path, method, ending
):
    """Selected or not, the file is the same; the scene keeps its selection."""
    scene = window.init_manager.scene
    scene.create_atom("N", QPointF(300, 0))
    pictures = []
    for name in ("plain", "selected"):
        dialogs["path"] = str(tmp_path / f"{name}.{ending}")
        getattr(window.export_manager, method)()
        pictures.append((tmp_path / f"{name}.{ending}").read_bytes())
        window.edit_actions_manager.select_all()
    selected = scene.selectedItems()
    assert selected
    changes = []
    scene.selectionChanged.connect(lambda: changes.append(1))
    getattr(window.export_manager, method)()
    assert set(scene.selectedItems()) == set(selected)
    assert changes == []
    assert pictures[0] == pictures[1]


@pytest.mark.parametrize("smiles", ["C/C=C/C", "C[C@H](N)O"])
def test_stereo_labels_have_no_black_outline_on_a_transparent_picture(
    window, dialogs, tmp_path, smiles
):
    """Without a background there is no outline; its color would be black."""
    window.edit_actions_manager.clear_all(skip_check=True)
    window.string_importer_manager.load_from_smiles(smiles)
    dialogs["path"] = str(tmp_path / "labels.svg")
    window.export_manager.export_2d_svg()
    drawing = (tmp_path / "labels.svg").read_text(encoding="utf-8")
    assert 'fill="#808080"' in drawing
    assert 'fill="#000000"' not in drawing

"""Integration tests for chiral atom label display in 3D view."""

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from moleditpy.core.stereo_check import stereocenter_labels
from moleditpy.ui.mirror_dialog import MirrorDialog


def test_chiral_labels_toggle_3d(window, qtbot):
    """
    Test that toggling 'Show Chiral Labels' correctly displays/hides labels in 3D.
    """
    window.string_importer_manager.load_from_smiles("C[C@H](O)CC")
    window.compute_manager.trigger_conversion()
    qtbot.waitUntil(
        lambda: window.view_3d_manager.current_mol is not None, timeout=15000
    )

    # Reset mock to clear any initialization calls
    window.view_3d_manager.plotter.add_point_labels.reset_mock()

    assert window.view_3d_manager.show_chiral_labels is False

    def labels_drawn():
        return any(
            call.kwargs.get("name") == "chiral_labels"
            for call in window.view_3d_manager.plotter.add_point_labels.call_args_list
        )

    assert not labels_drawn()

    window.init_manager.toggle_chiral_action.setChecked(True)
    window.init_manager.toggle_chiral_action.triggered[bool].emit(True)

    assert window.view_3d_manager.show_chiral_labels is True

    mol = window.view_3d_manager.current_mol
    chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    assert len(chiral_centers) == 1
    initial_label = chiral_centers[0][1]
    assert initial_label in ["R", "S"]

    qtbot.waitUntil(labels_drawn, timeout=5000)

    chiral_call = next(
        call
        for call in window.view_3d_manager.plotter.add_point_labels.call_args_list
        if call.kwargs.get("name") == "chiral_labels"
    )
    assert len(chiral_call.args) > 1, (
        "add_point_labels was not called with a labels argument"
    )
    labels = chiral_call.args[1]
    assert initial_label in labels

    # Commented out to avoid fatal exception in headless tests
    # atom_idx, label = chiral_centers[0]
    # atom_id = mol.GetAtomWithIdx(atom_idx).GetIntProp("_original_atom_id")
    # assert window.state_manager.data.atoms[atom_id]['item'].chiral_label == initial_label


def test_chiral_labels_mirror_inversion_3d(window, qtbot):
    """
    Test that mirror transformation inverts the chiral label in 3D.
    """
    window.string_importer_manager.load_from_smiles("C[C@H](O)CC")
    window.compute_manager.trigger_conversion()
    qtbot.waitUntil(
        lambda: window.view_3d_manager.current_mol is not None, timeout=15000
    )

    window.init_manager.toggle_chiral_action.setChecked(True)
    window.init_manager.toggle_chiral_action.triggered[bool].emit(True)

    qtbot.waitUntil(
        lambda: any(
            call.kwargs.get("name") == "chiral_labels"
            for call in window.view_3d_manager.plotter.add_point_labels.call_args_list
        ),
        timeout=5000,
    )
    mol = window.view_3d_manager.current_mol
    chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    initial_label = chiral_centers[0][1]
    assert initial_label in ["R", "S"]

    dialog = MirrorDialog(window.view_3d_manager.current_mol, window)
    dialog.xy_radio.setChecked(True)

    window.view_3d_manager.plotter.add_point_labels.reset_mock()
    dialog.apply_mirror()
    dialog.close()  # Close dialog

    mol = window.view_3d_manager.current_mol
    chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    assert len(chiral_centers) == 1
    new_label = chiral_centers[0][1]
    assert new_label != initial_label
    assert new_label in ["R", "S"]

    qtbot.waitUntil(
        lambda: any(
            call.kwargs.get("name") == "chiral_labels"
            for call in window.view_3d_manager.plotter.add_point_labels.call_args_list
        ),
        timeout=5000,
    )

    chiral_call = next(
        call
        for call in window.view_3d_manager.plotter.add_point_labels.call_args_list
        if call.kwargs.get("name") == "chiral_labels"
    )
    assert len(chiral_call.args) > 1, (
        "add_point_labels was not called with a labels argument"
    )
    labels = chiral_call.args[1]
    assert new_label in labels
    assert initial_label not in labels

    # Commented out to avoid fatal exception in headless tests
    # atom_idx, label = chiral_centers[0]
    # atom_id = mol.GetAtomWithIdx(atom_idx).GetIntProp("_original_atom_id")
    # assert window.state_manager.data.atoms[atom_id]['item'].chiral_label == new_label


def _embed(smiles, seed=7):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=seed)
    return mol


def _reflect(mol):
    """Mirror the coordinates; the stored stereo tags stay as they are."""
    conf = mol.GetConformer()
    for i, (x, y, z) in enumerate(conf.GetPositions()):
        conf.SetAtomPosition(i, (float(-x), float(y), float(z)))


def _drawn_labels(window, mol):
    """Draw *mol* and return {label actor name: texts}."""
    add_labels = window.view_3d_manager.plotter.add_point_labels
    add_labels.reset_mock()
    window.view_3d_manager.draw_molecule_3d(mol)
    return {c.kwargs.get("name"): c.args[1] for c in add_labels.call_args_list}


def test_labels_and_identifiers_follow_the_3d_coordinates(window):
    """A stereocenter inverted in 3D reads as inverted in the view and the file."""
    mol = _embed("C[C@H](O)F")
    window.set_current_molecule(mol)
    window.view_3d_manager.show_chiral_labels = True
    before = _drawn_labels(window, mol)["chiral_labels"]
    smiles = window.state_manager.create_json_data()["identifiers"]["smiles"]

    _reflect(mol)

    assert _drawn_labels(window, mol)["chiral_labels"] != before
    ids = window.state_manager.create_json_data()["identifiers"]
    assert ids["smiles"] != smiles
    assert ids["canonical_smiles"] == ids["smiles"]
    from_inchi = Chem.MolFromInchi(ids["inchi"])
    from_smiles = Chem.RemoveHs(Chem.MolFromSmiles(ids["smiles"]))
    assert Chem.MolToSmiles(from_smiles) == Chem.MolToSmiles(from_inchi)


def test_stereo_check_marks_end_with_the_flip_or_the_molecule(window):
    """Red only while the 3D structure differs, and only for this molecule."""
    window.string_importer_manager.load_from_smiles("C[C@H](O)F")  # R
    mol = Chem.AddHs(window.state_manager.data.to_rdkit_mol())
    AllChem.EmbedMolecule(mol, randomSeed=7)
    if stereocenter_labels(mol) == [(1, "R")]:
        _reflect(mol)
    window.set_current_molecule(mol)
    window.compute_manager.check_chirality_against_2d()
    dialog = window.compute_manager._chirality_dialog
    view = window.view_3d_manager
    assert _drawn_labels(window, mol) == {"chiral_labels_wrong": ["S"]}

    _reflect(mol)  # the user flips it
    assert _drawn_labels(window, mol) == {"chiral_labels": ["R"]}
    _reflect(mol)
    assert _drawn_labels(window, mol) == {"chiral_labels_wrong": ["S"]}

    window.set_current_molecule(_embed("C[C@@H](Cl)Br"))
    assert window.compute_manager._chirality_dialog is None
    assert not dialog.isVisible()
    assert view.chirality_mismatches == view.ez_mismatches == {}
    assert view.chirality_drawn == view.ez_drawn == {}
    assert view.show_chiral_labels is False


def test_stereo_check_marks_a_double_bond_until_it_matches(window):
    """The same for a bond labelled Z whose 3D structure came out E."""
    window.string_importer_manager.load_from_smiles(r"C/C=C\C")
    window.set_current_molecule(_embed("C/C=C/C"))
    mol = window.current_mol
    for idx in range(4):
        mol.GetAtomWithIdx(idx).SetIntProp("_original_atom_id", idx)
    window.compute_manager.check_chirality_against_2d()
    assert _drawn_labels(window, mol) == {"ez_labels_wrong": ["E"]}

    rdMolTransforms.SetDihedralDeg(mol.GetConformer(), 0, 1, 2, 3, 0.0)
    assert _drawn_labels(window, mol) == {"ez_labels": ["Z"]}
    window.set_current_molecule(None)
    assert window.compute_manager._chirality_dialog is None

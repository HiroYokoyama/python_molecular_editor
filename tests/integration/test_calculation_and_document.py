"""Calculations and the document around them, in a real window with real RDKit."""

from unittest.mock import MagicMock

import numpy as np
import pytest
from PySide6.QtCore import QByteArray, QMimeData, QPointF
from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox
from rdkit import Chem
from rdkit.Chem import AllChem

from moleditpy.ui.calculation_worker import CalculationWorker
from moleditpy.ui.compute_logic import ComputeManager
from moleditpy.ui.constrained_optimization_dialog import ConstrainedOptimizationDialog

# The window fixture replaces it with a synchronous stand-in.
REAL_TRIGGER_CONVERSION = ComputeManager.trigger_conversion

CONSTRAINT = ("Distance", (0, 1), 1.6, 1.0e5)


class Jobs:
    """Runs submitted calculations when told to, with the real worker."""

    def __init__(self, compute):
        self.compute = compute
        self.submitted = []

    def submit(self, block, options, run_id):
        self.submitted.append((block, options, run_id))

    def finish(self, index=-1):
        """Calculate one job and deliver its result to the window."""
        block, options, _run_id = self.submitted[index]
        results, errors, messages = [], [], []
        worker = CalculationWorker()
        worker.finished.connect(results.append)
        worker.error.connect(errors.append)
        worker.status_update.connect(messages.append)
        worker.run_calculation(block, options)
        for result in results:
            self.compute.on_calculation_finished(result)
        for error in errors:
            self.compute.on_calculation_error(error)
        return messages


@pytest.fixture
def jobs(window, monkeypatch):
    """The window with real conversions, whose workers wait for Jobs.finish."""
    jobs = Jobs(window.compute_manager)
    monkeypatch.setattr(ComputeManager, "trigger_conversion", REAL_TRIGGER_CONVERSION)
    monkeypatch.setattr(
        window.compute_manager, "_start_calculation_worker", jobs.submit
    )
    monkeypatch.setattr(QMessageBox, "critical", lambda *a, **k: None)
    return jobs


def draw(window, smiles):
    window.string_importer_manager.load_from_smiles(smiles)


def converted(window, jobs, smiles="CCO"):
    """Draw and convert, then add a constraint, all of it saved."""
    draw(window, smiles)
    window.compute_manager.trigger_conversion()
    jobs.finish()
    assert window.current_mol is not None
    window.set_constraints_3d([CONSTRAINT])
    window.edit_actions_manager.push_undo_state()
    window.set_has_unsaved_changes(False)
    return window.current_mol


def status(window):
    return window.statusBar().currentMessage()


def symbols(mol):
    return sorted(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def add_atom(window, symbol="N"):
    window.scene.create_atom(symbol, QPointF(300, 300))
    window.edit_actions_manager.push_undo_state()


def overload(window, atom_id):
    """Give the carbon *atom_id* more bonds than it can have."""
    carbon = window.scene.atom_items[atom_id]
    for dx in (-60, -30, 30, 60):
        new = window.scene.create_atom("C", carbon.pos() + QPointF(dx, 90))
        window.scene.create_bond(carbon, window.scene.atom_items[new])


def document(window):
    """What a project file would contain of the calculation's side."""
    return (
        window.current_mol,
        [tuple(c) for c in window.get_constraints_3d()],
        window.compute_manager.last_successful_optimization_method,
    )


# --- Running calculations -------------------------------------------------


def test_undo_stops_a_running_conversion(window, jobs):
    draw(window, "CC")
    add_atom(window)
    window.compute_manager.trigger_conversion()
    window.edit_actions_manager.undo()
    assert not window.compute_manager.active_worker_ids
    jobs.finish()
    assert window.current_mol is None
    assert len(window.edit_actions_manager.redo_stack) == 1
    window.edit_actions_manager.redo()
    assert len(window.state_manager.data.atoms) == 3


def test_undo_of_an_edit_made_during_a_conversion_brings_the_old_state(window, jobs):
    converted(window, jobs)
    window.compute_manager.trigger_conversion()
    add_atom(window)
    window.edit_actions_manager.undo()
    assert len(window.state_manager.data.atoms) == 3
    assert symbols(window.current_mol) == ["C", "C", "O"]


def test_redo_stops_a_running_optimization(window, jobs):
    converted(window, jobs)
    add_atom(window)
    window.edit_actions_manager.undo()
    window.compute_manager.optimize_3d_structure()
    window.edit_actions_manager.redo()
    assert not window.compute_manager.active_worker_ids
    before = window.current_mol
    jobs.finish()
    assert window.current_mol is before


@pytest.mark.parametrize("change", ["coordinates", "molecule"])
def test_optimization_of_a_changed_structure_is_discarded(window, jobs, change):
    mol = converted(window, jobs)
    window.compute_manager.optimize_3d_structure()
    if change == "coordinates":
        mol.GetConformer().SetAtomPosition(0, (9.0, 9.0, 9.0))
    else:
        window.set_current_molecule(Chem.Mol(mol))
    expected = window.current_mol
    positions = expected.GetConformer().GetPositions()
    jobs.finish()
    assert window.current_mol is expected
    np.testing.assert_array_equal(expected.GetConformer().GetPositions(), positions)
    assert "discarded" in status(window)
    assert window.init_manager.optimize_3d_button.text() == "Optimize 3D"


@pytest.mark.parametrize("edited", [True, False])
def test_edit_during_a_conversion_is_reported(window, jobs, edited):
    draw(window, "CC")
    window.compute_manager.trigger_conversion()
    if edited:
        add_atom(window)
    jobs.finish()
    assert symbols(window.current_mol) == ["C", "C"]
    assert ("edited during the conversion" in status(window)) is edited


def test_bond_made_dative_during_a_conversion_is_reported(window, jobs):
    """Neither its order nor its stereo changes, but the structure does."""
    draw(window, "CN")
    window.compute_manager.trigger_conversion()
    (bond,) = window.state_manager.data.bonds.values()
    bond["dative"] = True
    jobs.finish()
    assert "edited during the conversion" in status(window)


def test_new_conversion_replaces_a_running_one(window, jobs):
    draw(window, "CCCCCC")
    window.compute_manager.trigger_conversion()
    add_atom(window)
    window.compute_manager.trigger_conversion()
    assert len(window.compute_manager.active_worker_ids) == 1
    jobs.finish()
    new = window.current_mol
    jobs.finish(0)
    assert window.current_mol is new
    assert symbols(new) == ["C"] * 6 + ["N"]


def test_converting_an_emptied_drawing_stops_a_running_conversion(window, jobs):
    draw(window, "CC")
    window.compute_manager.trigger_conversion()
    window.scene.delete_items(set(window.scene.atom_items.values()))
    window.compute_manager.trigger_conversion()
    jobs.finish()
    assert window.current_mol is None


def test_new_optimization_replaces_a_running_one(window, jobs):
    converted(window, jobs)
    window.compute_manager.optimize_3d_structure()
    window.compute_manager.optimize_3d_structure()
    assert len(window.compute_manager.active_worker_ids) == 1


@pytest.mark.parametrize("end", ["halt", "error", "two halts"])
def test_conversion_without_result_brings_the_structure_back(window, jobs, end):
    converted(window, jobs)
    before = document(window)
    history = len(window.edit_actions_manager.undo_stack)
    compute = window.compute_manager
    compute.trigger_conversion()
    assert window.current_mol is None
    if end == "error":
        compute.on_calculation_error((jobs.submitted[-1][2], "no embedding"))
    else:
        if end == "two halts":
            compute.trigger_conversion()
        compute.halt_conversion()
    assert document(window) == before
    assert not window.state_manager.has_unsaved_changes
    assert len(window.edit_actions_manager.undo_stack) == history
    assert window.atom_id_to_rdkit_idx_map == {0: 0, 1: 1, 2: 2}
    assert window.init_manager.export_button.isEnabled()


def test_refused_conversion_changes_nothing(window, jobs):
    converted(window, jobs)
    before = document(window)
    overload(window, 1)
    window.compute_manager.trigger_conversion()
    assert len(jobs.submitted) == 1
    assert document(window) == before


def test_refused_conversion_without_structure_leaves_optimize_off(window, jobs):
    draw(window, "CC")
    overload(window, 1)
    window.compute_manager.trigger_conversion()
    assert not jobs.submitted
    assert not window.init_manager.optimize_3d_button.isEnabled()
    assert window.init_manager.convert_button.isEnabled()


def test_halting_an_optimization_gives_the_editing_back(window, jobs):
    converted(window, jobs)
    window.compute_manager.optimize_3d_structure()
    assert not window.mirror_action.isEnabled()
    assert not window.init_manager.edit_3d_action.isEnabled()
    window.compute_manager.halt_conversion()
    for control in (
        window.mirror_action,
        window.constrained_opt_action,
        window.init_manager.analysis_action,
        window.init_manager.export_button,
        window.init_manager.edit_3d_action,
        window.init_manager.optimize_3d_button,
    ):
        assert control.isEnabled()


def test_3d_drag_comes_back_after_a_failed_conversion(window, jobs):
    draw(window, "CC")
    window.compute_manager.trigger_conversion()
    assert not window.init_manager.edit_3d_action.isEnabled()
    window.compute_manager.on_calculation_error((jobs.submitted[-1][2], "no"))
    window.ui_manager.enable_3d_features(True)
    assert window.init_manager.edit_3d_action.isEnabled()
    assert window.init_manager.measurement_action.isEnabled()


# --- What an optimization keeps -------------------------------------------


def test_optimize_3d_keeps_the_data_on_the_molecule(window, jobs):
    mol = converted(window, jobs)
    mol.SetProp("moleditpy_cell", "10 10 10 90 90 90")
    mol.SetIntProp("_xyz_charge", -1)
    mol.GetAtomWithIdx(0).SetProp("custom_symbol", "Bq")
    mol.GetAtomWithIdx(0).SetIntProp("xyz_unique_id", 5)
    dialog = ConstrainedOptimizationDialog(mol, window, parent=window)
    window.dialog_manager._open_3d_edit_dialog(dialog)
    dialog.constraints.append(("Distance", (0, 2), 2.5, 1.0e5))
    old = mol.GetConformer().GetPositions()

    window.compute_manager.optimize_3d_structure("UFF_RDKIT")
    jobs.finish()

    result = window.current_mol
    assert not np.allclose(result.GetConformer().GetPositions(), old, atol=1e-3)
    assert result.GetProp("moleditpy_cell") == "10 10 10 90 90 90"
    assert result.GetIntProp("_xyz_charge") == -1
    assert result.GetAtomWithIdx(0).GetProp("custom_symbol") == "Bq"
    assert result.GetAtomWithIdx(0).GetIntProp("xyz_unique_id") == 5
    assert result.GetAtomWithIdx(2).GetIntProp("_original_atom_id") == 2
    assert window.compute_manager.last_successful_optimization_method == "UFF (RDKit)"
    assert window.init_manager.show_xyz_index_action.isEnabled()
    # The open dialog and what was entered in it stay as well.
    assert not dialog._closed
    assert dialog.constraints[-1][1] == (0, 2)


def test_optimize_3d_can_be_undone(window, jobs):
    mol = converted(window, jobs)
    old = mol.GetConformer().GetPositions()
    window.compute_manager.optimize_3d_structure("UFF_RDKIT")
    jobs.finish()
    window.edit_actions_manager.undo()
    np.testing.assert_allclose(window.current_mol.GetConformer().GetPositions(), old)


def test_optimize_3d_sets_the_stereo_of_the_result(window, jobs):
    mol = converted(window, jobs, "N[C@@H](C)C(=O)O")
    centre = next(a for a in mol.GetAtoms() if a.GetChiralTag())
    tag = centre.GetChiralTag()
    centre.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    window.compute_manager.optimize_3d_structure()
    jobs.finish()
    assert mol.GetAtomWithIdx(centre.GetIdx()).GetChiralTag() == tag


@pytest.mark.parametrize("raises", [False, True])
def test_failed_plugin_optimizer_leaves_the_coordinates(window, jobs, raises):
    mol = converted(window, jobs)
    old = mol.GetConformer().GetPositions()

    def callback(target):
        target.GetConformer().SetAtomPosition(0, (9.0, 9.0, 9.0))
        if raises:
            raise RuntimeError("diverged")
        return False

    window.plugin_manager.optimization_methods["BAD"] = {
        "label": "Bad",
        "callback": callback,
    }
    window.compute_manager.optimize_3d_structure("BAD")
    np.testing.assert_array_equal(mol.GetConformer().GetPositions(), old)


def test_removed_plugin_method_falls_back_to_the_built_in_one(window, jobs):
    window.plugin_manager.optimization_methods["GAFF"] = {
        "label": "GAFF (Open Babel)",
        "callback": lambda mol: True,
    }
    menus = window.plugin_menu_manager
    menus.integrate_plugin_optimization_methods()
    window.compute_manager.set_optimization_method("GAFF")
    window.plugin_manager.optimization_methods.clear()
    menus.integrate_plugin_optimization_methods()

    assert window.init_manager.optimization_method == "MMFF_RDKIT"
    assert window.init_manager.opt3d_actions["MMFF_RDKIT"].isChecked()
    # Its choice stays in the settings for when the plugin is back.
    assert window.init_manager.settings["optimization_method"] == "GAFF"
    window.plugin_manager.optimization_methods["GAFF"] = {
        "label": "GAFF (Open Babel)",
        "callback": lambda mol: True,
    }
    menus.integrate_plugin_optimization_methods()
    assert window.init_manager.optimization_method == "GAFF"


def test_unknown_method_is_recorded_as_what_ran(window, jobs):
    draw(window, "CC")
    window.compute_manager.trigger_conversion(optimization_method="GAFF")
    messages = jobs.finish()
    method = window.compute_manager.last_successful_optimization_method
    assert method == "MMFF94s (RDKit)"
    assert "MMFF94s (RDKit)" in messages[-1]


# --- Structures from XYZ files, 3D viewer mode ----------------------------


def benzene_without_chemistry():
    """Benzene as "Skip chemistry" loads it: single bonds from distances."""
    source = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(source, randomSeed=1)
    mol = Chem.RWMol()
    for atom in source.GetAtoms():
        new = mol.AddAtom(Chem.Atom(atom.GetAtomicNum()))
        mol.GetAtomWithIdx(new).SetIntProp("xyz_unique_id", new)
    for bond in source.GetBonds():
        mol.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    mol.AddConformer(source.GetConformer())
    mol = mol.GetMol()
    mol.SetIntProp("_xyz_skip_checks", 1)
    return mol


def open_viewer(window, mol, is_xyz_derived):
    """Show *mol* the way File > Import does."""
    window.edit_actions_manager.clear_all(skip_check=True)
    window.set_current_molecule(mol)
    window.is_xyz_derived = is_xyz_derived
    window.view_3d_manager.draw_molecule_3d(mol)
    window.ui_manager.enter_3d_viewer_mode()
    window.edit_actions_manager.reset_history()
    window.set_has_unsaved_changes(False)


def test_guessed_bonds_are_not_optimized(window, jobs):
    open_viewer(window, benzene_without_chemistry(), True)
    window.compute_manager.optimize_3d_structure()
    assert not jobs.submitted
    assert "guessed" in status(window)


def test_plugin_method_may_optimize_without_known_bonds(window, jobs):
    open_viewer(window, benzene_without_chemistry(), True)
    callback = MagicMock(return_value=True)
    window.plugin_manager.optimization_methods["XTB"] = {
        "label": "xTB",
        "callback": callback,
    }
    window.compute_manager.optimize_3d_structure("XTB")
    callback.assert_called_once_with(window.current_mol)


@pytest.mark.parametrize("way", ["undo", "project"])
def test_guessed_bonds_stay_marked(window, way):
    mol = benzene_without_chemistry()
    open_viewer(window, mol, True)
    if way == "undo":
        mol.GetConformer().SetAtomPosition(0, (9.0, 9.0, 9.0))
        window.edit_actions_manager.push_undo_state()
        window.edit_actions_manager.undo()
    else:
        data = window.state_manager.create_json_data()
        window.edit_actions_manager.clear_all(skip_check=True)
        assert not window.is_xyz_derived
        window.state_manager.load_from_json_data(data)
    assert window.is_xyz_derived
    assert not window.init_manager.optimize_3d_button.isEnabled()


@pytest.mark.parametrize("recorded_first", [True, False])
def test_flag_set_by_a_plugin_survives_undo_and_redo(window, recorded_first):
    """Such a molecule carries nothing that says so; only the window knows."""
    mol = ethanol_3d()
    open_viewer(window, mol, not recorded_first)
    if recorded_first:
        window.is_xyz_derived = True
        window.edit_actions_manager.push_undo_state()
    mol.GetConformer().SetAtomPosition(0, (9.0, 9.0, 9.0))
    window.edit_actions_manager.push_undo_state()
    window.edit_actions_manager.undo()
    assert window.is_xyz_derived
    assert not window.init_manager.optimize_3d_button.isEnabled()
    window.edit_actions_manager.redo()
    assert window.is_xyz_derived


@pytest.mark.parametrize("raw", [False, True])
@pytest.mark.parametrize("guessed", [False, True])
def test_project_keeps_the_flag_as_a_plugin_set_it(
    window, monkeypatch, tmp_path, guessed, raw
):
    """Set on a structure that looks known, or cleared on one that looks guessed."""
    path = str(tmp_path / ("a.pmeraw" if raw else "a.pmeprj"))
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (path, ""))
    monkeypatch.setattr(window.io_manager, "_confirm_pickle_load", lambda _path: True)
    open_viewer(window, ethanol_3d() if guessed else benzene_without_chemistry(), False)
    window.is_xyz_derived = guessed
    if raw:
        window.io_manager.save_raw_data()
    else:
        window.io_manager.save_project_as()
    window.edit_actions_manager.clear_all(skip_check=True)
    window.is_xyz_derived = not guessed

    window.io_manager.open_project_file(path)

    assert window.is_xyz_derived is guessed
    assert window.init_manager.optimize_3d_button.isEnabled() is not guessed


@pytest.mark.parametrize("raw", [False, True])
def test_older_project_takes_the_flag_from_the_molecule(window, raw):
    """5.4.0 and older wrote no flag."""
    states = window.state_manager
    for mol, expected in ((benzene_without_chemistry(), True), (ethanol_3d(), False)):
        open_viewer(window, mol, not expected)
        data = states.get_current_state() if raw else states.create_json_data()
        del (data if raw else data["3d_structure"])["is_xyz_derived"]
        (states.set_state_from_data if raw else states.load_from_json_data)(data)
        assert window.is_xyz_derived is expected


def test_undo_restores_the_flag_of_each_structure(window):
    """The guessed bonds of one structure say nothing about the one before."""
    open_viewer(window, ethanol_3d(), False)
    window.set_current_molecule(benzene_without_chemistry())
    window.is_xyz_derived = True
    window.edit_actions_manager.push_undo_state()
    window.edit_actions_manager.undo()
    assert not window.is_xyz_derived
    window.edit_actions_manager.redo()
    assert window.is_xyz_derived


def test_converted_salt_is_not_marked_as_xyz(window, jobs):
    """It has no bonds either, but they are known to be none."""
    converted(window, jobs, "[Na+].[Cl-]")
    add_atom(window)
    window.edit_actions_manager.undo()
    assert window.current_mol.GetNumBonds() == 0
    assert not window.is_xyz_derived


def ethanol_3d():
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    return mol


def test_viewer_mode_refuses_to_convert(window, jobs):
    mol = ethanol_3d()
    open_viewer(window, mol, False)
    window.compute_manager.trigger_conversion()
    assert window.current_mol is mol
    assert "3D viewer mode" in status(window)

    window.compute_manager.optimize_3d_structure()
    jobs.finish()
    assert not window.init_manager.convert_button.isEnabled()
    assert not window.init_manager.cleanup_button.isEnabled()


def test_clearing_the_3d_view_by_converting_nothing_can_be_undone(window, jobs):
    converted(window, jobs)
    window.scene.delete_items(set(window.scene.atom_items.values()))
    window.edit_actions_manager.push_undo_state()
    window.set_has_unsaved_changes(False)
    window.compute_manager.trigger_conversion()
    assert window.current_mol is None
    assert window.state_manager.has_unsaved_changes
    window.edit_actions_manager.undo()
    assert symbols(window.current_mol) == ["C", "C", "O"]


@pytest.mark.parametrize("source", ["smiles", "inchi", "mol file"])
def test_import_leaves_viewer_mode(window, tmp_path, source):
    mol = ethanol_3d()
    open_viewer(window, mol, False)
    if source == "smiles":
        window.string_importer_manager.load_from_smiles("CO")
    elif source == "inchi":
        window.string_importer_manager.load_from_inchi("InChI=1S/CH4O/c1-2/h2H,1H3")
    else:
        path = tmp_path / "methanol.mol"
        Chem.MolToMolFile(Chem.MolFromSmiles("CO"), str(path))
        window.io_manager.load_mol_file(str(path))
    assert len(window.state_manager.data.atoms) == 2
    assert window.ui_manager.is_2d_editable
    assert window.init_manager.convert_button.isEnabled()
    # The 3D structure is still there, and editable.
    assert window.current_mol is mol
    assert window.mirror_action.isEnabled()


@pytest.fixture
def clipboard():
    """The clipboard, emptied afterwards: offscreen Qt crashes on exit with data."""
    clipboard = QApplication.clipboard()
    yield clipboard
    clipboard.clear()


def test_paste_is_refused_in_viewer_mode(window, clipboard):
    draw(window, "CC")
    window.edit_actions_manager.select_all()
    window.edit_actions_manager.copy_selection()
    open_viewer(window, ethanol_3d(), False)
    window.edit_actions_manager.paste_from_clipboard()
    assert not window.state_manager.data.atoms
    assert "3D viewer mode" in status(window)


# --- Document state -------------------------------------------------------


def test_formula_of_an_invalid_drawing(window):
    draw(window, "CC")
    label = window.init_manager.formula_label
    assert "C2H6" in label.text()
    overload(window, 1)
    window.state_manager.update_realtime_info()
    assert label.text() == "Invalid structure"


def test_cut_with_only_a_bond_selected_keeps_it(window, clipboard):
    draw(window, "CC")
    mime = QMimeData()
    mime.setData("application/x-test", QByteArray(b"earlier"))
    clipboard.setMimeData(mime)
    next(iter(window.scene.bond_items.values())).setSelected(True)
    window.edit_actions_manager.cut_selection()
    assert len(window.state_manager.data.bonds) == 1
    assert "Nothing cut" in status(window)

    window.edit_actions_manager.select_all()
    window.edit_actions_manager.cut_selection()
    assert not window.state_manager.data.atoms


@pytest.mark.parametrize("hidden", [True, False])
def test_undo_leaves_the_2d_panel_as_it_is(window, hidden):
    window.resize(1200, 700)
    draw(window, "CC")
    add_atom(window)
    if hidden:
        window.ui_manager.minimize_2d_panel()
    sizes = window.init_manager.splitter.sizes()
    assert (sizes[0] == 0) is hidden
    window.edit_actions_manager.undo()
    assert window.init_manager.splitter.sizes() == sizes


def test_undo_into_viewer_mode_hides_the_2d_panel(window):
    window.resize(1200, 700)
    open_viewer(window, ethanol_3d(), False)
    draw(window, "CC")
    assert window.init_manager.splitter.sizes()[0] > 0
    window.edit_actions_manager.undo()
    assert not window.ui_manager.is_2d_editable
    assert window.init_manager.splitter.sizes()[0] == 0


def test_ids_of_3d_atoms_are_not_given_out_again(window, jobs):
    converted(window, jobs)
    window.scene.delete_items(set(window.scene.atom_items.values()))
    data = window.state_manager.create_json_data()
    assert "2d_structure" not in data
    window.edit_actions_manager.clear_all(skip_check=True)
    window.state_manager.load_from_json_data(data)
    draw(window, "N")
    assert list(window.state_manager.data.atoms) == [3]


# --- The picture after Undo --------------------------------------------------


def test_undoing_the_conversion_repaints_the_empty_3d_view(window, jobs, monkeypatch):
    """clear() does not repaint, so the molecule stayed on screen after Ctrl+Z."""
    draw(window, "CCO")
    window.compute_manager.trigger_conversion()
    jobs.finish()
    calls = MagicMock()
    plotter = window.view_3d_manager.plotter
    monkeypatch.setattr(plotter, "clear", calls.clear)
    monkeypatch.setattr(plotter, "render", calls.render)
    window.edit_actions_manager.undo()
    assert window.current_mol is None
    names = [call[0] for call in calls.mock_calls]
    assert "clear" in names and names[-1] == "render"


@pytest.mark.parametrize("end", ["halt", "finish"])
@pytest.mark.parametrize("action", ["save_project", "save_project_as", "save_raw_data"])
def test_a_save_during_a_conversion_keeps_the_structure(
    window, jobs, monkeypatch, tmp_path, action, end
):
    """The file holds what the view shows again after a halt."""
    mol = converted(window, jobs)
    before = document(window)
    positions = mol.GetConformer().GetPositions()
    method = window.compute_manager.last_successful_optimization_method
    path = tmp_path / ("saved.pmeraw" if action == "save_raw_data" else "saved.pmeprj")
    window.set_current_file_path(str(path))
    monkeypatch.setattr(
        "moleditpy.ui.io_logic.QFileDialog.getSaveFileName",
        lambda *_a, **_k: (str(path), ""),
    )
    window.compute_manager.trigger_conversion()

    getattr(window.io_manager, action)()

    # The running conversion is not disturbed.
    assert window.current_mol is None
    assert window.get_constraints_3d() == []
    assert window.compute_manager.last_successful_optimization_method is None
    if end == "halt":
        window.compute_manager.halt_conversion()
        assert document(window) == before
    else:
        jobs.finish()
        assert window.current_mol is not mol
    window.set_has_unsaved_changes(False)
    monkeypatch.setattr(window.io_manager, "_confirm_pickle_load", lambda _path: True)
    window.io_manager.open_project_file(str(path))
    np.testing.assert_allclose(
        window.current_mol.GetConformer().GetPositions(), positions, atol=1e-6
    )
    assert [tuple(c) for c in window.get_constraints_3d()] == [CONSTRAINT]
    assert window.compute_manager.last_successful_optimization_method == method


def test_a_conversion_that_ends_during_a_save_keeps_its_result(window, jobs):
    """A plugin's save handler may let events through."""
    mol = converted(window, jobs)
    window.compute_manager.trigger_conversion()
    with window.compute_manager.structure_before_conversion():
        assert window.current_mol is mol
        jobs.finish()
    assert window.current_mol is not None
    assert window.current_mol is not mol


def test_a_failed_save_during_a_conversion_does_not_disturb_it(window, jobs):
    mol = converted(window, jobs)
    window.compute_manager.trigger_conversion()
    with pytest.raises(RuntimeError):
        with window.compute_manager.structure_before_conversion():
            assert window.current_mol is mol
            raise RuntimeError
    assert window.current_mol is None
    assert window.get_constraints_3d() == []

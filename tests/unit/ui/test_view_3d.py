"""Unit tests for View3DManager rendering and camera operations."""

import pytest
from unittest.mock import MagicMock, patch
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from moleditpy.core.stereo_check import stereocenter_labels
from moleditpy.ui.view_3d_logic import View3DManager


def _make_view3d(mock_host):
    """Create a View3DManager instance with the given mock host."""
    from moleditpy.ui.view_3d_logic import View3DManager

    view3d = View3DManager.__new__(View3DManager)
    view3d.host = mock_host
    view3d._drawing_3d = False
    view3d.current_3d_style = "Ball and Stick"
    view3d.atom_info_display_mode = None
    view3d._3d_color_map = {}
    view3d._plugin_color_overrides = {}
    view3d._plugin_bond_color_overrides = {}
    view3d.atom_positions_3d = None
    view3d.atom_label_legend_names = []
    view3d.current_atom_info_labels = None
    view3d.axes_widget = None
    view3d.current_mol = None
    view3d.plotter = MagicMock()
    return view3d


def test_view_3d_draw_standard_3d_style(app, mock_parser_host):
    """Verify that draw_standard_3d_style clears the plotter and constructs the correct VTK meshes."""
    mock_parser_host.init_manager.settings.update(
        {
            "projection_mode": "Perspective",
            "background_color": "#ffffff",
            "display_kekule_3d": False,
        }
    )
    mock_parser_host.edit_3d_manager = MagicMock()

    view3d = _make_view3d(mock_parser_host)
    view3d.plotter = MagicMock()

    mol = Chem.MolFromSmiles("CCO")
    AllChem.EmbedMolecule(mol)

    with patch("moleditpy.ui.view_3d_logic.pv") as mock_pv:
        mock_pv.PolyData.return_value.glyph.return_value = MagicMock()
        mock_pv.PolyData.return_value.tube.return_value = MagicMock()
        mock_pv.Light.return_value = MagicMock()

        view3d.draw_standard_3d_style(mol)

        view3d.plotter.clear.assert_called()
        view3d.plotter.set_background.assert_called_with("#ffffff")
        assert view3d.plotter.add_mesh.call_count >= 1
        view3d.plotter.render.assert_called()

        import numpy as np

        assert hasattr(view3d, "atom_positions_3d")
        assert isinstance(view3d.atom_positions_3d, np.ndarray)
        assert len(view3d.atom_positions_3d) == 3


def test_view_3d_draw_none(app, mock_parser_host):
    """Verify that calling draw with None safely clears the renderer."""
    mock_parser_host.init_manager.settings.update({"background_color": "#000000"})
    mock_parser_host.edit_3d_manager = MagicMock()

    view3d = _make_view3d(mock_parser_host)
    view3d.plotter = MagicMock()

    view3d.draw_standard_3d_style(None)

    view3d.plotter.clear.assert_called()
    view3d.plotter.render.assert_called()
    assert view3d.current_mol is None


def test_original_id_mode_hides_rdkit_id_labels(app, mock_parser_host):
    """Original-ID labels should not fall back to RDKit index labels."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.view_3d_manager = view3d
    view3d.plotter = MagicMock()
    view3d.plotter.add_point_labels.return_value = MagicMock()
    view3d.plotter.add_text.return_value = MagicMock()
    view3d.plotter.remove_actor = MagicMock()
    view3d.current_atom_info_labels = None
    view3d.atom_label_legend_names = []
    view3d.atom_info_display_mode = "original_id"
    view3d.atom_index_base = 0
    view3d.atom_positions_3d = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])

    mol = Chem.RWMol()
    first_idx = mol.AddAtom(Chem.Atom("C"))
    mol.AddAtom(Chem.Atom("O"))
    mol.GetAtomWithIdx(first_idx).SetIntProp("_original_atom_id", 42)
    view3d.current_mol = mol

    view3d.show_all_atom_info()

    view3d.plotter.add_point_labels.assert_called_once()
    _, label_texts = view3d.plotter.add_point_labels.call_args.args[:2]
    assert label_texts == ["42"]
    view3d.plotter.add_text.assert_called_once()
    assert view3d.plotter.add_text.call_args.args[0] == "ID"


def test_fit_to_view_empty(app, mock_parser_host):
    """Verify that fit_to_view resets zoom when the scene has no items."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.init_manager.scene.items.return_value = []

    # Mock reset_zoom to verify it gets called
    view3d.reset_zoom = MagicMock()

    view3d.fit_to_view()

    view3d.reset_zoom.assert_called_once()


def test_fit_to_view_with_items(app, mock_parser_host):
    """Verify that fit_to_view calculates bounding box and fits view when scene has items."""
    view3d = _make_view3d(mock_parser_host)

    # Mock items in scene
    mock_item = MagicMock()
    mock_item.isVisible.return_value = True
    from PySide6.QtCore import QRectF

    mock_item.sceneBoundingRect.return_value = QRectF(10, 10, 50, 50)

    mock_parser_host.init_manager.scene.items.return_value = [mock_item]

    # Mock anchors and fitInView
    view_2d = mock_parser_host.init_manager.view_2d
    view_2d.transformationAnchor.return_value = 1
    view_2d.resizeAnchor.return_value = 2

    view3d.fit_to_view()

    view_2d.setTransformationAnchor.assert_called()
    view_2d.setResizeAnchor.assert_called()
    view_2d.fitInView.assert_called_once()


# ---------------------------------------------------------------------------
# Extended tests (use _make_view3d_ext — normal constructor with mock_host)
# ---------------------------------------------------------------------------


def _make_view3d_ext(mock_host):
    """Create a View3DManager using the normal constructor with a mock host."""
    view3d = View3DManager(mock_host)
    view3d._drawing_3d = False
    view3d.current_3d_style = "ball_and_stick"
    view3d.plotter = MagicMock()
    return view3d


@pytest.fixture
def mock_pv():
    """Patch PyVista in view_3d_logic with mesh factories that return mocks."""
    with patch("moleditpy.ui.view_3d_logic.pv") as mock:
        mock_poly = MagicMock()
        mock.PolyData.return_value = mock_poly
        mock_poly.glyph.return_value = MagicMock()
        mock_poly.tube.return_value = MagicMock()

        mock_spline = MagicMock()
        mock.Spline.return_value = mock_spline
        mock_spline.tube.return_value = MagicMock()

        mock.Light.return_value = MagicMock()

        yield mock


def test_add_3d_atom_glyphs_styles(app, mock_parser_host, mock_pv):
    """Verify radii and resolutions for different styles in _add_3d_atom_glyphs."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.MolFromSmiles("C")
    AllChem.EmbedMolecule(mol)
    conf = mol.GetConformer()
    sym = ["C"]
    col = np.array([[0.5, 0.5, 0.5]])
    mesh_props = {"smooth_shading": True}

    view3d._add_3d_atom_glyphs(mol, conf, sym, col, "ball_and_stick", True, mesh_props)
    assert mock_pv.PolyData.call_count >= 1

    mock_poly = mock_pv.PolyData.return_value
    assert "radii" in mock_poly.__setitem__.call_args_list[1][0]
    rad_array = mock_poly.__setitem__.call_args_list[1][0][1]
    assert np.isclose(rad_array[0], 0.51)  # Default VDW for C (1.7 * 0.3)

    mock_pv.PolyData.reset_mock()
    mock_parser_host.init_manager.settings["cpk_atom_scale"] = 1.0
    view3d._add_3d_atom_glyphs(mol, conf, sym, col, "cpk", True, mesh_props)
    rad_array = mock_pv.PolyData.return_value.__setitem__.call_args_list[1][0][1]
    assert rad_array[0] > 1.5

    mock_pv.PolyData.reset_mock()
    mock_parser_host.init_manager.settings["stick_bond_radius"] = 0.15
    view3d._add_3d_atom_glyphs(mol, conf, sym, col, "stick", True, mesh_props)
    rad_array = mock_pv.PolyData.return_value.__setitem__.call_args_list[1][0][1]
    assert np.isclose(rad_array[0], 0.15)


def test_add_3d_atom_glyphs_stick_split(app, mock_parser_host, mock_pv):
    """Verify that terminal multiple bonds lead to atom splitting in stick mode."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.MolFromSmiles("C=C")
    AllChem.EmbedMolecule(mol)
    conf = mol.GetConformer()
    sym = ["C", "C"]
    col = np.array([[0.5, 0.5, 0.5], [0.5, 0.5, 0.5]])
    mesh_props = {"smooth_shading": True}

    view3d.atom_positions_3d = np.array([[0.0, 0.0, 0.0], [1.33, 0.0, 0.0]])

    mock_pv.PolyData.reset_mock()
    view3d._add_3d_atom_glyphs(mol, conf, sym, col, "stick", True, mesh_props)

    assert mock_pv.PolyData.call_count >= 2
    new_positions = mock_pv.PolyData.call_args_list[-1][0][0]
    assert len(new_positions) == 4


def test_add_3d_bond_cylinders_basic(app, mock_parser_host, mock_pv):
    """Verify single, double, and triple bond generation."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.MolFromSmiles("C#CC=CC")
    AllChem.EmbedMolecule(mol)
    conf = mol.GetConformer()
    col = np.array([[0.5, 0.5, 0.5]] * 5)
    mesh_props = {"smooth_shading": True}

    view3d.plotter.add_mesh = MagicMock()

    view3d._add_3d_bond_cylinders(mol, conf, col, "ball_and_stick", mesh_props)

    assert mock_pv.PolyData.call_count >= 1
    points = mock_pv.PolyData.call_args_list[-1][0][0]
    assert len(points) == 14


@pytest.mark.parametrize("style", ["ball_and_stick", "stick", "wireframe"])
@pytest.mark.parametrize(
    "bond_type", [Chem.BondType.DATIVE, Chem.BondType.ZERO, Chem.BondType.HYDROGEN]
)
def test_add_3d_bond_cylinders_draws_other_bond_types(
    app, mock_parser_host, mock_pv, style, bond_type
):
    """Regression: only single, aromatic, double and triple bonds produced
    geometry, so a coordination (dative) bond read from a MOL/SDF file was
    present in the molecule but invisible in 3D. Other types draw as single."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.RWMol()
    mol.AddAtom(Chem.Atom("N"))
    mol.AddAtom(Chem.Atom("Pt"))
    mol.AddBond(0, 1, bond_type)
    conf = Chem.Conformer(2)
    conf.SetAtomPosition(1, (2.05, 0.0, 0.0))
    mol.AddConformer(conf)
    col = np.array([[0.2, 0.2, 1.0], [0.8, 0.8, 0.8]])

    view3d._add_3d_bond_cylinders(
        mol, mol.GetConformer(), col, style, {"smooth_shading": True}
    )

    assert mock_pv.PolyData.call_count >= 1
    points = mock_pv.PolyData.call_args_list[-1][0][0]
    assert len(points) == (2 if style == "ball_and_stick" else 4)
    # Exporters read these keys, so a dative bond must register like a single.
    if style == "ball_and_stick":
        assert "bond_0" in view3d._3d_color_map
    else:
        assert view3d._3d_color_map["bond_0_start"] == [51, 51, 255]
        assert view3d._3d_color_map["bond_0_end"] == [204, 204, 204]


@pytest.mark.parametrize("variant", ["cpk_bond_color", "plugin_override"])
def test_add_3d_bond_cylinders_dative_split_colors(
    app, mock_parser_host, mock_pv, variant
):
    """In ball-and-stick, CPK bond colouring and a plugin colour override
    split a dative bond at its midpoint, exactly as they do a single bond."""
    view3d = _make_view3d_ext(mock_parser_host)
    mol = Chem.RWMol()
    mol.AddAtom(Chem.Atom("N"))
    mol.AddAtom(Chem.Atom("Pt"))
    mol.AddBond(0, 1, Chem.BondType.DATIVE)
    conf = Chem.Conformer(2)
    conf.SetAtomPosition(1, (2.0, 0.0, 0.0))
    mol.AddConformer(conf)
    col = np.array([[0.2, 0.2, 1.0], [0.8, 0.8, 0.8]])
    if variant == "cpk_bond_color":
        mock_parser_host.init_manager.settings["ball_stick_use_cpk_bond_color"] = True
        expected = ([51, 51, 255], [204, 204, 204])
    else:
        view3d._plugin_bond_color_overrides = {0: "#FF0000"}
        expected = ([255, 0, 0], [255, 0, 0])

    view3d._add_3d_bond_cylinders(
        mol, mol.GetConformer(), col, "ball_and_stick", {"smooth_shading": True}
    )

    points = mock_pv.PolyData.call_args_list[-1][0][0]
    assert len(points) == 4
    assert np.allclose(points[1], [1.0, 0.0, 0.0])
    assert view3d._3d_color_map["bond_0_start"] == expected[0]
    assert view3d._3d_color_map["bond_0_end"] == expected[1]


def test_add_3d_bond_cylinders_styles(app, mock_parser_host, mock_pv):
    """Check style-dependent factors (radius/offset factors) in bond drawing."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.MolFromSmiles("C=C")
    AllChem.EmbedMolecule(mol)
    conf = mol.GetConformer()
    col = np.array([[0.5, 0.5, 0.5], [0.5, 0.5, 0.5]])
    mesh_props = {"smooth_shading": True}

    mock_parser_host.init_manager.settings.update(
        {
            "ball_stick_bond_radius": 0.1,
            "ball_stick_double_bond_radius_factor": 0.8,
            "ball_stick_double_bond_offset_factor": 2.0,
        }
    )
    view3d._add_3d_bond_cylinders(mol, conf, col, "ball_and_stick", mesh_props)
    mock_pd = mock_pv.PolyData.return_value
    radii = mock_pd.point_data.__setitem__.call_args_list[0][0][1]
    assert np.allclose(radii, 0.08)

    mock_pv.PolyData.reset_mock()
    mock_pd.point_data.reset_mock()
    mock_parser_host.init_manager.settings.update(
        {
            "stick_bond_radius": 0.15,
            "stick_double_bond_radius_factor": 0.6,
            "stick_double_bond_offset_factor": 1.5,
        }
    )
    view3d._add_3d_bond_cylinders(mol, conf, col, "stick", mesh_props)
    radii = mock_pd.point_data.__setitem__.call_args_list[0][0][1]
    assert np.allclose(radii, 0.09)


def test_add_3d_bond_cylinders_overrides(app, mock_parser_host, mock_pv):
    """Verify plugin bond color overrides."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.MolFromSmiles("CC")
    AllChem.EmbedMolecule(mol)
    conf = mol.GetConformer()
    col = np.array([[1.0, 1.0, 1.0], [1.0, 1.0, 1.0]])
    mesh_props = {"smooth_shading": True}

    view3d._plugin_bond_color_overrides = {0: "#FF0000"}

    view3d._add_3d_bond_cylinders(mol, conf, col, "stick", mesh_props)

    mock_pd = mock_pv.PolyData.return_value
    colors = mock_pd.cell_data.__setitem__.call_args_list[0][0][1]
    assert np.array_equal(colors[0], [255, 0, 0])


def test_add_3d_aromatic_rings(app, mock_parser_host, mock_pv):
    """Verify aromatic torus generation."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.MolFromSmiles("c1ccccc1")
    AllChem.EmbedMolecule(mol)
    view3d.atom_positions_3d = np.array(
        [list(mol.GetConformer().GetAtomPosition(i)) for i in range(6)]
    )

    mock_parser_host.init_manager.settings["display_aromatic_circles_3d"] = True
    view3d.plotter.add_mesh = MagicMock()

    mesh_props = {"smooth_shading": True}
    view3d._add_3d_aromatic_rings(mol, "ball_and_stick", mesh_props)

    assert mock_pv.Spline.call_count == 1
    assert view3d.plotter.add_mesh.call_count == 1


@pytest.mark.parametrize(
    "smiles, circles",
    [("c1ccc2c(c1)-c1ccccc1-2", 2), ("c1ccc2ccccc2c1", 2)],
)
def test_no_aromatic_circle_between_aromatic_rings(
    app, mock_parser_host, mock_pv, smiles, circles
):
    """The four-membered ring of biphenylene has aromatic atoms, not bonds."""
    view3d = _make_view3d_ext(mock_parser_host)
    mol = Chem.MolFromSmiles(smiles)
    AllChem.EmbedMolecule(mol, randomSeed=1)
    view3d.atom_positions_3d = mol.GetConformer().GetPositions()
    mock_parser_host.init_manager.settings["display_aromatic_circles_3d"] = True
    view3d._add_3d_aromatic_rings(mol, "ball_and_stick", {})
    assert mock_pv.Spline.call_count == circles


def test_calculate_double_bond_offset(app, mock_parser_host):
    """Verify neighbor-based plane calculation for double bond offset."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.MolFromSmiles("C=C(C)C")
    AllChem.EmbedMolecule(mol)
    conf = mol.GetConformer()
    bond = mol.GetBondWithIdx(0)

    offset = view3d._calculate_double_bond_offset(mol, bond, conf)
    assert len(offset) == 3
    assert np.isclose(np.linalg.norm(offset), 1.0)


def test_show_ez_labels_3d(app, mock_parser_host):
    """Verify EZ label detection and discrepancy marking."""
    view3d = _make_view3d_ext(mock_parser_host)

    mol = Chem.MolFromSmiles("C/C=C/C")
    AllChem.EmbedMolecule(mol)

    view3d.plotter.add_point_labels = MagicMock()

    view3d.show_ez_labels_3d(mol)

    args, kwargs = view3d.plotter.add_point_labels.call_args
    assert "E" in args[1]

    mock_parser_host.state_manager.data.bonds = {(1, 2): {"stereo": 3}}
    for i, atom in enumerate(mol.GetAtoms()):
        atom.SetIntProp("_original_atom_id", i)

    # A 2D label that disagrees used to turn the 3D label into "?"; the label
    # now always shows the real 3D configuration.
    view3d.plotter.add_point_labels.reset_mock()
    view3d.show_ez_labels_3d(mol)
    args, kwargs = view3d.plotter.add_point_labels.call_args
    assert args[1] == ["E"]


def test_chiral_labels_logic(app, mock_parser_host, mock_pv):
    """Verify chiral label toggling and update."""
    view3d = _make_view3d_ext(mock_parser_host)
    mock_parser_host.statusBar.return_value = MagicMock()
    view3d.plotter = MagicMock()

    mol = Chem.MolFromSmiles("C[C@H](F)Cl")
    AllChem.EmbedMolecule(mol)
    for i, atom in enumerate(mol.GetAtoms()):
        atom.SetIntProp("_original_atom_id", i + 1)

    view3d.plotter = MagicMock()
    view3d.host.view_3d_manager = view3d
    view3d.current_mol = mol

    view3d.plotter.add_point_labels = MagicMock()

    view3d.toggle_chiral_labels_display(True)
    assert view3d.show_chiral_labels is True

    atom_item = MagicMock()
    mock_parser_host.state_manager.data.atoms = {2: {"symbol": "C"}}
    mock_parser_host.init_manager.scene.atom_items[2] = atom_item

    with patch(
        "moleditpy.ui.view_3d_logic.stereocenter_labels", return_value=[(1, "S")]
    ):
        view3d.update_chiral_labels()
        assert atom_item.chiral_label == "S"


def test_color_overrides(app, mock_parser_host, mock_pv):
    """Verify color override API functions."""
    view3d = _make_view3d_ext(mock_parser_host)
    view3d.draw_molecule_3d = MagicMock()
    view3d.current_mol = Chem.MolFromSmiles("C")

    view3d.update_bond_color_override(0, "#FF0000")
    assert view3d._plugin_bond_color_overrides[0] == "#FF0000"
    view3d.draw_molecule_3d.assert_called()

    view3d.update_atom_color_override(0, "#00FF00")
    assert view3d._plugin_color_overrides[0] == "#00FF00"
    assert view3d.draw_molecule_3d.call_count == 2


# ---------------------------------------------------------------------------
# plotter property / cleanup / style switching
# ---------------------------------------------------------------------------


def test_plotter_property_roundtrip(mock_parser_host):
    """The plotter property returns what was assigned, including None."""
    view3d = _make_view3d(mock_parser_host)
    sentinel = MagicMock()
    view3d.plotter = sentinel
    assert view3d.plotter is sentinel
    view3d.plotter = None
    assert view3d.plotter is None


def test_cleanup_clears_and_closes_plotter(mock_parser_host):
    """cleanup() clears and closes the plotter and drops the current molecule."""
    view3d = _make_view3d(mock_parser_host)
    plotter = MagicMock()
    view3d.plotter = plotter
    view3d.current_mol = MagicMock()
    view3d.cleanup()
    plotter.clear.assert_called_once()
    plotter.close.assert_called_once()
    assert view3d.current_mol is None


def test_cleanup_without_plotter(mock_parser_host):
    """cleanup() with no plotter still drops the current molecule without raising."""
    view3d = _make_view3d(mock_parser_host)
    view3d.plotter = None
    view3d.current_mol = MagicMock()
    view3d.cleanup()  # must not raise
    assert view3d.current_mol is None


def test_set_3d_style_same_style_is_noop(mock_parser_host):
    """Selecting the active 3D style again changes nothing, not even the 3D selection."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_3d_style = "stick"
    view3d.set_3d_style("stick")
    mock_parser_host.edit_3d_manager.clear_3d_selection.assert_not_called()


def test_set_3d_style_disables_edit_modes_and_redraws(mock_parser_host):
    """A style change leaves measurement and 3D edit modes, clears the selection and redraws."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_3d_style = "ball_and_stick"
    view3d.current_mol = MagicMock()
    view3d.draw_molecule_3d = MagicMock()
    mock_parser_host.edit_3d_manager.measurement_mode = True
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = True

    view3d.set_3d_style("stick")

    mock_parser_host.init_manager.measurement_action.setChecked.assert_called_with(
        False
    )
    mock_parser_host.edit_3d_manager.toggle_measurement_mode.assert_called_once_with(
        False
    )
    mock_parser_host.ui_manager.toggle_3d_edit_mode.assert_called_once_with(False)
    mock_parser_host.edit_3d_manager.clear_3d_selection.assert_called_once()
    assert view3d.current_3d_style == "stick"
    view3d.draw_molecule_3d.assert_called_once_with(view3d.current_mol)


def test_set_3d_style_without_molecule_skips_redraw(mock_parser_host):
    """A style change with no molecule loaded records the style but draws nothing."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_3d_style = "ball_and_stick"
    view3d.current_mol = None
    view3d.draw_molecule_3d = MagicMock()
    mock_parser_host.edit_3d_manager.measurement_mode = False
    mock_parser_host.edit_3d_manager.is_3d_edit_mode = False

    view3d.set_3d_style("stick")

    view3d.draw_molecule_3d.assert_not_called()


def test_draw_molecule_3d_uses_plugin_custom_style(mock_parser_host):
    """A plugin-registered 3D style draws through its callback instead of the standard path."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_3d_style = "plugin_style"
    handler = MagicMock()
    mock_parser_host.plugin_manager.custom_3d_styles = {
        "plugin_style": {"callback": handler}
    }
    view3d.draw_standard_3d_style = MagicMock()
    mol = MagicMock()

    view3d.draw_molecule_3d(mol)

    handler.assert_called_once_with(mock_parser_host, mol)
    view3d.draw_standard_3d_style.assert_not_called()


def test_draw_molecule_3d_broken_plugin_falls_back_to_standard(
    mock_parser_host,
):
    """A plugin style callback that raises falls back to the standard drawing."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_3d_style = "plugin_style"
    mock_parser_host.plugin_manager.custom_3d_styles = {
        "plugin_style": {"callback": MagicMock(side_effect=RuntimeError("bug"))}
    }
    view3d.draw_standard_3d_style = MagicMock()
    mol = MagicMock()

    view3d.draw_molecule_3d(mol)

    view3d.draw_standard_3d_style.assert_called_once_with(mol)


@pytest.mark.parametrize("registered", [True, False])
def test_failed_or_missing_plugin_style_draws_ball_and_stick(
    mock_parser_host, registered
):
    """The standard drawing knew no bonds for the name of a plugin style."""
    view3d = _make_view3d(mock_parser_host)
    view3d.plotter = MagicMock()
    view3d.current_3d_style = "plugin_style"
    broken = {"callback": MagicMock(side_effect=RuntimeError("bug"))}
    mock_parser_host.plugin_manager.custom_3d_styles = (
        {"plugin_style": broken} if registered else {}
    )
    view3d._add_3d_bond_cylinders = MagicMock()
    view3d._add_3d_aromatic_rings = MagicMock()
    mol = Chem.MolFromSmiles("CCO")
    AllChem.EmbedMolecule(mol)

    with patch("moleditpy.ui.view_3d_logic.pv"):
        view3d.draw_molecule_3d(mol)

    assert view3d._add_3d_bond_cylinders.call_args[0][3] == "ball_and_stick"


def test_draw_molecule_3d_standard_when_style_not_custom(mock_parser_host):
    """A built-in style is drawn by draw_standard_3d_style."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_3d_style = "ball_and_stick"
    mock_parser_host.plugin_manager.custom_3d_styles = {}
    view3d.draw_standard_3d_style = MagicMock()
    mol = MagicMock()

    view3d.draw_molecule_3d(mol)

    view3d.draw_standard_3d_style.assert_called_once_with(mol)


@pytest.mark.parametrize("style", ["ball_and_stick", "plugin_style", "broken_style"])
def test_draw_molecule_3d_calls_after_draw_handlers_once(mock_parser_host, style):
    """Every style, a failing one included, reports the drawn molecule at its end."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_3d_style = style
    steps = []
    manager = mock_parser_host.plugin_manager
    manager.custom_3d_styles = {
        "plugin_style": {"callback": lambda _mw, _mol: steps.append("plugin")},
        "broken_style": {"callback": MagicMock(side_effect=RuntimeError("bug"))},
    }
    manager.invoke_after_draw_handlers = steps.append
    view3d.draw_standard_3d_style = lambda _mol: steps.append("standard")
    mol = MagicMock()

    view3d.draw_molecule_3d(mol)

    assert steps == ["plugin" if style == "plugin_style" else "standard", mol]


def test_after_draw_handler_that_draws_again_does_not_loop(mock_parser_host):
    """A draw from inside a handler is carried out but not reported again."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.plugin_manager.custom_3d_styles = {}
    view3d.draw_standard_3d_style = MagicMock()
    invoke = MagicMock(side_effect=view3d.draw_molecule_3d)
    mock_parser_host.plugin_manager.invoke_after_draw_handlers = invoke
    mol = MagicMock()

    view3d.draw_molecule_3d(mol)
    assert view3d.draw_standard_3d_style.call_count == 2
    invoke.assert_called_once_with(mol)

    invoke.side_effect = None
    view3d.draw_molecule_3d(mol)
    assert invoke.call_count == 2


def test_draw_inside_a_draw_is_left_to_the_outer_one(mock_parser_host):
    """An overlapping draw is skipped, so it does not report a drawn molecule."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.plugin_manager.custom_3d_styles = {}
    invoke = mock_parser_host.plugin_manager.invoke_after_draw_handlers = MagicMock()
    view3d._drawing_3d = True

    view3d.draw_molecule_3d(MagicMock())

    invoke.assert_not_called()


# ---------------------------------------------------------------------------
# Chiral labels
# ---------------------------------------------------------------------------


def test_toggle_chiral_labels_on_redraws_and_reports(mock_parser_host):
    """Turning chiral labels on redraws the molecule and reports it in the status bar."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = MagicMock()
    view3d.draw_molecule_3d = MagicMock()

    view3d.toggle_chiral_labels_display(True)

    assert view3d.show_chiral_labels is True
    view3d.draw_molecule_3d.assert_called_once()
    assert any(
        "Chiral labels" in str(c.args[0])
        for c in mock_parser_host.statusBar().showMessage.call_args_list
    )


def test_toggle_chiral_labels_off_reports_disabled(mock_parser_host):
    """Turning chiral labels off with no molecule reports 'Chiral labels disabled.'."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = None
    view3d.toggle_chiral_labels_display(False)
    assert view3d.show_chiral_labels is False
    assert any(
        "Chiral labels disabled." in str(c.args[0])
        for c in mock_parser_host.statusBar().showMessage.call_args_list
    )


def test_update_chiral_labels_disabled_clears_items(mock_parser_host):
    """With chiral labels off, every 2D atom item loses its R/S label."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_chiral_labels = False
    item = MagicMock()
    item.chiral_label = "R"
    mock_parser_host.init_manager.scene.atom_items = {1: item}

    view3d.update_chiral_labels()

    assert item.chiral_label is None
    mock_parser_host.init_manager.scene.update.assert_called()


def test_update_chiral_labels_assigns_r_or_s(mock_parser_host):
    """A real stereocenter gets an R or S label on its 2D atom item via _original_atom_id."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_chiral_labels = True

    mol = Chem.MolFromSmiles("[C@H](F)(Cl)Br")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    for atom in mol.GetAtoms():
        atom.SetIntProp("_original_atom_id", atom.GetIdx() + 100)
    view3d.current_mol = mol

    items = {
        idx + 100: MagicMock(chiral_label=None) for idx in range(mol.GetNumAtoms())
    }
    mock_parser_host.init_manager.scene.atom_items = items

    view3d.update_chiral_labels()

    labels = {i.chiral_label for i in items.values()}
    assert labels & {"R", "S"}, f"expected a chiral label, got {labels}"


# ---------------------------------------------------------------------------
# Atom info display
# ---------------------------------------------------------------------------


def test_toggle_atom_info_same_mode_turns_off(mock_parser_host):
    """Choosing the active atom info mode again turns the display off and unchecks its menus."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = "rdkit_index"
    view3d.clear_all_atom_info_labels = MagicMock()

    view3d.toggle_atom_info_display("rdkit_index")

    assert view3d.atom_info_display_mode is None
    mock_parser_host.init_manager.show_index_action.setChecked.assert_called_with(False)
    mock_parser_host.init_manager.atom_index_base_menu.setEnabled.assert_called_with(
        False
    )
    assert any(
        "Atom info display disabled." in str(c.args[0])
        for c in mock_parser_host.statusBar().showMessage.call_args_list
    )


def test_toggle_atom_info_new_index_mode_enables_base_menu(mock_parser_host):
    """Switching to an index mode checks its action, enables the 0/1 base menu and draws labels."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = None
    view3d.clear_all_atom_info_labels = MagicMock()
    view3d.show_all_atom_info = MagicMock()

    view3d.toggle_atom_info_display("rdkit_index")

    assert view3d.atom_info_display_mode == "rdkit_index"
    mock_parser_host.init_manager.show_index_action.setChecked.assert_called_with(True)
    mock_parser_host.init_manager.show_atom_symbol_action.setChecked.assert_called_with(
        False
    )
    mock_parser_host.init_manager.atom_index_base_menu.setEnabled.assert_called_with(
        True
    )
    view3d.show_all_atom_info.assert_called_once()
    view3d.plotter.render.assert_called_once()


def test_toggle_atom_info_symbol_mode_disables_base_menu(mock_parser_host):
    """Symbol mode disables the index base menu and reports the mode."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = None
    view3d.clear_all_atom_info_labels = MagicMock()
    view3d.show_all_atom_info = MagicMock()

    view3d.toggle_atom_info_display("symbol")

    mock_parser_host.init_manager.atom_index_base_menu.setEnabled.assert_called_with(
        False
    )
    assert any(
        "Displaying: Element Symbol" in str(c.args[0])
        for c in mock_parser_host.statusBar().showMessage.call_args_list
    )


def test_set_atom_index_base_syncs_checkmarks(mock_parser_host):
    """Setting the index base updates the 0-based / 1-based menu checkmarks."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = None
    view3d.set_atom_index_base(1)
    assert view3d.atom_index_base == 1
    mock_parser_host.init_manager.atom_index_base_0_action.setChecked.assert_called_with(
        False
    )
    mock_parser_host.init_manager.atom_index_base_1_action.setChecked.assert_called_with(
        True
    )


def test_set_atom_index_base_refreshes_active_index_labels(mock_parser_host):
    """Changing the base while an index mode is shown redraws the labels."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = "xyz_index"
    view3d.clear_all_atom_info_labels = MagicMock()
    view3d.show_all_atom_info = MagicMock()

    view3d.set_atom_index_base(0)

    view3d.clear_all_atom_info_labels.assert_called_once()
    view3d.show_all_atom_info.assert_called_once()
    view3d.plotter.render.assert_called_once()


# ---------------------------------------------------------------------------
# Molecule kind detection + menu state
# ---------------------------------------------------------------------------


def test_is_xyz_derived_molecule_detects_property(mock_parser_host):
    """An atom carrying xyz_unique_id marks the molecule as XYZ-derived."""
    view3d = _make_view3d(mock_parser_host)
    mol = Chem.MolFromSmiles("C")
    mol.GetAtomWithIdx(0).SetProp("xyz_unique_id", "7")
    view3d.current_mol = mol
    assert view3d.is_xyz_derived_molecule() is True


def test_is_xyz_derived_molecule_false_cases(mock_parser_host):
    """No molecule, or one without xyz_unique_id, is not XYZ-derived."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = None
    assert view3d.is_xyz_derived_molecule() is False
    view3d.current_mol = Chem.MolFromSmiles("C")
    assert view3d.is_xyz_derived_molecule() is False


def test_has_original_atom_ids(mock_parser_host):
    """has_original_atom_ids() is true once any atom carries _original_atom_id."""
    view3d = _make_view3d(mock_parser_host)
    mol = Chem.MolFromSmiles("CC")
    view3d.current_mol = mol
    assert view3d.has_original_atom_ids() is False
    mol.GetAtomWithIdx(1).SetIntProp("_original_atom_id", 5)
    assert view3d.has_original_atom_ids() is True


def test_update_atom_id_menu_state_enables_matching_actions(mock_parser_host):
    """For an XYZ-derived molecule, XYZ index is enabled and original ID is not."""
    view3d = _make_view3d(mock_parser_host)
    mol = Chem.MolFromSmiles("C")
    mol.GetAtomWithIdx(0).SetProp("xyz_unique_id", "1")
    view3d.current_mol = mol

    view3d.update_atom_id_menu_state()

    mock_parser_host.init_manager.show_original_id_action.setEnabled.assert_called_with(
        False
    )
    mock_parser_host.init_manager.show_xyz_index_action.setEnabled.assert_called_with(
        True
    )


# ---------------------------------------------------------------------------
# Zoom / fit / hover
# ---------------------------------------------------------------------------


def test_zoom_in_and_out_scale_view(mock_parser_host):
    """Zoom in and out scale the 2D view by 1.2 and its inverse."""
    view3d = _make_view3d(mock_parser_host)
    view3d.zoom_in()
    mock_parser_host.init_manager.view_2d.scale.assert_called_with(1.2, 1.2)
    view3d.zoom_out()
    mock_parser_host.init_manager.view_2d.scale.assert_called_with(1 / 1.2, 1 / 1.2)


def test_reset_zoom_sets_075_transform(mock_parser_host):
    """Reset zoom sets the 2D view transform to 0.75 scale."""
    view3d = _make_view3d(mock_parser_host)
    view3d.reset_zoom()
    transform = mock_parser_host.init_manager.view_2d.setTransform.call_args.args[0]
    assert transform.m11() == 0.75
    assert transform.m22() == 0.75


def test_fit_to_view_empty_scene_resets_zoom(mock_parser_host):
    """Fit to view on an empty scene falls back to reset zoom."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.init_manager.scene.items.return_value = []
    view3d.reset_zoom = MagicMock()
    view3d.fit_to_view()
    view3d.reset_zoom.assert_called_once()


def test_fit_to_view_fits_visible_items(mock_parser_host):
    """Fit to view fits the visible items' bounds plus 10% padding."""
    from PySide6.QtCore import QRectF

    view3d = _make_view3d(mock_parser_host)
    item = MagicMock()
    item.isVisible.return_value = True
    item.sceneBoundingRect.return_value = QRectF(0, 0, 100, 50)
    mock_parser_host.init_manager.scene.items.return_value = [item]
    view3d.reset_zoom = MagicMock()

    view3d.fit_to_view()

    view3d.reset_zoom.assert_not_called()
    mock_parser_host.init_manager.view_2d.fitInView.assert_called_once()
    padded = mock_parser_host.init_manager.view_2d.fitInView.call_args.args[0]
    assert padded.width() == pytest.approx(110.0)  # 10% padding
    assert padded.height() == pytest.approx(55.0)


def test_fit_to_view_after_view_deleted_is_a_no_op(mock_parser_host):
    """A deferred fit landing after window teardown does nothing and raises nothing."""
    from PySide6.QtCore import QRectF

    view3d = _make_view3d(mock_parser_host)
    item = MagicMock()
    item.isVisible.return_value = True
    item.sceneBoundingRect.return_value = QRectF(0, 0, 100, 50)
    mock_parser_host.init_manager.scene.items.return_value = [item]
    view_2d = mock_parser_host.init_manager.view_2d
    deleted = RuntimeError("wrapped C/C++ object of type ZoomableView has been deleted")
    view_2d.transformationAnchor.side_effect = deleted
    view_2d.setTransformationAnchor.side_effect = deleted

    view3d.reset_zoom = MagicMock()

    view3d.fit_to_view()
    view_2d.fitInView.assert_not_called()

    # The empty-scene path would reset the zoom on the deleted view.
    mock_parser_host.init_manager.scene.items.return_value = []
    view3d.fit_to_view()
    view3d.reset_zoom.assert_not_called()


def test_setup_3d_hover_only_refreshes_when_mode_active(mock_parser_host):
    """setup_3d_hover() redraws atom info only when a display mode is active."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_all_atom_info = MagicMock()
    view3d.atom_info_display_mode = None
    view3d.setup_3d_hover()
    view3d.show_all_atom_info.assert_not_called()
    view3d.atom_info_display_mode = "symbol"
    view3d.setup_3d_hover()
    view3d.show_all_atom_info.assert_called_once()


# ---------------------------------------------------------------------------
# Plugin color overrides
# ---------------------------------------------------------------------------


def test_update_atom_color_override_set_and_clear(mock_parser_host):
    """A single atom override is stored, removed with None, and redraws each time."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = MagicMock()
    view3d.draw_molecule_3d = MagicMock()

    view3d.update_atom_color_override(2, "#ff0000")
    assert view3d._plugin_color_overrides == {2: "#ff0000"}
    view3d.update_atom_color_override(2, None)
    assert view3d._plugin_color_overrides == {}
    assert view3d.draw_molecule_3d.call_count == 2


def test_update_bond_color_override_set_and_clear(mock_parser_host):
    """A single bond override is stored and removed; nothing is drawn with no molecule."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = None
    view3d.draw_molecule_3d = MagicMock()

    view3d.update_bond_color_override(1, "#00ff00")
    assert view3d._plugin_bond_color_overrides == {1: "#00ff00"}
    view3d.update_bond_color_override(1, None)
    assert view3d._plugin_bond_color_overrides == {}
    view3d.draw_molecule_3d.assert_not_called()  # no molecule loaded


def test_update_atom_color_overrides_batch_redraws_once(mock_parser_host):
    """A batch of atom overrides is applied, None removes one, others are kept, one redraw."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = MagicMock()
    view3d.draw_molecule_3d = MagicMock()
    view3d._plugin_color_overrides = {0: "#111111", 5: "#555555"}

    colors = dict.fromkeys(range(1, 200), "#ff0000")
    colors[5] = None
    view3d.update_atom_color_overrides(colors)

    assert view3d._plugin_color_overrides[0] == "#111111"
    assert view3d._plugin_color_overrides[1] == "#ff0000"
    assert 5 not in view3d._plugin_color_overrides
    view3d.draw_molecule_3d.assert_called_once_with(view3d.current_mol)


def test_update_bond_color_overrides_batch_redraws_once(mock_parser_host):
    """240 bond overrides apply with a single redraw, and None removes an existing one."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = MagicMock()
    view3d.draw_molecule_3d = MagicMock()
    view3d._plugin_bond_color_overrides = {3: "#333333"}

    colors = dict.fromkeys(range(240), "#00ff00")
    colors[3] = None
    view3d.update_bond_color_overrides(colors)

    assert len(view3d._plugin_bond_color_overrides) == 239
    assert 3 not in view3d._plugin_bond_color_overrides
    view3d.draw_molecule_3d.assert_called_once_with(view3d.current_mol)


def test_update_color_overrides_batch_without_molecule(mock_parser_host):
    """Batch overrides are stored even with no molecule loaded, without drawing."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = None
    view3d.draw_molecule_3d = MagicMock()

    view3d.update_atom_color_overrides({1: "#ff0000"})
    view3d.update_bond_color_overrides({1: "#00ff00"})

    assert view3d._plugin_color_overrides == {1: "#ff0000"}
    assert view3d._plugin_bond_color_overrides == {1: "#00ff00"}
    view3d.draw_molecule_3d.assert_not_called()


# ---------------------------------------------------------------------------
# show_all_atom_info — per-mode label building
# ---------------------------------------------------------------------------


def _labels_view(mock_parser_host, mode, mol=None, base=0):
    """A View3DManager with two atom positions, set up to draw labels in *mode*."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = mode
    view3d.atom_index_base = base
    view3d.atom_positions_3d = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype=float)
    view3d.current_mol = mol
    view3d.plotter = MagicMock()
    return view3d


def _label_calls(view3d):
    """Return {name: texts} for every add_point_labels call."""
    calls = {}
    for c in view3d.plotter.add_point_labels.call_args_list:
        calls[c.kwargs["name"]] = list(c.args[1])
    return calls


def test_show_all_atom_info_noop_without_mode(mock_parser_host):
    """No atom info mode means no labels are drawn."""
    view3d = _labels_view(mock_parser_host, None)
    view3d.show_all_atom_info()
    view3d.plotter.add_point_labels.assert_not_called()


def test_show_all_atom_info_noop_without_positions(mock_parser_host):
    """No 3D atom positions means no labels are drawn."""
    view3d = _labels_view(mock_parser_host, "rdkit_index")
    view3d.atom_positions_3d = None
    view3d.show_all_atom_info()
    view3d.plotter.add_point_labels.assert_not_called()


def test_show_all_atom_info_rdkit_index_respects_base(mock_parser_host):
    """RDKit index labels honor the 1-based setting and draw the RDKit legend."""
    view3d = _labels_view(mock_parser_host, "rdkit_index", base=1)
    view3d.show_all_atom_info()
    calls = _label_calls(view3d)
    assert calls == {"atom_labels_rdkit": ["1", "2"]}
    # Legend for RDKit-index labels is drawn and tracked
    assert view3d.atom_label_legend_names == ["legend_rdkit"]
    assert view3d.plotter.add_text.call_args.args[0] == "RDKit"


def test_show_all_atom_info_original_id_only_labels_tagged_atoms(
    mock_parser_host,
):
    """Original-ID mode labels only atoms that carry _original_atom_id."""
    mol = Chem.MolFromSmiles("CC")
    mol.GetAtomWithIdx(1).SetIntProp("_original_atom_id", 42)
    view3d = _labels_view(mock_parser_host, "original_id", mol=mol)
    view3d.show_all_atom_info()
    calls = _label_calls(view3d)
    assert calls == {"atom_labels_id": ["42"]}
    assert view3d.atom_label_legend_names == ["legend_id"]


def test_show_all_atom_info_xyz_index_mixes_with_rdkit_fallback(
    mock_parser_host,
):
    """XYZ index mode labels tagged atoms and falls back to RDKit indices for the rest."""
    mol = Chem.MolFromSmiles("CC")
    mol.GetAtomWithIdx(0).SetIntProp("xyz_unique_id", 10)
    view3d = _labels_view(mock_parser_host, "xyz_index", mol=mol, base=1)
    view3d.show_all_atom_info()
    calls = _label_calls(view3d)
    assert calls["atom_labels_xyz"] == ["11"]  # 10 + base 1
    assert calls["atom_labels_rdkit"] == ["2"]  # untagged atom falls back
    assert set(view3d.atom_label_legend_names) == {"legend_rdkit", "legend_xyz"}


def test_show_all_atom_info_coords_formats_positions(mock_parser_host):
    """Coordinate mode prints each position to two decimals, with no legend."""
    view3d = _labels_view(mock_parser_host, "coords")
    view3d.show_all_atom_info()
    calls = _label_calls(view3d)
    assert calls["atom_labels_other"] == [
        "(1.00,2.00,3.00)",
        "(4.00,5.00,6.00)",
    ]
    assert view3d.atom_label_legend_names == []  # no legend for coords


def test_show_all_atom_info_symbol_mode(mock_parser_host):
    """Symbol mode labels each atom with its element symbol."""
    mol = Chem.MolFromSmiles("CO")
    view3d = _labels_view(mock_parser_host, "symbol", mol=mol)
    view3d.show_all_atom_info()
    assert _label_calls(view3d)["atom_labels_other"] == ["C", "O"]


def test_show_all_atom_info_symbol_mode_without_mol_uses_placeholder(
    mock_parser_host,
):
    """Symbol mode with no molecule labels every position '?'."""
    view3d = _labels_view(mock_parser_host, "symbol", mol=None)
    view3d.show_all_atom_info()
    assert _label_calls(view3d)["atom_labels_other"] == ["?", "?"]


# ---------------------------------------------------------------------------
# clear_all_atom_info_labels
# ---------------------------------------------------------------------------


def test_clear_labels_removes_list_of_actors_and_legends(mock_parser_host):
    """Clearing removes every label actor and legend and resets the tracking state."""
    view3d = _make_view3d(mock_parser_host)
    actor_a, actor_b = MagicMock(), MagicMock()
    view3d.current_atom_info_labels = [actor_a, actor_b]
    view3d.atom_label_legend_names = ["legend_rdkit", "legend_xyz"]

    view3d.clear_all_atom_info_labels()

    removed = [c.args[0] for c in view3d.plotter.remove_actor.call_args_list]
    assert actor_a in removed and actor_b in removed
    assert "legend_rdkit" in removed and "legend_xyz" in removed
    assert view3d.current_atom_info_labels is None
    assert view3d.atom_label_legend_names == []


def test_clear_labels_handles_single_actor(mock_parser_host):
    """A single label actor (not a list) is removed too."""
    view3d = _make_view3d(mock_parser_host)
    actor = MagicMock()
    view3d.current_atom_info_labels = actor

    view3d.clear_all_atom_info_labels()

    view3d.plotter.remove_actor.assert_any_call(actor)
    assert view3d.current_atom_info_labels is None


def test_clear_labels_survives_remove_actor_failure(mock_parser_host):
    """A remove_actor failure does not stop the label state from being reset."""
    view3d = _make_view3d(mock_parser_host)
    view3d.plotter.remove_actor.side_effect = RuntimeError("actor gone")
    view3d.current_atom_info_labels = [MagicMock()]
    view3d.atom_label_legend_names = ["legend_rdkit"]

    view3d.clear_all_atom_info_labels()  # must not raise

    assert view3d.current_atom_info_labels is None
    assert view3d.atom_label_legend_names == []


# ---------------------------------------------------------------------------
# apply_3d_settings
# ---------------------------------------------------------------------------


def _settings_view(mock_host, **settings):
    """A View3DManager whose host settings are updated with *settings*."""
    view3d = _make_view3d(mock_host)
    mock_host.init_manager.settings.update(settings)
    view3d.axes_widget = None
    return view3d


def test_apply_3d_settings_orthographic_sets_parallel_projection(mock_parser_host):
    """Orthographic projection turns on parallel projection on the active camera."""
    view3d = _settings_view(
        mock_parser_host, projection_mode="Orthographic", show_3d_axes=False
    )
    cam = MagicMock()
    view3d.plotter.renderer.GetActiveCamera.return_value = cam

    with patch.object(view3d, "draw_molecule_3d"):
        view3d.apply_3d_settings(redraw=False)

    cam.SetParallelProjection.assert_called_once_with(True)


def test_apply_3d_settings_hides_axes_when_disabled(mock_parser_host):
    """With 3D axes off the axes are hidden, and the background color is applied."""
    view3d = _settings_view(
        mock_parser_host, show_3d_axes=False, background_color="#222222"
    )
    with patch.object(view3d, "draw_molecule_3d"):
        view3d.apply_3d_settings(redraw=False)

    view3d.plotter.hide_axes.assert_called_once()
    view3d.plotter.set_background.assert_called_with("#222222")


def test_apply_3d_settings_redraw_true_draws_molecule(mock_parser_host):
    """redraw=True redraws the current molecule."""
    view3d = _settings_view(mock_parser_host, show_3d_axes=False)
    view3d.current_mol = MagicMock()
    with patch.object(view3d, "draw_molecule_3d") as draw:
        view3d.apply_3d_settings(redraw=True)
    draw.assert_called_once_with(view3d.current_mol)


def test_apply_3d_settings_redraw_false_skips_draw(mock_parser_host):
    """redraw=False applies settings without redrawing."""
    view3d = _settings_view(mock_parser_host, show_3d_axes=False)
    with patch.object(view3d, "draw_molecule_3d") as draw:
        view3d.apply_3d_settings(redraw=False)
    draw.assert_not_called()


def test_apply_3d_settings_resets_camera_only_once(mock_parser_host):
    """The camera is reset on the first apply only, not on later ones."""
    view3d = _settings_view(mock_parser_host, show_3d_axes=False)
    with patch.object(view3d, "draw_molecule_3d"):
        view3d.apply_3d_settings(redraw=False)
        assert view3d._camera_initialized is True
        view3d.plotter.reset_camera.reset_mock()
        view3d.apply_3d_settings(redraw=False)
    view3d.plotter.reset_camera.assert_not_called()


def test_apply_3d_settings_axes_on_builds_orientation_widget(mock_parser_host):
    """With 3D axes on, an orientation marker widget is created."""
    view3d = _settings_view(
        mock_parser_host, show_3d_axes=True, background_color="#000000"
    )
    with (
        patch.object(view3d, "draw_molecule_3d"),
        patch("moleditpy.ui.view_3d_logic.vtk") as mock_vtk,
    ):
        view3d.apply_3d_settings(redraw=False)

    mock_vtk.vtkOrientationMarkerWidget.assert_called_once()
    assert view3d.axes_widget is not None


def test_apply_3d_settings_axes_widget_uses_vtk_interactor(mock_parser_host):
    """The widget is attached to the VTK interactor, not the Qt widget.

    VTK rejects plotter.interactor (the Qt widget) with a TypeError, which
    left the axes undrawn.
    """
    view3d = _settings_view(mock_parser_host, show_3d_axes=True)
    with (
        patch.object(view3d, "draw_molecule_3d"),
        patch("moleditpy.ui.view_3d_logic.vtk") as mock_vtk,
    ):
        view3d.apply_3d_settings(redraw=False)

    widget = mock_vtk.vtkOrientationMarkerWidget.return_value
    widget.SetInteractor.assert_called_once_with(view3d.plotter.iren.interactor)
    widget.SetEnabled.assert_called_once_with(True)


def test_apply_3d_settings_failed_axes_setup_leaves_no_widget(mock_parser_host):
    """A failed setup does not publish a half-built widget.

    Otherwise the next apply calls SetEnabled(False) on a widget with no
    interactor, and VTK logs "The interactor must be set prior to
    enabling/disabling widget".
    """
    view3d = _settings_view(mock_parser_host, show_3d_axes=True)
    with (
        patch.object(view3d, "draw_molecule_3d"),
        patch("moleditpy.ui.view_3d_logic.vtk") as mock_vtk,
    ):
        widget = mock_vtk.vtkOrientationMarkerWidget.return_value
        widget.SetInteractor.side_effect = TypeError("SetInteractor argument 1")
        view3d.apply_3d_settings(redraw=False)
        assert view3d.axes_widget is None

        view3d.apply_3d_settings(redraw=False)

    widget.SetEnabled.assert_not_called()


# ---------------------------------------------------------------------------
# update_chiral_labels / toggle_chiral_labels_display
# ---------------------------------------------------------------------------


def _scene_with_atom_items(mock_host, atom_ids):
    """Put mock 2D atom items with a stale chiral label into the host scene."""
    items = {}
    for aid in atom_ids:
        it = MagicMock()
        it.chiral_label = "STALE"
        items[aid] = it
    mock_host.init_manager.scene.atom_items = items
    return items


def test_update_chiral_labels_clears_when_disabled(mock_parser_host):
    """With chiral labels off, stale labels are cleared and the scene repainted."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_chiral_labels = False
    items = _scene_with_atom_items(mock_parser_host, [1, 2])

    view3d.update_chiral_labels()

    assert all(it.chiral_label is None for it in items.values())
    mock_parser_host.init_manager.scene.update.assert_called()


def test_update_chiral_labels_returns_when_no_current_mol(mock_parser_host):
    """With no 3D molecule, stale chiral labels are cleared and none assigned."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_chiral_labels = True
    view3d.current_mol = None
    items = _scene_with_atom_items(mock_parser_host, [1])

    view3d.update_chiral_labels()

    assert items[1].chiral_label is None


def test_update_chiral_labels_assigns_rs_to_matching_items(mock_parser_host):
    """The stereocenter's R/S lands on the 2D item matching its _original_atom_id."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_chiral_labels = True
    mol = Chem.MolFromSmiles("C[C@H](N)O")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=7)
    # Tag the stereocenter (atom idx 1) with an editor id
    mol.GetAtomWithIdx(1).SetIntProp("_original_atom_id", 55)
    view3d.current_mol = mol
    items = _scene_with_atom_items(mock_parser_host, [55])

    view3d.update_chiral_labels()

    assert items[55].chiral_label in ("R", "S")


def test_toggle_chiral_labels_display_on_redraws_and_reports(mock_parser_host):
    """Enabling chiral labels redraws and reports it in the status bar."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = MagicMock()
    with patch.object(view3d, "draw_molecule_3d") as draw:
        view3d.toggle_chiral_labels_display(True)
    assert view3d.show_chiral_labels is True
    draw.assert_called_once()
    assert "Chiral labels" in str(
        mock_parser_host.statusBar().showMessage.call_args.args[0]
    )


def test_toggle_chiral_labels_display_off_reports_disabled(mock_parser_host):
    """Disabling chiral labels shows exactly 'Chiral labels disabled.'."""
    view3d = _make_view3d(mock_parser_host)
    view3d.current_mol = None
    view3d.toggle_chiral_labels_display(False)
    assert view3d.show_chiral_labels is False
    mock_parser_host.statusBar().showMessage.assert_called_with(
        "Chiral labels disabled."
    )


# ---------------------------------------------------------------------------
# toggle_atom_info_display / set_atom_index_base
# ---------------------------------------------------------------------------


def test_toggle_atom_info_index_mode_enables_base_menu(mock_parser_host):
    """Index mode enables the index base menu and renders."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = None
    view3d.atom_positions_3d = None  # show_all_atom_info early-returns safely
    base_menu = mock_parser_host.init_manager.atom_index_base_menu

    view3d.toggle_atom_info_display("rdkit_index")

    assert view3d.atom_info_display_mode == "rdkit_index"
    base_menu.setEnabled.assert_called_with(True)
    view3d.plotter.render.assert_called()


def test_toggle_atom_info_coords_mode_disables_base_menu(mock_parser_host):
    """Coordinate mode disables the index base menu."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = None
    view3d.atom_positions_3d = None
    base_menu = mock_parser_host.init_manager.atom_index_base_menu

    view3d.toggle_atom_info_display("coords")

    assert view3d.atom_info_display_mode == "coords"
    base_menu.setEnabled.assert_called_with(False)


def test_set_atom_index_base_refreshes_when_index_mode_active(mock_parser_host):
    """Changing the base in an index mode redraws the labels and renders."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = "rdkit_index"
    view3d.atom_positions_3d = None
    with patch.object(view3d, "show_all_atom_info") as show:
        view3d.set_atom_index_base(1)
    assert view3d.atom_index_base == 1
    show.assert_called_once()
    view3d.plotter.render.assert_called()


def test_set_atom_index_base_no_refresh_when_no_index_mode(mock_parser_host):
    """Changing the base in a non-index mode stores it without redrawing labels."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = "symbol"
    with patch.object(view3d, "show_all_atom_info") as show:
        view3d.set_atom_index_base(0)
    assert view3d.atom_index_base == 0
    show.assert_not_called()


# ---------------------------------------------------------------------------
# update_atom_id_menu_state — auto-clear stale modes
# ---------------------------------------------------------------------------


def test_menu_state_clears_original_id_mode_when_ids_absent(mock_parser_host):
    """Original-ID mode is turned off when the molecule has no original IDs."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = "original_id"
    view3d.current_mol = Chem.MolFromSmiles("CC")  # no _original_atom_id props

    with patch.object(view3d, "clear_all_atom_info_labels") as clear:
        view3d.update_atom_id_menu_state()

    assert view3d.atom_info_display_mode is None
    clear.assert_called_once()


def test_menu_state_clears_xyz_mode_when_not_xyz_derived(mock_parser_host):
    """XYZ index mode is turned off when the molecule is not XYZ-derived."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = "xyz_index"
    view3d.current_mol = Chem.MolFromSmiles("CC")  # no xyz_unique_id props

    with patch.object(view3d, "clear_all_atom_info_labels") as clear:
        view3d.update_atom_id_menu_state()

    assert view3d.atom_info_display_mode is None
    clear.assert_called_once()


def test_menu_state_keeps_original_id_mode_when_ids_present(mock_parser_host):
    """Original-ID mode stays on while the molecule still has original IDs."""
    view3d = _make_view3d(mock_parser_host)
    view3d.atom_info_display_mode = "original_id"
    mol = Chem.MolFromSmiles("CC")
    mol.GetAtomWithIdx(0).SetIntProp("_original_atom_id", 3)
    view3d.current_mol = mol

    view3d.update_atom_id_menu_state()

    assert view3d.atom_info_display_mode == "original_id"


def _atom_info_view(mock_parser_host, settings):
    """A View3DManager showing RDKit indices for one carbon, with *settings* applied."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.init_manager.settings = settings
    view3d.atom_info_display_mode = "rdkit_index"
    view3d.atom_index_base = 0
    view3d.atom_positions_3d = np.array([[0.0, 0.0, 0.0]])
    view3d.current_mol = Chem.MolFromSmiles("C")
    return view3d


@pytest.mark.parametrize(
    "mode,kind",
    [
        ("rdkit_index", "index"),
        ("symbol", "symbol"),
        ("coords", "coords"),
    ],
)
def test_atom_info_labels_use_their_kind_style(mock_parser_host, mode, kind):
    """Each atom info mode is drawn with its own label color and the shared style."""
    settings = {
        f"label_color_{kind}_3d": "#123456",
        "label_background_color_3d": "#ffffff",
        "label_background_opacity_3d": 0.0,
        "label_font_size_3d": 36,
        "label_font_family_3d": "courier",
        "label_font_italic_3d": True,
    }
    view3d = _atom_info_view(mock_parser_host, settings)
    view3d.atom_info_display_mode = mode
    view3d.show_all_atom_info()

    kwargs = view3d.plotter.add_point_labels.call_args.kwargs
    assert kwargs["text_color"] == "#123456"
    assert kwargs["shape_color"] == "#ffffff"
    assert kwargs["shape_opacity"] == 0.0
    assert kwargs["font_size"] == 36
    assert kwargs["font_family"] == "courier"
    assert kwargs["italic"] is True


def test_coords_and_symbol_colors_are_independent(mock_parser_host):
    """Coordinates and symbols share a label group but not a color."""
    view3d = _atom_info_view(mock_parser_host, {"label_color_symbol_3d": "#445566"})
    view3d.atom_info_display_mode = "coords"
    view3d.show_all_atom_info()
    assert view3d.plotter.add_point_labels.call_args.kwargs["text_color"] == "#000000"


def test_chiral_labels_use_label_style(mock_parser_host):
    """3D R/S labels use the chiral label color and the shared style."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.init_manager.settings = {
        "label_color_chiral_3d": "#ff0000",
        "label_background_color_3d": "#00ff00",
    }
    view3d.show_chiral_labels = True
    view3d.show_ez_labels_3d = MagicMock()
    mol = Chem.AddHs(Chem.MolFromSmiles("N[C@@H](C)C(=O)O"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    Chem.AssignStereochemistryFrom3D(mol)
    view3d.atom_positions_3d = mol.GetConformer().GetPositions()

    view3d._add_3d_labels(mol, mol)

    kwargs = view3d.plotter.add_point_labels.call_args.kwargs
    assert kwargs["name"] == "chiral_labels"
    assert kwargs["text_color"] == "#ff0000"
    assert kwargs["shape_color"] == "#00ff00"
    assert kwargs["font_size"] == 18


def test_ez_labels_use_label_style(mock_parser_host):
    """3D E/Z labels use the E/Z label color and the shared style."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.init_manager.settings = {
        "label_color_ez_3d": "#aa00aa",
        "label_background_color_3d": "#00ffff",
    }
    mol = Chem.AddHs(Chem.MolFromSmiles("C/C=C/C"))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    view3d.show_ez_labels_3d(mol)

    kwargs = view3d.plotter.add_point_labels.call_args.kwargs
    assert kwargs["name"] == "ez_labels"
    assert kwargs["text_color"] == "#aa00aa"
    assert kwargs["shape_color"] == "#00ffff"


def test_labels_keep_previous_look_by_default(mock_parser_host):
    """With no label settings the index labels look exactly as before."""
    view3d = _atom_info_view(mock_parser_host, {})
    view3d.show_all_atom_info()
    kwargs = view3d.plotter.add_point_labels.call_args.kwargs
    assert kwargs["text_color"] == "#003366"
    assert kwargs["shape_color"] == "#808080"
    assert kwargs["shape_opacity"] == 0.5
    assert kwargs["font_size"] == 18
    assert kwargs["font_family"] == "arial"
    assert kwargs["bold"] is True
    assert kwargs["italic"] is False


def test_tool_labels_use_their_kind_style():
    """Selection, measurement and constraint labels each read their own style."""
    from types import SimpleNamespace

    from moleditpy.ui.dialog_3d_picking_mixin import Dialog3DPickingMixin
    from moleditpy.ui.edit_3d_logic import Edit3DManager

    settings = {
        "label_color_selection_3d": "#111111",
        "label_color_measurement_3d": "#222222",
        "label_font_size_3d": 30,
    }
    host = SimpleNamespace(init_manager=SimpleNamespace(settings=settings))

    picker = Dialog3DPickingMixin.__new__(Dialog3DPickingMixin)
    picker.main_window = host
    assert picker._selection_label_kwargs(None)["text_color"] == "#111111"
    # An explicit color from a caller still wins over the setting.
    assert picker._selection_label_kwargs("#abcdef")["text_color"] == "#abcdef"

    edit = Edit3DManager.__new__(Edit3DManager)
    edit.host = host
    measurement = edit._label_kwargs("measurement")
    assert measurement["text_color"] == "#222222"
    assert measurement["font_size"] == 30
    assert picker._label_kwargs("constraint")["text_color"] == "#00FFFF"


@pytest.mark.parametrize(
    "mode,kind,legend,prop",
    [
        ("rdkit_index", "index", "legend_rdkit", None),
        ("original_id", "original_id", "legend_id", "_original_atom_id"),
        ("xyz_index", "xyz_index", "legend_xyz", "xyz_unique_id"),
    ],
)
def test_legend_uses_label_color_setting(mock_parser_host, mode, kind, legend, prop):
    """The 3D legend entry is drawn in the same color as its labels."""
    view3d = _atom_info_view(mock_parser_host, {f"label_color_{kind}_3d": "#123456"})
    view3d.atom_info_display_mode = mode
    if prop:
        mol = Chem.RWMol(Chem.MolFromSmiles("C"))
        mol.GetAtomWithIdx(0).SetIntProp(prop, 0)
        view3d.current_mol = mol
    view3d.show_all_atom_info()

    calls = [
        c
        for c in view3d.plotter.add_text.call_args_list
        if c.kwargs.get("name") == legend
    ]
    assert calls, legend
    assert calls[0].kwargs["color"] == "#123456"
    labels = view3d.plotter.add_point_labels.call_args.kwargs
    assert labels["text_color"] == "#123456"


def test_wrong_chiral_centers_are_drawn_in_red(mock_parser_host):
    """Centers the chirality check found wrong get a red label; others keep theirs."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.init_manager.settings = {"label_color_chiral_3d": "#0000FF"}
    view3d.show_chiral_labels = True
    view3d.show_ez_labels_3d = MagicMock()
    mol = Chem.AddHs(Chem.MolFromSmiles("N[C@@H](C)[C@H](O)C(=O)O"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    Chem.AssignStereochemistryFrom3D(mol)
    view3d.atom_positions_3d = mol.GetConformer().GetPositions()
    labels = stereocenter_labels(mol)
    centers = [idx for idx, _ in labels]
    view3d.chirality_mismatches = {centers[0]: "S"}

    view3d._add_3d_labels(mol, mol)

    calls = {
        c.kwargs["name"]: c for c in view3d.plotter.add_point_labels.call_args_list
    }
    assert calls["chiral_labels_wrong"].kwargs["text_color"] == "#FF0000"
    # The letter comes from the coordinates, not from the check.
    assert calls["chiral_labels_wrong"].args[1] == [labels[0][1]]
    assert calls["chiral_labels"].kwargs["text_color"] == "#0000FF"
    assert len(calls["chiral_labels"].args[1]) == len(centers) - 1


def test_no_red_group_without_mismatches(mock_parser_host):
    """Normally only the usual chiral label group is drawn."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_chiral_labels = True
    view3d.show_ez_labels_3d = MagicMock()
    mol = Chem.AddHs(Chem.MolFromSmiles("N[C@@H](C)C(=O)O"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    Chem.AssignStereochemistryFrom3D(mol)
    view3d.atom_positions_3d = mol.GetConformer().GetPositions()

    view3d._add_3d_labels(mol, mol)

    names = [c.kwargs["name"] for c in view3d.plotter.add_point_labels.call_args_list]
    assert names == ["chiral_labels"]


def test_wrong_ez_labels_are_drawn_in_red(mock_parser_host):
    """Double bonds the stereo check found wrong get a red E/Z label."""
    view3d = _make_view3d(mock_parser_host)
    mock_parser_host.init_manager.settings = {"label_color_ez_3d": "#006400"}
    mol = Chem.AddHs(Chem.MolFromSmiles(r"C/C=C/C.C/C=C\C"))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    doubles = [b.GetIdx() for b in mol.GetBonds() if b.GetBondTypeAsDouble() == 2]
    # The first bond is E in 3D (drawn Z, say); the red label is its 3D E/Z.
    view3d.ez_mismatches = {doubles[0]: "E"}

    view3d.show_ez_labels_3d(mol)

    calls = {
        c.kwargs["name"]: c for c in view3d.plotter.add_point_labels.call_args_list
    }
    assert calls["ez_labels_wrong"].kwargs["text_color"] == "#FF0000"
    assert calls["ez_labels_wrong"].args[1] == ["E"]
    assert calls["ez_labels"].kwargs["text_color"] == "#006400"
    assert len(calls["ez_labels"].args[1]) == 1


def test_ez_label_lost_in_3d_uses_check_marker(mock_parser_host):
    """A labelled bond with no E/Z left in 3D is still marked, with "?"."""
    view3d = _make_view3d(mock_parser_host)
    mol = Chem.AddHs(Chem.MolFromSmiles("C=C"))  # no E/Z possible
    AllChem.EmbedMolecule(mol, randomSeed=5)
    double = next(b.GetIdx() for b in mol.GetBonds() if b.GetBondTypeAsDouble() == 2)
    view3d.ez_mismatches = {double: "?"}

    view3d.show_ez_labels_3d(mol)

    calls = {
        c.kwargs["name"]: c for c in view3d.plotter.add_point_labels.call_args_list
    }
    assert calls["ez_labels_wrong"].args[1] == ["?"]
    assert "ez_labels" not in calls


def test_chiral_labels_survive_actor_removal_errors(mock_parser_host):
    """A failing remove_actor for old chiral labels does not stop the redraw."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_chiral_labels = True
    mol = Chem.AddHs(Chem.MolFromSmiles("C[C@H](F)Cl"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    view3d.atom_positions_3d = mol.GetConformer().GetPositions()
    view3d.plotter.remove_actor.side_effect = RuntimeError("gone")

    view3d._add_3d_labels(mol, mol)

    names = [c.kwargs["name"] for c in view3d.plotter.add_point_labels.call_args_list]
    assert "chiral_labels" in names


def test_chiral_labels_skipped_without_3d_positions(mock_parser_host, caplog):
    """Chiral centers but no cached positions: warn and draw nothing."""
    view3d = _make_view3d(mock_parser_host)
    view3d.show_chiral_labels = True
    mol = Chem.AddHs(Chem.MolFromSmiles("C[C@H](F)Cl"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    view3d.atom_positions_3d = None

    view3d._add_3d_labels(mol, mol)

    assert "atom_positions_3d is None" in caplog.text
    view3d.plotter.add_point_labels.assert_not_called()


def test_ez_labels_survive_actor_removal_errors(mock_parser_host):
    """Old E/Z label actors that cannot be removed do not stop the new ones."""
    view3d = _make_view3d(mock_parser_host)
    view3d.plotter.renderer.actors = {"ez_labels": 1, "ez_labels_wrong": 1}
    view3d.plotter.remove_actor.side_effect = RuntimeError("gone")
    mol = Chem.AddHs(Chem.MolFromSmiles("C/C=C/C"))
    AllChem.EmbedMolecule(mol, randomSeed=5)

    view3d.show_ez_labels_3d(mol)

    call = view3d.plotter.add_point_labels.call_args
    assert call.kwargs["name"] == "ez_labels"
    assert call.args[1] == ["E"]


def test_ez_labels_skipped_when_3d_perception_fails(mock_parser_host):
    """An E/Z perception error leaves the scene without E/Z labels."""
    view3d = _make_view3d(mock_parser_host)
    mol = Chem.AddHs(Chem.MolFromSmiles("C/C=C/C"))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    with patch(
        "moleditpy.ui.view_3d_logic.actual_ez", side_effect=RuntimeError("boom")
    ):
        view3d.show_ez_labels_3d(mol)
    view3d.plotter.add_point_labels.assert_not_called()


def test_view_3d_draw_none_clears_last_optimization_method(app, mock_parser_host):
    """Drawing nothing over a molecule also drops the method that described it."""
    mock_parser_host.init_manager.settings.update({"background_color": "#000000"})
    mock_parser_host.edit_3d_manager = MagicMock()
    mock_parser_host.set_last_successful_optimization_method = MagicMock()
    view3d = _make_view3d(mock_parser_host)
    view3d.plotter = MagicMock()

    view3d.current_mol = MagicMock()
    view3d.draw_standard_3d_style(None)
    mock_parser_host.set_last_successful_optimization_method.assert_called_once_with(
        None
    )

    mock_parser_host.set_last_successful_optimization_method.reset_mock()
    view3d.draw_standard_3d_style(None)  # nothing was shown: nothing to clear
    mock_parser_host.set_last_successful_optimization_method.assert_not_called()

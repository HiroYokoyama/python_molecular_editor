"""Unit tests for 3D atom picking from screen coordinates."""

from types import SimpleNamespace
import numpy as np
import pytest
from moleditpy.ui.atom_picking import (
    pick_atom_index_from_screen,
    pick_atom_index_from_screen_vectorized,
    pick_atom_index_from_screen_sequential,
)


class _VtkMatrix:
    def __init__(self, elements):
        self.elements = elements

    def GetElement(self, i, j):
        return self.elements[i][j]


class _Camera:
    def GetCompositeProjectionTransformMatrix(self, aspect_ratio, near, far):
        # We need a matrix that maps x,y directly to display coords via:
        # display_x = (ndc_x + 1) * 0.5 * size_x
        # For size = (200, 200), display_x = 100 * ndc_x + 100
        # To match sequential display: 100.0 + x * 20.0, we want:
        # 100 * ndc_x + 100 = 100 + x * 20 => ndc_x = x * 0.2
        # ndc_x = clip_x / w. For w = 1.0, clip_x = 0.2 * x.
        # So matrix row 0: [0.2, 0, 0, 0]
        # matrix row 1: [0, 0.2, 0, 0]
        # matrix row 3: [0, 0, 0, 1]
        return _VtkMatrix(
            [
                [0.2, 0.0, 0.0, 0.0],
                [0.0, 0.2, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]
        )

    def GetParallelProjection(self):
        return True

    def GetParallelScale(self):
        return 1.0

    def GetViewUp(self):
        return (0.0, 1.0, 0.0)


class _Renderer:
    def SetWorldPoint(self, x, y, z, w):
        self._world_point = (x, y, z, w)

    def WorldToDisplay(self):
        pass

    def GetDisplayPoint(self):
        x, y, z, _ = self._world_point
        return (100.0 + x * 20.0, 100.0 + y * 20.0, z)

    def GetActiveCamera(self):
        return _Camera()

    def GetTiledAspectRatio(self):
        return 1.0

    def GetSize(self):
        return (200, 200)


class _Atom:
    def GetSymbol(self):
        return "C"


class _Mol:
    def GetNumAtoms(self):
        return 2

    def GetAtomWithIdx(self, _idx):
        return _Atom()


def _view():
    return SimpleNamespace(
        atom_positions_3d=np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]]),
        current_3d_style="ball_and_stick",
        current_mol=_Mol(),
        host=SimpleNamespace(
            init_manager=SimpleNamespace(settings={"ball_stick_atom_scale": 1.0})
        ),
        plotter=SimpleNamespace(renderer=_Renderer()),
    )


def test_pick_atom_index_from_screen_hits_projected_atom_edge():
    """Click on a projected atom edge returns that atom's index."""
    assert pick_atom_index_from_screen(_view(), (111, 100), _Mol()) == 0


def test_pick_atom_index_from_screen_returns_none_for_background():
    """Click on empty background returns None."""
    assert pick_atom_index_from_screen(_view(), (200, 200), _Mol()) is None


def test_pick_atom_index_from_screen_vectorized_success():
    """Vectorized implementation returns the correct atom index on a hit."""
    assert pick_atom_index_from_screen_vectorized(_view(), (111, 100), _Mol()) == 0


def test_pick_atom_index_from_screen_sequential_success():
    """Sequential implementation returns the correct atom index on a hit."""
    assert pick_atom_index_from_screen_sequential(_view(), (111, 100), _Mol()) == 0


def test_pick_atom_index_from_screen_fallback():
    """Falls back to sequential picking when the camera is unavailable."""
    view_obj = _view()
    # Deliberately mock GetActiveCamera as None to force fallback to sequential
    view_obj.plotter.renderer.GetActiveCamera = None
    assert pick_atom_index_from_screen(view_obj, (111, 100), _Mol()) == 0


def test_vectorized_miss_does_not_rerun_the_sequential_picker():
    """A miss is final; only an unavailable vectorized path falls back.

    Every hover over empty space in 3D edit mode used to re-check each atom
    with VTK calls after the vectorized picker had already missed.
    """
    from unittest.mock import patch as _patch

    with _patch(
        "moleditpy.ui.atom_picking.pick_atom_index_from_screen_sequential"
    ) as sequential:
        assert pick_atom_index_from_screen(_view(), (200, 200), _Mol()) is None
    sequential.assert_not_called()


# ---------------------------------------------------------------------------
# Helper internals and guard paths
# ---------------------------------------------------------------------------

from unittest.mock import patch

from moleditpy.ui.atom_picking import (
    _atom_world_radius,
    _projected_radius_px,
    _world_to_display,
)


class _BrokenRenderer:
    def SetWorldPoint(self, *a):
        raise RuntimeError("renderer gone")


def test_world_to_display_returns_none_on_broken_renderer():
    assert _world_to_display(_BrokenRenderer(), (0.0, 0.0, 0.0)) is None


def test_projected_radius_none_when_center_unprojectable():
    assert _projected_radius_px(_BrokenRenderer(), (0, 0, 0), 1.0) is None


class _BrokenMol:
    def GetAtomWithIdx(self, _idx):
        raise RuntimeError("no atoms")


def test_atom_world_radius_defaults_to_carbon_on_broken_mol():
    view_obj = _view()
    radius = _atom_world_radius(view_obj, _BrokenMol(), 0)
    assert radius == _atom_world_radius(view_obj, _Mol(), 0)


def test_atom_world_radius_survives_missing_settings():
    view_obj = _view()
    view_obj.host = None  # settings access raises AttributeError
    radius = _atom_world_radius(view_obj, _Mol(), 0)
    assert radius > 0


def test_atom_world_radius_stick_uses_bond_radius_setting():
    view_obj = _view()
    view_obj.current_3d_style = "stick"
    view_obj.host.init_manager.settings["stick_bond_radius"] = 0.25
    assert _atom_world_radius(view_obj, _Mol(), 0) == 0.25


def test_atom_world_radius_wireframe_is_hairline():
    view_obj = _view()
    view_obj.current_3d_style = "Wireframe"
    assert _atom_world_radius(view_obj, _Mol(), 0) == 0.01


def test_atom_world_radius_cpk_scales_rvdw():
    view_obj = _view()
    view_obj.current_3d_style = "CPK"
    view_obj.host.init_manager.settings["cpk_atom_scale"] = 2.0
    radius = _atom_world_radius(view_obj, _Mol(), 0)
    assert radius > 2.0  # carbon Rvdw (~1.7) doubled


def test_atom_world_radius_style_name_normalized():
    view_obj = _view()
    view_obj.current_3d_style = "Ball and Stick"
    assert _atom_world_radius(view_obj, _Mol(), 0) == _atom_world_radius(
        _view(), _Mol(), 0
    )


# ---------------------------------------------------------------------------
# Sequential guards
# ---------------------------------------------------------------------------


def test_sequential_none_when_no_plotter():
    view_obj = SimpleNamespace(atom_positions_3d=None)  # no plotter attr
    assert pick_atom_index_from_screen_sequential(view_obj, (0, 0)) is None


def test_sequential_none_when_positions_missing():
    view_obj = _view()
    view_obj.atom_positions_3d = None
    assert pick_atom_index_from_screen_sequential(view_obj, (0, 0)) is None


def test_sequential_none_when_positions_not_numeric():
    view_obj = _view()
    view_obj.atom_positions_3d = [["a", "b", "c"]]
    assert pick_atom_index_from_screen_sequential(view_obj, (0, 0)) is None


def test_sequential_none_when_positions_wrong_shape():
    view_obj = _view()
    view_obj.atom_positions_3d = np.array([1.0, 2.0, 3.0])  # 1-D
    assert pick_atom_index_from_screen_sequential(view_obj, (0, 0)) is None


def test_sequential_uses_current_mol_when_mol_omitted():
    view_obj = _view()
    assert pick_atom_index_from_screen_sequential(view_obj, (111, 100)) == 0


def test_sequential_falls_back_to_position_count_on_broken_mol():
    class _NoCountMol(_Mol):
        def GetNumAtoms(self):
            raise RuntimeError("boom")

    view_obj = _view()
    assert (
        pick_atom_index_from_screen_sequential(view_obj, (111, 100), _NoCountMol()) == 0
    )


# ---------------------------------------------------------------------------
# Vectorized guards and perspective path
# ---------------------------------------------------------------------------


def test_vectorized_none_when_positions_empty():
    view_obj = _view()
    view_obj.atom_positions_3d = np.zeros((0, 3))
    assert pick_atom_index_from_screen_vectorized(view_obj, (0, 0), _Mol()) is None


def test_vectorized_none_when_size_unavailable():
    class _NoSizeRenderer(_Renderer):
        def GetSize(self):
            raise RuntimeError("no window")

    view_obj = _view()
    view_obj.plotter = SimpleNamespace(renderer=_NoSizeRenderer())
    assert pick_atom_index_from_screen_vectorized(view_obj, (111, 100), _Mol()) is None


def test_vectorized_perspective_projection_path():
    class _PerspectiveCamera(_Camera):
        def GetParallelProjection(self):
            return False

        def GetViewAngle(self):
            return 30.0

    class _PerspectiveRenderer(_Renderer):
        def GetActiveCamera(self):
            return _PerspectiveCamera()

    view_obj = _view()
    view_obj.plotter = SimpleNamespace(renderer=_PerspectiveRenderer())
    assert pick_atom_index_from_screen_vectorized(view_obj, (100, 100), _Mol()) == 0


def test_vectorized_pixel_scale_fallback_on_camera_error():
    class _FlakyCamera(_Camera):
        def GetParallelProjection(self):
            raise RuntimeError("camera busy")

    class _FlakyRenderer(_Renderer):
        def GetActiveCamera(self):
            return _FlakyCamera()

    view_obj = _view()
    view_obj.plotter = SimpleNamespace(renderer=_FlakyRenderer())
    # Fallback pixel scale still yields a hit near the projected atom
    assert pick_atom_index_from_screen_vectorized(view_obj, (100, 100), _Mol()) == 0


def test_pick_falls_back_when_vectorized_raises():
    view_obj = _view()
    with patch(
        "moleditpy.ui.atom_picking.pick_atom_index_from_screen_vectorized",
        side_effect=RuntimeError("vtk exploded"),
    ):
        assert pick_atom_index_from_screen(view_obj, (111, 100), _Mol()) == 0


# ---------------------------------------------------------------------------
# _pick_vectorized: "could not run" versus "ran and missed"
# ---------------------------------------------------------------------------

from moleditpy.ui.atom_picking import _pick_vectorized  # noqa: E402


def _vm(positions, mol=None, plotter=True):
    vm = SimpleNamespace(atom_positions_3d=positions, current_mol=mol)
    if plotter:
        vm.plotter = SimpleNamespace(renderer=object())
    return vm


def test_pick_vectorized_cannot_run_without_plotter():
    assert _pick_vectorized(
        _vm([[0, 0, 0]], plotter=False), (0, 0), None, 8, 14, 96
    ) == (
        False,
        None,
    )


def test_pick_vectorized_cannot_run_on_unparseable_positions():
    assert _pick_vectorized(_vm([["a", "b", "c"]]), (0, 0), None, 8, 14, 96) == (
        False,
        None,
    )


def test_pick_vectorized_cannot_run_on_wrong_shape():
    assert _pick_vectorized(_vm([0.0, 1.0, 2.0]), (0, 0), None, 8, 14, 96) == (
        False,
        None,
    )


def test_pick_vectorized_broken_mol_falls_back_to_position_count():
    """A mol whose GetNumAtoms raises uses the position count instead."""

    class BrokenMol:
        def GetNumAtoms(self):
            raise RuntimeError("broken")

    class NoCamera:
        def GetActiveCamera(self):
            raise RuntimeError("no camera")

    vm = _vm(np.zeros((2, 3)), mol=BrokenMol())
    vm.plotter.renderer = NoCamera()
    ran, _idx = _pick_vectorized(vm, (0, 0), None, 8, 14, 96)
    # It got past the atom count; the camera then stops it.
    assert ran is False


def test_pick_vectorized_empty_molecule_is_a_miss():
    """Positions left over for a molecule with no atoms: ran, nothing picked."""
    empty = SimpleNamespace(GetNumAtoms=lambda: 0)
    assert _pick_vectorized(
        _vm(np.zeros((2, 3)), mol=empty), (0, 0), None, 8, 14, 96
    ) == (
        True,
        None,
    )


# ---------------------------------------------------------------------------
# Overlapping atoms and a real perspective matrix
# ---------------------------------------------------------------------------


class _RealCamera:
    """vtkCamera at (0, 0, 10) looking down -z, 200 x 200 px, near 0.1, far 100."""

    def __init__(self, parallel):
        self.parallel = parallel

    def GetCompositeProjectionTransformMatrix(self, _aspect, _near, _far):
        near, far = 0.1, 100.0
        view = np.eye(4)
        view[2, 3] = -10.0
        if self.parallel:
            projection = np.diag([1 / 5.0, 1 / 5.0, -2 / (far - near), 1.0])
            projection[2, 3] = -(far + near) / (far - near)
        else:
            focal = 1 / np.tan(np.radians(30.0) / 2)
            projection = np.diag([focal, focal, -(far + near) / (far - near), 0.0])
            projection[2, 3] = -2 * far * near / (far - near)
            projection[3, 2] = -1.0
        return _VtkMatrix((projection @ view).tolist())

    def GetParallelProjection(self):
        return self.parallel

    def GetParallelScale(self):
        return 5.0

    def GetViewAngle(self):
        return 30.0


def _real_view(symbols, positions, style="cpk", parallel=False):
    from rdkit import Chem

    mol = Chem.RWMol()
    for symbol in symbols:
        mol.AddAtom(Chem.Atom(symbol))
    view = _view()
    view.atom_positions_3d = np.array(positions, dtype=float)
    view.current_3d_style = style
    view.current_mol = mol
    renderer = _Renderer()
    renderer.GetActiveCamera = lambda: _RealCamera(parallel)
    view.plotter = SimpleNamespace(renderer=renderer)
    return view, mol


@pytest.mark.parametrize("parallel", [False, True])
def test_pick_takes_the_atom_drawn_in_front(parallel):
    """A hidden atom straight below the cursor loses to the sphere covering it."""
    view, mol = _real_view(["C", "C"], [[0, 0, 0], [0.9, 0, 2.0]], parallel=parallel)
    assert pick_atom_index_from_screen(view, (100, 100), mol) == 1
    # Swapped in depth, the other one is on top.
    view.atom_positions_3d[1, 2] = -2.0
    assert pick_atom_index_from_screen(view, (100, 100), mol) == 0


def test_pick_ignores_atoms_behind_the_camera():
    """Their projection is mirrored, so they appear under some pixel too."""
    view, mol = _real_view(["C", "C"], [[0, 0, 12.0], [40, 0, 0]])
    assert pick_atom_index_from_screen(view, (100, 100), mol) is None


def test_pick_covers_the_whole_of_a_large_sphere():
    """Zoomed in, the drawn sphere counts beyond the 96 px of the near miss."""
    view, mol = _real_view(["C"], [[0, 0, 6.5]])
    assert pick_atom_index_from_screen(view, (199, 100), mol) == 0


def test_pick_near_miss_still_takes_the_closest_atom():
    """Beside every drawn sphere the tolerance around the centres applies."""
    view, mol = _real_view(["C", "C"], [[0, 0, 0], [1.5, 0, 0]], style="stick")
    x = 100 + 1.5 / 10 / np.tan(np.radians(15)) * 100
    assert pick_atom_index_from_screen(view, (int(x) + 9, 100), mol) == 1


def test_radii_are_looked_up_per_element():
    from moleditpy.ui.atom_picking import _atom_world_radius, _world_radii

    view, mol = _real_view(["C", "H", "O", "C"], np.zeros((4, 3)))
    assert _world_radii(view, mol, 4).tolist() == [
        _atom_world_radius(view, mol, i) for i in range(4)
    ]
    assert _world_radii(view, None, 1).tolist() == [_atom_world_radius(view, None, 0)]


@pytest.mark.parametrize(
    "style, settings",
    [
        ("cpk", {}),
        ("ball_and_stick", {"ball_stick_atom_scale": 1.5}),
        ("ball_and_stick", {}),
        ("stick", {}),
    ],
)
def test_highlight_encloses_the_drawn_atom(style, settings):
    """The yellow sphere is visible round the atom in every style."""
    from moleditpy.ui.atom_picking import _atom_world_radius, highlight_radius

    view, mol = _real_view(["C"], [[0, 0, 0]], style=style)
    view.host.init_manager.settings = settings
    drawn = _atom_world_radius(view, mol, 0)
    assert highlight_radius(view, mol, 0) >= 1.25 * drawn
    view.host.init_manager.settings = {}
    view.current_3d_style = "ball_and_stick"
    default = highlight_radius(view, mol, 0)
    view.current_3d_style = "stick"
    assert highlight_radius(view, mol, 0) == default

"""Edit > Fuse Atoms (Ctrl+F): the two selected atoms become one."""

import pytest
from PySide6.QtCore import QPointF
from PySide6.QtGui import QKeySequence


def _atom(scene, symbol, x, y):
    return scene.atom_items[scene.create_atom(symbol, QPointF(x, y))]


def _bonded_ids(scene, atom_id):
    return set(scene.data.adjacency_list.get(atom_id, []))


def test_fuse_two_carbons_transfers_bonds(window):
    """Fusing a duplicate carbon moves its bond onto the survivor."""
    scene = window.init_manager.scene
    survivor = _atom(scene, "C", 100.0, 100.0)
    duplicate = _atom(scene, "C", 106.0, 100.0)
    tail = _atom(scene, "C", 180.0, 100.0)
    scene.create_bond(duplicate, tail, bond_order=2)

    assert scene.fuse_atoms(survivor, duplicate) is True

    assert len(scene.data.atoms) == 2
    assert duplicate.atom_id not in scene.data.atoms
    assert _bonded_ids(scene, survivor.atom_id) == {tail.atom_id}
    bond = scene.data.bonds[(survivor.atom_id, tail.atom_id)]
    assert bond["order"] == 2


def test_fuse_keeps_the_non_carbon_atom(window):
    """The oxygen of a C/O pair survives, whichever way round they are passed."""
    scene = window.init_manager.scene
    carbon = _atom(scene, "C", 100.0, 100.0)
    oxygen = _atom(scene, "O", 105.0, 100.0)
    tail = _atom(scene, "C", 100.0, 180.0)
    scene.create_bond(carbon, tail, bond_order=1)

    assert scene.fuse_atoms(carbon, oxygen) is True

    assert len(scene.data.atoms) == 2
    assert carbon.atom_id not in scene.data.atoms
    assert oxygen.atom_id in scene.data.atoms
    assert _bonded_ids(scene, oxygen.atom_id) == {tail.atom_id}


def test_fuse_removes_hydrogen_against_carbon(window):
    """Hydrogen (Z=1) is the atom removed when fused with a carbon."""
    scene = window.init_manager.scene
    carbon = _atom(scene, "C", 100.0, 100.0)
    hydrogen = _atom(scene, "H", 105.0, 100.0)

    assert scene.fuse_atoms(hydrogen, carbon) is True

    assert len(scene.data.atoms) == 1
    assert carbon.atom_id in scene.data.atoms
    assert hydrogen.atom_id not in scene.data.atoms


def test_fuse_larger_atomic_number_wins_between_heteroatoms(window):
    """Between nitrogen (Z=7) and oxygen (Z=8), the oxygen survives."""
    scene = window.init_manager.scene
    nitrogen = _atom(scene, "N", 100.0, 100.0)
    oxygen = _atom(scene, "O", 105.0, 100.0)

    assert scene.fuse_atoms(nitrogen, oxygen) is True

    assert len(scene.data.atoms) == 1
    assert oxygen.atom_id in scene.data.atoms
    assert nitrogen.atom_id not in scene.data.atoms


def test_fuse_same_element_keeps_the_first_drawn_atom(window):
    """Two oxygens fuse regardless of distance; the first drawn survives."""
    scene = window.init_manager.scene
    first = _atom(scene, "O", 100.0, 100.0)
    second = _atom(scene, "O", 400.0, 100.0)

    assert scene.fuse_atoms(second, first) is True

    assert len(scene.data.atoms) == 1
    assert first.atom_id in scene.data.atoms
    assert second.atom_id not in scene.data.atoms


def test_fuse_bonded_pair_drops_the_shared_bond(window):
    """Fusing two bonded atoms must not leave a self-bond behind."""
    scene = window.init_manager.scene
    first = _atom(scene, "C", 100.0, 100.0)
    second = _atom(scene, "C", 105.0, 100.0)
    tail = _atom(scene, "N", 180.0, 100.0)
    scene.create_bond(first, second, bond_order=1)
    scene.create_bond(second, tail, bond_order=1)

    assert scene.fuse_atoms(first, second) is True

    assert len(scene.data.atoms) == 2
    assert _bonded_ids(scene, first.atom_id) == {tail.atom_id}
    assert all(a != b for a, b in scene.data.bonds)


def test_fuse_does_not_duplicate_an_existing_bond(window):
    """A transferred bond that already exists on the survivor is dropped."""
    scene = window.init_manager.scene
    survivor = _atom(scene, "C", 100.0, 100.0)
    duplicate = _atom(scene, "C", 105.0, 100.0)
    shared = _atom(scene, "O", 180.0, 100.0)
    scene.create_bond(survivor, shared, bond_order=1)
    scene.create_bond(duplicate, shared, bond_order=2)

    assert scene.fuse_atoms(survivor, duplicate) is True

    assert len(scene.data.bonds) == 1
    bond = scene.data.bonds[(survivor.atom_id, shared.atom_id)]
    assert bond["order"] == 1


def test_fuse_atoms_rejects_an_atom_passed_twice(window):
    """An atom cannot fuse with itself."""
    scene = window.init_manager.scene
    atom = _atom(scene, "C", 100.0, 100.0)

    assert scene.fuse_atoms(atom, atom) is False
    assert len(scene.data.atoms) == 1


def test_fuse_action_is_in_the_edit_menu_with_ctrl_f(window):
    """The Edit menu carries Fuse Atoms with the Ctrl+F shortcut."""
    action = window.init_manager.fuse_atoms_action
    assert action.text() == "Fuse Atoms"
    assert action.shortcut() == QKeySequence("Ctrl+F")


def test_fuse_action_fuses_exactly_the_two_selected_atoms(window):
    """The action fuses the selected pair and leaves a third atom alone."""
    scene = window.init_manager.scene
    first = _atom(scene, "C", 100.0, 100.0)
    second = _atom(scene, "C", 300.0, 100.0)
    bystander = _atom(scene, "O", 500.0, 100.0)
    first.setSelected(True)
    second.setSelected(True)

    window.init_manager.fuse_atoms_action.trigger()

    assert len(scene.data.atoms) == 2
    assert bystander.atom_id in scene.data.atoms


def test_fuse_action_with_one_selected_atom_does_nothing(window):
    """The action is limited to a two-atom selection."""
    scene = window.init_manager.scene
    first = _atom(scene, "C", 100.0, 100.0)
    _atom(scene, "C", 105.0, 100.0)
    first.setSelected(True)

    window.init_manager.fuse_atoms_action.trigger()

    assert len(scene.data.atoms) == 2


def test_fuse_action_with_three_selected_atoms_does_nothing(window):
    """The action is limited to a two-atom selection."""
    scene = window.init_manager.scene
    for x in (100.0, 200.0, 300.0):
        _atom(scene, "C", x, 100.0).setSelected(True)

    window.init_manager.fuse_atoms_action.trigger()

    assert len(scene.data.atoms) == 3


def test_fuse_transfers_bonds_where_removed_atom_is_second(window):
    """Bond transfer also works when the removed atom is a bond's atom2."""
    scene = window.init_manager.scene
    tail = _atom(scene, "C", 100.0, 100.0)
    duplicate = _atom(scene, "C", 106.0, 100.0)
    oxygen = _atom(scene, "O", 180.0, 100.0)
    scene.create_bond(tail, duplicate, bond_order=1)

    assert scene.fuse_atoms(duplicate, oxygen) is True

    assert duplicate.atom_id not in scene.data.atoms
    assert _bonded_ids(scene, oxygen.atom_id) == {tail.atom_id}


@pytest.mark.parametrize("stereo", [1, 2], ids=["wedge", "hash"])
@pytest.mark.parametrize("removed_first", [True, False])
def test_fuse_transfers_stereo_in_both_endpoint_orientations(
    window, stereo, removed_first
):
    """A transferred stereo bond keeps its stereo and its direction.

    The removed atom is placed at each endpoint of the bond in turn:
    wedge/hash direction is defined by the endpoint order, so both
    the data model and the BondItem must preserve it.
    """
    scene = window.init_manager.scene
    survivor = _atom(scene, "O", 100.0, 100.0)
    removed = _atom(scene, "C", 106.0, 100.0)
    tail = _atom(scene, "C", 180.0, 100.0)
    if removed_first:
        scene.create_bond(removed, tail, bond_order=1, bond_stereo=stereo)
        expected_key = (survivor.atom_id, tail.atom_id)
    else:
        scene.create_bond(tail, removed, bond_order=1, bond_stereo=stereo)
        expected_key = (tail.atom_id, survivor.atom_id)

    assert scene.fuse_atoms(removed, survivor) is True

    assert list(scene.data.bonds) == [expected_key]
    bond = scene.data.bonds[expected_key]
    assert bond["order"] == 1
    assert bond["stereo"] == stereo

    bond_item = scene.bond_items[expected_key]
    assert (bond_item.atom1.atom_id, bond_item.atom2.atom_id) == expected_key
    assert bond_item.stereo == stereo


def test_fuse_unknown_symbol_counts_as_atomic_number_zero(window):
    """An atom whose symbol is not an element loses to any real element."""
    scene = window.init_manager.scene
    carbon = _atom(scene, "C", 100.0, 100.0)
    dummy = _atom(scene, "C", 106.0, 100.0)
    dummy.symbol = "Xx"

    assert scene.fuse_atoms(dummy, carbon) is True

    assert dummy.atom_id not in scene.data.atoms
    assert carbon.atom_id in scene.data.atoms


def test_fuse_action_does_nothing_while_2d_editing_is_locked(window):
    """In 3D viewer mode the 2D data is locked; Ctrl+F must not edit it."""
    scene = window.init_manager.scene
    first = _atom(scene, "C", 100.0, 100.0)
    second = _atom(scene, "C", 106.0, 100.0)
    first.setSelected(True)
    second.setSelected(True)
    window.ui_manager.is_2d_editable = False

    window.edit_actions_manager.fuse_selected_atoms()

    assert len(scene.data.atoms) == 2

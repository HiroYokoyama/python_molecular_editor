"""Integration tests for CalculationWorker with real RDKit computation."""

import math
import threading
import time
import pytest
from rdkit import Chem
import numpy as np
from rdkit.Chem import AllChem, rdDepictor, rdForceFieldHelpers, rdMolTransforms
from moleditpy.ui.calculation_worker import CalculationWorker
from moleditpy.core.mol_geometry import calculate_dihedral
from moleditpy.core.molecular_data import MolecularData
from moleditpy.core.spin_state import estimate_charge_and_multiplicity
from moleditpy.ui.angle_dialog import AngleDialog
from moleditpy.ui.bond_length_dialog import BondLengthDialog
from PySide6.QtCore import QPointF
from unittest.mock import patch, MagicMock


def test_calculation_worker_bond_length_validation(qtbot, app):
    """
    Integration test: Run a real 3D optimization for Ethane.
    Compare the resulting C-C bond length against RDKit's reference calculated value.
    No hard-coded bond length value is used.
    """
    # 1. Setup MolecularData (2D Ethane)
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(50, 0))
    data.add_bond(c1, c2, order=1)
    mol_block = data.to_mol_block()

    # 2. Run CalculationWorker (Real 3D Embedded + Optimization)
    worker = CalculationWorker()
    settings = {"conversion_mode": "rdkit", "do_optimize": True}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    result = blocker.args[0]
    # result is (mol_block_3d, rdkit_mol, info_dict)
    mol_3d = result[1]
    assert mol_3d is not None

    # 3. Validation: Compare against RDKit's own reference calculations
    # We find the C-C bond in the result mol.
    cc_bonds = [
        b
        for b in mol_3d.GetBonds()
        if b.GetBeginAtom().GetSymbol() == "C" and b.GetEndAtom().GetSymbol() == "C"
    ]
    assert len(cc_bonds) >= 1
    target_bond = cc_bonds[0]

    # Get optimized distance from the result conformer
    conf = mol_3d.GetConformer()

    # Use BondLengthDialog logic via importing
    main_window = MagicMock()
    dialog = BondLengthDialog(mol_3d, main_window)
    dialog.atom1_idx = target_bond.GetBeginAtomIdx()
    dialog.atom2_idx = target_bond.GetEndAtomIdx()
    dialog.update_display()

    # Dialog distance text holds the value formatted to 3 decimal places
    dist_measured_text = dialog.distance_input.text()
    if dist_measured_text == "":
        p1 = np.array(conf.GetAtomPosition(target_bond.GetBeginAtomIdx()))
        p2 = np.array(conf.GetAtomPosition(target_bond.GetEndAtomIdx()))
        dist_measured = np.linalg.norm(p2 - p1)
    else:
        dist_measured = float(dist_measured_text)

    # Get "Reference" RDKit distance for a standard ETKDG embedded molecule
    ref_mol = Chem.MolFromSmiles("CC")
    ref_mol = Chem.AddHs(ref_mol)
    params = AllChem.ETKDGv2()
    params.randomSeed = 42
    AllChem.EmbedMolecule(ref_mol, params)
    AllChem.MMFFOptimizeMolecule(ref_mol, mmffVariant="MMFF94s")
    ref_conf = ref_mol.GetConformer()
    # In ref_mol (from "CC"), C-C bond is between atoms 0 and 1
    dist_ref = rdMolTransforms.GetBondLength(ref_conf, 0, 1)

    assert dist_measured == pytest.approx(dist_ref, rel=1e-2)


def test_calculation_worker_angle_validation(qtbot, app):
    """
    Integration test: Run 3D optimization for Propane.
    Compare the C-C-C angle against RDKit's reference.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(50, 0))
    c3 = data.add_atom("C", QPointF(100, 50))
    data.add_bond(c1, c2, order=1)
    data.add_bond(c2, c3, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "rdkit", "do_optimize": True}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    mol_3d.GetConformer()

    # Find C-C-C triplet by symbol and connectivity
    # Central carbon has 2 carbon neighbors.
    central = -1
    neighbors = []
    for atom in mol_3d.GetAtoms():
        if atom.GetSymbol() == "C":
            c_neighbors = [
                n.GetIdx() for n in atom.GetNeighbors() if n.GetSymbol() == "C"
            ]
            if len(c_neighbors) == 2:
                central = atom.GetIdx()
                neighbors = c_neighbors
                break

    assert central != -1, "Could not find central carbon in propane"

    # Use AngleDialog logic via importing
    main_window = MagicMock()
    dialog = AngleDialog(mol_3d, main_window)
    dialog.atom1_idx = neighbors[0]
    dialog.atom2_idx = central
    dialog.atom3_idx = neighbors[1]
    dialog.update_display()

    angle_measured_text = dialog.angle_input.text()
    if angle_measured_text == "":
        current_angle = dialog.calculate_angle()
        angle_measured = current_angle
    else:
        angle_measured = float(angle_measured_text)

    # Reference Propane (Identical setup to CalculationWorker)
    ref_mol = Chem.MolFromSmiles("CCC")
    ref_mol = Chem.AddHs(ref_mol)
    params = AllChem.ETKDGv2()
    params.randomSeed = 42
    AllChem.EmbedMolecule(ref_mol, params)
    AllChem.MMFFOptimizeMolecule(ref_mol, mmffVariant="MMFF94s")

    # In ref_mol (from SMILES "CCC"), C atoms are 0, 1, 2. Central is 1.
    angle_ref = rdMolTransforms.GetAngleDeg(ref_mol.GetConformer(), 0, 1, 2)

    assert angle_measured == pytest.approx(angle_ref, abs=5.0), (
        f"Angle mismatch: measured {angle_measured:.2f} vs ref {angle_ref:.2f}"
    )


def test_calculation_worker_dihedral_validation(qtbot, app):
    """
    Integration test: Run 3D optimization for n-Butane.
    Check if it converges to a staggered conformation (Trans or Gauche).
    No hardcoded values; check against RDKit staggered preference.
    """
    data = MolecularData()
    # Linear start to avoid bias
    for i in range(4):
        data.add_atom("C", QPointF(i * 50, 0))
        if i > 0:
            data.add_bond(i - 1, i, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "rdkit", "do_optimize": True}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    conf = mol_3d.GetConformer()

    # Path C1-C2-C3-C4
    # We find a chain of 4 carbons.
    positions = conf.GetPositions()
    dihedral = calculate_dihedral(positions, 0, 1, 2, 3)

    # A staggered conformation should have dihedral around 60 (gauche) or 180 (trans).
    # We check if it is NOT eclipsed (near 0, 120).
    is_staggered = (40 < abs(dihedral) < 80) or (160 < abs(dihedral) <= 180)

    assert is_staggered


def test_calculation_worker_conversion_no_optimize(qtbot, app):
    """
    Integration test: 2D to 3D without optimization.
    Check if atom counts and symbols are preserved.
    """
    data = MolecularData()
    data.add_atom("F", QPointF(0, 0))
    data.add_atom("Cl", QPointF(50, 0))
    data.add_bond(0, 1, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "rdkit", "do_optimize": False}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    symbols = {a.GetSymbol() for a in mol_3d.GetAtoms()}
    assert "F" in symbols
    assert "Cl" in symbols
    # Verification: Bond length is non-zero (3D coordinates generated)
    conf = mol_3d.GetConformer()
    dist = rdMolTransforms.GetBondLength(conf, 0, 1)
    assert dist > 0.1


def test_calculation_worker_direct_mode(qtbot, app):
    """
    Integration test: Direct conversion mode.
    Ensures the sketch is centred on the origin, rescaled to ~1.5 A bonds and kept
    flat at Z=0, while added Hs get a small Z offset.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(10, 20))
    c2 = data.add_atom("C", QPointF(60, 20))
    data.add_bond(c1, c2, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "direct", "do_optimize": False}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    conf = mol_3d.GetConformer()

    # Check heavy atoms (should be at Z=0 and match input coords)
    # Note: MolecularData coords are in pixels, MOL block might scale them or keep them.
    # Usually they are kept as is in the MOL block generated by to_mol_block.
    p1 = conf.GetAtomPosition(0)
    p2 = conf.GetAtomPosition(1)

    # Heavy atoms stay coplanar (centring shifts the shared z off exactly 0)
    assert p1.z == pytest.approx(p2.z)
    # The 50 px bond is rescaled to the standard 1.5 A, not left at 50*0.02 = 1.0 A
    assert p2.x - p1.x == pytest.approx(1.5)
    assert p2.y - p1.y == pytest.approx(0.0)

    # The sketch was drawn away from the canvas origin; the result must be centred
    positions = [conf.GetAtomPosition(i) for i in range(mol_3d.GetNumAtoms())]
    n = len(positions)
    assert sum(p.x for p in positions) / n == pytest.approx(0.0, abs=1e-6)
    assert sum(p.y for p in positions) / n == pytest.approx(0.0, abs=1e-6)
    assert sum(p.z for p in positions) / n == pytest.approx(0.0, abs=1e-6)

    # Check added hydrogens (should have non-zero Z)
    h_atoms = [a.GetIdx() for a in mol_3d.GetAtoms() if a.GetSymbol() == "H"]
    assert len(h_atoms) > 0
    for h_idx in h_atoms:
        hp = conf.GetAtomPosition(h_idx)
        assert abs(hp.z) > 0.05


def test_calculation_worker_direct_mode_far_from_canvas_origin(qtbot, app):
    """
    Regression: a sketch drawn far from the canvas origin used to come out of direct
    conversion at its raw canvas position (centroid near 50, 50), so the 3D view
    showed the molecule hundreds of angstroms off-centre.
    """
    data = MolecularData()
    ids = [data.add_atom("C", QPointF(2500 + 75 * i, -2500)) for i in range(4)]
    for a, b in zip(ids, ids[1:]):
        data.add_bond(a, b, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "direct", "do_optimize": False}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    conf = mol_3d.GetConformer()
    positions = [conf.GetAtomPosition(i) for i in range(mol_3d.GetNumAtoms())]

    n = len(positions)
    assert sum(p.x for p in positions) / n == pytest.approx(0.0, abs=1e-6)
    assert sum(p.y for p in positions) / n == pytest.approx(0.0, abs=1e-6)
    assert sum(p.z for p in positions) / n == pytest.approx(0.0, abs=1e-6)
    # Nothing should sit further out than the molecule's own size
    assert max(math.dist((p.x, p.y, p.z), (0.0, 0.0, 0.0)) for p in positions) < 10.0


def test_calculation_worker_direct_mode_rescales_stretched_sketch(qtbot, app):
    """
    Direct mode should normalise the drawn bond length: atoms dragged to a 300 px
    separation must not become a 6 A bond in the 3D result.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(300, 0))
    data.add_bond(c1, c2, order=1)

    worker = CalculationWorker()
    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(
            data.to_mol_block(), {"conversion_mode": "direct", "do_optimize": False}
        )

    conf = blocker.args[0][1].GetConformer()
    p1, p2 = conf.GetAtomPosition(0), conf.GetAtomPosition(1)
    assert math.dist((p1.x, p1.y, p1.z), (p2.x, p2.y, p2.z)) == pytest.approx(1.5)


def _direct(qtbot, block, optimize):
    worker = CalculationWorker()
    with qtbot.waitSignal(worker.finished, timeout=30000) as blocker:
        worker.run_calculation(
            block, {"conversion_mode": "direct", "do_optimize": optimize}
        )
    return blocker.args[0][1]


@pytest.mark.parametrize("smiles", ["CC[C@@H](F)C(=O)O", "CC[C@H](F)C(=O)O"])
def test_direct_mode_tilts_the_added_h_away_from_the_wedge(qtbot, app, smiles):
    """An H on the side of the wedge left the center to chance."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    Chem.WedgeMolBonds(mol, mol.GetConformer())
    (wedge,) = [
        b
        for b in mol.GetBonds()
        if b.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH)
    ]
    center, end = wedge.GetBeginAtomIdx(), wedge.GetEndAtomIdx()

    placed = _direct(qtbot, Chem.MolToMolBlock(mol), optimize=False)
    conf = placed.GetConformer()
    (h_idx,) = [
        n.GetIdx()
        for n in placed.GetAtomWithIdx(center).GetNeighbors()
        if n.GetAtomicNum() == 1
    ]
    level = conf.GetAtomPosition(center).z
    lift = conf.GetAtomPosition(end).z - level
    assert (conf.GetAtomPosition(h_idx).z - level) * lift < 0
    assert (lift > 0) == (wedge.GetBondDir() == Chem.BondDir.BEGINWEDGE)

    built = _direct(qtbot, Chem.MolToMolBlock(mol), optimize=True)
    Chem.AssignStereochemistryFrom3D(built)
    assert Chem.MolToSmiles(Chem.RemoveHs(built)) == Chem.CanonSmiles(smiles)


@pytest.mark.parametrize("force_v3000", [False, True])
def test_direct_mode_reads_the_wedges_of_a_large_molecule(qtbot, app, force_v3000):
    """V2000 leaves no blank between three-digit atom and bond counts."""
    mol = Chem.MolFromSmiles("C[C@](O)(CC)C(=O)O" + "CCO" * 40)
    rdDepictor.Compute2DCoords(mol)
    Chem.WedgeMolBonds(mol, mol.GetConformer())
    block = Chem.MolToMolBlock(mol, forceV3000=force_v3000)

    conf = _direct(qtbot, block, optimize=False).GetConformer()

    depths = [conf.GetAtomPosition(i).z for i in range(mol.GetNumAtoms())]
    assert max(depths) - min(depths) > 0.5


@pytest.mark.parametrize("smiles", ["C/C=C/C", r"C/C=C\C", "O=C(O)/C=C/c1ccccc1"])
def test_second_embedding_attempt_works_for_e_and_z(qtbot, app, smiles):
    """5 A between the ends of an E bond is out of reach, so the retry failed."""
    from moleditpy.ui import calculation_worker

    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    embed = calculation_worker.rdDistGeom.EmbedMolecule
    results = [-1]

    def first_fails(*args):
        if len(results) == 1:
            results.append(-1)
            return -1
        results.append(embed(*args))
        return results[-1]

    worker = CalculationWorker()
    with patch.object(calculation_worker.rdDistGeom, "EmbedMolecule", first_fails):
        with qtbot.waitSignal(worker.finished, timeout=30000) as blocker:
            worker.run_calculation(
                Chem.MolToMolBlock(mol), {"conversion_mode": "rdkit"}
            )

    assert results == [-1, -1, 0]
    built = blocker.args[0][1]
    Chem.AssignStereochemistryFrom3D(built)
    assert Chem.MolToSmiles(Chem.RemoveHs(built)) == Chem.CanonSmiles(smiles)


def test_calculation_worker_halt_logic(qtbot, app):
    """
    Integration test: Verify halt mechanism.
    """
    data = MolecularData()
    data.add_atom("C", QPointF(0, 0))
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    worker.halt_ids = {123}  # Halt this specific ID
    settings = {"worker_id": 123}

    with qtbot.waitSignal(worker.error, timeout=5000) as blocker:
        worker.run_calculation(mol_block, settings)

    # Payload is (worker_id, msg)
    err_id, err_msg = blocker.args[0]
    assert err_id == 123
    assert "Halted" in err_msg


def test_calculation_worker_global_halt(qtbot, app):
    """
    Integration test: Verify global halt.
    """
    data = MolecularData()
    data.add_atom("C", QPointF(0, 0))
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    worker.halt_all = True
    settings = {"worker_id": None}

    with qtbot.waitSignal(worker.error, timeout=5000) as blocker:
        worker.run_calculation(mol_block, settings)

    err_id, err_msg = blocker.args[0]
    assert err_id is None
    assert "Halted" in err_msg


def test_calculation_worker_invalid_input(qtbot, app):
    """
    Test error handling for empty input.
    """
    worker = CalculationWorker()
    with qtbot.waitSignal(worker.error, timeout=5000) as blocker:
        worker.run_calculation("", None)

    _, err_msg = blocker.args[0]
    assert "No atoms to convert" in err_msg


def test_calculation_worker_isolation(qtbot, app):
    """
    Ensure worker_id correctly isolates halt signals.
    """
    data = MolecularData()
    data.add_atom("C", QPointF(0, 0))
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    worker.halt_ids = {456}  # Halt 456, but 789 should run

    # Run for 789
    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, {"worker_id": 789})

    res_id, _ = blocker.args[0]
    assert res_id == 789


def test_calculation_worker_direct_mode_stereo(qtbot, app):
    """
    Integration test: Direct mode with wedge/dash bonds.
    Verify that Z-offsets are applied to the 'end' atoms of stereo bonds.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(50, 0))  # Bond 0-1
    c3 = data.add_atom("C", QPointF(0, 50))  # Bond 0-2 (stereo)
    data.add_bond(c1, c2, order=1)
    # 0 -> 2 is wedge
    data.add_bond(c1, c3, order=1, stereo=1)  # 1=wedge
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "direct", "do_optimize": False}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    conf = mol_3d.GetConformer()

    # c1(0) is at origin, c2(1) is flat, c3(2) should have Z offset
    p1 = conf.GetAtomPosition(0)
    p2 = conf.GetAtomPosition(1)
    p3 = conf.GetAtomPosition(2)

    assert p1.z == pytest.approx(p2.z)
    # The wedge is tilted out of plane by 35 deg, which keeps the bond at 1.5 A
    assert p3.z - p1.z == pytest.approx(1.5 * math.sin(math.radians(35.0)))
    assert math.dist((p1.x, p1.y, p1.z), (p3.x, p3.y, p3.z)) == pytest.approx(1.5)


def test_calculation_worker_constraint_embedding_fallback(qtbot, app):
    """
    Test the fallback to constraint-based embedding when initial embedding fails.
    """
    data = MolecularData()
    data.add_atom("C", QPointF(0, 0))
    mol_block = data.to_mol_block()

    worker = CalculationWorker()

    with patch(
        "moleditpy.ui.calculation_worker.rdDistGeom.EmbedMolecule"
    ) as mock_embed:
        # First (standard) fails (-1), second (constraint) succeeds (1);
        # extend list to avoid StopIteration if called more than twice
        mock_embed.side_effect = [-1] + [1] * 5

        with qtbot.waitSignal(worker.finished, timeout=10000):
            worker.run_calculation(mol_block, {"conversion_mode": "rdkit"})

        assert mock_embed.call_count >= 2


def test_calculation_worker_opt_failure_auto_fallback_to_uff(qtbot, app):
    """
    Test that MMFF optimization failure auto-falls back to UFF.
    """
    data = MolecularData()
    c = data.add_atom("C", QPointF(0, 0))
    # We use at least 2 atoms so RDKit Mol is definitely valid
    c2 = data.add_atom("C", QPointF(50, 0))
    data.add_bond(c, c2)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    status_messages = []
    worker.status_update.connect(lambda msg: status_messages.append(msg))

    with (
        patch(
            "moleditpy.ui.calculation_worker.rdForceFieldHelpers."
            "MMFFGetMoleculeProperties",
            return_value=None,
        ) as mock_mmff_props,
    ):
        with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
            worker.run_calculation(
                mol_block,
                {"conversion_mode": "rdkit", "optimization_method": "MMFF_RDKIT"},
            )

        assert mock_mmff_props.called
        res_id, res_mol = blocker.args[0]
        assert res_mol is not None
        assert res_mol.HasProp("_pme_optimization_method")
        assert res_mol.GetProp("_pme_optimization_method") == "UFF_RDKIT"
        assert any(
            "Process completed (RDKit Conversion / UFF (RDKit))" in msg
            for msg in status_messages
        )


def test_calculation_worker_mmff_variants(qtbot, app):
    """
    Test switching between MMFF94 and MMFF94s.
    """
    data = MolecularData()
    data.add_atom("C", QPointF(0, 0))
    mol_block = data.to_mol_block()

    worker = CalculationWorker()

    with patch(
        "moleditpy.ui.calculation_worker.rdForceFieldHelpers.MMFFGetMoleculeProperties"
    ) as mock_props:
        # Test MMFF94
        worker.run_calculation(mol_block, {"optimization_method": "MMFF94_RDKIT"})
        qtbot.wait(500)
        # Check if called with MMFF94
        found = False
        for call in mock_props.call_args_list:
            if call.kwargs.get("mmffVariant") == "MMFF94":
                found = True
        assert found


def test_calculation_worker_complex_direct_h_placement(qtbot, app):
    """
    Test direct mode with 4 hydrogens on a carbon to hit the rotation/offset logic.
    """
    data = MolecularData()
    c = data.add_atom("C", QPointF(0, 0))
    # Add 4 Hs in 2D
    h1 = data.add_atom("H", QPointF(10, 0))
    h2 = data.add_atom("H", QPointF(-10, 0))
    h3 = data.add_atom("H", QPointF(0, 10))
    h4 = data.add_atom("H", QPointF(0, -10))
    data.add_bond(c, h1)
    data.add_bond(c, h2)
    data.add_bond(c, h3)
    data.add_bond(c, h4)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "direct", "do_optimize": False}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    assert mol_3d.GetNumAtoms() >= 5


# ---------------------------------------------------------------------------
# Unit tests for module-level helpers and new code paths
# ---------------------------------------------------------------------------
from moleditpy.ui.calculation_worker import (
    WorkerHaltError,
    _iterative_optimize,
    _adjust_collision_avoidance,
)


def test_worker_halt_error_is_exception():
    """WorkerHaltError is a proper Exception subclass."""
    err = WorkerHaltError("test halt")
    assert isinstance(err, Exception)
    assert str(err) == "test halt"


def test_worker_halt_error_not_caught_by_generic():
    """WorkerHaltError should propagate through except Exception if re-raised."""
    with pytest.raises(WorkerHaltError, match="Halted"):
        try:
            raise WorkerHaltError("Halted")
        except WorkerHaltError:
            raise


@pytest.mark.parametrize("mode", ["fallback", "direct"])
@pytest.mark.parametrize("radical", [0, 1])
def test_conversion_keeps_the_radicals_of_a_metal_with_arrows(
    qtbot, app, mode, radical
):
    """[Mg(H2O)6]2+ came out as a triplet, as RDKit counts the arrows."""
    data = MolecularData()
    data.add_atom("Mg", QPointF(0, 0), 2 - radical, radical)
    for i in range(6):
        angle = math.radians(60 * i)
        data.add_atom("O", QPointF(75 * math.cos(angle), 75 * math.sin(angle)))
        data.add_bond(i + 1, 0, dative=True)
    worker = CalculationWorker()

    with qtbot.waitSignal(worker.finished, timeout=30000) as blocker:
        worker.run_calculation(data.to_mol_block(), {"conversion_mode": mode})

    mol = blocker.args[0][1]
    assert mol.GetNumAtoms() == 19
    assert estimate_charge_and_multiplicity(mol) == (2 - radical, 1 + radical)


def test_iterative_optimize_mmff(app):
    """_iterative_optimize: MMFF method converges on ethane."""
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    result = _iterative_optimize(
        mol, "MMFF94s", lambda: False, lambda m: None, max_iters=200, chunk_size=50
    )
    assert result is True


def test_iterative_optimize_uff(app):
    """_iterative_optimize: UFF method converges on ethane."""
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    result = _iterative_optimize(
        mol, "UFF", lambda: False, lambda m: None, max_iters=200, chunk_size=50
    )
    assert result is True


def test_iterative_optimize_mmff94_variant(app):
    """_iterative_optimize: MMFF94 (non-s) variant."""
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    result = _iterative_optimize(
        mol, "MMFF94", lambda: False, lambda m: None, max_iters=200, chunk_size=50
    )
    assert result is True


def test_iterative_optimize_unknown_method(app):
    """_iterative_optimize: unknown method returns False."""
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    result = _iterative_optimize(mol, "INVALID", lambda: False, lambda m: None)
    assert result is False


def test_iterative_optimize_halt_during_optimization(app):
    """_iterative_optimize: raises WorkerHaltError when halted during chunks."""
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    call_count = [0]

    def check_halted():
        call_count[0] += 1
        return call_count[0] >= 2  # Halt on 2nd check (after 1st chunk completes)

    with pytest.raises(WorkerHaltError):
        _iterative_optimize(
            mol, "UFF", check_halted, lambda m: None, max_iters=4000, chunk_size=10
        )


def _embedded(smiles):
    """The conformer a conversion hands to the force field."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv2()
    params.randomSeed = 42
    assert AllChem.EmbedMolecule(mol, params) == 0
    return mol


def _distances(mol):
    positions = mol.GetConformer().GetPositions()
    return np.linalg.norm(positions[:, None] - positions[None], axis=2)


@pytest.mark.parametrize(
    "metal, smiles",
    [
        ("Pt", "[NH3+][Pt-2]([NH3+])(Cl)Cl"),
        ("Pd", "CC(=O)O[Pd]OC(C)=O"),
        (
            "Pd",
            "Cl[Pd-2](Cl)([P+](c1ccccc1)(c1ccccc1)c1ccccc1)"
            "[P+](c1ccccc1)(c1ccccc1)c1ccccc1",
        ),
        ("Cu", "CC1=CC(C)=[O+][Cu-2]2(O1)OC(C)=CC(C)=[O+]2"),
        ("Zn", "CC[Zn]CC"),
        ("Fe", "Cl[Fe](Cl)Cl"),
    ],
)
def test_uff_keeps_the_ligands_of_untyped_metals(app, metal, smiles):
    """UFF has no terms for them, so their ligands collapsed or flew off."""
    mol = _embedded(smiles)
    centre = next(a for a in mol.GetAtoms() if a.GetSymbol() == metal)
    fixed = [centre.GetIdx(), *(n.GetIdx() for n in centre.GetNeighbors())]
    before = mol.GetConformer().GetPositions()[fixed]
    notes = []
    assert _iterative_optimize(mol, "UFF", lambda: False, lambda m: None, notes=notes)
    np.testing.assert_allclose(mol.GetConformer().GetPositions()[fixed], before)
    after = _distances(mol)
    np.fill_diagonal(after, 9.0)
    assert after.min() > 0.9
    assert notes == [
        f"no UFF parameters for {metal}: metal and bonded atoms kept in place"
    ]


def test_uff_keeps_a_square_planar_metal(app):
    """RDKit's UFF knows square-planar Pt, but bends it to 71 and 109 degrees."""
    mol = Chem.MolFromSmiles("Cl[Pt-2](Cl)(Cl)Cl")
    conf = Chem.Conformer(5)
    corners = {0: (1, 0), 2: (0, 1), 3: (-1, 0), 4: (0, -1)}
    for atom, (x, y) in corners.items():
        conf.SetAtomPosition(atom, (2.33 * x, 2.33 * y, 0.05 * x))
    mol.AddConformer(conf)
    mol = Chem.MolFromMolBlock(Chem.MolToMolBlock(mol))
    before = _distances(mol)
    notes = []
    assert _iterative_optimize(mol, "UFF", lambda: False, lambda m: None, notes=notes)
    np.testing.assert_allclose(_distances(mol), before, atol=0.02)
    assert notes == [
        "UFF cannot treat square-planar Pt: metal and bonded atoms kept in place"
    ]


def test_uff_moves_typed_metals_freely(app):
    """A metal UFF has parameters for is optimized as before."""
    mol = _embedded("Cl[Ti](Cl)(Cl)Cl")
    notes = []
    assert _iterative_optimize(mol, "UFF", lambda: False, lambda m: None, notes=notes)
    chlorines = [2, 3, 4]
    np.testing.assert_allclose(_distances(mol)[0, chlorines], 3.82, atol=0.02)
    assert notes == []


def test_conversion_names_the_missing_uff_parameters(app):
    """The status says it, while the stored method name stays."""
    worker = CalculationWorker()
    messages, results = [], []
    worker.status_update.connect(messages.append)
    worker.finished.connect(results.append)
    mol = Chem.MolFromSmiles("CC[Zn]CC")
    AllChem.Compute2DCoords(mol)
    worker.run_calculation(Chem.MolToMolBlock(mol), {"worker_id": 1})
    assert "UFF (RDKit); no UFF parameters for Zn" in messages[-1]
    assert results[0][1].GetProp("_pme_optimization_method") == "UFF_RDKIT"


def test_minimizer_gets_all_steps_in_one_run(app, monkeypatch):
    """Every restart loses what it learned, so large molecules never converged."""
    calls = []
    optimize = rdForceFieldHelpers.OptimizeMolecule

    def recorded(ff, maxIters):
        calls.append(maxIters)
        return optimize(ff, maxIters=maxIters)

    monkeypatch.setattr(rdForceFieldHelpers, "OptimizeMolecule", recorded)
    mol = _embedded("C" * 16)
    notes = []
    assert _iterative_optimize(
        mol, "MMFF94s", lambda: False, lambda m: None, notes=notes
    )
    assert calls == [4000]
    assert notes == []


def test_unconverged_result_is_named(app):
    """Ending at the step limit is no failure, but not the minimum either."""
    notes = []
    assert _iterative_optimize(
        _embedded("CCCCCC"),
        "MMFF94s",
        lambda: False,
        lambda m: None,
        max_iters=3,
        notes=notes,
    )
    assert notes == ["not converged"]


def test_crowded_drawing_is_not_torn_apart(qtbot, app):
    """Direct mode left morphine with broken bonds and called it completed."""
    mol = Chem.MolFromSmiles("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5")
    rdDepictor.Compute2DCoords(mol)
    worker = CalculationWorker()
    with qtbot.waitSignal(worker.finished, timeout=30000) as done:
        worker.run_calculation(
            Chem.MolToMolBlock(mol),
            {"conversion_mode": "direct", "optimization_method": "UFF_RDKIT"},
        )
    built = done.args[0][1]
    points = built.GetConformer().GetPositions()
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in built.GetBonds()]
    lengths = [np.linalg.norm(points[i] - points[j]) for i, j in bonds]
    assert 0.9 < min(lengths) and max(lengths) < 1.7


def test_a_stuck_minimization_is_named(app, monkeypatch):
    """RDKit answers 0 for converged also where it only finds no way on."""
    monkeypatch.setattr(rdForceFieldHelpers, "OptimizeMolecule", lambda ff, maxIters: 0)
    mol = _embedded("CCCCCC")
    mol.GetConformer().SetAtomPosition(0, [9.0, 0.0, 0.0])
    notes = []
    assert _iterative_optimize(mol, "UFF", lambda: False, lambda m: None, notes=notes)
    assert notes == ["not converged"]


def test_halt_does_not_wait_for_the_minimizer(app, monkeypatch):
    """RDKit cannot be interrupted, so the worker leaves the run behind."""
    release = threading.Event()
    started = threading.Event()

    def endless(ff, maxIters):
        started.set()
        release.wait(20)
        return 0

    monkeypatch.setattr(rdForceFieldHelpers, "OptimizeMolecule", endless)
    begin = time.monotonic()
    try:
        with pytest.raises(WorkerHaltError):
            _iterative_optimize(
                _embedded("CC"), "MMFF94s", started.is_set, lambda m: None
            )
        assert time.monotonic() - begin < 1.0
    finally:
        release.set()


def test_error_of_the_minimizer_reaches_the_worker(app, monkeypatch):
    """It ran on a thread of its own, where nobody would see it."""

    def broken(ff, maxIters):
        raise RuntimeError("bad direction")

    monkeypatch.setattr(rdForceFieldHelpers, "OptimizeMolecule", broken)
    messages = []
    assert not _iterative_optimize(
        _embedded("CC"), "MMFF94s", lambda: False, messages.append
    )
    assert "bad direction" in messages[-1]


def test_rdkit_without_optimize_molecule_minimizes_in_chunks(app, monkeypatch):
    """The older call blocks the window, so it only gets short runs."""
    monkeypatch.delattr(rdForceFieldHelpers, "OptimizeMolecule")
    mol = _embedded("CCO")
    reference = Chem.Mol(mol)
    assert _iterative_optimize(mol, "MMFF94s", lambda: False, lambda m: None)
    AllChem.MMFFOptimizeMolecule(reference, mmffVariant="MMFF94s", maxIters=4000)
    np.testing.assert_allclose(
        mol.GetConformer().GetPositions(),
        reference.GetConformer().GetPositions(),
        atol=1e-4,
    )
    checks = iter([False, True])
    with pytest.raises(WorkerHaltError):
        _iterative_optimize(
            _embedded("C" * 12),
            "MMFF94s",
            lambda: next(checks),
            lambda m: None,
            chunk_size=2,
        )


def test_iterative_optimize_props_none(app):
    """_iterative_optimize: returns False when MMFF properties cannot be computed."""
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    with (
        patch(
            "moleditpy.ui.calculation_worker.rdForceFieldHelpers.MMFFGetMoleculeProperties",
            return_value=None,
        ),
        patch(
            "moleditpy.ui.calculation_worker.rdForceFieldHelpers.UFFGetMoleculeForceField",
            return_value=None,
        ),
    ):
        result = _iterative_optimize(mol, "MMFF94s", lambda: False, lambda m: None)
    assert result is False


def test_iterative_optimize_ff_none(app):
    """_iterative_optimize: returns False when UFF force field is None."""
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    with patch(
        "moleditpy.ui.calculation_worker.rdForceFieldHelpers.UFFGetMoleculeForceField",
        return_value=None,
    ):
        result = _iterative_optimize(mol, "UFF", lambda: False, lambda m: None)
    assert result is False


def test_adjust_collision_avoidance_single_fragment(app):
    """_adjust_collision_avoidance: single fragment returns immediately (no-op)."""
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    status_msgs = []
    _adjust_collision_avoidance(mol, lambda: False, lambda m: status_msgs.append(m))
    # Single fragment → should return before emitting any status
    assert len(status_msgs) == 0


def test_adjust_collision_avoidance_multi_fragment(app):
    """_adjust_collision_avoidance: two overlapping fragments get separated."""
    # Create two separate methane molecules very close together
    mol = Chem.MolFromSmiles("C.C")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    # Force the two carbons on top of each other
    conf = mol.GetConformer()
    frags = Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False)
    assert len(frags) == 2

    # Move all atoms of second fragment to same position as first fragment
    ref_pos = conf.GetAtomPosition(frags[0][0])
    for idx in frags[1]:
        conf.SetAtomPosition(idx, [ref_pos.x, ref_pos.y, ref_pos.z])

    status_msgs = []
    _adjust_collision_avoidance(mol, lambda: False, lambda m: status_msgs.append(m))

    # Should have emitted at least "Resolving..." and "Collision avoidance completed."
    assert len(status_msgs) >= 2
    assert "Resolving" in status_msgs[0]
    assert "completed" in status_msgs[-1]


def test_adjust_collision_avoidance_halt(app):
    """_adjust_collision_avoidance: raises WorkerHaltError when halted."""
    mol = Chem.MolFromSmiles("C.C")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())

    # Force collision
    conf = mol.GetConformer()
    frags = Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False)
    ref_pos = conf.GetAtomPosition(frags[0][0])
    for idx in frags[1]:
        conf.SetAtomPosition(idx, [ref_pos.x, ref_pos.y, ref_pos.z])

    with pytest.raises(WorkerHaltError):
        _adjust_collision_avoidance(mol, lambda: True, lambda m: None)


def test_calculation_worker_direct_with_optimize(qtbot, app):
    """
    Integration test: Direct conversion mode with do_optimize=True.
    Ensures optimization runs on the direct-mode structure.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(10, 20))
    c2 = data.add_atom("C", QPointF(60, 20))
    data.add_bond(c1, c2, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "direct", "do_optimize": True}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None
    assert mol_3d.GetNumConformers() >= 1


def test_calculation_worker_optimized_result_better(qtbot, app):
    """
    Integration test: Optimized ethane should have a C-C bond length
    within a reasonable range (~1.52 Å for MMFF94s).
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(50, 0))
    data.add_bond(c1, c2, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(
            mol_block, {"conversion_mode": "rdkit", "do_optimize": True}
        )

    mol_3d = blocker.args[0][1]
    conf = mol_3d.GetConformer()

    # Find C-C bond
    for b in mol_3d.GetBonds():
        if b.GetBeginAtom().GetSymbol() == "C" and b.GetEndAtom().GetSymbol() == "C":
            dist = rdMolTransforms.GetBondLength(
                conf, b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            )
            # Reasonable C-C single bond range after optimization
            assert 1.3 < dist < 1.7, f"Unexpected C-C bond length: {dist}"
            break


def test_calculation_worker_optimize_only_mmff(qtbot, app):
    """
    Integration test: optimize_only mode with MMFF method.
    Verifies that optimize_only skips embedding and only runs optimization.
    """
    # Create ethane with a valid 3D conformer
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())
    mol_block = Chem.MolToMolBlock(mol)

    worker = CalculationWorker()
    settings = {"conversion_mode": "optimize_only", "optimization_method": "MMFF94s"}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None
    assert mol_3d.GetNumConformers() >= 1


def test_calculation_worker_optimize_only_uff(qtbot, app):
    """
    Integration test: optimize_only mode with UFF method.
    """
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())
    mol_block = Chem.MolToMolBlock(mol)

    worker = CalculationWorker()
    settings = {"conversion_mode": "optimize_only", "optimization_method": "UFF"}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None


def test_calculation_worker_optimize_only_default(qtbot, app):
    """
    Integration test: optimize_only mode with default (no optimization_method).
    Should fallback to MMFF94s then UFF if needed.
    """
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())
    mol_block = Chem.MolToMolBlock(mol)

    worker = CalculationWorker()
    settings = {"conversion_mode": "optimize_only"}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None


def test_calculation_worker_optimize_only_mmff94_variant(qtbot, app):
    """
    Integration test: optimize_only mode with MMFF94 (non-s) variant.
    """
    mol = Chem.MolFromSmiles("CC")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())
    mol_block = Chem.MolToMolBlock(mol)

    worker = CalculationWorker()
    settings = {
        "conversion_mode": "optimize_only",
        "optimization_method": "MMFF94_RDKIT",
    }

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None


def test_calculation_worker_status_signals(qtbot, app):
    """
    Integration test: verify status_update signals are emitted during conversion.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(50, 0))
    data.add_bond(c1, c2, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    status_messages = []
    worker.status_update.connect(lambda msg: status_messages.append(msg))

    with qtbot.waitSignal(worker.finished, timeout=10000):
        worker.run_calculation(
            mol_block, {"conversion_mode": "rdkit", "do_optimize": True}
        )

    # Should have received at least one status update
    assert len(status_messages) >= 1
    assert any("3D" in msg or "Creating" in msg for msg in status_messages)


def test_calculation_worker_multi_fragment_rdkit(qtbot, app):
    """
    Integration test: multi-fragment molecule triggers collision avoidance in RDKit path.
    """
    # Two separate methane molecules
    mol = Chem.MolFromSmiles("C.C")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())
    mol_block = Chem.MolToMolBlock(mol)

    worker = CalculationWorker()
    status_messages = []
    worker.status_update.connect(lambda msg: status_messages.append(msg))

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(
            mol_block, {"conversion_mode": "rdkit", "do_optimize": True}
        )

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None
    # Multi-fragment should trigger collision avoidance status messages
    collision_msgs = [
        m for m in status_messages if "collision" in m.lower() or "Resolving" in m
    ]
    assert len(collision_msgs) >= 1


def test_calculation_worker_direct_dash_stereo(qtbot, app):
    """
    Integration test: direct mode with a dash bond.
    Verifies negative Z-offset for the dash end atom.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(50, 0))
    c3 = data.add_atom("C", QPointF(0, 50))
    data.add_bond(c1, c2, order=1)
    data.add_bond(c1, c3, order=1, stereo=2)  # 2=dash
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {"conversion_mode": "direct", "do_optimize": False}

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    conf = mol_3d.GetConformer()
    # The dash end atom should be tilted below the plane without stretching the bond
    p1 = conf.GetAtomPosition(0)
    p3 = conf.GetAtomPosition(2)
    assert p3.z - p1.z == pytest.approx(-1.5 * math.sin(math.radians(35.0)))
    assert math.dist((p1.x, p1.y, p1.z), (p3.x, p3.y, p3.z)) == pytest.approx(1.5)


def test_calculation_worker_direct_mmff94_rdkit_variant(qtbot, app):
    """
    Integration test: direct mode with do_optimize=True and MMFF94_RDKIT variant.
    Covers line 832 where optimization_method is checked for MMFF94_RDKIT.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(10, 20))
    c2 = data.add_atom("C", QPointF(60, 20))
    data.add_bond(c1, c2, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    settings = {
        "conversion_mode": "direct",
        "do_optimize": True,
        "optimization_method": "MMFF94_RDKIT",
    }

    with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
        worker.run_calculation(mol_block, settings)

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None
    assert mol_3d.GetNumConformers() >= 1


def test_calculation_worker_fallback_to_direct(qtbot, app):
    """
    Integration test: fallback mode with
    RDKit embedding forced to fail. Should fall through to direct conversion
    as last resort.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(50, 0))
    data.add_bond(c1, c2, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()
    status_messages = []
    worker.status_update.connect(lambda msg: status_messages.append(msg))

    # Force embedding failure to exercise Direct fallback.
    with (
        patch(
            "moleditpy.ui.calculation_worker.rdDistGeom.EmbedMolecule", return_value=-1
        ),
    ):
        with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
            worker.run_calculation(
                mol_block, {"conversion_mode": "fallback", "do_optimize": False}
            )

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None
    assert mol_3d.GetNumConformers() >= 1
    # Should have hit the direct conversion path message
    assert any("direct" in m.lower() or "Direct" in m for m in status_messages)


def test_calculation_worker_fallback_to_direct_with_optimize(qtbot, app):
    """
    Integration test: fallback-to-direct with do_optimize=True.
    Direct conversion should still run optimization after coordinate placement.
    """
    data = MolecularData()
    c1 = data.add_atom("C", QPointF(0, 0))
    c2 = data.add_atom("C", QPointF(50, 0))
    data.add_bond(c1, c2, order=1)
    mol_block = data.to_mol_block()

    worker = CalculationWorker()

    with (
        patch(
            "moleditpy.ui.calculation_worker.rdDistGeom.EmbedMolecule", return_value=-1
        ),
    ):
        with qtbot.waitSignal(worker.finished, timeout=10000) as blocker:
            worker.run_calculation(
                mol_block, {"conversion_mode": "fallback", "do_optimize": True}
            )

    mol_3d = blocker.args[0][1]
    assert mol_3d is not None
    assert mol_3d.GetNumConformers() >= 1


def test_direct_mode_reads_wedges_of_a_v3000_block(qtbot, app):
    """A dative bond makes the block V3000; its wedge must still lift the atom."""
    data = MolecularData()
    for symbol, x, y in (
        ("P", 0, 0),
        ("C", 75, 0),
        ("F", 0, 75),
        ("Cl", -75, 0),
        ("Pd", 0, -75),
    ):
        data.add_atom(symbol, (x, y))
    data.add_bond(0, 1, 1, 1)
    data.add_bond(0, 2, 1, 2)
    data.add_bond(0, 3)
    data.add_bond(0, 4, dative=True)
    block = data.to_mol_block()
    assert "V3000" in block

    worker = CalculationWorker()
    results = []
    worker.finished.connect(results.append)
    worker.run_calculation(block, {"conversion_mode": "direct", "do_optimize": False})

    assert results
    mol = results[0][1] if isinstance(results[0], tuple) else results[0]
    z = [mol.GetConformer().GetAtomPosition(i).z for i in range(5)]
    assert z[1] - z[0] > 0.5
    assert z[2] - z[0] < -0.5

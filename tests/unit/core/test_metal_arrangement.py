"""Reading, tagging and restoring the ligand order of four-coordinate metals."""

import math

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor

from moleditpy.core.metal_arrangement import (
    clear_square_planar_tags,
    has_planar_chelate,
    is_square_planar,
    lay_out_keeping_arrangements,
    opposite_ligands,
    read_arrangements,
    tag_arrangements,
)

CISPLATIN = "[NH3]->[Pt](<-[NH3])(Cl)Cl"
GLYCINATE = "O=C1C[NH2]->[Pt]2(O1)<-[NH2]CC(=O)O2"


def _metal(mol):
    return next(
        a for a in mol.GetAtoms() if a.GetDegree() == 4 and a.GetAtomicNum() > 20
    )


def _swap(mol):
    """Coordinates of *mol* with two neighbouring ligands of its metal exchanged."""
    order = read_arrangements(mol)[_metal(mol).GetIdx()]
    conf = mol.GetConformer()
    first, second = (conf.GetAtomPosition(i) for i in order[:2])
    conf.SetAtomPosition(order[0], second)
    conf.SetAtomPosition(order[1], first)


def _opposites(mol):
    order = read_arrangements(mol)[_metal(mol).GetIdx()]
    return {frozenset(order[::2]), frozenset(order[1::2])}


@pytest.mark.parametrize(
    "smiles, expected",
    [
        (CISPLATIN, True),
        ("N[Pt](N)(Cl)Cl", True),  # ammine on a plain bond
        ("[Cl-]->[Pt+2](<-[Cl-])(<-[Cl-])<-[Cl-]", True),
        ("Cl[Pt-2](Cl)(Cl)Cl", True),
        ("CP(C)(C)->[Pd](Cl)(Cl)<-P(C)(C)C", True),
        ("[NH3]->[Ni](Cl)(Cl)<-[NH3]", True),
        ("CP(C)(C)->[Rh](Cl)(<-P(C)(C)C)<-P(C)(C)C", True),
        ("[O+]#[C-]->[Ir](Cl)(<-P(C)(C)C)<-P(C)(C)C", True),
        ("O=C=[Ir](Cl)(<-P(C)(C)C)<-P(C)(C)C", True),
        ("Cl[Au](Cl)(Cl)<-n1ccccc1", True),
        ("Cl[Ni-2](Cl)(Cl)Cl", False),
        ("[O+]#[C-]->[Ni](<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]", False),
        ("CP(C)(C)->[Pd](<-P(C)(C)C)(<-P(C)(C)C)<-P(C)(C)C", False),
        ("[NH3]->[Zn](Cl)(Cl)<-[NH3]", False),
        ("[NH3]->[Cu](Cl)(Cl)<-[NH3]", False),
        ("Cl[Ti](Cl)(Cl)Cl", False),
        ("[NH3]->[Pt](Cl)Cl", False),  # three ligands
        ("CC(C)(C)C", False),
    ],
)
def test_which_metals_are_square_planar(smiles, expected):
    mol = Chem.MolFromSmiles(smiles)
    centre = max(mol.GetAtoms(), key=lambda a: (a.GetDegree(), a.GetAtomicNum()))
    assert is_square_planar(centre) is expected


@pytest.mark.parametrize(
    "wedged, planar", [(0, True), (1, False), (2, False), (4, True)]
)
@pytest.mark.parametrize("v3000", [False, True])
def test_wedges_at_the_metal_draw_a_tetrahedron(wedged, planar, v3000):
    mol = Chem.MolFromSmiles("Cl[Pt-2](Cl)(Cl)Cl")
    rdDepictor.Compute2DCoords(mol)
    lines = Chem.MolToMolBlock(mol, forceV3000=v3000).splitlines()
    rewritten = 0
    for n, line in enumerate(lines):
        fields = line.split()
        if v3000:
            if line.startswith("M  V30") and len(fields) == 6 and rewritten < wedged:
                a, b = sorted(fields[4:], key=lambda i: i != "2")
                lines[n] = f"M  V30 {fields[2]} 1 {a} {b} CFG={1 + 2 * (rewritten % 2)}"
                rewritten += 1
        elif len(fields) in (3, 4) and n > 8 and rewritten < wedged:
            a, b = sorted(fields[:2], key=lambda i: i != "2")
            lines[n] = f"{a:>3}{b:>3}  1  {1 + 5 * (rewritten % 2)}"
            rewritten += 1
    assert rewritten == wedged
    read = Chem.MolFromMolBlock("\n".join(lines), removeHs=False)
    assert is_square_planar(_metal(read)) is planar


def test_tag_says_which_ligands_are_opposite():
    mol = Chem.MolFromSmiles("[NH3]->[Pt](Br)(Cl)F")
    rdDepictor.Compute2DCoords(mol)
    for _ in range(3):
        _swap(mol)
        tag_arrangements(mol, read_arrangements(mol))
        pairs = {frozenset(pair) for pair in opposite_ligands(_metal(mol))}
        assert pairs == _opposites(mol)
        # RDKit reads the tag the same way.
        embedded = Chem.AddHs(mol)
        assert AllChem.EmbedMolecule(embedded, randomSeed=42) == 0
        assert _opposites(embedded) == pairs
    assert clear_square_planar_tags(mol) == [_metal(mol).GetIdx()]
    assert opposite_ligands(_metal(mol)) == []
    assert clear_square_planar_tags(mol) == []


@pytest.mark.parametrize("coordgen", [False, True])
@pytest.mark.parametrize(
    "smiles",
    [
        CISPLATIN,
        "[NH3]->[Zn](Cl)(Cl)<-[NH3]",
        "CP(C)(C)->[Pd](Cl)(Br)<-P(C)(C)c1ccccc1",
        CISPLATIN + ".CCO",  # another molecule on the canvas
        "Cl[Pt](<-[NH3])(<-[NH3])<-[NH2]CCCCCC[NH2]->[Pt](Cl)(<-[NH3])<-[NH3]",
        GLYCINATE,
        "CC1C[NH2]->[Ni]2(O1)<-[NH2]CC(=O)O2",
    ],
)
def test_layout_keeps_the_arrangement(smiles, coordgen):
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)

    def lay_out(target):
        rdDepictor.SetPreferCoordGen(coordgen)
        try:
            rdDepictor.Compute2DCoords(target)
        finally:
            rdDepictor.SetPreferCoordGen(False)

    chelates = "1" in smiles and "c1" not in smiles
    for _ in range(1 if chelates else 3):
        wanted = _opposites(mol)
        lay_out_keeping_arrangements(mol, lay_out)
        assert _opposites(mol) == wanted
        assert _metal(mol).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        points = mol.GetConformer().GetPositions()
        lengths = [
            math.dist(points[b.GetBeginAtomIdx()], points[b.GetEndAtomIdx()])
            for b in mol.GetBonds()
        ]
        assert max(lengths) < 1.5 * min(lengths)
        if not chelates:
            _swap(mol)


@pytest.mark.parametrize("coordgen", [False, True])
def test_layout_keeps_cis_and_trans_of_two_chelates(coordgen):
    """Mirroring one chelate is the only way from one isomer to the other."""
    results = set()
    for start in (GLYCINATE, "O=C1C[NH2]->[Pt]2(O1)OC(=O)C[NH2]->2"):
        mol = Chem.MolFromSmiles(start)
        rdDepictor.Compute2DCoords(mol)
        for mirrored in (False, True):
            if mirrored:
                metal = _metal(mol).GetIdx()
                order = read_arrangements(mol)[metal]
                tagged = Chem.Mol(mol)
                tag_arrangements(
                    tagged, {metal: (order[1], order[0], order[2], order[3])}
                )
                rdDepictor.Compute2DCoords(tagged)
                mol = tagged
                clear_square_planar_tags(mol)
            wanted = _opposites(mol)
            results.add(
                frozenset(
                    "".join(sorted(mol.GetAtomWithIdx(i).GetSymbol() for i in pair))
                    for pair in wanted
                )
            )
            rdDepictor.SetPreferCoordGen(coordgen)
            try:
                lay_out_keeping_arrangements(mol, rdDepictor.Compute2DCoords)
            finally:
                rdDepictor.SetPreferCoordGen(False)
            assert _opposites(mol) == wanted
    assert len(results) == 2


def test_a_tag_of_the_molecule_itself_is_put_back():
    mol = Chem.MolFromSmiles("[NH3][Pt@SP1]([NH3])(Cl)Cl")
    rdDepictor.Compute2DCoords(mol)
    wanted = _opposites(mol)
    lay_out_keeping_arrangements(mol, rdDepictor.Compute2DCoords)
    assert _metal(mol).GetChiralTag() == Chem.ChiralType.CHI_SQUAREPLANAR
    assert _opposites(mol) == wanted


def test_a_layout_without_coordinates_is_left_to_rdkit():
    mol = Chem.MolFromSmiles(CISPLATIN)
    assert read_arrangements(mol) == {}
    lay_out_keeping_arrangements(mol, rdDepictor.Compute2DCoords)
    assert mol.GetNumConformers() == 1


def test_atoms_on_top_of_the_metal_have_no_arrangement():
    mol = Chem.MolFromSmiles(CISPLATIN)
    rdDepictor.Compute2DCoords(mol)
    metal = _metal(mol).GetIdx()
    conf = mol.GetConformer()
    conf.SetAtomPosition(0, conf.GetAtomPosition(metal))
    assert read_arrangements(mol) == {}


@pytest.mark.parametrize("smiles, expected", [(CISPLATIN, False), (GLYCINATE, True)])
def test_chelate_rings_closed_by_arrows_are_seen(smiles, expected):
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    assert not has_planar_chelate(mol)
    tag_arrangements(mol, read_arrangements(mol))
    assert has_planar_chelate(mol) is expected


@pytest.mark.parametrize(
    "smiles",
    [
        "C1C[Pt]1([PH3])[PH3]",
        "O1O[Pt]1(N)N",
        "C1C[Zr]1(Cl)Cl",
        "[CH2]1=[CH2]->[Pt]<-1(Cl)Cl",
    ],
)
def test_a_metal_in_a_three_membered_ring_has_no_arrangement(smiles):
    """Two bonded ligands cannot stand at 90 degrees; the ring was stretched."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    assert read_arrangements(mol) == {}
    lay_out_keeping_arrangements(mol, rdDepictor.Compute2DCoords)
    metal = next(a for a in mol.GetAtoms() if a.GetDegree() == 4)
    ring = [a.GetIdx() for a in metal.GetNeighbors() if a.GetDegree() == 2]
    points = mol.GetConformer().GetPositions()
    sides = [
        np.linalg.norm(points[i] - points[j])
        for i, j in [ring, (ring[0], metal.GetIdx()), (ring[1], metal.GetIdx())]
    ]
    assert max(sides) == pytest.approx(min(sides), rel=0.05)

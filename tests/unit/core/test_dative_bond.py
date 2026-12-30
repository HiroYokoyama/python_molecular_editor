"""Dative bonds in the data model: hydrogens, valence, MOL blocks and InChI."""

import pytest
from rdkit import Chem
from rdkit.Chem import Descriptors, rdDepictor
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from moleditpy.core.dative_bond import (
    drawn_charge,
    is_arrow,
    parse_with_dative,
    points_to_acceptor,
    wedge_beside_arrows,
    without_dative_bonds,
)
from moleditpy.core.formal_charge import infer_charge_adjustments
from moleditpy.core.mol_geometry import (
    identify_valence_problems,
    inject_ez_stereo_to_mol_block,
)
from moleditpy.core.molecular_data import MolecularData
from moleditpy.core.project_validation import validate_project_data
from moleditpy.core.spin_state import estimate_charge_and_multiplicity


def _build(atoms, bonds):
    """MolecularData from (symbol, x, y) atoms and add_bond argument tuples."""
    data = MolecularData()
    for symbol, x, y in atoms:
        data.add_atom(symbol, (x, y))
    for bond in bonds:
        data.add_bond(*bond)
    return data


def _cisplatin():
    return _build(
        [("Pt", 0, 0), ("Cl", 75, 0), ("Cl", 0, 75), ("N", -75, 0), ("N", 0, -75)],
        [(0, 1), (0, 2), (3, 0, 1, 0, True), (4, 0, 1, 0, True)],
    )


def _adduct(donor, acceptor, substituent=None, count=0):
    """donor -> acceptor, with *count* substituents on the acceptor."""
    atoms = [(donor, -75, 0), (acceptor, 0, 0)]
    atoms += [(substituent, 75 * i, 75) for i in range(count)]
    bonds = [(0, 1, 1, 0, True)] + [(1, 2 + i) for i in range(count)]
    return _build(atoms, bonds)


def _smiles(text, **kwargs):
    return parse_with_dative(
        lambda sanitize: Chem.MolFromSmiles(text, sanitize=sanitize), **kwargs
    )


# --- the record -------------------------------------------------------------


def test_key_runs_from_donor_to_acceptor():
    data = _build([("Pt", 0, 0), ("N", 75, 0)], [])

    key, status = data.add_bond(1, 0, dative=True)

    assert (key, status) == ((1, 0), "created")
    assert data.bonds == {(1, 0): {"order": 1, "stereo": 0, "dative": True}}


def test_other_bonds_are_recorded_as_before():
    """No mark on a bond that is not dative, so old readers see no new key."""
    data = _build([("C", 0, 0), ("N", 75, 0)], [])

    key, _ = data.add_bond(1, 0)

    assert key == (0, 1)
    assert data.bonds[key] == {"order": 1, "stereo": 0}


@pytest.mark.parametrize("order,stereo", [(2, 0), (3, 0), (1, 1), (1, 2)])
def test_only_a_plain_single_bond_can_be_dative(order, stereo):
    data = _build([("N", 0, 0), ("Pt", 75, 0)], [])

    key, _ = data.add_bond(0, 1, order, stereo, dative=True)

    assert "dative" not in data.bonds[key]


def test_adding_a_plain_bond_over_a_dative_one_clears_the_mark():
    data = _build([("Pt", 0, 0), ("N", 75, 0)], [(1, 0, 1, 0, True)])

    key, status = data.add_bond(1, 0)

    assert (key, status) == ((0, 1), "updated")
    assert data.bonds == {(0, 1): {"order": 1, "stereo": 0}}


# --- hydrogens and valence --------------------------------------------------


def test_cisplatin_keeps_its_ammine_hydrogens():
    mol = _cisplatin().to_rdkit_mol()

    assert CalcMolFormula(mol) == "H6Cl2N2Pt"
    assert [b.GetBondType() for b in mol.GetBonds()].count(Chem.BondType.DATIVE) == 2


@pytest.mark.parametrize(
    "data,formula",
    [
        (_adduct("N", "B"), "H6BN"),
        (_adduct("O", "B", "F", 3), "H2BF3O"),
        (_adduct("N", "Al", "Cl", 3), "H3AlCl3N"),
        (_adduct("N", "Sn", "Cl", 4), "H3Cl4NSn"),
        (_adduct("S", "O"), "H2OS"),
    ],
)
def test_main_group_acceptors_get_the_right_hydrogens(data, formula):
    """RDKit refuses these as dative bonds, or gives the acceptor a wrong H."""
    mol = data.to_rdkit_mol()

    assert mol is not None
    assert CalcMolFormula(mol) == formula
    assert identify_valence_problems(data.atoms, data.bonds) == []


def test_a_bond_too_many_is_still_flagged():
    data = _adduct("N", "B", "F", 4)

    assert identify_valence_problems(data.atoms, data.bonds) == [1]


def test_heuristic_valence_check_does_not_count_arrows():
    """The fallback for symbols RDKit does not know: NMe3 -> Xx has 3 bonds."""
    data = _build(
        [("N", 0, 0), ("C", 75, 0), ("C", 0, 75), ("C", -75, 0), ("Xx", 0, -75)],
        [(0, 1), (0, 2), (0, 3), (0, 4, 1, 0, True)],
    )

    assert identify_valence_problems(data.atoms, data.bonds) == []


def test_adjust_charges_leaves_an_adduct_alone():
    data = _adduct("O", "B", "F", 3)

    assert infer_charge_adjustments(data) == {}


def test_adjust_charges_works_beside_an_arrow():
    """H3P -> N(CH3)2 needs N+, on top of the charge the arrow stands for."""
    data = _build(
        [("P", -75, 0), ("N", 0, 0), ("C", 75, 0), ("C", 0, 75)],
        [(0, 1, 1, 0, True), (1, 2), (1, 3)],
    )
    assert identify_valence_problems(data.atoms, data.bonds) == [1]

    assert infer_charge_adjustments(data) == {1: 1}


@pytest.mark.parametrize(
    "first,second,forward",
    [
        ("N", "Pt", True),
        ("Pt", "N", False),
        ("O", "B", True),
        ("Al", "Cl", False),
        ("B", "Pd", True),
        ("C", "N", True),
    ],
)
def test_direction_guess_points_to_the_metal_or_group_13(first, second, forward):
    assert points_to_acceptor(first, second) is forward


# --- MOL blocks -------------------------------------------------------------


def test_mol_block_is_v3000_and_reads_back():
    block = _cisplatin().to_mol_block()

    assert "V3000" in block
    back = Chem.MolFromMolBlock(block)
    assert CalcMolFormula(back) == "H6Cl2N2Pt"
    arrows = [b for b in back.GetBonds() if b.GetBondType() == Chem.BondType.DATIVE]
    assert [
        (b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()) for b in arrows
    ] == [("N", "Pt")] * 2


def test_mol_block_to_boron_is_charge_separated_v2000():
    block = _adduct("N", "B").to_mol_block()

    assert "V2000" in block
    assert Chem.MolToSmiles(Chem.MolFromMolBlock(block)) == "[BH3-][NH3+]"


def test_fallback_mol_block_writes_the_v3000_dative_type():
    """The hand-written block for symbols RDKit does not know."""
    data = _adduct("N", "Xx")

    lines = data.to_mol_block().splitlines()

    assert "V3000" in lines[3]
    assert "M  V30 1 9 1 2" in lines


def test_ez_lines_are_not_put_into_a_v3000_block():
    """RDKit rejects a V3000 block with an M  CFG line in it."""
    data = _build(
        [("C", 0, 0), ("C", 75, 0), ("C", 100, 75), ("N", -25, 75), ("Pt", -25, 150)],
        [(0, 1, 2, 3), (1, 2), (0, 3), (3, 4, 1, 0, True)],
    )
    mol = data.to_rdkit_mol()

    block = inject_ez_stereo_to_mol_block(data.to_mol_block(), mol, data.bonds)

    assert Chem.MolFromMolBlock(block) is not None


# --- reading ----------------------------------------------------------------


def test_parse_marks_a_main_group_arrow_and_its_drawn_charges():
    mol = _smiles("F[B](F)(F)<-O(CC)CC")

    assert CalcMolFormula(mol) == "C4H10BF3O"
    assert [b.GetBeginAtom().GetSymbol() for b in mol.GetBonds() if is_arrow(b)] == [
        "O"
    ]
    assert [drawn_charge(a) for a in mol.GetAtoms()] == [0] * mol.GetNumAtoms()


def test_parse_leaves_other_input_to_rdkit():
    assert _smiles("not a molecule") is None
    assert Chem.MolToSmiles(_smiles("OCC")) == "CCO"


@pytest.mark.parametrize(
    "text", ["C[P@](c1ccccc1)(CC)->B", "C[P@](c1ccccc1)(CC)->[Pd]"]
)
def test_wedges_are_never_put_on_an_arrow(text):
    mol = _smiles(text)
    rdDepictor.Compute2DCoords(mol)
    wanted = Chem.MolToSmiles(mol)

    wedge_beside_arrows(mol)

    wedged = [b for b in mol.GetBonds() if b.GetBondDir() != Chem.BondDir.NONE]
    assert wedged and not any(is_arrow(b) for b in wedged)
    (arrow,) = [b for b in mol.GetBonds() if is_arrow(b)]
    assert arrow.GetBeginAtom().GetSymbol() == "P"
    assert Chem.MolToSmiles(Chem.MolFromMolBlock(Chem.MolToMolBlock(mol))) == wanted


def test_inchi_of_a_complex():
    """PubChem's InChIKey of cisplatin; RDKit alone returns an empty InChI."""
    mol = _cisplatin().to_rdkit_mol()

    for candidate in (mol, Chem.AddHs(mol)):
        key = Chem.MolToInchiKey(without_dative_bonds(candidate))
        assert key == "LXZZYRPGZAFOLE-UHFFFAOYSA-L"
    assert mol.GetNumBonds() == 4


def test_cutting_an_arrow_adds_no_hydrogen_to_the_acceptor():
    """A sodium atom that loses its only bond would turn into NaH."""
    mol = _build([("N", 0, 0), ("Na", 75, 0)], [(0, 1, 1, 0, True)]).to_rdkit_mol()

    assert CalcMolFormula(mol) == "H3NNa"
    assert CalcMolFormula(without_dative_bonds(mol)) == "H3NNa"


# --- radicals and hydrogens of group 1 and 2 metals --------------------------

METALS = [("Li", 1), ("Na", 1), ("K", 1), ("Rb", 1), ("Cs", 1)]
METALS += [("Be", 2), ("Mg", 2), ("Ca", 2), ("Sr", 2), ("Ba", 2), ("Ra", 2)]


def _hydrate(metal, charge, count, radical=0):
    """A metal ion with *count* arrows from water."""
    data = MolecularData()
    data.add_atom(metal, (0, 0), charge, radical)
    for i in range(count):
        data.add_atom("O", (75, 75 * i))
        data.add_bond(i + 1, 0, dative=True)
    return data


def _back(data):
    """The drawing exported to a MOL block and to SMILES, and read again."""
    block = data.to_mol_block()
    yield parse_with_dative(
        lambda sanitize: Chem.MolFromMolBlock(block, sanitize=sanitize, removeHs=False)
    )
    text = Chem.MolToSmiles(data.to_rdkit_mol())
    yield _smiles(text, from_smiles=True)


@pytest.mark.parametrize("metal,charge", METALS)
def test_arrows_give_a_metal_ion_no_radicals_or_hydrogens(metal, charge):
    for count in range(1, 5):
        data = _hydrate(metal, charge, count)
        drawn = data.to_rdkit_mol()
        assert CalcMolFormula(drawn).startswith(f"H{2 * count}")
        for mol in (drawn, *_back(data)):
            assert Descriptors.NumRadicalElectrons(mol) == 0
            assert estimate_charge_and_multiplicity(mol) == (charge, 1)
            assert CalcMolFormula(mol) == CalcMolFormula(drawn)


def test_a_drawn_radical_on_the_metal_survives():
    """Mg+ has one electron left, whatever is coordinated to it."""
    data = _hydrate("Mg", 1, 6, radical=1)

    for mol in (data.to_rdkit_mol(), *_back(data)):
        assert estimate_charge_and_multiplicity(mol) == (1, 2)


@pytest.mark.parametrize(
    "text,radicals",
    [
        ("O->[Mg]", 2),
        ("O->[Na]", 1),
        ("O->[Mg+2]", 0),
        ("C[Mg](Br)(<-O)<-O", 0),
        ("C[Mg]<-O", 1),
        ("O->[MgH]Cl", 0),
    ],
)
def test_electrons_left_on_the_metal_in_a_smiles(text, radicals):
    mol = _smiles(text, from_smiles=True)

    assert Descriptors.NumRadicalElectrons(mol) == radicals


@pytest.mark.parametrize("text", ["[Mg]", "[Fe+3]", "N->[Cu+2]", "N->[Fe+3]", "C[Mg]"])
def test_other_radicals_are_left_to_rdkit(text):
    mol, expected = _smiles(text, from_smiles=True), Chem.MolFromSmiles(text)

    assert [a.GetNumRadicalElectrons() for a in mol.GetAtoms()] == [
        a.GetNumRadicalElectrons() for a in expected.GetAtoms()
    ]


def test_radicals_are_kept_beside_an_arrow_to_boron():
    """This molecule takes the other way through the parser."""
    mol = _smiles("N->B.O->[Mg+2].O->[Mg+]", from_smiles=True)

    metals = [a for a in mol.GetAtoms() if a.GetSymbol() == "Mg"]
    assert [a.GetNumRadicalElectrons() for a in metals] == [0, 1]


# --- project files ----------------------------------------------------------


def _project(**bond):
    record = {"atom1": 0, "atom2": 1, "order": 1, "stereo": 0, **bond}
    atoms = [{"id": i, "symbol": s, "x": i, "y": 0} for i, s in enumerate(("N", "Pt"))]
    return {"2d_structure": {"atoms": atoms, "bonds": [record]}}


def test_project_validation_accepts_the_mark():
    validate_project_data(_project(dative=True))


def test_project_validation_rejects_a_mark_that_is_no_boolean():
    with pytest.raises(ValueError, match="dative"):
        validate_project_data(_project(dative="yes"))


def test_template_dict_keeps_the_mark_and_direction():
    bonds = _cisplatin().to_template_dict("cis")["bonds"]

    assert [(b["atom1"], b["atom2"]) for b in bonds if b.get("dative")] == [
        (3, 0),
        (4, 0),
    ]
    assert all("dative" not in b for b in bonds[:2])

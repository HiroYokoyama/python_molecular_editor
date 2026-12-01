"""resolve_wedge_chirality keeps every stereocenter of RDKit's own depictions.

RDKit lays each molecule out (several layouts per molecule, some rotated)
and wedges it with ``WedgeMolBonds``. RDKit reads those wedges correctly, so
re-wedging must never change or drop a center RDKit read right, and no CIP
label read back from the wedges afterwards may disagree with the SMILES.

21 molecules x 40 layouts = 840 drawings. Crowded layouts are the point:
artemisinin's peroxide bridge draws two bonds of one center 5 degrees apart,
where ``wedge_reading`` used to return CHI_UNSPECIFIED and the re-wedge then
cleared a center RDKit had read correctly.
"""

import math
import random

import pytest
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDepictor

from moleditpy.core.molecular_data import resolve_wedge_chirality, wedge_reading

RDLogger.DisableLog("rdApp.*")

MOLECULES = {
    "tetrodotoxin": "OC[C@@]1(O)[C@H]2O[C@@H]3[C@@H](O)[C@]1(O)[C@@H]1N=C(N)N[C@]3(O)[C@H]12",
    "glucose": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "cholesterol": "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
    "morphine": "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",
    "taxol": (
        "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)"
        "OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C"
    ),
    "artemisinin": "C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1[C@]32OO4",
    "strychnine": "C1CN2CC3=CCO[C@H]4CC(=O)N5[C@H]6[C@H]4[C@H]3C[C@H]2[C@@]61C7=CC=CC=C75",
    "menthol": "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O",
    "alanine": "C[C@H](N)C(=O)O",
    "ephedrine": "C[C@@H]([C@@H](c1ccccc1)O)NC",
    "quinine": "COc1ccc2nccc([C@@H](O)[C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)c2c1",
    "inositol": "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "sucrose": "OC[C@H]1O[C@@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O",
    "erythromycin": (
        "CC[C@@H]1[C@@]([C@@H]([C@H](C(=O)[C@@H](C[C@@]([C@@H]([C@H]([C@@H]([C@H](C(=O)O1)C)"
        "O[C@H]2C[C@@]([C@H]([C@@H](O2)C)O)(C)OC)C)O[C@H]3[C@@H]([C@H](C[C@H](O3)C)N(C)C)O)"
        "(C)O)C)C)O)(C)O"
    ),
    "penicillin_g": "CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)Cc3ccccc3)C(=O)O)C",
    "camphor": "C[C@@]12CC[C@@H](C1(C)C)CC2=O",
    "cocaine": "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)c3ccccc3)C(=O)OC",
    "estradiol": "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCc4c3ccc(c4)O",
    "dexamethasone": (
        "C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@@]4([C@]3([C@H](C[C@@]2([C@]1(C(=O)CO)O)C)O)F)C"
    ),
    "vinblastine": (
        "CC[C@@]1(C[C@@H]2C[C@@](c3[nH]c4ccccc4c3CCN(C2)C1)(c5cc6c(cc5OC)N(C)[C@H]7[C@](O)"
        "([C@H](OC(C)=O)[C@]8(CC)C=CCN9CC[C@]76[C@@H]98)C(=O)OC)C(=O)OC)O"
    ),
    "spiroketal": "C[C@H]1CC[C@@]2(CC1)OCCO2",
}
LAYOUTS = 40

CASES = [(name, layout) for name in MOLECULES for layout in range(LAYOUTS)]


def _cip(mol):
    """CIP labels by atom index, from the chiral tags of *mol*."""
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return {
        atom.GetIdx(): atom.GetProp("_CIPCode")
        for atom in mol.GetAtoms()
        if atom.HasProp("_CIPCode")
    }


def _cip_from_wedges(mol):
    """CIP labels RDKit reads from the wedges and coordinates alone."""
    probe = Chem.Mol(mol)
    for atom in probe.GetAtoms():
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if atom.HasProp("_CIPCode"):
            atom.ClearProp("_CIPCode")
    Chem.AssignChiralTypesFromBondDirs(probe)
    return _cip(probe)


def _depict(smiles, layout):
    """RDKit's wedged depiction of *smiles*: layout *layout*, odd ones rotated."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(
        mol,
        nSample=(layout % 5) * 3,
        sampleSeed=layout,
        nFlipsPerSample=layout % 3,
        permuteDeg4Nodes=bool(layout % 2),
    )
    if layout % 2:
        angle = random.Random(layout).uniform(0.0, 2.0 * math.pi)
        conf = mol.GetConformer()
        for idx in range(mol.GetNumAtoms()):
            pos = conf.GetAtomPosition(idx)
            conf.SetAtomPosition(
                idx,
                (
                    pos.x * math.cos(angle) - pos.y * math.sin(angle),
                    pos.x * math.sin(angle) + pos.y * math.cos(angle),
                    0.0,
                ),
            )
    Chem.WedgeMolBonds(mol, mol.GetConformer())
    # The editor builds its molecule from the drawing: no chiral tags, only
    # coordinates and bond directions.
    for atom in mol.GetAtoms():
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return mol


@pytest.mark.parametrize(("name", "layout"), CASES)
def test_rewedge_keeps_every_center_of_rdkit_depiction(name, layout):
    smiles = MOLECULES[name]
    expected = _cip(Chem.MolFromSmiles(smiles))
    mol = _depict(smiles, layout)
    # RDKit releases differ in how they read their own depictions: 2026.9.3
    # cannot read artemisinin's crowded quaternary carbon back, 2025.9.2
    # reverses a quinine center drawn on a slightly bent line. The re-wedge
    # must keep every center RDKit read right and never leave a wrong one.
    before = _cip_from_wedges(mol)
    read_right = {
        idx: label for idx, label in before.items() if expected.get(idx) == label
    }

    resolve_wedge_chirality(mol)
    after = _cip_from_wedges(mol)

    assert {idx: after.get(idx) for idx in read_right} == read_right
    assert {
        idx: label for idx, label in after.items() if expected.get(idx) != label
    } == {}


def test_wedge_reading_never_answers_unspecified():
    """A reading that decides nothing is None, never CHI_UNSPECIFIED."""
    for name, layout in CASES:
        mol = _depict(MOLECULES[name], layout)
        for idx in range(mol.GetNumAtoms()):
            assert wedge_reading(mol, idx) != Chem.ChiralType.CHI_UNSPECIFIED, (
                name,
                layout,
                idx,
            )

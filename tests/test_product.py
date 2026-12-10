"""Tests for the built product of a pair (``library/product.py``).

Rule decided 2026-12-10: the product is built, not summed. The OH of the acid, the halogen of the
electrophile and one H of the amine leave (an ordinary H before a deuterium; a D on the leaving
atom leaves with it); the two reacting atoms bond; the product must be one sanitised molecule, and
RDKit's ``MolWt`` of it is the mass the cap reads. Every molecule is open and hand-written.
"""

import dataclasses
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import Descriptors

from platepu.classify.engine import load_class
from platepu.library.product import product_masses, product_mol

ROOT = Path(__file__).parents[1]
AMIDE = load_class(ROOT / "configs" / "classes" / "amide_coupling.yml")
BH = load_class(ROOT / "configs" / "classes" / "buchwald_hartwig.yml")
# The earlier electrophile pattern, which still read an iodine(III) as a halide.
BH_TERMINAL_HALIDE_NOT_REQUIRED = dataclasses.replace(
    BH, pattern_a=Chem.MolFromSmarts("[c:1]-[Cl,Br,I]")
)

BENZOIC_ACID = "OC(=O)c1ccccc1"
BENZYLAMINE = "NCc1ccccc1"
ACETIC_ACID = "CC(=O)O"
MORPHOLINE = "C1COCCN1"
BROMOTOLUENE = "Cc1ccc(Br)cc1"
CHLOROBENZENE = "Clc1ccccc1"
ANILINE = "Nc1ccccc1"
IODOANISOLE = "COc1ccc(I)cc1"
PIPERIDINE = "C1CCNCC1"


def product_mass(smiles_a: str, smiles_b: str, rule) -> float:
    return float(product_masses([(smiles_a, smiles_b)], rule)[0])


def weight(smiles: str) -> float:
    """RDKit molecular weight of a written structure."""
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Descriptors.MolWt(mol)


# --- product_mol: the product is built, then weighed ----------------------------------------------


def canonical(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Chem.MolToSmiles(mol)


PRODUCTS = [
    (AMIDE, BENZOIC_ACID, BENZYLAMINE, "O=C(NCc1ccccc1)c1ccccc1"),
    (AMIDE, ACETIC_ACID, MORPHOLINE, "CC(=O)N1CCOCC1"),
    (BH, BROMOTOLUENE, MORPHOLINE, "Cc1ccc(N2CCOCC2)cc1"),
    (BH, CHLOROBENZENE, ANILINE, "c1ccccc1Nc1ccccc1"),
    (BH, IODOANISOLE, PIPERIDINE, "COc1ccc(N2CCCCC2)cc1"),
]


@pytest.mark.parametrize(("rule", "a", "b", "product"), PRODUCTS)
def test_the_built_product_is_the_written_product(
    rule, a: str, b: str, product: str
) -> None:
    assert Chem.MolToSmiles(product_mol(a, b, rule)) == canonical(product)


@pytest.mark.parametrize(("rule", "a", "b", "product"), PRODUCTS)
def test_the_product_mass_is_the_weight_of_the_written_product(
    rule, a: str, b: str, product: str
) -> None:
    assert product_mass(a, b, rule) == pytest.approx(weight(product), abs=1e-6)


def test_benzoic_acid_and_benzylamine_give_n_benzylbenzamide_mass() -> None:
    assert product_mass(BENZOIC_ACID, BENZYLAMINE, AMIDE) == pytest.approx(
        211.26, abs=0.01
    )


def test_iodoanisole_and_piperidine_mass() -> None:
    assert product_mass(IODOANISOLE, PIPERIDINE, BH) == pytest.approx(191.27, abs=0.01)


def test_a_molecule_with_two_acid_groups_has_no_single_product() -> None:
    with pytest.raises(ValueError, match="2 acid groups"):
        product_mol("OC(=O)CCC(=O)O", BENZYLAMINE, AMIDE)


def test_acetic_acid_with_a_deuterium_on_oxygen_leaves_it_in_the_water() -> None:
    """``CC(=O)O[2H]``: the D goes with the OH, so the product is plain N-benzylacetamide."""
    built = product_mol("CC(=O)O[2H]", BENZYLAMINE, AMIDE)
    assert Chem.MolToSmiles(built) == canonical("CC(=O)NCc1ccccc1")


def test_an_amine_whose_only_hydrogen_is_a_deuterium_loses_that_atom() -> None:
    """``CN([2H])C``: the N-D leaves, so the product is N,N-dimethylacetamide."""
    built = product_mol(ACETIC_ACID, "CN([2H])C", AMIDE)
    assert Chem.MolToSmiles(built) == canonical("CC(=O)N(C)C")


def test_an_amine_with_a_hydrogen_and_a_deuterium_keeps_the_deuterium() -> None:
    """``[2H]NC``: an ordinary H leaves first, so the D stays on the amide nitrogen."""
    built = product_mol(ACETIC_ACID, "[2H]NC", AMIDE)
    assert Chem.MolToSmiles(built) == canonical("CC(=O)N([2H])C")


def test_a_product_that_falls_apart_is_a_value_error() -> None:
    """PIDA's iodine is bonded to three atoms: removing it as a "halide" leaves two acetates loose,
    so there is no one product to weigh (found on the inventory space, 2026-12-10)."""
    pida = "CC(=O)OI(OC(C)=O)c1ccccc1"
    rule = BH_TERMINAL_HALIDE_NOT_REQUIRED
    with pytest.raises(ValueError, match="not one molecule"):
        product_mol(pida, MORPHOLINE, rule)


def test_an_unparsable_partner_is_a_value_error() -> None:
    with pytest.raises(ValueError, match="unparsable"):
        product_mol("C(", BENZYLAMINE, AMIDE)

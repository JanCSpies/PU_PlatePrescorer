"""Synthetic BH contracts; no publication or server data."""

import dataclasses
from pathlib import Path

import pytest
from rdkit import Chem

from platepu.classify.engine import load_class
from platepu.standardise.bh import BHStandardiser
from platepu.standardise.molecule import StdResult, load_std_config
from platepu.standardise.table import substrate_policy

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "configs/classes/buchwald_hartwig.yml"


def is_a_bh_amine(smiles: str) -> bool:
    """The class's amine pattern matches the molecule."""
    return Chem.MolFromSmiles(smiles).HasSubstructMatch(load_class(CONFIG).pattern_b)


@pytest.mark.parametrize(
    "smiles", ["CN.OC(=O)C(F)(F)F", "N1CCCCC1.O=S(=O)(O)c1ccc(C)cc1"]
)
def test_disconnected_substrate_is_not_largest_fragment(smiles):
    """With no counter-ion allowlist nothing is dropped: two fragments are refused, never reduced."""
    result = BHStandardiser().transform(smiles)
    assert result.reason == "fragment_ambiguous"


@pytest.mark.parametrize("amine", ["CN", "CNC", "Nc1ncccc1", "c1ccccc1Nc1ccccc1"])
def test_primary_secondary_and_heteroaryl_amines_in_scope(amine):
    assert is_a_bh_amine(amine)


@pytest.mark.parametrize(
    "nitrogen",
    [
        "N",
        "c1cc[nH]c1",
        "CC(=O)N",
        "CN[Si](C)(C)C",
        "CP(=O)(C)NC",
        "CS(=O)NC",
        "CNBC",
        "CNN",
        "CNO",
    ],
)
def test_other_nitrogen_classes_outside_v1(nitrogen):
    assert not is_a_bh_amine(nitrogen)


def test_stereo_and_isotopes_retained_with_conservative_flat_group():
    standardiser = BHStandardiser()
    for left, right in [("N[C@H](C)c1ccccc1", "NC(C)c1ccccc1"), ("[13CH3]N", "CN")]:
        first, second = standardiser.transform(left), standardiser.transform(right)
        assert first.key_stereo != second.key_stereo
        assert first.key_flat == second.key_flat


# --- bh-mol-v2 (2026-11-24) -----------------------------------------------------------------------
# Hard cases are the forms the stockroom writes (counted 2026-11-24). The allowlist is the shipped
# class YAML's (no alkali cation); "[Cl]" is the neutral HCl spelling. The refusal count is defined
# by the implementation, so only behaviour per molecule is pinned here. Constructor pinned:
# BHStandardiser(counter_ions=<allowlist SMILES>). The policy has one version, ``bh-mol-v2``.

V2_ALLOWLIST = load_class(
    CONFIG
).counter_ions  # the shipped YAML: test and production cannot drift
PHOSPHINE = "c1ccc(P(c2ccccc2)c2ccccc2)cc1"


def v2(smiles: str) -> StdResult:
    return BHStandardiser(counter_ions=V2_ALLOWLIST).transform(smiles)


@pytest.mark.parametrize(
    "smiles",
    [
        "CCCN.[H+].[Cl-]",  # amine hydrochloride written as separate ions
        "CCCN.[Cl]",  # the neutral [Cl] spelling (5 of the 104 stockroom refusals)
        "CCCN.Cl",  # hydrogen chloride as a molecule
        "CCC[NH3+].[Cl-]",  # ammonium with its counter-ion
        "CCC[NH3+]",  # ammonium with no separate counter-ion at all
    ],
)
def test_propylamine_hydrochloride_recovers_the_free_amine(smiles):
    result = v2(smiles)
    assert (result.smiles, result.reason) == ("CCCN", None)
    assert result.key_stereo and result.std_version == "bh-mol-v2"


def test_amine_hydrochloride_and_free_amine_share_one_key():
    assert v2("CCCN.[H+].[Cl-]").key_stereo == v2("CCCN").key_stereo


def test_sodium_carboxylate_is_refused_not_turned_into_a_second_key():
    """Na+ is off the allowlist: stripping it would leave a carboxylate anion, a second key_stereo
    for a stockroom substrate also held as the free acid. The rule refuses two fragments."""
    result = v2("O=C([O-])c1ccc(Br)cc1.[Na+]")
    assert (result.smiles, result.reason) == (None, "fragment_ambiguous")


def test_free_substrate_is_unchanged_by_v2():
    assert v2("Brc1ccccc1").smiles == "Brc1ccccc1"
    assert v2("Brc1ccccc1").key_stereo == "QARVLSVVCXYDNA-UHFFFAOYSA-N"


def test_bare_quaternary_ammonium_is_returned_as_written():
    """No removable hydrogen on N+: a single fragment is accepted exactly as written."""
    result = v2("C[N+](C)(C)C")
    assert (result.smiles, result.reason) == ("C[N+](C)(C)C", None)


def test_quaternary_ammonium_chloride_is_refused_as_a_deliberate_limit():
    """The survivor of stripping Cl- is a cation, so the plain rule applies: two fragments, refused.
    An aryl ammonium salt is a real if uncommon BH electrophile; the stockroom count found none,
    so no branch exists for it (decided 2026-11-24)."""
    assert v2("C[N+](C)(C)C.[Cl-]").reason == "fragment_ambiguous"


def test_zwitterionic_amino_acid_is_returned_as_written_not_an_anion():
    """Deprotonating N+ would leave a carboxylate with another key_stereo than the neutral spelling."""
    smiles = "[NH3+]C(Cc1ccc(Br)cc1)C(=O)[O-]"
    result = v2(smiles)
    assert (result.smiles, result.reason) == (smiles, None)
    assert "[O-]" in str(result.smiles)


def test_pd_chloride_written_as_ions_is_refused_not_reduced_to_bare_pd():
    assert v2("[Pd+2].[Cl-].[Cl-]").reason == "fragment_ambiguous"


@pytest.mark.parametrize(
    "smiles",
    [
        "CCCN.CS(=O)(=O)O",  # mesylate salt, neutral acid
        "CCC[NH3+].[O-]C(=O)C(F)(F)F",  # trifluoroacetate salt, anion spelling
        "CCC[NH3+].[Cl-:90]",  # a chloride that carries an atom map
    ],
)
def test_other_amine_salts_recover_the_free_amine(smiles):
    assert v2(smiles).smiles == "CCCN"


@pytest.mark.parametrize("smiles", ["C(=O", "CCN.C(=O", "C(=O.[Cl-]", "CCN..[Cl-]"])
def test_unparsable_substrate_is_a_reason_not_an_exception(smiles):
    """A row with an unreadable molecule must reach the rejects table as ``unparsable``."""
    assert v2(smiles).smiles is None
    assert v2(smiles).reason == "unparsable"


def test_readable_salt_v2_cannot_resolve_stays_fragment_ambiguous():
    """Readable but not one neutral molecule: still the fragment reason, not ``unparsable``."""
    assert v2("[Pd+2].[Cl-].[Cl-]").reason == "fragment_ambiguous"


def test_unreadable_counter_ion_in_allowlist_stops_the_load():
    with pytest.raises(ValueError, match="counter-ion"):
        BHStandardiser(["[Cl-"])


def test_n_oxide_is_returned_as_written():
    result = v2("C[N+]1([O-])CCCCC1")
    assert (result.smiles, result.reason) == ("C[N+]1([O-])CCCCC1", None)


HARD_CASES = [
    "Brc1ccccc1",
    "CCCN",
    "C[N+](C)(C)C",
    "[NH3+]C(Cc1ccc(Br)cc1)C(=O)[O-]",
    "O=C([O-])c1ccc(Br)cc1",
    "C[N+]1([O-])CCCCC1",
    "CCCN.[H+].[Cl-]",
    "CCCN.[Cl]",
    "CCC[NH3+]",
    "CCC[NH3+].[Cl-]",
    "CCN.CCO",
    "O=C([O-])c1ccc(Br)cc1.[Na+]",
    "[Pd+2].[Cl-].[Cl-]",
    f"[Cl-].[Cl-].[Ni+2].{PHOSPHINE}",
    "C[N+](C)(C)C.[Cl-]",
    "C(=O",
    "*C(=O)O",
]


@pytest.mark.parametrize("smiles", HARD_CASES)
def test_the_salt_move_only_ever_adds_single_neutral_molecules(smiles):
    """Invariant: wherever the answer is not the molecule exactly as written (a salt recovered, a
    bare [NH3+] deprotonated), it is one fragment without a charged atom."""
    result = v2(smiles)
    if result.smiles is not None and result.smiles != smiles:
        assert "." not in result.smiles
        assert all(
            a.GetFormalCharge() == 0
            for a in Chem.MolFromSmiles(result.smiles).GetAtoms()
        )


def test_nickel_chloride_phosphine_complex_is_refused():
    """A metal fragment is never stripped: Ni2+ stays beside the phosphine, so two fragments."""
    result = v2(f"[Cl-].[Cl-].[Ni+2].{PHOSPHINE}")
    assert (result.smiles, result.reason) == (None, "fragment_ambiguous")


@pytest.mark.parametrize(
    "smiles",
    ["CCN.CCO", "CN.OC(=O)c1ccccc1", "CCN.[Cl-].CCO", "CCCCCCN.CN"],
)
def test_two_carbon_bearing_fragments_are_refused_not_reduced_to_the_largest(smiles):
    assert v2(smiles).reason == "fragment_ambiguous"


def test_class_asking_for_a_policy_version_nothing_implements_is_refused():
    """``bh-mol-v2`` is the only version of the policy; a class naming another must stop the
    stage, never fall through to another policy under that name."""
    rule = dataclasses.replace(load_class(CONFIG), std_version="bh-mol-x1")
    with pytest.raises(ValueError, match="bh-mol-x1"):
        substrate_policy(rule, load_std_config(ROOT / "configs/standardise.yml"))

"""Synthetic BH contracts; no publication, benchmark or server data."""

import hashlib
import json
from pathlib import Path

import pyarrow as pa
import pytest
from rdkit import Chem

from platepu.classify.engine import fits_roles, load_class
from platepu.ingest.record import records_to_table
from platepu.ingest.resolved import ResolvedMetadata, ResolvedSourceAdapter
from platepu.reactions.bh_cache import BHMappingCache
from platepu.reactions.mapping import CACHE_SCHEMA
from platepu.reactions.smiles import rsmi_table
from platepu.standardise.bh import BHStandardiser, BHValidator
from platepu.standardise.bh_run import run_bh
from platepu.standardise.molecule import StdResult

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "configs/classes/buchwald_hartwig.yml"
MAPPED = "[c:1]1([Br:7])[cH:2][cH:3][cH:4][cH:5][cH:6]1.[CH3:8][NH2:9]>>[c:1]1([NH:9][CH3:8])[cH:2][cH:3][cH:4][cH:5][cH:6]1"


def document(catalyst="Pd(OAc)2", yield_value=70):
    return {
        "compounds": [],
        "reactions": [
            {
                "id": "1",
                "outcome": "success",
                "steps": [
                    {
                        "participants": [
                            {"role": "reactant", "smiles": "Brc1ccccc1"},
                            {"role": "reactant", "smiles": "CN"},
                            {"role": "catalyst", "name": catalyst},
                        ],
                        "products": [
                            {
                                "smiles": "CNc1ccccc1",
                                "yield_value": yield_value,
                                "yield_unit": "%",
                            }
                        ],
                    }
                ],
            }
        ],
    }


def adapted(tmp_path, payload=None, **changes):
    path = tmp_path / "synthetic.resolved.json"
    path.write_text(json.dumps(payload or document()))
    metadata = ResolvedMetadata(
        "synthetic",
        "synthetic-doi",
        "open",
        False,
        None,
        hashlib.sha256(path.read_bytes()).hexdigest(),
    )
    if changes:
        from dataclasses import replace

        metadata = replace(metadata, **changes)
    return ResolvedSourceAdapter().read(path, metadata)


def test_adapter_preserves_raw_evidence(tmp_path):
    batch = adapted(tmp_path)
    assert len(batch.records) == 1
    assert (
        json.loads(batch.evidence[0]["parsed_entry_json"]) == document()["reactions"][0]
    )
    assert batch.evidence[0]["evaluation_lineage_flag"] is None


def test_numeric_percent_yield_is_isolated(tmp_path):
    record = adapted(tmp_path).records[0]
    assert record.yield_pct == 70.0
    assert record.yield_kind == "isolated"


def test_missing_yield_has_no_yield_kind(tmp_path):
    record = adapted(tmp_path, document(yield_value=None)).records[0]
    assert record.yield_pct is None
    assert record.yield_kind is None


def test_held_file_is_not_opened(tmp_path):
    metadata = ResolvedMetadata("synthetic", "held", "open", True, None, "0" * 64)
    with pytest.raises(ValueError, match="held"):
        ResolvedSourceAdapter().read(tmp_path / "absent.json", metadata)


@pytest.mark.parametrize(
    "catalyst,reason", [("CuI", "pd_evidence_missing"), (None, "pd_evidence_missing")]
)
def test_graph_class_is_independent_of_catalyst(tmp_path, catalyst, reason):
    batch = adapted(tmp_path, document(catalyst))
    result = BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])
    assert result["structural_match"]
    assert reason in result["reasons"]
    assert not result["candidate_eligible"]
    if catalyst == "CuI":
        assert "competing_metal_evidence" in result["reasons"]


def test_pd_product_and_yield_are_candidate_not_approved(tmp_path):
    batch = adapted(tmp_path)
    result = BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])
    assert result["candidate_eligible"]
    assert not result["training_approved"]
    assert result["key_a_flat"]


@pytest.mark.parametrize(
    "smiles", ["CN.OC(=O)C(F)(F)F", "N1CCCCC1.O=S(=O)(O)c1ccc(C)cc1"]
)
def test_disconnected_substrate_is_not_largest_fragment(smiles):
    result = BHStandardiser("bh-mol-v1").transform(smiles)
    assert result.reason == "fragment_ambiguous"


@pytest.mark.parametrize("yield_value", [None, "70", True, 19, float("nan"), 101])
def test_unusable_yield_cannot_be_candidate(tmp_path, yield_value):
    batch = adapted(tmp_path, document(yield_value=yield_value))
    result = BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])
    assert result["structural_match"]
    assert not result["candidate_eligible"]


def test_wrong_product_is_not_a_match(tmp_path):
    batch = adapted(tmp_path)
    wrong = MAPPED.replace("[NH:9][CH3:8]", "[N:9]=[CH2:8]")
    assert not BHValidator(CONFIG).assess(wrong, batch.evidence[0])["structural_match"]


def test_entry_without_steps_and_missing_structures_are_retained(tmp_path):
    payload = document()
    payload["reactions"].append({"steps": []})
    payload["reactions"][0]["steps"][0]["participants"][0]["smiles"] = None
    batch = adapted(tmp_path, payload)
    assert not batch.records
    assert {row["reason"] for row in batch.rejected} == {
        "missing_structure",
        "entry_without_steps",
    }
    assert len(batch.evidence) == 2


def cache_for(batch, mapped=MAPPED):
    stage2, _ = rsmi_table(records_to_table(batch.records))
    return pa.Table.from_pylist(
        [
            {**row, "mapped_rsmi": mapped, "confidence": 0.99}
            for row in stage2.to_pylist()
        ],
        schema=CACHE_SCHEMA,
    )


def test_end_to_end_uses_actual_rxnutils_and_retains_unknown_lineage(tmp_path):
    batch = adapted(tmp_path)
    rows, report = run_bh(batch, BHMappingCache(cache_for(batch)), ROOT)
    assert len(rows) == 1
    assert rows[0]["candidate_eligible"]
    assert rows[0]["n_dynamic_bonds"] == 2
    assert rows[0]["evaluation_lineage_flag"] is None
    assert report["evaluation_clearance"] == "not_performed"
    assert report["training_approved"] == 0


def test_cache_miss_is_retained_without_mapper(tmp_path):
    batch = adapted(tmp_path)
    rows, _ = run_bh(batch, BHMappingCache(CACHE_SCHEMA.empty_table()), ROOT)
    assert rows[0]["reasons"] == ["cache_missing"]


def test_conflicting_cache_is_blocked(tmp_path):
    batch = adapted(tmp_path)
    table = cache_for(batch)
    altered = cache_for(batch, MAPPED.replace("Br", "Cl"))
    with pytest.raises(ValueError, match="conflicting cache"):
        BHMappingCache(pa.concat_tables([table, altered]))


def test_graph_changing_mapping_is_blocked(tmp_path):
    batch = adapted(tmp_path)
    with pytest.raises(ValueError, match="changed source graphs"):
        run_bh(
            batch, BHMappingCache(cache_for(batch, MAPPED.replace("Br", "Cl"))), ROOT
        )


def test_empty_and_all_rejected_batches(tmp_path):
    batch = adapted(tmp_path, {"reactions": []})
    rows, report = run_bh(batch, BHMappingCache(CACHE_SCHEMA.empty_table()), ROOT)
    assert not rows and report["occurrences_out"] == 0
    batch = adapted(tmp_path, {"reactions": [{"steps": []}]})
    rows, _ = run_bh(batch, BHMappingCache(CACHE_SCHEMA.empty_table()), ROOT)
    assert rows[0]["reasons"] == ["entry_without_steps"]


def test_failure_and_template_kept_despite_numeric_yield(tmp_path):
    payload = document()
    payload["reactions"][0].update(outcome="failure", entry_type="General Procedure")
    batch = adapted(tmp_path, payload)
    rows, _ = run_bh(batch, BHMappingCache(cache_for(batch)), ROOT)
    assert {"explicit_failure", "general_procedure_template"} <= set(rows[0]["reasons"])
    assert rows[0]["structural_match"] and not rows[0]["candidate_eligible"]


@pytest.mark.parametrize(
    "metal", ["CuI", "CuBr", "CuCl", "CuCN", "NiCl2", "NiBr2·glyme"]
)
def test_pd_plus_competing_metal_is_not_candidate(tmp_path, metal):
    payload = document()
    payload["reactions"][0]["steps"][0]["participants"].append(
        {"role": "reagent", "name": metal}
    )
    batch = adapted(tmp_path, payload)
    result = BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])
    assert result["structural_match"] and result["pd_supported"]
    assert "competing_metal_evidence" in result["reasons"]
    assert not result["candidate_eligible"]


@pytest.mark.parametrize(
    "catalyst", ["PdCl2", "PdCl2(dppf)", "PdBr2", "Palladium acetate"]
)
def test_pd_formula_and_full_name_supported(tmp_path, catalyst):
    batch = adapted(tmp_path, document(catalyst))
    assert BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])["candidate_eligible"]


@pytest.mark.parametrize("role", ["reagent", "additive", "ligand"])
def test_pd_recorded_in_another_role_is_supported(tmp_path, role):
    """ADR 037: sources rarely type Pd as catalyst; Pd in any same-step role counts."""
    payload = document()
    payload["reactions"][0]["steps"][0]["participants"][2]["role"] = role
    batch = adapted(tmp_path, payload)
    result = BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])
    assert result["pd_supported"] and result["candidate_eligible"]


@pytest.mark.parametrize(
    "catalyst", ["Pd-free", "without Pd", "no palladium", "residual Pd 5 ppm"]
)
def test_negated_or_residual_pd_is_not_evidence(tmp_path, catalyst):
    batch = adapted(tmp_path, document(catalyst))
    assert not BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])["pd_supported"]


@pytest.mark.parametrize(
    "entry_type", ["General Procedure A", "general procedure B", " GENERAL PROCEDURE "]
)
def test_template_variants_are_not_candidates(tmp_path, entry_type):
    payload = document()
    payload["reactions"][0]["entry_type"] = entry_type
    batch = adapted(tmp_path, payload)
    result = BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])
    assert "general_procedure_template" in result["reasons"]


def test_clearance_bound_to_artifact_before_parsing(tmp_path):
    with pytest.raises(ValueError, match="artifact hash mismatch"):
        adapted(tmp_path, artifact_sha256="0" * 64)


def test_duplicate_json_keys_are_rejected(tmp_path):
    path = tmp_path / "duplicate.json"
    path.write_text('{"reactions": [], "reactions": []}')
    metadata = ResolvedMetadata(
        "synthetic",
        "doc",
        "open",
        False,
        None,
        hashlib.sha256(path.read_bytes()).hexdigest(),
    )
    with pytest.raises(ValueError, match="duplicate JSON key"):
        ResolvedSourceAdapter().read(path, metadata)


@pytest.mark.parametrize("amine", ["CN", "CNC", "Nc1ncccc1", "c1ccccc1Nc1ccccc1"])
def test_primary_secondary_and_heteroaryl_amines_in_scope(amine):
    assert fits_roles("Brc1ccccc1", amine, load_class(CONFIG))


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
    assert not fits_roles("Brc1ccccc1", nitrogen, load_class(CONFIG))


def test_multiple_leaving_groups_unique_mapped_transformation_allowed(tmp_path):
    mapped = MAPPED.replace("[cH:4]", "[c:4]([Cl:10])")
    payload = document()
    step = payload["reactions"][0]["steps"][0]
    step["participants"][0]["smiles"] = "Brc1ccc(Cl)cc1"
    step["products"][0]["smiles"] = "CNc1ccc(Cl)cc1"
    batch = adapted(tmp_path, payload)
    rows, _ = run_bh(batch, BHMappingCache(cache_for(batch, mapped)), ROOT)
    assert rows[0]["candidate_eligible"]


def test_secondary_amine_product_allowed(tmp_path):
    mapped = MAPPED.replace("[NH2:9]", "[NH:9][CH3:10]")
    mapped = mapped.replace("[NH:9][CH3:8]", "[N:9]([CH3:10])[CH3:8]")
    payload = document()
    step = payload["reactions"][0]["steps"][0]
    step["participants"][1]["smiles"] = "CNC"
    step["products"][0]["smiles"] = "CN(C)c1ccccc1"
    batch = adapted(tmp_path, payload)
    rows, _ = run_bh(batch, BHMappingCache(cache_for(batch, mapped)), ROOT)
    assert rows[0]["candidate_eligible"]


@pytest.mark.parametrize("halide", ["Cl", "I"])
def test_chloride_and_iodide_transformations(tmp_path, halide):
    payload = document()
    payload["reactions"][0]["steps"][0]["participants"][0]["smiles"] = (
        f"{halide}c1ccccc1"
    )
    batch = adapted(tmp_path, payload)
    rows, _ = run_bh(
        batch, BHMappingCache(cache_for(batch, MAPPED.replace("Br", halide))), ROOT
    )
    assert rows[0]["candidate_eligible"]


def test_source_role_and_product_conflicts_are_not_eligible(tmp_path):
    payload = document()
    step = payload["reactions"][0]["steps"][0]
    step["participants"][1]["role"] = "catalyst"
    step["participants"].append({"role": "reactant", "smiles": "CC"})
    step["products"][0]["smiles"] = "CCNc1ccccc1"
    batch = adapted(tmp_path, payload)
    result = BHValidator(CONFIG).assess(MAPPED, batch.evidence[0])
    assert {"source_substrate_role_conflict", "source_product_conflict"} <= set(
        result["reasons"]
    )


def test_contradictory_occurrences_do_not_share_yield_evidence(tmp_path):
    payload = document()
    failed = json.loads(json.dumps(payload["reactions"][0]))
    failed["outcome"] = "failure"
    failed["steps"][0]["products"][0]["yield_value"] = 0
    payload["reactions"].append(failed)
    batch = adapted(tmp_path, payload)
    rows, _ = run_bh(batch, BHMappingCache(cache_for(batch)), ROOT)
    assert len(rows) == 2
    assert rows[0]["candidate_eligible"] and not rows[1]["candidate_eligible"]
    assert rows[0]["record_id"] != rows[1]["record_id"]


def test_stereo_and_isotopes_retained_with_conservative_flat_group():
    standardiser = BHStandardiser("bh-mol-v1")
    for left, right in [("N[C@H](C)c1ccccc1", "NC(C)c1ccccc1"), ("[13CH3]N", "CN")]:
        first, second = standardiser.transform(left), standardiser.transform(right)
        assert first.key_stereo != second.key_stereo
        assert first.key_flat == second.key_flat


# --- bh-mol-v2 (ADR 045, agreed with Luka 2026-11-24) -------------------------------------------
# Hard cases are the forms the stockroom writes (counted 2026-11-24, scratch/u_space_counts_20261124).
# The allowlist is the shipped class YAML's (no alkali cation); "[Cl]" is the neutral HCl (ADR 045). The refusal count is defined by the implementation, so only behaviour per molecule is
# pinned here. Constructor pinned: BHStandardiser("bh-mol-v2", counter_ions=<allowlist SMILES>).

V2_ALLOWLIST = load_class(
    CONFIG
).counter_ions  # the shipped YAML: test and production cannot drift
PHOSPHINE = "c1ccc(P(c2ccccc2)c2ccccc2)cc1"


def v1(smiles: str) -> StdResult:
    return BHStandardiser("bh-mol-v1").transform(smiles)


def v2(smiles: str) -> StdResult:
    return BHStandardiser("bh-mol-v2", counter_ions=V2_ALLOWLIST).transform(smiles)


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
    for a substrate we also hold as the free acid. Two fragments, so v1's answer: refused."""
    result = v2("O=C([O-])c1ccc(Br)cc1.[Na+]")
    assert (result.smiles, result.reason) == (None, "fragment_ambiguous")


def test_free_substrate_is_unchanged_by_v2():
    assert v2("Brc1ccccc1").smiles == "Brc1ccccc1"
    assert (
        v2("Brc1ccccc1").key_stereo
        == BHStandardiser("bh-mol-v1").transform("Brc1ccccc1").key_stereo
    )


def test_bare_quaternary_ammonium_is_returned_as_written():
    """No removable hydrogen on N+: a single fragment is accepted as v1 accepts it."""
    result = v2("C[N+](C)(C)C")
    assert (result.smiles, result.reason) == ("C[N+](C)(C)C", None)


def test_quaternary_ammonium_chloride_is_refused_as_a_deliberate_limit():
    """The survivor of stripping Cl- is a cation, so v2 falls back to v1: two fragments, refused.
    An aryl ammonium salt is a real if uncommon BH electrophile; v1 refused it too and the stockroom
    count found none, so no branch exists for it (decided 2026-11-24)."""
    assert v2("C[N+](C)(C)C.[Cl-]").reason == "fragment_ambiguous"


def test_zwitterionic_amino_acid_is_returned_as_written_not_an_anion():
    """Deprotonating N+ would leave a carboxylate with another key_stereo than the neutral spelling."""
    smiles = "[NH3+]C(Cc1ccc(Br)cc1)C(=O)[O-]"
    result = v2(smiles)
    assert (result.smiles, result.reason) == (
        v1(smiles).smiles,
        None,
    ) and "[O-]" in str(result.smiles)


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
@pytest.mark.parametrize("policy", [v1, v2])
def test_unparsable_substrate_is_a_reason_not_an_exception(policy, smiles):
    """A row with an unreadable molecule must reach the rejects table as ``unparsable``."""
    assert policy(smiles).smiles is None
    assert policy(smiles).reason == "unparsable"


def test_readable_salt_v2_cannot_resolve_stays_fragment_ambiguous():
    """Readable but not one neutral molecule: still the fragment reason, not ``unparsable``."""
    assert v2("[Pd+2].[Cl-].[Cl-]").reason == "fragment_ambiguous"


def test_unreadable_counter_ion_in_allowlist_stops_the_load():
    with pytest.raises(ValueError, match="counter-ion"):
        BHStandardiser("bh-mol-v2", ["[Cl-"])


def test_n_oxide_is_returned_as_written():
    result = v2("C[N+]1([O-])CCCCC1")
    assert result.smiles == v1("C[N+]1([O-])CCCCC1").smiles and result.reason is None


V1_CASES = [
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


@pytest.mark.parametrize("smiles", V1_CASES)
def test_v2_accepts_everything_v1_accepts_and_adds_only_neutral_molecules(smiles):
    """Invariant: where v1 gives a molecule, v2 gives one too; wherever v2's answer differs from
    v1's (a refusal, or a bare [NH3+] deprotonated), it is a single neutral fragment."""
    first, second = v1(smiles), v2(smiles)
    if first.smiles is not None:
        assert second.smiles is not None  # v2 accepts everything v1 accepts
    if second.smiles is not None and second.smiles != first.smiles:
        assert "." not in second.smiles
        assert Chem.GetFormalCharge(Chem.MolFromSmiles(second.smiles)) == 0
        assert all(
            a.GetFormalCharge() == 0
            for a in Chem.MolFromSmiles(second.smiles).GetAtoms()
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


def test_v1_still_refuses_the_salt_that_v2_recovers():
    """The version string selects the policy: v1 stays as it was, in code and in written tables."""
    assert BHStandardiser("bh-mol-v1").transform("CCCN.[H+].[Cl-]").reason == (
        "fragment_ambiguous"
    )

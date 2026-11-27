"""Tests for benchmark measurements and reaction labels, on the six hand-written Chemlex-layout rows."""

from pathlib import Path

import pandas as pd
import pytest

from platepu.benchmarks.labels import LabelRule
from platepu.benchmarks.measurements import (
    authors_reaction_labels,
    measurements,
    reaction_labels,
)
from platepu.classify.engine import fits_roles, load_class
from platepu.ingest.chemlex import records_from_table, splits_from_table
from platepu.ingest.record import ReactionRecord, records_to_table
from platepu.positives.build import group_fails
from platepu.standardise.molecule import UNREADABLE, load_std_config
from platepu.standardise.table import substrate_policy

ROOT = Path(__file__).parents[1]
RULE = load_class(ROOT / "configs" / "classes" / "amide_coupling.yml")
CONFIG = load_std_config(ROOT / "configs" / "standardise.yml")
TABLE = pd.read_parquet(ROOT / "tests" / "data" / "chemlex_like_6rows.parquet")
SPLITS = splits_from_table(TABLE).assign(
    record_id=lambda t: "chemlex:" + t["source_id"]
)


@pytest.fixture(scope="module")
def measured() -> pd.DataFrame:
    """Measurements of the fixture rows."""
    return measurements(records_to_table(records_from_table(TABLE)), RULE, CONFIG)


def test_roles_come_from_the_columns(measured: pd.DataFrame) -> None:
    """Acid and amine are taken as given; all six fixture amines are true amines."""
    assert measured["in_class"].all()
    assert measured.set_index("record_id").loc["chemlex:0", "substrate_a"] == (
        "O=C(O)CCCc1ccccc1"
    )


def test_sulfonamide_does_not_fit_the_class() -> None:
    """Chemlex's sulfonamide 'amines' are outside amide_coupling (decided 2026-10-09)."""
    assert not fits_roles("CC(=O)O", "CC(C)(C)NS(=O)(=O)c1ccccc1", RULE)
    assert fits_roles("CC(=O)O", "NCc1ccccc1", RULE)


def test_unreadable_reagent_keeps_the_row(measured: pd.DataFrame) -> None:
    """PyBrOP's PF6 cannot be read: the row stays, with a condition that never matches."""
    assert measured.set_index("record_id").loc["chemlex:3", "condition"] == UNREADABLE


def test_replicates_become_one_labelled_reaction(measured: pd.DataFrame) -> None:
    """Rows 4 (31 %) and 5 (0 %): one reaction, inconsistent, no label; splits kept per reaction."""
    labels = reaction_labels(
        measured,
        SPLITS,
        ["one_unseen", "both_unseen"],
        LabelRule(20.0, 10.0),
        {"chemlex:4"},
    )
    pair = labels[labels["substrate_a"] == "O=C(O)c1ccc(Cl)cc1"].iloc[0]
    assert (pair["n_measurements"], pair["status"]) == (2, "inconsistent")
    assert pd.isna(pair["label"])
    assert pair["both_unseen"] == "test"
    assert pair["n_mapped_in_class"] == 1  # only row 4 was given as mapped in class
    assert len(labels) == 5


def test_disagreeing_splits_become_none(measured: pd.DataFrame) -> None:
    """If replicates disagree on a split, that split is unusable for the reaction, and flagged."""
    splits = SPLITS.copy()
    splits.loc[splits["record_id"] == "chemlex:5", "one_unseen"] = "train"
    labels = reaction_labels(
        measured, splits, ["one_unseen"], LabelRule(20.0, 10.0), set()
    )
    pair = labels[labels["substrate_a"] == "O=C(O)c1ccc(Cl)cc1"].iloc[0]
    assert pair["one_unseen"] is None and pair["split_conflict"]
    assert labels["split_conflict"].sum() == 1


def test_failed_substrate_stops_the_benchmark() -> None:
    """No Chemlex substrate fails standardisation (23,338 counted 2026-10-20). A failure would give a
    null key that pandas drops silently when grouping replicates, so it stops with the record."""
    broken = TABLE.assign(Acid=["*C(=O)O", *TABLE["Acid"][1:]])
    with pytest.raises(ValueError, match="chemlex:0"):
        measurements(records_to_table(records_from_table(broken)), RULE, CONFIG)


def test_measurements_carry_std_version(measured: pd.DataFrame) -> None:
    """Every measurement names the standardisation of its keys (CLAUDE.md section 6)."""
    assert set(measured["std_version"]) == {CONFIG.std_version}


def test_reaction_labels_carry_std_version(measured: pd.DataFrame) -> None:
    """Replicates collapse to one reaction, which keeps the one std_version."""
    labels = reaction_labels(
        measured, SPLITS, ["one_unseen"], LabelRule(20.0, 10.0), set()
    )
    assert set(labels["std_version"]) == {CONFIG.std_version}


# --- bh-hte-ood (JnJ25, ADR 041), made-up rows; written 2026-11-27 before the code ---

BH_RULE = load_class(ROOT / "configs" / "classes" / "buchwald_hartwig.yml")
PD = "CC(=O)O[Pd]OC(C)=O"


def bh_record(
    source_id: int, amine: str = "C1COCCN1", agents: tuple[str, ...] = ()
) -> ReactionRecord:
    """A bromobenzene + amine record in the adapter's layout, built without the adapter."""
    return ReactionRecord(
        source="bh_hte", source_id=str(source_id), licence="open",
        reactants=("Brc1ccccc1", amine), agents=agents, solvents=("C1CCOC1",),
        products=("c1ccccc1N",), source_rxn=None, temperature_c=None,
        reaction_time_h=None, yield_pct=None, yield_kind=None, year=None,
        source_document=None,
    )  # fmt: skip


def bh_measured(*source_ids: int) -> pd.DataFrame:
    """Measurements of bromobenzene + morpholine; distinct agents make distinct conditions."""
    agents = {1: (PD,), 2: (PD, "O=C([O-])[O-]")}
    return measurements(
        records_to_table([bh_record(i, agents=agents.get(i, ())) for i in source_ids]),
        BH_RULE,
        CONFIG,
    )


def bh_measured_amine(amine: str) -> pd.Series:
    """The one measurement row of bromobenzene + ``amine``."""
    return measurements(
        records_to_table([bh_record(1, amine=amine)]), BH_RULE, CONFIG
    ).iloc[0]


def test_amine_hydrochloride_gets_the_v2_key_of_stage_6() -> None:
    """CN.Cl is standardised by the class's own policy, exactly as stage 6 does for P."""
    row = bh_measured_amine("CN.Cl")
    expected = substrate_policy(BH_RULE, CONFIG)("CN.Cl")
    assert row["std_version"] == "bh-mol-v2"
    assert row["substrate_b"] == expected.smiles == "CN"
    assert row["key_b_stereo"] == expected.key_stereo
    assert row["key_b_flat"] == expected.key_flat


def test_amide_measurements_keep_the_default_policy(measured: pd.DataFrame) -> None:
    """Chemlex rows still carry the default std_version of configs/standardise.yml."""
    assert set(measured["std_version"]) == {CONFIG.std_version}


def test_authors_label_becomes_one_row_per_reaction() -> None:
    """Two conditions of one pair: two reactions, one measurement each, status single."""
    labels = pd.DataFrame(
        {"record_id": ["bh_hte:1", "bh_hte:2"], "label": [True, False]}
    )
    result = authors_reaction_labels(bh_measured(1, 2), labels)
    assert len(result) == 2
    assert set(result["n_measurements"]) == {1}
    assert set(result["status"]) == {"single"}
    assert set(result["std_version"]) == {"bh-mol-v2"}
    assert sorted(result["label"].tolist()) == [False, True]
    assert {"substrate_a", "key_a_flat", "substrate_b", "key_b_flat"} <= set(result)


def test_same_reaction_twice_stops() -> None:
    """No replicate rule exists (ADR 041): the same pair and condition twice is an error."""
    labels = pd.DataFrame(
        {"record_id": ["bh_hte:3", "bh_hte:4"], "label": [True, True]}
    )
    with pytest.raises(ValueError):
        authors_reaction_labels(bh_measured(3, 4), labels)


def test_measured_record_without_a_label_stops() -> None:
    """A record the authors' column does not cover cannot be silently dropped."""
    labels = pd.DataFrame({"record_id": ["bh_hte:1"], "label": [True]})
    with pytest.raises(ValueError):
        authors_reaction_labels(bh_measured(1, 2), labels)


def test_out_of_class_row_is_kept_with_in_class_false() -> None:
    """Benzene is no amine: the row stays in the authors' labels, flagged, never filtered."""
    measured = measurements(
        records_to_table(
            [bh_record(1, agents=(PD,)), bh_record(2, amine="c1ccccc1", agents=(PD,))]
        ),
        BH_RULE,
        CONFIG,
    )
    labels = pd.DataFrame(
        {"record_id": ["bh_hte:1", "bh_hte:2"], "label": [True, False]}
    )
    result = authors_reaction_labels(measured, labels)
    assert len(result) == 2
    assert sorted(result["in_class"].tolist()) == [False, True]


def test_label_for_an_unmeasured_record_stops() -> None:
    """The measured ids and the label ids must be the same set; an extra label is an error too."""
    labels = pd.DataFrame(
        {"record_id": ["bh_hte:1", "bh_hte:2", "bh_hte:9"], "label": [True] * 3}
    )
    with pytest.raises(ValueError):
        authors_reaction_labels(bh_measured(1, 2), labels)


def test_duplicate_reaction_message_counts_the_unreadable_conditions() -> None:
    """The error says how many repeated rows had the condition '(unreadable)'."""
    labels = pd.DataFrame(
        {"record_id": ["bh_hte:3", "bh_hte:4"], "label": [True, True]}
    )
    with pytest.raises(ValueError, match="unreadable"):
        authors_reaction_labels(bh_measured(3, 4), labels)


def test_dihalide_fails_the_single_site_rule_of_stage_7a() -> None:
    """The report counts with the same public function stage 7a uses."""
    rows = pd.DataFrame(
        {
            "substrate_a": ["Clc1ccc(Br)cc1", "Brc1ccccc1"],
            "substrate_b": ["C1COCCN1", "C1COCCN1"],
        }
    )
    assert group_fails(rows, BH_RULE).tolist() == [True, False]

"""Tests for stage 6 on the 12 rows mapped for real (clean -> classify -> standardise)."""

from pathlib import Path

import pyarrow.parquet as pq
import pytest

from platepu.classify.engine import classify_table, load_class
from platepu.reactions.clean import clean_table, load_pipeline
from platepu.standardise.molecule import load_std_config
from platepu.standardise.table import standardise_table

ROOT = Path(__file__).parents[1]


@pytest.fixture(scope="module")
def rows() -> dict[str, dict[str, object]]:
    """Stage 6 rows of the fixture, looked up by the fixture's record_id.

    Stages 4 to 6 know a reaction by its ``rsmi_hash`` only, so replicates of one
    reaction (handwritten:4 and :5) share one row.
    """
    mapped = pq.read_table(ROOT / "tests" / "data" / "mapped_12rows.parquet")
    cleaned, _ = clean_table(mapped, load_pipeline(ROOT / "configs" / "clean.yml"))
    amide = load_class(ROOT / "configs" / "classes" / "amide_coupling.yml")
    classified, _ = classify_table(cleaned, [amide])
    table, rejected = standardise_table(
        classified,
        load_std_config(ROOT / "configs" / "standardise.yml"),
        {amide.name: amide},
    )
    assert rejected.num_rows == 0
    by_hash = {row["rsmi_hash"]: row for row in table.to_pylist()}
    pairs = zip(
        mapped["record_id"].to_pylist(), mapped["rsmi_hash"].to_pylist(), strict=True
    )
    return {rid: by_hash[h] for rid, h in pairs if h in by_hash}


def test_both_hatu_drawings_give_one_condition(
    rows: dict[str, dict[str, object]],
) -> None:
    """handwritten:0 (O-form) and handwritten:1 (N-oxide): HATU + DIEA + DMF, PF6 dropped."""
    assert (
        rows["handwritten:0"]["condition_key"] == rows["handwritten:1"]["condition_key"]
    )
    assert len(rows["handwritten:0"]["condition_key"]) == 3


def test_condition_comes_from_the_mapped_reagents(
    rows: dict[str, dict[str, object]],
) -> None:
    """ORDerly 638744 (EDC, HOBt, Et3N, DMF; HCl dropped): roles from the mapping, not columns."""
    key = rows["orderly:638744"]["condition_key"]
    assert "CCN=C=NCCCN(C)C" in key and "CN(C)C=O" in key and "Cl" not in key


def test_substrates_have_both_keys(rows: dict[str, dict[str, object]]) -> None:
    """Stereo-aware and stereo-agnostic keys for each substrate; the version is recorded."""
    row = rows["handwritten:0"]
    assert row["key_a_flat"] == str(row["key_a_stereo"]).split("-")[0]
    assert row["std_version"] == "2"


def test_replicates_share_their_keys(rows: dict[str, dict[str, object]]) -> None:
    """handwritten:4 and :5 are one reaction measured twice: same substrates, same condition."""
    a, b = rows["handwritten:4"], rows["handwritten:5"]
    assert (a["key_a_stereo"], a["key_b_stereo"], a["condition_key"]) == (
        b["key_a_stereo"],
        b["key_b_stereo"],
        b["condition_key"],
    )

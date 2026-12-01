"""Tests for platepu.benchmarks.keys, the flat substrate keys of a benchmark label table.

The two functions move unchanged from scripts/library.py (ADR 052, written 2026-12-01 before the
code): ``role_keys`` reads a label table's key columns and ``std_version`` only, and stops on an
empty table, a missing key or keys of another standardisation; ``role_keys_from`` splits a table
into the class's two roles. Molecules are made up: benzoic acid and morpholine.
"""

from pathlib import Path

import pandas as pd
import pytest

from platepu.benchmarks.keys import role_keys, role_keys_from
from platepu.classify.engine import load_class

RULE = load_class(Path("configs/classes/amide_coupling.yml"))
BENZOIC_ACID_KEY = "WPYMKLBDIGXBTP-UHFFFAOYSA-N"
MORPHOLINE_KEY = "YNAVUWVOSKDBBP-UHFFFAOYSA-N"


def write_labels(path: Path, **override: list[object]) -> Path:
    """One benzoic acid + morpholine row, standardisation '2'; a column in ``override`` replaces it."""
    columns: dict[str, list[object]] = {
        "key_a_flat": [BENZOIC_ACID_KEY],
        "key_b_flat": [MORPHOLINE_KEY],
        "std_version": ["2"],
        "label": [True],
    }
    pd.DataFrame(columns | override).to_parquet(path)
    return path


def test_role_keys_gives_the_flat_keys_of_each_role(tmp_path: Path) -> None:
    path = write_labels(tmp_path / "labels.parquet")
    assert role_keys(path, RULE, "2") == {
        RULE.role_a: frozenset({BENZOIC_ACID_KEY}),
        RULE.role_b: frozenset({MORPHOLINE_KEY}),
    }


def test_role_keys_from_collapses_repeated_keys_into_one() -> None:
    table = pd.DataFrame(
        {"key_a_flat": [BENZOIC_ACID_KEY] * 3, "key_b_flat": [MORPHOLINE_KEY] * 3}
    )
    keys = role_keys_from(table, RULE)
    assert keys[RULE.role_a] == {BENZOIC_ACID_KEY}
    assert keys[RULE.role_b] == {MORPHOLINE_KEY}


def test_role_keys_never_returns_the_label_column(tmp_path: Path) -> None:
    path = write_labels(tmp_path / "labels.parquet")
    assert set(role_keys(path, RULE, "2")) == {RULE.role_a, RULE.role_b}


def test_empty_label_table_stops(tmp_path: Path) -> None:
    path = write_labels(
        tmp_path / "labels.parquet",
        key_a_flat=[],
        key_b_flat=[],
        std_version=[],
        label=[],
    )
    with pytest.raises(ValueError, match="empty or missing"):
        role_keys(path, RULE, "2")


@pytest.mark.parametrize("column", ["key_a_flat", "key_b_flat"])
def test_label_table_with_a_missing_key_stops(tmp_path: Path, column: str) -> None:
    path = write_labels(tmp_path / "labels.parquet", **{column: [None]})
    with pytest.raises(ValueError, match="empty or missing"):
        role_keys(path, RULE, "2")


def test_keys_of_another_std_version_stop(tmp_path: Path) -> None:
    path = write_labels(tmp_path / "labels.parquet", std_version=["bh-mol-v2"])
    with pytest.raises(ValueError, match="bh-mol-v2"):
        role_keys(path, RULE, "2")


def test_a_table_mixing_two_std_versions_stops(tmp_path: Path) -> None:
    path = write_labels(
        tmp_path / "labels.parquet",
        key_a_flat=[BENZOIC_ACID_KEY] * 2,
        key_b_flat=[MORPHOLINE_KEY] * 2,
        std_version=["2", "1"],
        label=[True, False],
    )
    with pytest.raises(ValueError):
        role_keys(path, RULE, "2")

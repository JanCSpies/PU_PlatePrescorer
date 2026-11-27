"""Tests for the AIChemEco adapter (the amide validation set, ADR 046) on made-up wells.

Cases are invented for the test, counted nowhere; the real CSV is never opened. Written 2026-11-27.
"""

import io
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest
from aichemeco_synthetic import WELLS, expected_conditions, expected_records, write_csv

from platepu.ingest.aichemeco import SOURCE, condition_ids, read_aichemeco
from platepu.ingest.record import records_to_table

READ_COLUMNS = {
    "idx", "sub_1_smiles", "sub_2_smiles", "product_smiles", "Activation_ID",
    "Additive_ID", "Base_ID", "solvent_id", "condition_SMILES", "yield",
}  # fmt: skip
NEVER_READ = ["yield_clf", "y_pred", "text", "train_or_test", "archive", "name0"]


def test_benzoic_acid_benzylamine_well_is_one_record(tmp_path: Path) -> None:
    """Acid first, agents split on '.', no solvent, yield 0.50 becomes 50 %, kind hte_yield."""
    records, rejected = read_aichemeco(write_csv(tmp_path / "a.csv"))
    first = records[0]
    assert rejected == []
    assert SOURCE == "aichemeco"
    assert (first.source, first.source_id, first.licence) == ("aichemeco", "0", "open")
    assert first.record_id == "aichemeco:0"
    assert first.reactants == ("O=C(O)c1ccccc1", "NCc1ccccc1")
    assert first.agents == ("CC(C)N=C=NC(C)C", "CCN(CC)CC", "ClCCl")
    assert first.solvents == ()
    assert first.products == ("O=C(NCc1ccccc1)c1ccccc1",)
    assert first.yield_pct == pytest.approx(50.0)
    assert first.yield_kind == "hte_yield"


def test_every_well_is_one_record_as_written_by_hand(tmp_path: Path) -> None:
    records, _ = read_aichemeco(write_csv(tmp_path / "a.csv"))
    assert len(records) == len(WELLS) == 8
    for given, expected in zip(records, expected_records(), strict=True):
        assert given.yield_pct == pytest.approx(expected.yield_pct)
        assert given == replace(expected, yield_pct=given.yield_pct)


def test_hte_yield_record_survives_the_record_table(tmp_path: Path) -> None:
    records, _ = read_aichemeco(write_csv(tmp_path / "a.csv"))
    table = records_to_table(records)
    assert set(table.column("yield_kind").to_pylist()) == {"hte_yield"}


def test_malformed_condition_smiles_is_kept_as_written(tmp_path: Path) -> None:
    """Agents are provenance only: the broken 'C1CC(' is not parsed, so the well is still read."""
    records, _ = read_aichemeco(write_csv(tmp_path / "a.csv"))
    assert records[7].agents == ("CCN(CC)CC", "C1CC(")


def test_garbage_in_unread_columns_cannot_matter(tmp_path: Path) -> None:
    n = len(WELLS)
    path = write_csv(
        tmp_path / "a.csv",
        yield_clf=["x"] * n,
        y_pred=["x"] * n,
        text=["x"] * n,
    )
    records, _ = read_aichemeco(path)
    assert len(records) == n
    assert condition_ids(path)["condition"].tolist() == (
        expected_conditions()["condition"].tolist()
    )


def test_read_csv_is_asked_for_the_ten_columns_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """usecols is the guard that keeps the outcome-like columns unread, so it is tested on the call."""
    path = write_csv(tmp_path / "a.csv")
    seen: list[object] = []
    real_read_csv = pd.read_csv

    def spy(*args: object, **kwargs: object) -> pd.DataFrame:
        seen.append(kwargs.get("usecols"))
        return real_read_csv(*args, **kwargs)  # type: ignore[call-overload]

    monkeypatch.setattr(pd, "read_csv", spy)
    read_aichemeco(path)
    condition_ids(path)
    assert seen
    for usecols in seen:
        assert usecols is not None
        assert not set(NEVER_READ) & set(usecols)  # type: ignore[call-overload]
        assert set(usecols) <= READ_COLUMNS  # type: ignore[call-overload]
    assert set(seen[0]) == READ_COLUMNS  # type: ignore[call-overload]


def test_condition_is_the_id_quadruple_and_ids_9_and_75_are_one_condition(
    tmp_path: Path,
) -> None:
    conditions = condition_ids(write_csv(tmp_path / "a.csv"))
    assert list(conditions.columns) == ["record_id", "condition"]
    assert conditions["record_id"].tolist() == [f"aichemeco:{i}" for i in range(8)]
    assert conditions["condition"].tolist()[0] == "R2/A5/B1/S1"
    pd.testing.assert_frame_equal(conditions, expected_conditions())
    assert (
        conditions["condition"].nunique() == 3
    )  # four condition_ids, three quadruples


def test_both_readers_accept_a_binary_file_object(tmp_path: Path) -> None:
    path = write_csv(tmp_path / "a.csv")
    from_path, _ = read_aichemeco(path)
    from_bytes, _ = read_aichemeco(io.BytesIO(path.read_bytes()))
    assert from_bytes == from_path
    pd.testing.assert_frame_equal(
        condition_ids(io.BytesIO(path.read_bytes())), condition_ids(path)
    )


@pytest.mark.parametrize(
    "column", ["sub_1_smiles", "sub_2_smiles", "product_smiles", "condition_SMILES"]
)
def test_missing_structure_value_stops(tmp_path: Path, column: str) -> None:
    values: list[object] = ["CC"] * len(WELLS)
    values[3] = None
    path = write_csv(tmp_path / "a.csv", **{column: values})
    with pytest.raises(ValueError):
        read_aichemeco(path)


@pytest.mark.parametrize(
    "column", ["Activation_ID", "Additive_ID", "Base_ID", "solvent_id", "yield"]
)
def test_missing_id_or_yield_stops(tmp_path: Path, column: str) -> None:
    values: list[object] = ["R1"] * len(WELLS)
    if column == "yield":
        values = [0.5] * len(WELLS)
    values[2] = None
    path = write_csv(tmp_path / "a.csv", **{column: values})
    with pytest.raises(ValueError):
        read_aichemeco(path)
    with pytest.raises(ValueError):
        condition_ids(path)


@pytest.mark.parametrize("bad_idx", ["3.0", "a", "-1"])
def test_idx_that_is_not_a_non_negative_integer_stops(
    tmp_path: Path, bad_idx: str
) -> None:
    path = write_csv(tmp_path / "a.csv", idx=[0, 1, 2, 3, 4, 5, 6, bad_idx])
    with pytest.raises(ValueError, match="idx"):
        read_aichemeco(path)


def test_duplicate_idx_stops(tmp_path: Path) -> None:
    path = write_csv(tmp_path / "a.csv", idx=[0, 1, 2, 3, 4, 5, 6, 6])
    with pytest.raises(ValueError, match="idx"):
        read_aichemeco(path)


@pytest.mark.parametrize("bad_yield", [1.2, -0.01])
def test_yield_outside_zero_to_one_stops(tmp_path: Path, bad_yield: float) -> None:
    """A fraction above 1 would be a percentage: the file is not the one this was built for."""
    path = write_csv(
        tmp_path / "a.csv", **{"yield": [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, bad_yield]}
    )
    with pytest.raises(ValueError):
        read_aichemeco(path)


def test_yield_of_exactly_zero_and_one_are_accepted(tmp_path: Path) -> None:
    path = write_csv(
        tmp_path / "a.csv", **{"yield": [0.0, 1.0, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5]}
    )
    records, _ = read_aichemeco(path)
    assert [records[0].yield_pct, records[1].yield_pct] == [0.0, 100.0]

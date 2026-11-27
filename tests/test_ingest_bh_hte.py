"""Tests for the bh-hte-ood adapter (JnJ25 rows only, ADR 041) on made-up rows.

Cases are invented for the test, counted nowhere; the real CSV is never opened. Written 2026-11-27.
"""

import io
from pathlib import Path

import pandas as pd
import pytest
from bh_hte_synthetic import BOTH_ROWS, ROWS, write_csv

from platepu.ingest.bh_hte import (
    JNJ_SOURCE,
    STRUCTURE_COLUMNS,
    authors_labels,
    read_bh_hte,
)


def test_bromobenzene_morpholine_with_pd_base_and_solvent(tmp_path: Path) -> None:
    """Catalyst and base split on '.' into agents, the solvent into solvents, no yield."""
    records, rejected = read_bh_hte(write_csv(tmp_path / "bh.csv"))
    first = records[0]
    assert rejected == []
    assert (first.source, first.source_id, first.licence) == ("bh_hte", "10", "open")
    assert first.reactants == ("Brc1ccccc1", "C1COCCN1")
    assert first.agents == ("CC(=O)O[Pd]OC(C)=O", "[Na+]", "CC(C)(C)[O-]")
    assert first.solvents == ("C1CCOC1", "Cc1ccccc1")
    assert first.products == ("c1ccc(cc1)N1CCOCC1",)
    assert first.yield_pct is None


def test_non_jnj_row_is_ignored(tmp_path: Path) -> None:
    """The Merck row (with broken SMILES) is neither a record nor an error."""
    records, _ = read_bh_hte(write_csv(tmp_path / "bh.csv"))
    assert [record.source_id for record in records] == ["10", "11", "12", "13"]
    assert JNJ_SOURCE == "JNJ HTE 2024"


def test_adapter_never_reads_yield_or_labels(tmp_path: Path) -> None:
    """Garbage in Yield and labels cannot matter: only the structure columns are read."""
    path = write_csv(
        tmp_path / "bh.csv",
        Yield=["do-not-read"] * len(ROWS),
        labels=["do-not-read"] * len(ROWS),
    )
    records, _ = read_bh_hte(path)
    assert len(records) == 4


def test_structure_columns_are_the_agreed_eight() -> None:
    """No outcome column is among them."""
    assert STRUCTURE_COLUMNS == [
        "Unnamed: 0", "Source", "Aryl SMILES", "Amine SMILES",
        "Catalyst SMILES", "Base SMILES", "Solvent SMILES", "Product SMILES",
    ]  # fmt: skip


def test_missing_structure_value_in_jnj_row_stops(tmp_path: Path) -> None:
    """An empty amine in a JnJ row is a broken file, not a row to skip."""
    rows = [(*ROWS[0][:3], None, *ROWS[0][4:])]
    with pytest.raises(ValueError):
        read_bh_hte(write_csv(tmp_path / "bh.csv", rows))


def test_authors_labels_by_record_id_for_jnj_rows_only(tmp_path: Path) -> None:
    """labels 1, 0, 1, 0 for the four JnJ rows; the Merck row is absent."""
    labels = authors_labels(write_csv(tmp_path / "bh.csv"))
    assert list(labels.columns) == ["record_id", "label"]
    assert labels["record_id"].tolist() == [f"bh_hte:{i}" for i in (10, 11, 12, 13)]
    assert labels["label"].tolist() == [True, False, True, False]
    assert pd.api.types.is_bool_dtype(labels["label"])


def test_label_2_stops(tmp_path: Path) -> None:
    """The authors' column is 0 or 1; anything else is not the file this was built for."""
    path = write_csv(tmp_path / "bh.csv", labels=[1, 0, 2, 0, 1])
    with pytest.raises(ValueError):
        authors_labels(path)


def with_labels(labels: list[object]) -> list[tuple]:
    """The synthetic rows with their ``labels`` column replaced (five values)."""
    return [(*row[:-1], label) for row, label in zip(ROWS, labels, strict=True)]


def test_non_numeric_label_in_a_non_jnj_row_does_not_break_a_jnj_label(
    tmp_path: Path,
) -> None:
    path = write_csv(tmp_path / "bh.csv", with_labels([1, 0, 1, 0, "n/a"]))
    assert authors_labels(path)["label"].tolist() == [True, False, True, False]


def test_blank_id_in_a_non_jnj_row_keeps_jnj_ids_integer(tmp_path: Path) -> None:
    # Int64 so the CSV holds "10", not "10.0": a float column would change the file, not the reader.
    ids = pd.array([10, 11, 12, 13, None], dtype="Int64")
    path = write_csv(tmp_path / "bh.csv", **{"Unnamed: 0": ids})
    records, _ = read_bh_hte(path)
    assert records[0].source_id == "10"
    assert authors_labels(path)["record_id"].iloc[0] == "bh_hte:10"


@pytest.mark.parametrize("bad_id", [None, "1.5", "abc"])
def test_blank_or_non_integer_id_in_a_jnj_row_stops_both_readers(
    tmp_path: Path, bad_id: object
) -> None:
    ids = [bad_id, 11, 12, 13, 14]
    path = write_csv(tmp_path / "bh.csv", **{"Unnamed: 0": ids})
    with pytest.raises(ValueError):
        read_bh_hte(path)
    with pytest.raises(ValueError):
        authors_labels(path)


def test_file_without_a_jnj_row_stops_both_readers(tmp_path: Path) -> None:
    path = write_csv(tmp_path / "bh.csv", ROWS[-1:])
    with pytest.raises(ValueError, match="no JnJ25 rows"):
        read_bh_hte(path)
    with pytest.raises(ValueError, match="no JnJ25 rows"):
        authors_labels(path)


def test_label_texts_are_mapped_and_nothing_else_is_accepted(tmp_path: Path) -> None:
    path = write_csv(
        tmp_path / "bh.csv", with_labels(["1.0", "False", "True", "0.0", 1])
    )
    assert authors_labels(path)["label"].tolist() == [True, False, True, False]
    for bad in ["", "yes", "2", "0.5"]:
        broken = write_csv(tmp_path / "bad.csv", with_labels([1, 0, 1, bad, 1]))
        with pytest.raises(ValueError):
            authors_labels(broken)


def test_both_readers_accept_a_binary_file_object(tmp_path: Path) -> None:
    path = write_csv(tmp_path / "bh.csv")
    from_path, _ = read_bh_hte(path)
    from_bytes, _ = read_bh_hte(io.BytesIO(path.read_bytes()))
    assert from_bytes == from_path
    pd.testing.assert_frame_equal(
        authors_labels(io.BytesIO(path.read_bytes())), authors_labels(path)
    )


# --- JACS.25 ("Merck 2025") through the same adapter, by name (ADR 046, ADR 049) ---


def test_sources_name_the_two_readable_sets() -> None:
    from platepu.ingest.bh_hte import SOURCES

    assert SOURCES == {"bh_hte": "JNJ HTE 2024", "jacs25": "Merck 2025"}


def test_jacs25_records_are_the_merck_rows_with_their_own_prefix(
    tmp_path: Path,
) -> None:
    records, rejected = read_bh_hte(write_csv(tmp_path / "bh.csv", BOTH_ROWS), "jacs25")
    assert rejected == []
    assert [record.source for record in records] == ["jacs25"] * 5
    assert [record.source_id for record in records] == ["20", "21", "22", "23", "24"]
    assert records[0].reactants == ("c1ccc(Br)cc1", "C1CCNCC1")
    assert records[0].agents == ("CC(=O)O[Pd]OC(C)=O", "[Na+]", "CC(C)(C)[O-]")
    assert records[0].solvents == ("C1CCOC1",)
    assert records[0].yield_pct is None


def test_default_name_still_reads_only_the_jnj_rows_of_a_two_source_file(
    tmp_path: Path,
) -> None:
    records, _ = read_bh_hte(write_csv(tmp_path / "bh.csv", BOTH_ROWS))
    assert [record.source_id for record in records] == ["10", "11", "12", "13"]
    assert {record.source for record in records} == {"bh_hte"}


def test_jacs25_never_reads_a_row_of_another_source(tmp_path: Path) -> None:
    """The broken row of 'Some Other 2023' neither becomes a record nor stops the read."""
    path = write_csv(tmp_path / "bh.csv", BOTH_ROWS)
    records, _ = read_bh_hte(path, "jacs25")
    assert "30" not in [record.source_id for record in records]
    assert "jacs25:30" not in authors_labels(path, "jacs25")["record_id"].tolist()


def test_jacs25_labels_by_record_id_ignore_garbage_labels_of_other_sources(
    tmp_path: Path,
) -> None:
    """JnJ and other-source labels are 'do-not-read' in this file; Merck's are 1, 0, 1, 1, 0."""
    labels = authors_labels(write_csv(tmp_path / "bh.csv", BOTH_ROWS), "jacs25")
    assert labels["record_id"].tolist() == [f"jacs25:{i}" for i in range(20, 25)]
    assert labels["label"].tolist() == [True, False, True, True, False]


def test_unknown_source_name_stops_both_readers(tmp_path: Path) -> None:
    path = write_csv(tmp_path / "bh.csv", BOTH_ROWS)
    with pytest.raises(ValueError):
        read_bh_hte(path, "merck")
    with pytest.raises(ValueError):
        authors_labels(path, "merck")


def test_file_without_a_merck_row_stops_the_jacs25_readers(tmp_path: Path) -> None:
    path = write_csv(tmp_path / "bh.csv", ROWS[:4])
    with pytest.raises(ValueError):
        read_bh_hte(path, "jacs25")
    with pytest.raises(ValueError):
        authors_labels(path, "jacs25")


def test_missing_structure_value_in_a_merck_row_stops_jacs25(tmp_path: Path) -> None:
    broken = (*BOTH_ROWS[4][:3], None, *BOTH_ROWS[4][4:])
    rows = [*BOTH_ROWS[:4], broken, *BOTH_ROWS[5:]]
    with pytest.raises(ValueError):
        read_bh_hte(write_csv(tmp_path / "bh.csv", rows), "jacs25")

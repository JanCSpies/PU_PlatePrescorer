"""Test for scripts/features.py on tiny hand-written inputs in a tmp root (open, made-up molecules).

Rule agreed with Luka 2026-11-30 (docs/design/modeling.md, "Stage F at full scale"; ADR 050):
the validation set is named (``--validation aichemeco`` or ``jacs25``), its label table is read
with an explicit column list (the ``label`` column never enters the process), only ``scored`` rows
enter F, and the ``morgan_near`` distance is the class's. The configs are the repository's own,
read from the working folder; the tables are made up. Written before the code, 2026-11-30.
"""

import hashlib
import json
from pathlib import Path
from typing import Any

import features as features_script
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from features import main as features

AMIDE_STD = "std1"
BH_STD = "bh-mol-v2"
READ_COLUMNS = {
    "substrate_a", "substrate_b", "key_a_stereo", "key_b_stereo",
    "key_a_flat", "key_b_flat", "std_version", "licence", "scored",
}  # fmt: skip


def collect_keys(value: object) -> set[str]:
    """All dictionary keys in a nested JSON report."""
    if not isinstance(value, dict):
        return set()
    return set(value).union(*(collect_keys(item) for item in value.values()))


def pair_row(
    key_a: str, smiles_a: str, key_b: str, smiles_b: str, std: str, **extra: Any
) -> dict[str, Any]:
    """One pair row in the layout of positives and labels; flat keys are the lower-cased stereo keys."""
    return {
        "key_a_stereo": key_a, "substrate_a": smiles_a, "key_a_flat": key_a.lower(),
        "key_b_stereo": key_b, "substrate_b": smiles_b, "key_b_flat": key_b.lower(),
        "std_version": std, "licence": "open", **extra,
    }  # fmt: skip


def library_row(key: str, smiles: str, role: str, std: str) -> dict[str, str]:
    return {
        "key_stereo": key, "key_flat": key.lower(), "smiles": smiles, "role": role,
        "licence": "internal", "std_version": std,
    }  # fmt: skip


# What each class gets: positives, library and the labels of its validation set. Every substrate is
# a textbook molecule. In the labels, row 0 is scored and all in P; row 1 is scored and brings a new
# electrophile-side and amine-side substrate; row 2 is not scored and holds a substrate that fails
# substrate_features; row 3 is not scored, new on the first side, and holds a library substrate.
AMIDE = {
    "benchmark": "aichemeco",
    "std": AMIDE_STD,
    "distance": 5,
    "positives": [
        ("A1", "CC(=O)O", "N1", "NCc1ccccc1"),
    ],
    "library": [("A1", "CC(=O)O", "acid"), ("N2", "C1COCCN1", "amine")],
    "labels": [
        ("A1", "CC(=O)O", "N1", "NCc1ccccc1", True),  # scored, all in P
        ("A3", "O=C(O)c1ccccc1", "N3", "Nc1ccccc1", True),  # scored, new in validation
        (
            "A4",
            "CCC(=O)O",
            "NS",
            "CS(N)(=O)=O",
            False,
        ),  # sulfonamide "amine": not a substrate
        ("A4", "CCC(=O)O", "N2", "C1COCCN1", False),  # unscored, N2 is a library amine
    ],
    "failing": "NS",
    "only_unscored": "A4",
    "scored_only": ("A3", "N3"),
    "library_unscored": "N2",
}
BH = {
    "benchmark": "jacs25",
    "std": BH_STD,
    "distance": 4,
    "positives": [
        ("E1", "Cc1ccc(Br)cc1", "M1", "C1COCCN1"),
    ],
    "library": [("E2", "Clc1ccccc1", "electrophile"), ("M2", "CCCCN", "amine")],
    "labels": [
        ("E1", "Cc1ccc(Br)cc1", "M1", "C1COCCN1", True),
        ("E3", "N#Cc1ccc(Br)cc1", "M3", "Nc1ccccc1", True),
        ("E4", "Clc1ccc(Br)cc1", "M1", "C1COCCN1", False),  # two halides: not a BH electrophile
        ("E5", "Brc1ccccc1", "M2", "CCCCN", False),  # unscored, M2 is a library amine
    ],
    "failing": "E4",
    "only_unscored": "E5",
    "scored_only": ("E3", "M3"),
    "library_unscored": "M2",
}  # fmt: skip


def write_inputs(root: Path, case: dict[str, Any], scored_column: bool = True) -> Path:
    """Write positives, library and the label table of ``case`` under ``root``; return the labels path.

    The label table carries a ``label`` column and extra columns the script must not need.
    """
    name = class_of(case)
    std = case["std"]
    positives = pd.DataFrame(
        [{**pair_row(*row, std), "family": "all"} for row in case["positives"]]
    )
    library = pd.DataFrame(
        [library_row(key, smiles, role, std) for key, smiles, role in case["library"]]
    )
    labels = pd.DataFrame(
        [
            pair_row(*row[:4], std, scored=row[4], label=True, condition="c1")
            for row in case["labels"]
        ]
    )
    if not scored_column:
        labels = labels.drop(columns="scored")
    (root / "positives" / name).mkdir(parents=True)
    (root / "private" / "library").mkdir(parents=True)
    positives.to_parquet(root / "positives" / name / "positives.parquet")
    library.to_parquet(root / "private" / "library" / f"{name}.parquet")
    labels_path = root / "private" / "benchmarks" / case["benchmark"] / "labels.parquet"
    labels_path.parent.mkdir(parents=True)
    labels.to_parquet(labels_path)
    return labels_path


def class_of(case: dict[str, Any]) -> str:
    return "amide_coupling" if case is AMIDE else "buchwald_hartwig"


def run(root: Path, case: dict[str, Any]) -> pd.DataFrame:
    """Run stage F for ``case`` and return its table."""
    features([class_of(case), str(root), "--validation", case["benchmark"]])
    return pq.read_table(
        root / "private" / "features" / class_of(case) / "substrates.parquet"
    ).to_pandas()


def report_of(root: Path, case: dict[str, Any]) -> dict[str, Any]:
    path = root / "private" / "features" / class_of(case) / "substrates.report.json"
    return json.loads(path.read_text(encoding="utf-8"))


CASES = pytest.param(AMIDE, id="amide"), pytest.param(BH, id="bh")


def test_features_written_under_private_with_fixed_size_morgan(tmp_path: Path) -> None:
    """Amide: acids A1, A3; amines N1, N3, N2 (library): 5 rows; Morgan is fixed_size_list<uint8>[2048]
    in all three blocks (`morgan_near` was variable-length until 2026-11-03)."""
    write_inputs(tmp_path, AMIDE)
    table = run(tmp_path, AMIDE)
    assert len(table) == 5
    stored = pq.read_table(
        tmp_path / "private" / "features" / "amide_coupling" / "substrates.parquet"
    )
    for block in ("morgan", "morgan_centre", "morgan_near"):
        assert stored.schema.field(block).type == pa.list_(pa.uint8(), 2048)
    assert not (tmp_path / "features").exists()


def test_bh_run_gives_one_row_per_scored_or_p_or_library_key(tmp_path: Path) -> None:
    """BH: electrophiles E1 (P), E2 (library), E3 (validation); amines M1 (P), M2 (library), M3."""
    write_inputs(tmp_path, BH)
    table = run(tmp_path, BH)
    assert sorted(table["key_stereo"]) == ["E1", "E2", "E3", "M1", "M2", "M3"]
    assert set(table["role"]) == {"electrophile", "amine"}
    assert set(table["std_version"]) == {BH_STD}


@pytest.mark.parametrize("case", CASES)
def test_unscored_only_substrate_gets_no_row(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    write_inputs(tmp_path, case)
    table = run(tmp_path, case)
    assert case["only_unscored"] not in set(table["key_stereo"])


@pytest.mark.parametrize("case", CASES)
def test_substrate_that_fails_features_in_an_unscored_row_does_not_stop_the_run(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    """Sulfonamide as the amide amine, two halides as the BH electrophile: the row is unscored."""
    write_inputs(tmp_path, case)
    table = run(tmp_path, case)
    assert case["failing"] not in set(table["key_stereo"])


@pytest.mark.parametrize("case", CASES)
def test_the_same_failing_substrate_in_a_scored_row_stops_the_run(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    """The filter is the `scored` column and nothing else: the run with it unchanged succeeds,
    and the run with every row marked scored stops on the failing substrate."""
    write_inputs(tmp_path / "as_written", case)
    run(tmp_path / "as_written", case)
    labels_path = write_inputs(tmp_path / "all_scored", case)
    labels = pd.read_parquet(labels_path)
    labels["scored"] = True
    labels.to_parquet(labels_path)
    with pytest.raises(ValueError):
        run(tmp_path / "all_scored", case)
    assert not (tmp_path / "all_scored" / "private" / "features").exists()


@pytest.mark.parametrize("case", CASES)
def test_library_substrate_in_an_unscored_row_is_not_in_validation(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    write_inputs(tmp_path, case)
    table = run(tmp_path, case).set_index("key_stereo")
    row = table.loc[case["library_unscored"]]
    assert row["in_library"]
    assert not row["in_validation"]


@pytest.mark.parametrize("case", CASES)
def test_scored_row_substrates_are_in_validation(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    write_inputs(tmp_path, case)
    table = run(tmp_path, case).set_index("key_stereo")
    for key in case["scored_only"]:
        assert table.loc[key, "in_validation"]
        assert not table.loc[key, "in_positives"]


def test_label_column_never_reaches_substrate_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The label table has `label` and `condition`; F reads the nine named columns and hands on
    only those (F used to read its validation file whole)."""
    write_inputs(tmp_path, AMIDE)
    seen: list[set[str]] = []
    real = features_script.substrate_table

    def spy(positives: Any, library: Any, validation: Any, *args: Any) -> Any:
        seen.append(set(validation.columns))
        return real(positives, library, validation, *args)

    monkeypatch.setattr(features_script, "substrate_table", spy)
    run(tmp_path, AMIDE)
    assert seen == [READ_COLUMNS]


def test_label_table_without_the_extra_columns_works_too(tmp_path: Path) -> None:
    """Only the nine columns are needed; a table that holds exactly them is read."""
    labels_path = write_inputs(tmp_path, AMIDE)
    pd.read_parquet(labels_path)[sorted(READ_COLUMNS)].to_parquet(labels_path)
    assert len(run(tmp_path, AMIDE)) == 5


def test_label_table_without_scored_stops_naming_the_column(tmp_path: Path) -> None:
    """A table built before ADR 050 (AIChemEco without `scored`) is refused, not read as all-scored."""
    write_inputs(tmp_path, AMIDE, scored_column=False)
    with pytest.raises(ValueError, match="scored"):
        run(tmp_path, AMIDE)
    assert not (tmp_path / "private" / "features").exists()


def test_features_refuses_a_test_benchmark(tmp_path: Path) -> None:
    """chemlex.yml says split: test; the name is refused before its label table is read."""
    write_inputs(tmp_path, AMIDE)
    labels_path = tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    labels_path.parent.mkdir(parents=True)
    pd.read_parquet(
        tmp_path / "private" / "benchmarks" / "aichemeco" / "labels.parquet"
    ).to_parquet(labels_path)
    with pytest.raises(ValueError, match="chemlex is a .test. set"):
        features(["amide_coupling", str(tmp_path), "--validation", "chemlex"])
    assert not (tmp_path / "private" / "features").exists()


def test_features_refuses_a_benchmark_of_the_other_class(tmp_path: Path) -> None:
    """JACS.25 is a BH validation set, not an amide one."""
    write_inputs(tmp_path, AMIDE)
    with pytest.raises(
        ValueError, match="jacs25 is a .validation. set of buchwald_hartwig"
    ):
        features(["amide_coupling", str(tmp_path), "--validation", "jacs25"])
    assert not (tmp_path / "private" / "features").exists()


def test_validation_path_argument_is_gone(tmp_path: Path) -> None:
    """The old `--validation validation.parquet` path is not a benchmark name."""
    write_inputs(tmp_path, AMIDE)
    with pytest.raises(ValueError, match="not a benchmark name"):
        features(
            [
                "amide_coupling",
                str(tmp_path),
                "--validation",
                str(tmp_path / "validation.parquet"),
            ]
        )
    assert not (tmp_path / "private" / "features").exists()


@pytest.mark.parametrize("case", CASES)
def test_report_names_the_validation_set_and_its_labels(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    labels_path = write_inputs(tmp_path, case)
    run(tmp_path, case)
    report = report_of(tmp_path, case)
    assert report["validation"] == case["benchmark"]
    assert report["labels"] == {
        "path": str(labels_path),
        "sha256": hashlib.sha256(labels_path.read_bytes()).hexdigest(),
    }


@pytest.mark.parametrize("case", CASES)
def test_report_counts_all_validation_rows_and_the_scored_ones(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    write_inputs(tmp_path, case)
    run(tmp_path, case)
    rows_in = report_of(tmp_path, case)["rows_in"]
    assert rows_in["validation"] == 4
    assert rows_in["validation_scored"] == 2
    assert rows_in["positives"] == 1
    assert rows_in["library"] == 2


@pytest.mark.parametrize("case", CASES)
def test_report_carries_the_distance_of_the_class(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    """Amide 5, Buchwald-Hartwig 4 (ADR 050)."""
    write_inputs(tmp_path, case)
    run(tmp_path, case)
    assert report_of(tmp_path, case)["near_distance"] == case["distance"]


def test_report_keeps_the_domain_shift_record_and_the_config_hashes(
    tmp_path: Path,
) -> None:
    write_inputs(tmp_path, AMIDE)
    run(tmp_path, AMIDE)
    report = report_of(tmp_path, AMIDE)
    assert {
        "rows_out",
        "keys_with_several_smiles",
        "overlaps",
        "by_input",
    } <= collect_keys(report)
    assert "morgan_near" in report
    assert set(report["configs"]) == {
        "configs/classes/amide_coupling.yml",
        "configs/features.yml",
        "configs/benchmarks/aichemeco.yml",
    }


def test_substrate_measured_in_a_scored_row_carries_the_licence_of_that_row(
    tmp_path: Path,
) -> None:
    """The licence is read from the label table, never stamped (ADR 009): N3 is only in a
    noncommercial scored row, N2 only in the internal library, N1 in open P and a scored row."""
    labels_path = write_inputs(tmp_path, AMIDE)
    labels = pd.read_parquet(labels_path)
    labels["licence"] = "noncommercial"
    labels.to_parquet(labels_path)
    licence = run(tmp_path, AMIDE).set_index("key_stereo")["licence"]
    assert (licence["N3"], licence["N2"], licence["N1"]) == (
        "noncommercial",
        "internal",
        "noncommercial",
    )


def test_scored_column_with_a_missing_value_stops_the_run(tmp_path: Path) -> None:
    """A nullable `scored` would let pandas drop the unknown row silently; F refuses it instead."""
    labels_path = write_inputs(tmp_path, AMIDE)
    labels = pd.read_parquet(labels_path)
    labels["scored"] = pd.array([True, None, False, False], dtype="boolean")
    labels.to_parquet(labels_path)
    with pytest.raises(ValueError, match="scored"):
        run(tmp_path, AMIDE)
    assert not (tmp_path / "private" / "features").exists()

"""Test for scripts/features.py on tiny hand-written inputs in a tmp root (open, made-up molecules).

Rule agreed with Luka 2026-11-30 (docs/design/modeling.md, "Stage F at full scale"; ADR 050), cut
down on 2026-12-05 when the validation sets left the pipeline: F reads the positives and the library
and nothing else, no label table, and the ``morgan_near`` distance is the class's. The configs are
the repository's own, read from the working folder; the tables are made up.
"""

import json
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from features import main as features

AMIDE_STD = "std1"
BH_STD = "bh-mol-v2"
GONE_WITH_VALIDATION = {"validation", "validation_scored", "labels", "in_validation"}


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


# What each class gets: positives and library. Every substrate is a textbook molecule. In the amide
# case acetic acid A1 is in both inputs, so it is one row, and N1 (P) and N2 (library) are the amines.
AMIDE = {
    "std": AMIDE_STD,
    "distance": 5,
    "positives": [("A1", "CC(=O)O", "N1", "NCc1ccccc1")],
    "library": [("A1", "CC(=O)O", "acid"), ("N2", "C1COCCN1", "amine")],
}
BH = {
    "std": BH_STD,
    "distance": 4,
    "positives": [("E1", "Cc1ccc(Br)cc1", "M1", "C1COCCN1")],
    "library": [("E2", "Clc1ccccc1", "electrophile"), ("M2", "CCCCN", "amine")],
}


def write_inputs(root: Path, case: dict[str, Any], **positives_extra: Any) -> None:
    """Write positives and library of ``case`` under ``root``; no label table exists."""
    name = class_of(case)
    std = case["std"]
    positives = pd.DataFrame(
        [
            {**pair_row(*row, std), "family": "all", **positives_extra}
            for row in case["positives"]
        ]
    )
    library = pd.DataFrame(
        [library_row(key, smiles, role, std) for key, smiles, role in case["library"]]
    )
    (root / "positives" / name).mkdir(parents=True)
    (root / "private" / "library").mkdir(parents=True)
    positives.to_parquet(root / "positives" / name / "positives.parquet")
    library.to_parquet(root / "private" / "library" / f"{name}.parquet")


def class_of(case: dict[str, Any]) -> str:
    return "amide_coupling" if case is AMIDE else "buchwald_hartwig"


def run(root: Path, case: dict[str, Any]) -> pd.DataFrame:
    """Run stage F for ``case`` and return its table."""
    features([class_of(case), str(root)])
    return pq.read_table(
        root / "private" / "features" / class_of(case) / "substrates.parquet"
    ).to_pandas()


def report_of(root: Path, case: dict[str, Any]) -> dict[str, Any]:
    path = root / "private" / "features" / class_of(case) / "substrates.report.json"
    return json.loads(path.read_text(encoding="utf-8"))


CASES = pytest.param(AMIDE, id="amide"), pytest.param(BH, id="bh")


def test_features_written_under_private_with_fixed_size_morgan(tmp_path: Path) -> None:
    """Amide: acid A1 (P and library); amines N1 (P), N2 (library): 3 rows; Morgan is
    fixed_size_list<uint8>[2048] (`morgan_near` was variable-length until 2026-11-03)."""
    write_inputs(tmp_path, AMIDE)
    table = run(tmp_path, AMIDE)
    assert len(table) == 3
    stored = pq.read_table(
        tmp_path / "private" / "features" / "amide_coupling" / "substrates.parquet"
    )
    assert stored.schema.field("morgan_near").type == pa.list_(pa.uint8(), 2048)
    assert not (tmp_path / "features").exists()


def test_bh_run_gives_one_row_per_p_or_library_key(tmp_path: Path) -> None:
    """BH: electrophiles E1 (P), E2 (library); amines M1 (P), M2 (library)."""
    write_inputs(tmp_path, BH)
    table = run(tmp_path, BH)
    assert sorted(table["key_stereo"]) == ["E1", "E2", "M1", "M2"]
    assert set(table["role"]) == {"electrophile", "amine"}
    assert set(table["std_version"]) == {BH_STD}


@pytest.mark.parametrize("case", CASES)
def test_the_table_has_no_in_validation_column(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    write_inputs(tmp_path, case)
    table = run(tmp_path, case)
    assert "in_validation" not in table.columns
    assert {"in_positives", "in_library"} <= set(table.columns)


@pytest.mark.parametrize("case", CASES)
def test_run_needs_no_benchmark_folder(tmp_path: Path, case: dict[str, Any]) -> None:
    """No label table is read: the run succeeds with no ``private/benchmarks`` at all."""
    write_inputs(tmp_path, case)
    run(tmp_path, case)
    assert not (tmp_path / "private" / "benchmarks").exists()


def test_the_validation_option_is_gone(tmp_path: Path) -> None:
    write_inputs(tmp_path, AMIDE)
    with pytest.raises(SystemExit):
        features(["amide_coupling", str(tmp_path), "--validation", "aichemeco"])
    assert not (tmp_path / "private" / "features").exists()


@pytest.mark.parametrize("case", CASES)
def test_report_has_no_validation_or_labels_key(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    write_inputs(tmp_path, case)
    run(tmp_path, case)
    report = report_of(tmp_path, case)
    assert not GONE_WITH_VALIDATION & collect_keys(report)


@pytest.mark.parametrize("case", CASES)
def test_report_counts_the_two_inputs(tmp_path: Path, case: dict[str, Any]) -> None:
    write_inputs(tmp_path, case)
    run(tmp_path, case)
    assert report_of(tmp_path, case)["rows_in"] == {"positives": 1, "library": 2}


def test_report_overlap_names_positives_and_library_only(tmp_path: Path) -> None:
    """Acetic acid A1 is in both inputs; the other amide substrates are in one each."""
    write_inputs(tmp_path, AMIDE)
    run(tmp_path, AMIDE)
    assert report_of(tmp_path, AMIDE)["overlaps"] == {
        "acid": {"positives_library": 1},
        "amine": {"positives_library": 0},
    }


@pytest.mark.parametrize("case", CASES)
def test_report_carries_the_feature_settings_of_the_class(
    tmp_path: Path, case: dict[str, Any]
) -> None:
    """The whole FeatureConfig, distance per class: amide 5, Buchwald-Hartwig 4 (ADR 050).

    ``score/bound.py::check_feature_table`` compares this block field by field, so the report has
    to carry every field and not only the distance.
    """
    write_inputs(tmp_path, case)
    run(tmp_path, case)
    assert report_of(tmp_path, case)["features"] == {
        "near_radius": 2,
        "near_bits": 2048,
        "near_distance": case["distance"],
    }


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
    }


def test_by_input_lists_positives_and_library_per_role(tmp_path: Path) -> None:
    write_inputs(tmp_path, AMIDE)
    run(tmp_path, AMIDE)
    assert set(report_of(tmp_path, AMIDE)["by_input"]) == {
        "positives_acid",
        "positives_amine",
        "library_acid",
        "library_amine",
    }


def test_substrate_licence_is_read_from_the_positives_and_the_library(
    tmp_path: Path,
) -> None:
    """The licence is read, never stamped (ADR 009): N1 is only in a noncommercial positive, N2 only
    in the internal library, A1 in both, so the strictest, internal."""
    write_inputs(tmp_path, AMIDE, licence="noncommercial")
    licence = run(tmp_path, AMIDE).set_index("key_stereo")["licence"]
    assert (licence["N1"], licence["N2"], licence["A1"]) == (
        "noncommercial",
        "internal",
        "internal",
    )

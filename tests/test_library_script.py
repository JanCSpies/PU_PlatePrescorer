"""Tests for scripts/library.py on a hand-written inventory (real layout) in a tmp root.

Rule agreed with Luka 2026-11-27 (rebuild.md, "Library, the plate frame"): the script takes
``--test NAME --validation NAME`` (benchmark names). Each ``configs/benchmarks/<name>.yml`` must say
the class and ``split`` test / validation; its labels are read from
``<root>/private/benchmarks/<name>/labels.parquet``, columns ``key_a_flat``, ``key_b_flat`` and
``std_version`` only (role a = key_a, role b = key_b). Positives keys come from
``<root>/positives/<class>/positives.parquet``, family ``all``. Outputs go to
``<root>/private/library/<class>.*``. Molecules are made up: bromobenzene, morpholine, 4-bromoaniline.
"""

import hashlib
import json
from pathlib import Path
from typing import Any

import library as library_script
import pandas as pd
import pyarrow.parquet as pq
import pytest
from library import main as library
from test_library import write_inventory

from platepu.io import benchmark_labels
from platepu.standardise.molecule import load_std_config, standardize

ROOT = Path(__file__).parents[1]
STD = load_std_config(ROOT / "configs" / "standardise.yml")
ROWS = [
    ("bromobenzene", "Brc1ccccc1"),
    ("4-bromotoluene", "Cc1ccc(Br)cc1"),
    ("morpholine", "C1COCCN1"),
    ("piperidine", "C1CCNCC1"),
    ("4-bromoaniline", "Nc1ccc(Br)cc1"),
    ("unknown", None),
]
LABEL_COLUMNS = {"key_a_flat", "key_b_flat", "std_version"}


def key(smiles: str) -> str:
    """Flat InChIKey of a made-up substrate."""
    flat = standardize(smiles, "substrate", STD).key_flat
    assert flat is not None
    return flat


def _labels(
    root: Path,
    name: str,
    a: str | None,
    b: str | None,
    version: str = "bh-mol-v2",
    rows: int = 1,
) -> Path:
    """A labels table of benchmark ``name`` with the columns the script reads and one it must not."""
    path = root / "private" / "benchmarks" / name / "labels.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {
            "key_a_flat": [None if a is None else key(a)] * rows,
            "key_b_flat": [None if b is None else key(b)] * rows,
            "std_version": [version] * rows,
            "label": [True] * rows,
        }
    ).to_parquet(path)
    return path


def _positives(root: Path) -> None:
    """Literature P of one pair: 4-bromotoluene with morpholine."""
    folder = root / "positives" / "buchwald_hartwig"
    folder.mkdir(parents=True)
    pd.DataFrame(
        {
            "family": ["all"],
            "key_a_flat": [key("Cc1ccc(Br)cc1")],
            "key_b_flat": [key("C1COCCN1")],
        }
    ).to_parquet(folder / "positives.parquet")


def _setup(root: Path) -> Path:
    """Inventory, both BH label tables and positives in ``root``; returns the inventory."""
    inventory = write_inventory(root / "inv.xlsx", ROWS)
    _labels(root, "bh_hte", "Brc1ccccc1", "CN")
    _labels(root, "jacs25", "Clc1ccccc1", "C1COCCN1")
    _positives(root)
    return inventory


def _run(root: Path, test: str = "bh_hte", validation: str = "jacs25") -> None:
    """Run the script for BH with the given benchmark names."""
    library(
        ["buchwald_hartwig", str(root / "inv.xlsx"), str(root)]
        + ["--test", test, "--validation", validation]
    )


@pytest.fixture
def run(tmp_path: Path) -> Path:
    """Run for BH: bromobenzene is a test electrophile (the test amine, methylamine, is not in the
    inventory), morpholine a validation amine, 4-bromotoluene also a literature P electrophile."""
    _setup(tmp_path)
    _run(tmp_path)
    return tmp_path / "private" / "library"


def _report(folder: Path) -> dict[str, Any]:
    return json.loads(
        (folder / "buchwald_hartwig.report.json").read_text(encoding="utf-8")
    )


def test_run_writes_three_files(run: Path) -> None:
    for name in ("", ".rejected", ".report"):
        suffix = ".json" if name == ".report" else ".parquet"
        assert (run / f"buchwald_hartwig{name}{suffix}").exists()


def test_library_has_the_usable_untested_compounds(run: Path) -> None:
    compounds = pd.read_parquet(run / "buchwald_hartwig.parquet")
    assert dict(zip(compounds["smiles"], compounds["role"], strict=True)) == {
        "Cc1ccc(Br)cc1": "electrophile",
        "C1COCCN1": "amine",
        "C1CCNCC1": "amine",
    }


def test_test_substrate_and_both_roles_are_rejected_with_reasons(run: Path) -> None:
    rejected = pd.read_parquet(run / "buchwald_hartwig.rejected.parquet")
    assert dict(zip(rejected["container_id"], rejected["reason"], strict=True)) == {
        "0": "test_substrate",
        "4": "both_roles",
        "5": "no_smiles",
    }


def test_report_rejected_validation_and_positives(run: Path) -> None:
    report = _report(run)
    assert report["rejected"] == {
        "test_substrate": 1,
        "both_roles": 1,
        "no_smiles": 1,
    }
    assert report["in_validation_per_role"] == {"amine": 1}
    assert report["in_positives_per_role"] == {"electrophile": 1, "amine": 1}
    assert report["compounds_per_role"] == {"electrophile": 1, "amine": 2}
    assert report["configs"]


def test_report_rows_in_equal_rows_out_plus_rejected(run: Path) -> None:
    report = _report(run)
    compounds = pd.read_parquet(run / "buchwald_hartwig.parquet")
    assert report["containers"] == compounds["n_containers"].sum() + sum(
        report["rejected"].values()
    )


def test_report_labels_carry_path_and_sha256_of_the_files(
    tmp_path: Path, run: Path
) -> None:
    labels = _report(run)["labels"]
    for split, name in (("test", "bh_hte"), ("validation", "jacs25")):
        path = tmp_path / "private" / "benchmarks" / name / "labels.parquet"
        assert labels[split] == {
            "path": str(path),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }


def test_compounds_carry_the_bh_std_version(run: Path) -> None:
    compounds = pd.read_parquet(run / "buchwald_hartwig.parquet")
    assert set(compounds["std_version"]) == {"bh-mol-v2"}


def test_script_reads_only_the_key_columns_of_the_labels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Spy on both parquet readers: any read of a labels file names exactly its key columns."""
    _setup(tmp_path)
    benchmarks = tmp_path / "private" / "benchmarks"
    label_files = {
        str(benchmarks / "bh_hte" / "labels.parquet"),
        str(benchmarks / "jacs25" / "labels.parquet"),
    }
    seen: list[tuple[str, set[str] | None]] = []
    real_read_table, real_read_parquet = pq.read_table, pd.read_parquet

    def spy_table(source: Any, *args: Any, **kwargs: Any) -> Any:
        columns = kwargs.get("columns", args[0] if args else None)
        seen.append((str(source), None if columns is None else set(columns)))
        return real_read_table(source, *args, **kwargs)

    def spy_pandas(path: Any, *args: Any, **kwargs: Any) -> Any:
        columns = kwargs.get("columns")
        seen.append((str(path), None if columns is None else set(columns)))
        return real_read_parquet(path, *args, **kwargs)

    monkeypatch.setattr(pq, "read_table", spy_table)
    monkeypatch.setattr(pd, "read_parquet", spy_pandas)
    _run(tmp_path)
    reads = [columns for path, columns in seen if path in label_files]
    assert len(reads) == 2
    assert all(columns is not None and columns <= LABEL_COLUMNS for columns in reads)


def test_names_are_required(tmp_path: Path) -> None:
    inventory = write_inventory(tmp_path / "inv.xlsx", ROWS)
    with pytest.raises(SystemExit):
        library(["buchwald_hartwig", str(inventory), str(tmp_path)])


def _assert_stops_without_output(root: Path, **names: str) -> None:
    """The run raises ValueError and leaves no ``private/library`` folder."""
    with pytest.raises(ValueError):
        _run(root, **names)
    assert not (root / "private" / "library").exists()


def test_swapped_test_and_validation_names_stop(tmp_path: Path) -> None:
    _setup(tmp_path)
    _assert_stops_without_output(tmp_path, test="jacs25", validation="bh_hte")


def test_benchmark_of_the_other_class_stops(tmp_path: Path) -> None:
    """Chemlex is an amide_coupling test set; its labels are not even needed to refuse it."""
    _setup(tmp_path)
    _assert_stops_without_output(tmp_path, test="chemlex")


def test_empty_test_table_stops(tmp_path: Path) -> None:
    _setup(tmp_path)
    _labels(tmp_path, "bh_hte", "Brc1ccccc1", "CN", rows=0)
    _assert_stops_without_output(tmp_path)


@pytest.mark.parametrize("name", ["bh_hte", "jacs25"])
@pytest.mark.parametrize("empty_role", ["a", "b"])
def test_null_key_stops(tmp_path: Path, name: str, empty_role: str) -> None:
    _setup(tmp_path)
    a, b = ("Brc1ccccc1", "CN")
    _labels(
        tmp_path,
        name,
        None if empty_role == "a" else a,
        None if empty_role == "b" else b,
    )
    _assert_stops_without_output(tmp_path)


@pytest.mark.parametrize("name", ["bh_hte", "jacs25"])
def test_wrong_std_version_stops(tmp_path: Path, name: str) -> None:
    """BH keys must come from bh-mol-v2; keys of the default standardisation are refused."""
    _setup(tmp_path)
    _labels(tmp_path, name, "Brc1ccccc1", "CN", version=STD.std_version)
    _assert_stops_without_output(tmp_path)


def test_missing_positives_file_leaves_no_library_output(tmp_path: Path) -> None:
    _setup(tmp_path)
    (tmp_path / "positives" / "buchwald_hartwig" / "positives.parquet").unlink()
    with pytest.raises(FileNotFoundError):
        _run(tmp_path)
    assert not (tmp_path / "private" / "library").exists()


def test_label_path_comes_from_io_and_is_not_defined_in_the_script() -> None:
    """The one resolver is platepu.io.benchmark_labels (ADR 050); scripts/library.py holds no copy."""
    assert not hasattr(library_script, "labels_path")
    assert library_script.benchmark_labels is benchmark_labels

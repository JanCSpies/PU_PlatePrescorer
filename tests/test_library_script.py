"""Tests for scripts/library.py on a hand-written inventory (real layout) in a tmp root.

Rule agreed with Luka 2026-11-27 (rebuild.md, "Library, the plate frame"): ``--test NAME`` names a
benchmark. ``configs/benchmarks/<name>.yml`` must say the class and ``split: test``; its labels are
read from ``<root>/private/benchmarks/<name>/labels.parquet``, columns ``key_a_flat``, ``key_b_flat``
and ``std_version`` only (role a = key_a, role b = key_b). Since 2026-12-05 Chemlex is the only
benchmark: the amide tests below run with ``--test chemlex`` and are the firewall, and
Buchwald-Hartwig, which has no public test set, runs without ``--test``. Positives keys come from
``<root>/positives/<class>/positives.parquet``, family ``all``. Outputs go to
``<root>/private/spaces/<class>/library.*``. Molecules are made up: benzoic acids, benzylamine, bromobenzene.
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
    ("benzoic acid", "OC(=O)c1ccccc1"),
    ("4-methylbenzoic acid", "Cc1ccc(C(=O)O)cc1"),
    ("benzylamine", "NCc1ccccc1"),
    ("cyclohexylamine", "NC1CCCCC1"),
    ("4-aminobenzoic acid", "Nc1ccc(C(=O)O)cc1"),
    ("unknown", None),
]
BH_ROWS = [
    ("bromobenzene", "Brc1ccccc1"),
    ("morpholine", "C1COCCN1"),
]
LABEL_COLUMNS = {"key_a_flat", "key_b_flat", "std_version"}


SPACE = ["--space", "library"]


def key(smiles: str) -> str:
    """Flat InChIKey of a made-up substrate."""
    flat = standardize(smiles, "substrate", STD).key_flat
    assert flat is not None
    return flat


def _labels(
    root: Path,
    a: str | None,
    b: str | None,
    version: str = STD.std_version,
    rows: int = 1,
) -> Path:
    """A Chemlex-like labels table with the columns the script reads and one it must not."""
    path = root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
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


def _positives(root: Path, name: str, a: str, b: str) -> None:
    """Literature P of one pair of ``name``."""
    folder = root / "positives" / name
    folder.mkdir(parents=True)
    pd.DataFrame(
        {"family": ["all"], "key_a_flat": [key(a)], "key_b_flat": [key(b)]}
    ).to_parquet(folder / "positives.parquet")


def _setup(root: Path) -> Path:
    """Amide inventory, Chemlex-like test labels and positives in ``root``."""
    inventory = write_inventory(root / "inv.xlsx", ROWS)
    _labels(root, "OC(=O)c1ccccc1", "CN")
    _positives(root, "amide_coupling", "Cc1ccc(C(=O)O)cc1", "NCc1ccccc1")
    return inventory


def _run(root: Path, test: str = "chemlex") -> None:
    """Run the script for the amide class with the given test benchmark name."""
    library(
        ["amide_coupling", str(root / "inv.xlsx"), str(root), "--test", test] + SPACE
    )


@pytest.fixture
def run(tmp_path: Path) -> Path:
    """Run for amides: benzoic acid is a test acid (the test amine, methylamine, is not in the
    inventory); 4-methylbenzoic acid and benzylamine are also literature P."""
    _setup(tmp_path)
    _run(tmp_path)
    return tmp_path / "private" / "spaces" / "amide_coupling"


def _report(folder: Path, name: str = "library") -> dict[str, Any]:
    return json.loads((folder / f"{name}.report.json").read_text(encoding="utf-8"))


def test_run_writes_three_files(run: Path) -> None:
    for name in ("", ".rejected", ".report"):
        suffix = ".json" if name == ".report" else ".parquet"
        assert (run / f"library{name}{suffix}").exists()


def test_library_has_the_usable_untested_compounds(run: Path) -> None:
    compounds = pd.read_parquet(run / "library.parquet")
    assert dict(zip(compounds["smiles"], compounds["role"], strict=True)) == {
        "Cc1ccc(C(=O)O)cc1": "acid",
        "NCc1ccccc1": "amine",
        "NC1CCCCC1": "amine",
    }


def test_test_substrate_and_both_roles_are_rejected_with_reasons(run: Path) -> None:
    rejected = pd.read_parquet(run / "library.rejected.parquet")
    assert dict(zip(rejected["container_id"], rejected["reason"], strict=True)) == {
        "0": "test_substrate",
        "4": "both_roles",
        "5": "no_smiles",
    }


def test_report_rejected_and_positives(run: Path) -> None:
    report = _report(run)
    assert report["rejected"] == {
        "test_substrate": 1,
        "both_roles": 1,
        "no_smiles": 1,
    }
    assert report["in_positives_per_role"] == {"acid": 1, "amine": 1}
    assert report["compounds_per_role"] == {"acid": 1, "amine": 2}
    assert report["configs"]


def test_report_has_no_validation_keys(run: Path) -> None:
    """The validation sets left the pipeline on 2026-12-05: no flag count, only the test label."""
    report = _report(run)
    assert "in_validation_per_role" not in report
    assert list(report["labels"]) == ["test"]


def test_compounds_have_no_in_validation_column(run: Path) -> None:
    compounds = pd.read_parquet(run / "library.parquet")
    assert "in_validation" not in compounds.columns


def test_report_rows_in_equal_rows_out_plus_rejected(run: Path) -> None:
    report = _report(run)
    compounds = pd.read_parquet(run / "library.parquet")
    assert report["containers"] == compounds["n_containers"].sum() + sum(
        report["rejected"].values()
    )


def test_report_labels_carry_path_and_sha256_of_the_test_file(
    tmp_path: Path, run: Path
) -> None:
    path = tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    assert _report(run)["labels"] == {
        "test": {
            "path": str(path),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }
    }


def test_compounds_carry_the_default_std_version(run: Path) -> None:
    compounds = pd.read_parquet(run / "library.parquet")
    assert set(compounds["std_version"]) == {STD.std_version}


def test_script_reads_only_the_key_columns_of_the_labels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Spy on both parquet readers: any read of a labels file names exactly its key columns."""
    _setup(tmp_path)
    label_files = {
        str(tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet")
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
    assert len(reads) == 1
    assert all(columns is not None and columns <= LABEL_COLUMNS for columns in reads)


def test_amide_run_without_test_stops_before_the_frame_is_written(
    tmp_path: Path,
) -> None:
    """The amide class has a test set, so a run that forgets --test must not build a plate frame.

    `--test` was optional for one day, on 2026-12-05, so that Buchwald-Hartwig could run without a
    test set. For the amide class that let the Chemlex test substrates into the frame with no
    `test_substrate` rejection and no error -- a chemist would have weighed out the held-out test
    set (data-guardian BLOCK, ADR 047 item 2). Whether a class has a test set is now read from
    `configs/benchmarks/`, never from what the operator typed.
    """
    write_inventory(tmp_path / "inv.xlsx", ROWS)
    _positives(tmp_path, "amide_coupling", "Cc1ccc(C(=O)O)cc1", "NCc1ccccc1")
    with pytest.raises(SystemExit):
        library(["amide_coupling", str(tmp_path / "inv.xlsx"), str(tmp_path)] + SPACE)
    assert not (tmp_path / "private" / "spaces").exists()


def test_bh_run_with_test_stops_because_bh_has_no_test_set(tmp_path: Path) -> None:
    """The guard works both ways: BH has no test set, so naming one counts an overlap with nothing.

    A label table passed to a class with no test set is either the wrong class or a test set that
    left the pipeline (ADR 055), and both must be said out loud rather than quietly used.
    """
    write_inventory(tmp_path / "inv.xlsx", BH_ROWS)
    _positives(tmp_path, "buchwald_hartwig", "Brc1ccccc1", "C1COCCN1")
    with pytest.raises(SystemExit):
        library(
            ["buchwald_hartwig", str(tmp_path / "inv.xlsx"), str(tmp_path)]
            + ["--test", "chemlex"]
            + SPACE
        )
    assert not (tmp_path / "private" / "spaces").exists()


def test_bh_run_without_test_builds_a_frame_and_refuses_no_test_substrate(
    tmp_path: Path,
) -> None:
    """Buchwald-Hartwig has no test set, so its frame is built with nothing to refuse (ADR 055)."""
    write_inventory(tmp_path / "inv.xlsx", BH_ROWS)
    _positives(tmp_path, "buchwald_hartwig", "Brc1ccccc1", "C1COCCN1")
    library(["buchwald_hartwig", str(tmp_path / "inv.xlsx"), str(tmp_path)] + SPACE)
    report = _report(tmp_path / "private" / "spaces" / "buchwald_hartwig")
    assert "test_substrate" not in report["rejected"]
    assert report["labels"] == {}


def test_a_class_with_two_test_benchmarks_is_refused_and_nothing_is_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Naming one would let the substrates of the other into the plate frame. No class has two today,
    so the configs are stood in for by a patched answer."""
    _setup(tmp_path)
    monkeypatch.setattr(
        library_script, "class_test_benchmarks", lambda name: ["chemlex", "second"]
    )
    with pytest.raises(SystemExit):
        _run(tmp_path)
    assert "chemlex" in capsys.readouterr().err
    assert not (tmp_path / "private" / "spaces").exists()


def test_the_validation_option_is_gone(tmp_path: Path) -> None:
    _setup(tmp_path)
    with pytest.raises(SystemExit):
        library(
            ["amide_coupling", str(tmp_path / "inv.xlsx"), str(tmp_path)]
            + SPACE
            + ["--test", "chemlex", "--validation", "jacs25"]
        )


def _assert_stops_without_output(root: Path, **names: str) -> None:
    """The run raises ValueError and leaves no ``private/spaces`` folder."""
    with pytest.raises(ValueError):
        _run(root, **names)
    assert not (root / "private" / "spaces").exists()


@pytest.mark.parametrize("removed", ["jacs25", "aichemeco", "bh_hte"])
def test_a_removed_benchmark_named_as_the_test_set_stops(
    tmp_path: Path, removed: str
) -> None:
    """Their YAML left on 2026-12-05, so the name cannot be resolved and nothing is written."""
    _setup(tmp_path)
    with pytest.raises(FileNotFoundError):
        _run(tmp_path, test=removed)
    assert not (tmp_path / "private" / "spaces").exists()


# `test_benchmark_of_the_other_class_stops` lived here until 2026-12-05. It ran Buchwald-Hartwig with
# `--test chemlex` and expected `benchmark_labels` to refuse a benchmark of another class. BH is now
# stopped one step earlier, by the guard that reads from `configs/benchmarks/` that BH has no test
# set at all, so the script can no longer reach that refusal. The rule itself is unchanged and is
# pinned where it lives: `tests/test_io.py::test_benchmark_of_another_class_is_refused`.


def test_empty_test_table_stops(tmp_path: Path) -> None:
    _setup(tmp_path)
    _labels(tmp_path, "OC(=O)c1ccccc1", "CN", rows=0)
    _assert_stops_without_output(tmp_path)


@pytest.mark.parametrize("empty_role", ["a", "b"])
def test_null_key_stops(tmp_path: Path, empty_role: str) -> None:
    _setup(tmp_path)
    a, b = ("OC(=O)c1ccccc1", "CN")
    _labels(
        tmp_path,
        None if empty_role == "a" else a,
        None if empty_role == "b" else b,
    )
    _assert_stops_without_output(tmp_path)


def test_wrong_std_version_stops(tmp_path: Path) -> None:
    """Keys of another standardisation (here bh-mol-v2) are refused for the amide class."""
    _setup(tmp_path)
    _labels(tmp_path, "OC(=O)c1ccccc1", "CN", version="bh-mol-v2")
    _assert_stops_without_output(tmp_path)


def test_missing_positives_file_leaves_no_library_output(tmp_path: Path) -> None:
    _setup(tmp_path)
    (tmp_path / "positives" / "amide_coupling" / "positives.parquet").unlink()
    with pytest.raises(FileNotFoundError):
        _run(tmp_path)
    assert not (tmp_path / "private" / "spaces").exists()


# --- Buchwald-Hartwig has no public test set since 2026-12-05: it runs without --test ---


@pytest.fixture
def bh_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """BH library run with no --test; reading any label table would fail the run."""

    def forbidden(*_: object) -> None:
        raise AssertionError("a label table was resolved although --test was omitted")

    monkeypatch.setattr(library_script, "benchmark_labels", forbidden)
    write_inventory(tmp_path / "inv.xlsx", BH_ROWS)
    _positives(tmp_path, "buchwald_hartwig", "Brc1ccccc1", "C1COCCN1")
    library(["buchwald_hartwig", str(tmp_path / "inv.xlsx"), str(tmp_path)] + SPACE)
    return tmp_path / "private" / "spaces" / "buchwald_hartwig"


def test_buchwald_hartwig_without_test_reads_no_label_table(bh_run: Path) -> None:
    assert (bh_run / "library.parquet").exists()


def test_buchwald_hartwig_without_test_refuses_no_test_substrate(bh_run: Path) -> None:
    """Bromobenzene was a JnJ25 test electrophile; with no test set it stays in the library."""
    compounds = pd.read_parquet(bh_run / "library.parquet")
    assert dict(zip(compounds["smiles"], compounds["role"], strict=True)) == {
        "Brc1ccccc1": "electrophile",
        "C1COCCN1": "amine",
    }
    assert "test_substrate" not in _report(bh_run)["rejected"]


def test_buchwald_hartwig_without_test_has_empty_labels_in_its_report(
    bh_run: Path,
) -> None:
    report = _report(bh_run)
    assert report["labels"] == {}
    assert set(pd.read_parquet(bh_run / "library.parquet")["std_version"]) == {
        "bh-mol-v2"
    }


def test_label_path_comes_from_io_and_is_not_defined_in_the_script() -> None:
    """The one resolver is platepu.io.benchmark_labels (ADR 050); scripts/library.py holds no copy."""
    assert not hasattr(library_script, "labels_path")
    assert library_script.benchmark_labels is benchmark_labels


def test_rejected_containers_are_counted_by_reason(tmp_path: Path) -> None:
    """Survey 4.4, 2026-12-04: the amide library report counts metal salts under ``metal_salt``.

    Lead and copper acetate are refused, both of which would have entered the frame as acetic acid;
    sodium benzoate is kept as benzoic acid, so the count is exactly 2 and ``containers`` still
    equals compounds' containers plus rejected.
    """
    rows = [
        ("lead acetate", "CC(=O)[O-].CC(=O)[O-].[Pb+2]"),
        ("copper acetate", "CC(=O)[O-].CC(=O)[O-].[Cu+2]"),
        ("sodium benzoate", "[Na+].[O-]C(=O)c1ccccc1"),
    ]
    inventory = write_inventory(tmp_path / "inv.xlsx", rows)
    path = tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    path.parent.mkdir(parents=True)
    pd.DataFrame(
        {
            "key_a_flat": [key("OC(=O)CCC")],
            "key_b_flat": [key("NCCC")],
            "std_version": [STD.std_version],
            "label": [True],
        }
    ).to_parquet(path)
    positives = tmp_path / "positives" / "amide_coupling"
    positives.mkdir(parents=True)
    pd.DataFrame(
        {"family": ["all"], "key_a_flat": [key("OC(=O)CC")], "key_b_flat": [key("NCC")]}
    ).to_parquet(positives / "positives.parquet")
    library(
        ["amide_coupling", str(inventory), str(tmp_path), "--test", "chemlex"] + SPACE
    )
    report = json.loads(
        (
            tmp_path / "private" / "spaces" / "amide_coupling" / "library.report.json"
        ).read_text(encoding="utf-8")
    )
    assert report["rejected"] == {"metal_salt": 2}
    assert report["compounds_per_role"] == {"acid": 1}


def test_report_names_the_class_test_benchmarks_even_when_there_are_none(
    tmp_path: Path,
) -> None:
    """ "No test set" has to be a statement in the report, not the absence of one.

    A reader of a Buchwald-Hartwig report must be able to tell "this class has no test set, so
    nothing was refused" from "nobody looked". `labels` being empty says the first only to a reader
    who already knows the layout, so the class's test benchmarks are named as well -- an empty list
    for BH, `["chemlex"]` for the amide class (data-guardian, 2026-12-05).
    """
    write_inventory(tmp_path / "inv.xlsx", BH_ROWS)
    _positives(tmp_path, "buchwald_hartwig", "Brc1ccccc1", "C1COCCN1")
    library(["buchwald_hartwig", str(tmp_path / "inv.xlsx"), str(tmp_path)] + SPACE)
    report = _report(tmp_path / "private" / "spaces" / "buchwald_hartwig")
    assert report["test_benchmarks"] == []


def test_a_missing_space_argument_is_refused(tmp_path: Path) -> None:
    _setup(tmp_path)
    with pytest.raises(SystemExit):
        library(
            ["amide_coupling", str(tmp_path / "inv.xlsx"), str(tmp_path)]
            + ["--test", "chemlex"]
        )
    assert not (tmp_path / "private" / "spaces").exists()


def test_the_space_name_decides_the_file_and_is_in_the_report(tmp_path: Path) -> None:
    """A second laboratory's shelf is a second file in the same class folder."""
    _setup(tmp_path)
    library(
        ["amide_coupling", str(tmp_path / "inv.xlsx"), str(tmp_path)]
        + ["--test", "chemlex", "--space", "shelf_two"]
    )
    folder = tmp_path / "private" / "spaces" / "amide_coupling"
    assert (folder / "shelf_two.parquet").exists()
    assert _report(folder, "shelf_two")["space"] == "shelf_two"


def test_a_path_like_space_name_is_refused(tmp_path: Path) -> None:
    _setup(tmp_path)
    with pytest.raises(ValueError, match="space"):
        library(
            ["amide_coupling", str(tmp_path / "inv.xlsx"), str(tmp_path)]
            + ["--test", "chemlex", "--space", "../x"]
        )
    assert not (tmp_path / "private" / "spaces").exists()

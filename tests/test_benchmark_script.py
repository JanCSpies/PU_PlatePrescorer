"""Tests for scripts/benchmark.py (stage 7b labels) and the licence of its table, ADR 009 item 3.

Run on the six hand-written Chemlex-layout rows (tests/data/chemlex_like_6rows.parquet, no Chemlex
data), ingested by scripts/ingest.py into a tmp root. The script reads the real
configs/classes/amide_coupling.yml and configs/standardise.yml, so run from the repository root.
Written 2026-10-22 before the code; on 2026-12-05 Chemlex became the only benchmark, so the
AIChemEco, JACS.25 and bh-hte-ood tests were deleted and the Chemlex lane pinned here. On
2026-12-06 the mapping cross-check (``n_mapped_in_class``) and ``--config`` were removed.
"""

import argparse
import json
import shutil
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow.parquet as pq
import pytest
import yaml
from benchmark import build, summary
from benchmark import main as benchmark
from ingest import main as ingest

from platepu.classify.engine import load_class
from platepu.io import sha256, space_path, write_table
from platepu.library.pairs import SPACE_COLUMNS

FIXTURE = Path(__file__).parent / "data" / "chemlex_like_6rows.parquet"
CONFIG = Path("configs/benchmarks/chemlex.yml")


def prepare(root: Path) -> Path:
    """Stage 1 for the fixture, the only stage the benchmark needs.
    Returns the raw .xlsx (the real file's format, written from the fixture rows) for the splits."""
    raw = root / "chemlex.xlsx"
    pd.read_parquet(FIXTURE).to_excel(raw.resolve())
    ingest(["chemlex", str(raw.resolve()), str(root.resolve())])
    return raw.resolve()


def use_changed_config(
    folder: Path, monkeypatch: pytest.MonkeyPatch, **changes: Any
) -> None:
    """Run from a copy of ``configs/`` whose ``benchmarks/chemlex.yml`` has ``changes`` applied.

    The script finds its config by the benchmark's name, so a test that needs another setting
    changes the file where the script looks, in a copy, and never the repository's own.
    """
    shutil.copytree("configs", folder / "configs")
    config = yaml.safe_load(CONFIG.read_text(encoding="utf-8")) | changes
    (folder / CONFIG).write_text(yaml.safe_dump(config), encoding="utf-8")
    monkeypatch.chdir(folder)


def test_chemlex_config_declares_the_benchmark_licence() -> None:
    """The licence comes from the benchmark config (ADR 009 item 3), not from the code."""
    config = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    assert config["licence"] == "noncommercial"


def test_labels_are_written_under_private_with_the_config_licence(
    tmp_path: Path,
) -> None:
    """labels.parquet moves to <root>/private/benchmarks/chemlex/ and carries licence in every row."""
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    labels = pd.read_parquet(
        tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    )
    assert set(labels["licence"]) == {"noncommercial"}
    assert not (tmp_path / "benchmarks").exists()


def test_labels_licence_is_read_from_the_config_not_hard_coded(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A config that says licence: internal gives internal labels."""
    raw = prepare(tmp_path)
    use_changed_config(tmp_path / "repo", monkeypatch, licence="internal")
    benchmark(["chemlex", str(tmp_path), str(raw)])
    labels = pd.read_parquet(
        tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    )
    assert set(labels["licence"]) == {"internal"}


def test_config_whose_name_is_not_its_file_name_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every reader finds configs/benchmarks/<name>.yml by name; the file must agree with it."""
    raw = prepare(tmp_path)
    use_changed_config(tmp_path / "repo", monkeypatch, name="chemlex_copy")
    with pytest.raises(ValueError, match="chemlex_copy"):
        benchmark(["chemlex", str(tmp_path), str(raw)])
    assert not (tmp_path / OUT).exists()


def test_config_option_is_gone(tmp_path: Path) -> None:
    """``--config`` let one run read another file than every other reader of the benchmark."""
    with pytest.raises(SystemExit):
        benchmark(["chemlex", str(tmp_path), "raw.xlsx", "--config", str(CONFIG)])


def test_labels_are_written_outside_private_and_keep_their_licence(
    tmp_path: Path,
) -> None:
    """ADR 040: write_table no longer refuses the old open location. ADR 009 item 3 stays as
    provenance: the labels table still carries its licence column."""
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    labels = pq.read_table(
        tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    )
    assert "licence" in labels.column_names
    outside = tmp_path / "benchmarks" / "chemlex" / "labels.parquet"
    write_table(labels, outside, root=tmp_path)
    assert pq.read_table(outside).equals(labels)


def test_labels_report_writes_no_statistic_of_the_labels() -> None:
    """The report counts labels; it does not average them (ADR 061, data-guardian BLOCK 2026-12-05).

    `positive_share_outside_test` and a `positive_share` per condition stood here from 2026-10-22,
    over the rows Chemlex's own `both_unseen` leaves out of its test split. That split is not the
    line that matters any more: since ADR 055 the whole Chemlex table is our one test set, read once
    under ADR 059, so a mean of any of its labels is a test-side outcome published early.

    The fixture keeps the shape the old test used -- 4 labelled non-test rows, 3 of them positive,
    5 negative test rows -- so that a returning share would show up as 0.75 again."""
    rows = [
        ("X", True, "train"),
        ("X", True, None),
        ("X", False, "train"),
        ("Y", True, None),
        ("X", False, "test"),
        ("X", False, "test"),
        ("X", False, "test"),
        ("X", False, "test"),
        ("T", False, "test"),
    ]
    labels = pd.DataFrame(rows, columns=["condition", "label", "both_unseen"]).assign(
        label=lambda t: t["label"].astype("boolean"),
        status="ok",
        split_conflict=False,
    )
    report = summary(labels, pd.DataFrame({"in_class": [True] * len(labels)}))
    assert report["labelled_outside_test"] == 4
    assert report["both_unseen_test"] == 5
    assert "positive_share_outside_test" not in report
    assert "top_conditions_outside_test" not in report
    # Nothing in the report may be a mean, a share or a rate of the label column.
    assert not [key for key in report if "share" in key or "positive" in key]


OUT = Path("private") / "benchmarks" / "chemlex"


def test_report_counts_of_the_six_fixture_rows(tmp_path: Path) -> None:
    """Six measurements, all in class, replicates 4 and 5 merge: 5 reactions, 4 labelled, 2 of them
    on the both-unseen test side, so 2 outside it, all negative (the 80 % row is test side)."""
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    report = json.loads((tmp_path / OUT / "labels.report.json").read_text("utf-8"))
    assert report["rows"] == 6
    assert report["rows_in_class"] == 6
    assert report["reactions"] == 5
    assert report["status"] == {"single": 4, "inconsistent": 1}
    assert report["labelled"] == 4
    assert report["both_unseen_test"] == 2
    assert report["labelled_outside_test"] == 2
    assert report["split_conflicts"] == 0


def test_the_mapping_cross_check_is_gone_from_the_table_and_the_report(
    tmp_path: Path,
) -> None:
    """Removed 2026-12-06: the count needed stages 3 to 5 run a second time for the benchmark."""
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    report = json.loads((tmp_path / OUT / "labels.report.json").read_text("utf-8"))
    assert "reactions_not_all_mapped_in_class" not in report
    names = pq.read_schema(tmp_path / OUT / "labels.parquet").names
    assert "n_mapped_in_class" not in names


def test_label_is_the_conversion_rule_of_the_config(tmp_path: Path) -> None:
    """80 % is positive; the 31 % and 0 % replicates disagree, so that reaction has no label."""
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    labels = pd.read_parquet(tmp_path / OUT / "labels.parquet")
    assert labels["label"].isna().sum() == 1
    assert labels.loc[labels["conversion_mean"] == 80.0, "label"].tolist() == [True]
    assert labels.loc[labels["status"] == "inconsistent", "label"].isna().all()


def test_report_names_the_labels_file_and_the_configs_by_hash(tmp_path: Path) -> None:
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    report = json.loads((tmp_path / OUT / "labels.report.json").read_text("utf-8"))
    assert report["table_sha256"] == sha256(tmp_path / OUT / "labels.parquet")
    assert set(report["configs"]) == {
        "configs/benchmarks/chemlex.yml",
        "configs/classes/amide_coupling.yml",
        "configs/standardise.yml",
    }


def test_console_line_of_chemlex_shows_how_much_was_built_and_no_outcome(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """It printed the positive share of the one test set on the terminal until 2026-12-05."""
    raw = prepare(tmp_path)
    capsys.readouterr()
    benchmark(["chemlex", str(tmp_path), str(raw)])
    printed = capsys.readouterr().out
    assert "chemlex: 5 reactions, 4 labelled, 2 on the both-unseen test side" in printed
    assert "positive" not in printed


def test_removed_benchmark_names_are_refused_by_the_command_line(
    tmp_path: Path,
) -> None:
    """AIChemEco, JACS.25 and the JnJ25 set left on 2026-12-05; only chemlex is a name."""
    for name in ("aichemeco", "jacs25", "bh_hte"):
        with pytest.raises(SystemExit):
            benchmark([name, str(tmp_path), str(tmp_path / "raw.csv")])


@pytest.mark.parametrize("source", ["authors", "any_well"])
def test_build_refuses_a_removed_label_source_and_names_the_config(
    tmp_path: Path, source: str
) -> None:
    raw = prepare(tmp_path)
    config = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    config["label_source"] = source
    other = tmp_path / "other.yml"
    other.write_text(yaml.safe_dump(config), encoding="utf-8")
    args = argparse.Namespace(
        name="chemlex",
        root=tmp_path,
        raw=raw,
        standardise=Path("configs/standardise.yml"),
    )
    rule = load_class(Path("configs/classes/amide_coupling.yml"))
    with pytest.raises(ValueError, match="other.yml"):
        build(args, other, config, rule)
    assert not (tmp_path / OUT).exists()


def test_the_report_merges_the_two_replicate_agreement_statuses() -> None:
    """`all_zero` against `all_above_min` is the direction of the outcome (ADR 061).

    What the stage has to report is how many reactions are usable and why the rest are not, so the
    two agreeing statuses are one count and `single` and `inconsistent` stay apart.
    """
    labels = pd.DataFrame(
        {
            "condition": ["X"] * 4,
            "label": pd.array([True, False, True, None], dtype="boolean"),
            "status": ["all_above_min", "all_zero", "single", "inconsistent"],
            "split_conflict": False,
        }
    )
    report = summary(labels, pd.DataFrame({"in_class": [True] * 4}))
    assert report["status"] == {
        "replicates_agree": 2,
        "single": 1,
        "inconsistent": 1,
    }


# --- the benchmark's substrates as a space (ADR 063): structures only, no outcome ---

KEY_COLUMNS = ["key_a_stereo", "key_b_stereo"]
OUTCOME_COLUMNS = {"label", "conversion_mean", "status", "n_measurements"}


def test_the_benchmark_substrates_are_written_as_a_space_without_outcome(
    tmp_path: Path,
) -> None:
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    path = space_path(tmp_path, "amide_coupling", "chemlex")
    assert path.exists()
    space = pd.read_parquet(path)
    assert list(space.columns) == SPACE_COLUMNS
    assert not OUTCOME_COLUMNS & set(space.columns)


def test_the_space_keys_are_keys_of_the_label_table(tmp_path: Path) -> None:
    """Only the key columns of the labels are read here, never an outcome column."""
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    space = pd.read_parquet(space_path(tmp_path, "amide_coupling", "chemlex"))
    labels = pd.read_parquet(
        tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet",
        columns=KEY_COLUMNS,
    )
    label_keys = set(labels["key_a_stereo"]) | set(labels["key_b_stereo"])
    assert set(space["key_stereo"]) <= label_keys


def test_the_space_report_names_the_stage_and_the_space(tmp_path: Path) -> None:
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    path = space_path(tmp_path, "amide_coupling", "chemlex")
    report = json.loads(path.with_suffix(".report.json").read_text(encoding="utf-8"))
    assert report["stage"] == "benchmark_space"
    assert report["space"] == "chemlex"
    assert {"class", "substrates_per_role", "rejected"} <= set(report)

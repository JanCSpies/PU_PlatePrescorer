"""Tests for scripts/benchmark_read.py: the one read of a benchmark, on an invented tree.

Written 2026-12-06 from the script docstring, ADR 064 and docs/design/modeling.md ("The read"). No
benchmark row is used: the labels table is built here with the six columns the script reads
(``key_a_stereo``, ``key_b_stereo``, ``key_a_flat``, ``key_b_flat``, ``condition``, ``label``).
The script reads ``configs/benchmarks/chemlex.yml``, the class and ``configs/standardise.yml`` from
the working folder, so each test runs from the repository root; the YAML says k = 96, hence 96 or
more measured pairs are needed.

The tree: 12 acids ``a01``..``a12`` x 10 amines ``b01``..``b10``, 120 pairs under the HATU family,
all ranked, with score ``i + j / 100`` (acid i, amine j), so within an amine a higher acid scores
higher. Acids 7..12 are positive for every amine, 1..6 negative. By hand:

- within one amine every positive beats every negative: 6 x 6 comparisons x 10 amines = 360, all
  won, value 1.0 over 10 amines;
- the 96 best-scored pairs are acids 12 down to 4 (90 pairs) and 6 of acid 3: all 60 positives, so
  60 hits; 96 pairs drawn from 120 with 60 positives find 96 * 60 / 120 = 48 on average;
- ``size_only`` ranks the smaller pair first and acid size grows with the index (10 + i), so it
  puts every negative above every positive within an amine: 0.0;
- 5 further HATU rows, acid ``x1``..``x5``, are not in the score table: measured 125, ranked 120.
"""

import hashlib
import json
from collections.abc import Callable
from pathlib import Path

import benchmark_read as read_script
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest

from platepu.io import report_path
from platepu.positives.build import load_positives_config
from platepu.standardise.molecule import condition_text, load_std_config

REPO = Path(__file__).parents[1]
CLASS = "amide_coupling"
STEM = "pu_spy_test"
ACIDS = [f"a{i:02d}" for i in range(1, 13)]
AMINES = [f"b{j:02d}" for j in range(1, 11)]
EXTRA_ACIDS = [f"x{i}" for i in range(1, 6)]
DIPEA = "CCN(C(C)C)C(C)C"
DMF = "CN(C)C=O"


def hatu_text() -> str:
    """The condition text of the HATU_DIPEA_DMF family, as the stage that wrote the labels would."""
    families = load_positives_config(
        REPO / "configs" / "classes" / f"{CLASS}.yml",
        load_std_config(REPO / "configs" / "standardise.yml"),
    ).families
    return condition_text(tuple(sorted(families["HATU_DIPEA_DMF"])))


def label_rows(acids: list[str], condition: str, flip: bool) -> pd.DataFrame:
    """Every (acid, amine) pair of ``acids`` under ``condition``; acids 7..12 positive."""
    rows = [
        (a, b, int(a[1:]) >= 7 if not flip else int(a[1:]) < 7)
        for a in acids
        for b in AMINES
    ]
    return pd.DataFrame(
        {
            "key_a_stereo": [a.upper() for a, _, _ in rows],
            "key_b_stereo": [b.upper() for _, b, _ in rows],
            "key_a_flat": [a for a, _, _ in rows],
            "key_b_flat": [b for _, b, _ in rows],
            "condition": condition,
            "label": pd.array([label for _, _, label in rows], dtype="boolean"),
        }
    )


def write_tree(root: Path, other_condition_rows: bool) -> None:
    """Labels, scores with a vouching report, and the stage F table, at the designed paths."""
    parts = [label_rows(ACIDS, hatu_text(), flip=False)]
    unranked = label_rows(EXTRA_ACIDS, hatu_text(), flip=False).iloc[:5]
    parts.append(unranked)
    if other_condition_rows:
        other = condition_text((DIPEA, DMF))  # no HATU: not in the family
        parts += [
            label_rows(ACIDS, other, flip=True),  # the opposite label for every pair
            label_rows(ACIDS, "(unreadable)", flip=True),
        ]
    labels = root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    labels.parent.mkdir(parents=True)
    pd.concat(parts, ignore_index=True).to_parquet(labels)

    ranked = label_rows(ACIDS, "", flip=False).drop(columns=["condition", "label"])
    ranked["score"] = [
        float(int(a[1:])) + int(b[1:]) / 100
        for a, b in zip(ranked["key_a_flat"], ranked["key_b_flat"], strict=True)
    ]
    scores = root / "private" / "scores" / CLASS / "chemlex" / f"{STEM}.parquet"
    scores.parent.mkdir(parents=True)
    ranked.to_parquet(scores)
    report = {"table_sha256": hashlib.sha256(scores.read_bytes()).hexdigest()}
    report_path(scores).write_text(json.dumps(report), encoding="utf-8")

    sizes = pd.DataFrame(
        {
            "key_flat": [*ACIDS, *AMINES],
            "n_heavy_atoms": [10 + i for i in range(1, 13)]
            + [5 + j for j in range(1, 11)],
        }
    )
    features = root / "private" / "features" / CLASS / "chemlex.parquet"
    features.parent.mkdir(parents=True)
    sizes.to_parquet(features)


@pytest.fixture
def at_repo(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(REPO)


@pytest.fixture
def model_config(tmp_path: Path) -> Path:
    path = tmp_path / f"{STEM}.yml"
    path.write_text("seed: 7\n", encoding="utf-8")
    return path


def run(root: Path, model_config: Path) -> dict[str, object]:
    read_script.main(["chemlex", str(root), "--config", str(model_config)])
    report = root / "private" / "evaluation" / "chemlex" / f"{STEM}.report.json"
    return json.loads(report.read_text(encoding="utf-8"))  # type: ignore[no-any-return]


def tree(tmp_path: Path, name: str, other_condition_rows: bool = False) -> Path:
    root = tmp_path / name
    write_tree(root, other_condition_rows)
    return root


# --- one read -----------------------------------------------------------------------------------


@pytest.mark.usefixtures("at_repo")
def test_the_report_holds_the_funnel_the_three_blocks_and_k(
    tmp_path: Path, model_config: Path
) -> None:
    report = run(tree(tmp_path, "root"), model_config)
    assert report["stage"] == "benchmark_read"
    assert report["condition_family"] == "HATU_DIPEA_DMF"
    assert report["funnel"] == {
        "measured_rows": 125,
        "ranked_rows": 120,
        "not_ranked_rows": 5,
        "flat_pairs": 120,
        "evaluable": 120,
        "no_usable_label": 0,
    }
    assert (report["k"], report["evaluable_pairs"], report["positives"]) == (
        96,
        120,
        60,
    )
    for block in ("score", "random", "size_only"):
        assert set(report[block]) == {"within_amine", "same_size_decile", "top_k_hits"}  # type: ignore[call-overload]
    assert set(report["inputs_sha256"]) == {"labels", "scores", "panel"}  # type: ignore[call-overload]
    assert "configs" in report


@pytest.mark.usefixtures("at_repo")
def test_the_model_ranks_every_acid_within_every_amine_and_finds_all_60_hits(
    tmp_path: Path, model_config: Path
) -> None:
    report = run(tree(tmp_path, "root"), model_config)
    within = report["score"]["within_amine"]  # type: ignore[index]
    assert (within["auc"], within["comparisons"], within["groups"]) == (1.0, 360, 10)
    assert within["at_least_3_each"] == {"auc": 1.0, "groups": 10}
    assert report["score"]["top_k_hits"] == 60  # type: ignore[index]


@pytest.mark.usefixtures("at_repo")
def test_ranking_the_smaller_acid_first_gets_every_comparison_wrong_here(
    tmp_path: Path, model_config: Path
) -> None:
    """Acid size grows with the acid's index and the positives are the larger acids."""
    report = run(tree(tmp_path, "root"), model_config)
    assert report["size_only"]["within_amine"]["auc"] == 0.0  # type: ignore[index]


@pytest.mark.usefixtures("at_repo")
def test_picking_96_of_120_pairs_at_random_finds_48_hits_on_average(
    tmp_path: Path, model_config: Path
) -> None:
    drawn = run(tree(tmp_path, "root"), model_config)["random_draw_of_k"]
    assert drawn["mean"] == pytest.approx(48.0, abs=0.5)  # type: ignore[index]
    assert drawn["share_at_least"] < 0.001  # type: ignore[index]


@pytest.mark.usefixtures("at_repo")
def test_the_panel_is_written_without_a_label_before_the_labels_are_opened(
    tmp_path: Path,
    model_config: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Wrap ``read_table``: note, at every call that asks for ``label``, whether the panel table is
    already on disk; and which calls asked for it."""
    root = tree(tmp_path, "root")
    panel = root / "private" / "evaluation" / "chemlex" / f"{STEM}.parquet"
    original: Callable[..., pd.DataFrame] = read_script.read_table
    asked_for_label: list[bool] = []

    def watching(path: Path, columns: list[str], what: str) -> pd.DataFrame:
        if "label" in columns:
            asked_for_label.append(panel.exists())
        return original(path, columns, what)

    monkeypatch.setattr(read_script, "read_table", watching)
    run(root, model_config)
    assert asked_for_label == [
        True
    ]  # one read of the label column, after the panel was written
    assert "label" not in pq.read_schema(panel).names
    assert {"key_a_flat", "key_b_flat", "score", "random", "size_only"} <= set(
        pq.read_schema(panel).names
    )
    assert len(pq.read_table(panel)) == 120


@pytest.mark.usefixtures("at_repo")
def test_rows_under_another_condition_are_not_read(
    tmp_path: Path, model_config: Path
) -> None:
    """The second tree adds, for every pair, a row under another condition and one under an
    unreadable condition, each with the opposite label. Nothing in the numbers moves."""
    plain = run(tree(tmp_path, "plain"), model_config)
    mixed = run(tree(tmp_path, "mixed", other_condition_rows=True), model_config)
    for key in (
        "funnel",
        "k",
        "evaluable_pairs",
        "positives",
        "score",
        "random",
        "size_only",
        "random_draw_of_k",
    ):
        assert mixed[key] == plain[key]
    assert mixed["inputs_sha256"]["labels"] != plain["inputs_sha256"]["labels"]  # type: ignore[index]


# --- what it refuses ----------------------------------------------------------------------------


@pytest.mark.usefixtures("at_repo")
def test_a_second_read_is_refused_because_the_report_exists(
    tmp_path: Path, model_config: Path
) -> None:
    root = tree(tmp_path, "root")
    run(root, model_config)
    with pytest.raises(ValueError, match="read once"):
        run(root, model_config)


@pytest.mark.usefixtures("at_repo")
def test_a_score_table_that_does_not_match_its_report_is_refused_and_no_panel_is_written(
    tmp_path: Path, model_config: Path
) -> None:
    root = tree(tmp_path, "root")
    scores = root / "private" / "scores" / CLASS / "chemlex" / f"{STEM}.parquet"
    pd.read_parquet(scores).assign(score=np.arange(120.0)).to_parquet(scores)
    with pytest.raises(ValueError, match="re-run stage S"):
        run(root, model_config)
    assert not (root / "private" / "evaluation").exists()

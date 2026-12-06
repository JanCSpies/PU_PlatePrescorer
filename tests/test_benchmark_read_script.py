"""Tests for scripts/benchmark_read.py: the one read of a benchmark, on an invented tree.

Written 2026-12-06 from the script docstring, ADR 064 and docs/design/modeling.md ("The read");
rewritten the same day after the second audit (a read only for the model configs the benchmark names,
a score report that must be of this class, space and config, labels read with a storage filter). No
benchmark row is used: the labels table is built here with the six columns the script reads
(``key_a_stereo``, ``key_b_stereo``, ``key_a_flat``, ``key_b_flat``, ``condition``, ``label``).

The script reads ``configs/benchmarks/<name>.yml``, the class and ``configs/standardise.yml`` from
the working folder. Each test therefore runs in a small copy of ``configs/`` where the benchmark
config says ``n_draws: 200`` instead of the shipped 2000 (the read is the same, only the bootstrap is
shorter; the shipped numbers are pinned in one test, ``test_the_shipped_read_settings``). The YAML
says k = 96, hence 96 or more measured pairs are needed.

The tree: 12 acids ``a01``..``a12`` x 10 amines ``b01``..``b10``, 120 pairs under the HATU family,
all ranked, with score ``i + j / 100`` (acid i, amine j), so within an amine a higher acid scores
higher. Acids 7..12 are positive for every amine, 1..6 negative. By hand:

- within one amine every positive beats every negative: 6 x 6 comparisons x 10 amines = 360, all
  won, value 1.0 over 10 amines;
- the 96 best-scored pairs are acids 12 down to 4 (90 pairs) and 6 of acid 3: all 60 positives, so
  60 hits; 96 pairs drawn from 120 with 60 positives find 96 * 60 / 120 = 48 on average;
- ``size_only`` ranks the smaller pair first and acid size grows with the index (10 + i), so it
  puts every negative above every positive within an amine: 0.0;
- 5 further HATU rows, acid ``x1``..``x5``, are not in the score table: measured 125, ranked 120;
- the labels file also holds, for every pair, a row under another condition and one under an
  unreadable condition, each with the opposite label: 120 + 120 rows that must never be loaded.

The read-only assertions share one run (``read``, module scope); a test that needs another tree
builds its own and refuses before anything heavy happens.
"""

import json
import shutil
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import benchmark_read as read_script
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest
import yaml

from platepu.benchmarks.config import ReadRule, load_read_rule
from platepu.io import evaluation_path, report_path, scores_path, sha256
from platepu.positives.build import load_positives_config
from platepu.standardise.molecule import condition_text, load_std_config

REPO = Path(__file__).parents[1]
CLASS = "amide_coupling"
SPACE = "chemlex"
STEM = "pu_spy_hatu"  # one of the model configs the shipped benchmark config names
OTHER_STEM = "pu_spy"  # the second
N_DRAWS = 200
ACIDS = [f"a{i:02d}" for i in range(1, 13)]
AMINES = [f"b{j:02d}" for j in range(1, 11)]
EXTRA_ACIDS = [f"x{i}" for i in range(1, 6)]
DIPEA = "CCN(C(C)C)C(C)C"
DMF = "CN(C)C=O"
UNREADABLE = "(unreadable)"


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


def make_workdir(directory: Path, split: str = "test") -> Path:
    """A copy of ``configs/`` where the benchmark reads ``N_DRAWS`` draws and says ``split``."""
    shutil.copytree(REPO / "configs", directory / "configs")
    path = directory / "configs" / "benchmarks" / "chemlex.yml"
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    config["read"]["n_draws"] = N_DRAWS
    config["split"] = split
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
    return directory


def make_model_config(directory: Path, stem: str = STEM) -> Path:
    """A copy of the shipped model config of that name: a valid one, hashed by the script."""
    path = directory / f"{stem}.yml"
    shutil.copy(REPO / "configs" / "models" / f"{stem}.yml", path)
    return path


def write_scores(root: Path, model_config: Path, **override: Any) -> Path:
    """The stage S table of the benchmark's space and the report stage S writes beside it."""
    ranked = label_rows(ACIDS, "", flip=False).drop(columns=["condition", "label"])
    ranked["score"] = [
        float(int(a[1:])) + int(b[1:]) / 100
        for a, b in zip(ranked["key_a_flat"], ranked["key_b_flat"], strict=True)
    ]
    scores = scores_path(root, CLASS, SPACE, model_config.stem)
    scores.parent.mkdir(parents=True, exist_ok=True)
    ranked.to_parquet(scores)
    report = {
        "stage": "score",
        "class": CLASS,
        "space": SPACE,
        "config": str(model_config),
        "config_sha256": sha256(model_config),
        "table_sha256": sha256(scores),
    } | override
    report_path(scores).write_text(json.dumps(report), encoding="utf-8")
    return scores


def write_tree(root: Path, model_configs: list[Path]) -> None:
    """Labels (with rows of other conditions), scores with a vouching report per model config, and
    the stage F table, at the designed paths."""
    hatu = hatu_text()
    parts = [
        label_rows(ACIDS, hatu, flip=False),
        label_rows(EXTRA_ACIDS, hatu, flip=False).iloc[:5],
        label_rows(
            ACIDS, condition_text((DIPEA, DMF)), flip=True
        ),  # no HATU: not in the family
        label_rows(ACIDS, UNREADABLE, flip=True),
    ]
    labels = root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    labels.parent.mkdir(parents=True)
    pd.concat(parts, ignore_index=True).to_parquet(labels)
    for model_config in model_configs:
        write_scores(root, model_config)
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


def run(root: Path, model_config: Path) -> dict[str, Any]:
    """Run the script from the current folder and return its report."""
    read_script.main(["chemlex", str(root), "--config", str(model_config)])
    report = report_path(evaluation_path(root, "chemlex", model_config.stem))
    return json.loads(report.read_text(encoding="utf-8"))  # type: ignore[no-any-return]


@pytest.fixture
def tree(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path]:
    """A fresh tree for one test, run from a fresh copy of the configs: ``(root, model_config)``."""
    monkeypatch.chdir(make_workdir(tmp_path / "work"))
    model_config = make_model_config(tmp_path)
    root = tmp_path / "derived"
    write_tree(root, [model_config, make_model_config(tmp_path, OTHER_STEM)])
    return root, model_config


# --- the one run the read-only assertions share -------------------------------------------------


@dataclass
class Watched:
    """What one run did: its report, its tree, and every read of the label column it made."""

    root: Path
    model_config: Path
    report: dict[str, Any]
    label_reads: list[dict[str, Any]] = field(default_factory=list)
    io_reads_with_label: int = 0


class WatchedParquet:
    """Stands in for ``pyarrow.parquet`` inside the script: notes each read of the labels file.

    A read is noted with its filter, whether the panel table was already on disk, and which
    conditions the returned rows hold, so a test can say what was opened and when.
    """

    def __init__(self, labels: Path, panel: Path, calls: list[dict[str, Any]]) -> None:
        self.labels, self.panel, self.calls = labels, panel, calls

    def read_table(self, path: Path, *args: Any, **kwargs: Any) -> Any:
        table = pq.read_table(path, *args, **kwargs)
        if Path(path) == self.labels:
            self.calls.append(
                {
                    "columns": kwargs.get("columns"),
                    "filters": kwargs.get("filters"),
                    "panel_on_disk": self.panel.exists(),
                    "conditions": set(table["condition"].to_pylist()),
                    "rows": table.num_rows,
                }
            )
        return table

    def __getattr__(self, name: str) -> Any:
        return getattr(pq, name)


@pytest.fixture(scope="module")
def read(tmp_path_factory: pytest.TempPathFactory) -> Iterator[Watched]:
    """One read of the invented benchmark, shared by every test that only looks at its outcome."""
    base = tmp_path_factory.mktemp("read")
    model_config = make_model_config(base)
    root = base / "derived"
    write_tree(root, [model_config])
    panel = evaluation_path(root, "chemlex", STEM)
    labels = root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    watched = Watched(root, model_config, {})
    original = read_script.read_table

    def io_read(path: Path, columns: list[str], what: str) -> pd.DataFrame:
        if "label" in columns:
            watched.io_reads_with_label += 1
        return original(path, columns, what)

    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(make_workdir(base / "work"))
        patch.setattr(read_script, "read_table", io_read)
        patch.setattr(
            read_script, "pq", WatchedParquet(labels, panel, watched.label_reads)
        )
        watched.report = run(root, model_config)
    yield watched


def test_the_report_holds_the_funnel_the_three_blocks_and_k(read: Watched) -> None:
    report = read.report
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
        assert set(report[block]) == {"within_amine", "same_size_decile", "top_k_hits"}
    assert set(report["inputs_sha256"]) == {"labels", "scores", "panel"}
    assert "configs" in report


def test_the_report_hashes_are_those_of_the_files_it_read(read: Watched) -> None:
    root = read.root
    assert read.report["inputs_sha256"] == {
        "labels": sha256(
            root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
        ),
        "scores": sha256(scores_path(root, CLASS, SPACE, STEM)),
        "panel": sha256(evaluation_path(root, "chemlex", STEM)),
    }
    assert read.report["config"] == str(read.model_config)
    assert str(read.model_config) in read.report["configs"]


def test_the_model_ranks_every_acid_within_every_amine_and_finds_all_60_hits(
    read: Watched,
) -> None:
    within = read.report["score"]["within_amine"]
    assert (within["auc"], within["comparisons"], within["groups"]) == (1.0, 360, 10)
    assert within["at_least_3_each"] == {"auc": 1.0, "groups": 10}
    assert read.report["score"]["top_k_hits"] == 60


def test_ranking_the_smaller_acid_first_gets_every_comparison_wrong_here(
    read: Watched,
) -> None:
    """Acid size grows with the acid's index and the positives are the larger acids."""
    assert read.report["size_only"]["within_amine"]["auc"] == 0.0


def test_picking_96_of_120_pairs_at_random_finds_48_hits_on_average(
    read: Watched,
) -> None:
    drawn = read.report["random_draw_of_k"]
    assert drawn["mean"] == pytest.approx(
        48.0, abs=1.0
    )  # 200 draws: sd of the mean 0.16
    assert drawn["share_at_least"] < 0.01


def test_the_panel_is_written_without_a_label_before_the_labels_are_opened(
    read: Watched,
) -> None:
    """The label column is asked for once, by the storage-level read, and the panel table was on
    disk by then; the helper that reads key columns never asked for it."""
    assert read.io_reads_with_label == 0
    assert [call["panel_on_disk"] for call in read.label_reads] == [True]
    assert read.label_reads[0]["columns"] == [
        "key_a_stereo",
        "key_b_stereo",
        "key_a_flat",
        "key_b_flat",
        "condition",
        "label",
    ]
    panel = evaluation_path(read.root, "chemlex", STEM)
    assert "label" not in pq.read_schema(panel).names
    assert {"key_a_flat", "key_b_flat", "score", "random", "size_only"} <= set(
        pq.read_schema(panel).names
    )
    assert pq.read_table(panel).num_rows == 120


def test_rows_of_another_condition_are_filtered_out_before_they_are_loaded(
    read: Watched,
) -> None:
    """The file holds 245 rows: 125 HATU, 120 under another condition and 120 unreadable. The read
    asks storage for the HATU text only, and only HATU rows came back: the others, whose labels are
    the opposite of the family's, were never in memory."""
    labels = read.root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    assert pq.read_metadata(labels).num_rows == 125 + 120 + 120
    [call] = read.label_reads
    assert call["filters"] == [("condition", "in", [hatu_text()])]
    assert call["conditions"] == {hatu_text()}
    assert call["rows"] == 125


def test_the_other_conditions_move_no_number_of_the_report(read: Watched) -> None:
    """Had the 240 opposite-label rows been counted, positives would not be 60 of 120."""
    assert read.report["positives"] == 60
    assert read.report["funnel"]["measured_rows"] == 125


# --- what it refuses ----------------------------------------------------------------------------


def test_a_second_read_is_refused_because_the_report_exists(read: Watched) -> None:
    """The shared run is the first read; asking again changes nothing on disk."""
    before = sha256(evaluation_path(read.root, "chemlex", STEM))
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(read.model_config.parent / "work")
        with pytest.raises(ValueError, match="read once"):
            run(read.root, read.model_config)
    assert sha256(evaluation_path(read.root, "chemlex", STEM)) == before


def test_a_run_that_died_after_the_panel_was_written_is_a_read_too(
    tree: tuple[Path, Path],
) -> None:
    """The panel exists but its report does not: the labels may have been opened."""
    root, model_config = tree
    panel = evaluation_path(root, "chemlex", STEM)
    panel.parent.mkdir(parents=True)
    panel.write_bytes(b"left by a run that died")
    with pytest.raises(ValueError, match="read once"):
        run(root, model_config)
    assert not report_path(panel).exists()


def test_a_config_the_benchmark_does_not_name_is_refused_before_anything_is_written(
    tree: tuple[Path, Path], tmp_path: Path
) -> None:
    """``pu_spy_grid`` is a model config of the repository but not one the read is registered for:
    any other read is a second look at the outcomes."""
    root, _ = tree
    other = make_model_config(tmp_path, "pu_spy_grid")
    write_scores(root, other)
    with pytest.raises(ValueError, match="pu_spy_grid is not one of the model configs"):
        run(root, other)
    assert not (root / "private" / "evaluation").exists()


def test_the_second_model_config_of_the_benchmark_is_read_under_its_own_name(
    tree: tuple[Path, Path], tmp_path: Path
) -> None:
    """Both stems of ``read.configs`` are accepted, each writing its own panel and report."""
    root, _ = tree
    report = run(root, make_model_config(tmp_path, OTHER_STEM))
    assert report["config"].endswith(f"{OTHER_STEM}.yml")
    assert evaluation_path(root, "chemlex", OTHER_STEM).exists()
    assert not evaluation_path(root, "chemlex", STEM).exists()


def test_a_score_table_that_does_not_match_its_report_is_refused_and_no_panel_is_written(
    tree: tuple[Path, Path],
) -> None:
    root, model_config = tree
    scores = scores_path(root, CLASS, SPACE, STEM)
    pd.read_parquet(scores).assign(score=np.arange(120.0)).to_parquet(scores)
    with pytest.raises(ValueError, match="re-run stage S"):
        run(root, model_config)
    assert not (root / "private" / "evaluation").exists()


def test_a_score_table_without_a_report_is_refused(tree: tuple[Path, Path]) -> None:
    root, model_config = tree
    report_path(scores_path(root, CLASS, SPACE, STEM)).unlink()
    with pytest.raises(ValueError, match="re-run stage S"):
        run(root, model_config)
    assert not (root / "private" / "evaluation").exists()


@pytest.mark.parametrize(
    ("key", "wrong"),
    [
        ("class", "buchwald_hartwig"),
        ("space", "library"),
        ("config_sha256", "0" * 64),
    ],
)
def test_a_score_report_of_another_class_space_or_config_is_refused(
    tree: tuple[Path, Path], key: str, wrong: str
) -> None:
    """The table is the one its report describes, but the report is of another run."""
    root, model_config = tree
    write_scores(root, model_config, **{key: wrong})
    with pytest.raises(ValueError, match=rf"\['{key}'\] differ; re-run stage S"):
        run(root, model_config)
    assert not (root / "private" / "evaluation").exists()


def test_a_model_config_edited_after_stage_s_is_refused(
    tree: tuple[Path, Path],
) -> None:
    """The scores were made by another version of the config: its hash is no longer the recorded one."""
    root, model_config = tree
    model_config.write_text(
        model_config.read_text(encoding="utf-8") + "\n# edited\n", encoding="utf-8"
    )
    with pytest.raises(ValueError, match=r"\['config_sha256'\] differ"):
        run(root, model_config)
    assert not (root / "private" / "evaluation").exists()


def test_a_score_report_that_never_recorded_the_config_is_refused(
    tree: tuple[Path, Path],
) -> None:
    root, model_config = tree
    scores = scores_path(root, CLASS, SPACE, STEM)
    report = json.loads(report_path(scores).read_text(encoding="utf-8"))
    del report["config_sha256"]
    report_path(scores).write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match=r"\['config_sha256'\] differ"):
        run(root, model_config)
    assert not (root / "private" / "evaluation").exists()


def test_a_benchmark_config_that_says_validation_is_refused_and_no_panel_is_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """There is no validation split any more: the config is not the test set of the class."""
    monkeypatch.chdir(make_workdir(tmp_path / "work", split="validation"))
    model_config = make_model_config(tmp_path)
    root = tmp_path / "derived"
    write_tree(root, [model_config])
    with pytest.raises(ValueError, match="not the test set"):
        run(root, model_config)
    assert not (root / "private" / "evaluation").exists()


# --- the settings that ship --------------------------------------------------------------------


def test_the_shipped_read_settings() -> None:
    """The read of ADR 064 as fixed in ``configs/benchmarks/chemlex.yml`` before it happens."""
    rule = load_read_rule(REPO / "configs" / "benchmarks" / "chemlex.yml")
    assert rule == ReadRule(
        configs=("pu_spy_hatu", "pu_spy"),
        condition_family="HATU_DIPEA_DMF",
        k=96,
        n_draws=2000,
        seed=20261022,
    )
    for stem in rule.configs:
        assert (REPO / "configs" / "models" / f"{stem}.yml").exists()

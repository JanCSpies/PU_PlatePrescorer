"""Tests for scripts/score_mean_rank.py, the stage S2c entry point, on tiny hand-written tables.

Written BEFORE the script exists (2026-12-01); until then every test fails with ModuleNotFoundError.
Rule: docs/design/modeling.md "Stage S at full scale, and stage E" item 6 and Verification items 6
and 8; ADR 051 item 2. The pure part (checks, mean rank, agreement) is tested in
tests/test_score_mean_rank.py; here only the script's own work is pinned: how many draws it expects
(the ``draws`` key of the stage U config the S2b config names), which files it reads, what it checks
against the U draw files on disk, where it writes and what the report says.

No fitting happens: the S2b draw tables are written directly, in S2b's shape (S1's eleven columns,
``draw``, three hashes), and each U draw file is a few bytes whose hash the tables carry. Three draws:

    key   draw 0   draw 1   draw 2   ranks             mean rank
    k1      1        10       4      1, 1, 4           2
    k2      2        20       3      2, 2, 3           7/3
    k3      3        30       2      3, 3, 2           8/3
    k4      4        40       1      4, 4, 1           3

Draws 0 and 1 order the keys alike, draw 2 reverses them, so Spearman is [1, -1, -1] for the pairs
(0,1), (0,2), (1,2). The library has four keys, fewer than 96, so every top-96 set is the whole
library: size 4, overlap 4.

The script is imported inside ``run`` so that until it exists every test fails by itself. No
benchmark file and no label file exists in the fixture at all: a script that tried to read one would
fail, which is how "reads no label" is tested.
"""

import importlib
import json
import shutil
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from platepu.io import sha256
from platepu.score.pu_config import (
    config_sha256,
    load_pu_config,
    load_pu_score_config,
)
from platepu.score.sets import SCORED_SET_NAMES, read_scored_sets

REPOSITORY = Path(__file__).parents[1]
CLASS = "amide_coupling"
STEM = "pu_score_test"
U_STEM = "u_stem"
SPY_STEM = "pu_spy_test"
N_DRAWS = 3
BASE_SEED = 7
COLUMNS = [
    "score_set", "key_a_stereo", "key_b_stereo", "score", "model", "feature_block", "p_width",
    "seed", "config_sha256", "std_version", "licence",
]  # fmt: skip
KEYS = [("A1", "B1"), ("A1", "B2"), ("A2", "B1"), ("A2", "B2")]
# Stereo -> flat. A1 and A2 are two stereoisomers of one flat acid "a", so four stereo pairs make only
# two flat pairs: (a, b1) for A1B1 and A2B1, (a, b2) for A1B2 and A2B2.
FLAT = {"A1": "a", "A2": "a", "B1": "b1", "B2": "b2"}
PAIR_KEYS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]
SCORES = {0: [1, 2, 3, 4], 1: [10, 20, 30, 40], 2: [4, 3, 2, 1]}
# The pairs each U draw holds. Against the library (the four KEYS):
#   draw 0: A1B2 -> 1 stereo; A1B2 and A2B2 share flat (a, b2) -> 2 flat.
#   draw 1: A2B1, A2B2 -> 2 stereo; flat (a, b1) and (a, b2) -> all 4.
#   draw 2: a pair outside the library -> 0 and 0.
U_DRAWS = [[("A1", "B2")], [("A2", "B1"), ("A2", "B2")], [("Z9", "Y9")]]
HAND_MEAN_RANKS = [2.0, 7 / 3, 8 / 3, 3.0]
SCORE_YAML = f"""\
model: pair_hgb_spy
feature_block: morgan_near
p_width: all
unlabeled: {U_STEM}
negatives: {SPY_STEM}
learner: HistGradientBoostingClassifier
learner_params:
  max_iter: 20
  early_stopping: false
seed: {BASE_SEED}
"""
SPY_YAML = """\
model: pair_hgb
feature_block: morgan_near
p_width: all
unlabeled: u_stem
spy_fraction: 0.25
spy_recall: 0.95
spy_scoring: out_of_fold
n_folds: 2
learner: HistGradientBoostingClassifier
learner_params:
  max_iter: 20
  early_stopping: false
seed: 7
"""
UNLABELED_YAML = f"""\
k: 10
seed: 1
draws: {N_DRAWS}
size_bins: 10
p_width: all
subtract_p_on: key_flat
match: size_stratified_one_side
"""


@pytest.fixture(autouse=True)
def in_repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Work in tmp_path/repo: the S2b config, the stage U config it names, the class config."""
    models = tmp_path / "repo" / "configs" / "models"
    models.mkdir(parents=True)
    classes = tmp_path / "repo" / "configs" / "classes"
    classes.mkdir()
    shutil.copy(REPOSITORY / "configs" / "classes" / f"{CLASS}.yml", classes)
    (models / f"{STEM}.yml").write_text(SCORE_YAML, encoding="utf-8")
    (models / f"{SPY_STEM}.yml").write_text(SPY_YAML, encoding="utf-8")
    (models / f"{U_STEM}.yml").write_text(UNLABELED_YAML, encoding="utf-8")
    monkeypatch.chdir(tmp_path / "repo")


def config_path() -> Path:
    return Path("configs/models") / f"{STEM}.yml"


def spy_config_path() -> Path:
    """The S2a config the score config's ``negatives`` names; the draws are stamped with its hash."""
    return Path("configs/models") / f"{SPY_STEM}.yml"


def draw_dir(root: Path) -> Path:
    return root / "private" / "scores" / CLASS / STEM


def unlabeled_file(root: Path, draw: int) -> Path:
    return root / "unlabeled" / CLASS / U_STEM / f"draw-{draw}.parquet"


def positives_file(root: Path) -> Path:
    return root / "positives" / CLASS / "positives.parquet"


def features_file(root: Path) -> Path:
    return root / "private" / "features" / CLASS / "substrates.parquet"


def library_file(root: Path) -> Path:
    return root / "private" / "library" / f"{CLASS}.parquet"


def draw_table(draw: int, root: Path, **changes: Any) -> pd.DataFrame:
    """One S2b table bound to the P, F and U draw files written under root (their real hashes).

    ``spy_config_sha256`` is the hash of the S2a config on disk; a test passes another as a change.
    """
    scores = changes.pop("scores", SCORES[draw])
    table = pd.DataFrame(
        {
            "score_set": "library",
            "key_a_stereo": [a for a, _ in KEYS],
            "key_b_stereo": [b for _, b in KEYS],
            "score": np.asarray(scores, dtype=np.float32),
            "model": "pair_hgb_spy",
            "feature_block": "morgan_near",
            "p_width": "all",
            "seed": BASE_SEED + draw,
            "config_sha256": config_sha256(load_pu_score_config(config_path())),
            "std_version": "std1",
            "licence": "open",
            "draw": np.int8(draw),
            "positives_sha256": sha256(positives_file(root)),
            "features_sha256": sha256(features_file(root)),
            "unlabeled_sha256": sha256(unlabeled_file(root, draw)),
            "spy_config_sha256": config_sha256(load_pu_config(spy_config_path())),
        }
    )
    for column, value in changes.items():
        table[column] = value
    return table


def write_inputs(root: Path, n_draws: int = N_DRAWS) -> None:
    """The U draw files (a few bytes each) and the S2b tables of draws 0..n_draws-1."""
    write_features(root)
    write_positives(root)
    write_library(root)
    for draw in range(n_draws):
        write_unlabeled(root, draw, U_DRAWS[draw])
    for draw in range(n_draws):
        write_draw(root, draw, draw_table(draw, root))


def keyed(rows: list[tuple[str, str]]) -> pd.DataFrame:
    """Four-key rows from stereo pairs, the flat keys taken from FLAT."""
    return pd.DataFrame(
        [(a, b, FLAT.get(a, a.lower()), FLAT.get(b, b.lower())) for a, b in rows],
        columns=PAIR_KEYS,
    )


def write_parquet(path: Path, table: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pandas(table, preserve_index=False), path)


def write_features(root: Path) -> None:
    """The stage F table: every stereo key with its flat key."""
    write_parquet(
        features_file(root),
        pd.DataFrame({"key_stereo": list(FLAT), "key_flat": list(FLAT.values())}),
    )


def write_library(root: Path, keys: list[tuple[str, str]] = KEYS) -> None:
    """The class's library: one row per distinct acid (role acid) and amine (role amine) of ``keys``."""
    acids = sorted({a for a, _ in keys})
    amines = sorted({b for _, b in keys})
    rows = [("acid", key) for key in acids] + [("amine", key) for key in amines]
    write_parquet(
        library_file(root),
        pd.DataFrame(
            {
                "role": [role for role, _ in rows],
                "key_stereo": [key for _, key in rows],
                "key_flat": [FLAT.get(key, key.lower()) for _, key in rows],
                "smiles": "CC",
                "std_version": "std1",
                "licence": "internal",
            }
        ),
    )


def touch(path: Path) -> None:
    """Rewrite a parquet file with the same rows and other bytes (a schema-metadata note)."""
    table = pq.read_table(path)
    pq.write_table(table.replace_schema_metadata({"touched": "yes"}), path)


def write_positives(root: Path) -> None:
    """One positive of the class width, and one of another family that must not be counted."""
    wanted = keyed([("A1", "B1")]).assign(family="all")
    unwanted = keyed([("A2", "B2")]).assign(family="other_family")
    write_parquet(
        positives_file(root), pd.concat([wanted, unwanted], ignore_index=True)
    )


def write_unlabeled(root: Path, draw: int, rows: list[tuple[str, str]]) -> None:
    write_parquet(unlabeled_file(root, draw), keyed(rows))


def write_draw(root: Path, draw: int, table: pd.DataFrame) -> None:
    path = draw_dir(root) / f"draw-{draw}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pandas(table, preserve_index=False), path)


def run(root: Path) -> Path:
    """Run the script (imported here, see the module docstring); return the table it writes."""
    module = importlib.import_module("score_mean_rank")
    module.main([CLASS, str(root), "--config", str(config_path())])
    return root / "private" / "scores" / CLASS / f"{STEM}.parquet"


def read_report(table_path: Path) -> dict[str, Any]:
    path = table_path.with_suffix(".report.json")
    return json.loads(path.read_text(encoding="utf-8"))


@pytest.fixture
def root(tmp_path: Path) -> Path:
    path = tmp_path / "derived"
    write_inputs(path)
    return path


# --- what it writes ----------------------------------------------------------------------------


def test_three_draws_give_the_hand_mean_ranks(root: Path) -> None:
    table = pd.read_parquet(run(root))
    assert list(table.columns) == COLUMNS
    assert table["score"].dtype == np.float32
    assert table["score"].to_list() == pytest.approx(HAND_MEAN_RANKS, rel=1e-6)
    assert table["key_a_stereo"].to_list() == [a for a, _ in KEYS]


def test_rows_carry_the_base_seed_the_class_width_and_the_config_hash(
    root: Path,
) -> None:
    table = pd.read_parquet(run(root))
    assert set(table["seed"]) == {BASE_SEED}
    assert set(table["p_width"]) == {"all"}
    assert set(table["config_sha256"]) == {
        config_sha256(load_pu_score_config(config_path()))
    }


def test_the_report_lists_the_hashes_counts_and_agreement(root: Path) -> None:
    report = read_report(run(root))
    assert report["n_draws"] == N_DRAWS
    assert report["positives_sha256"] == sha256(positives_file(root))
    assert report["features_sha256"] == sha256(features_file(root))
    assert report["unlabeled_sha256"] == [
        sha256(unlabeled_file(root, draw)) for draw in range(N_DRAWS)
    ]
    assert report["rows_out"] == 4
    agreement = report["agreement"]
    assert [pair["draws"] for pair in agreement["pairs"]] == [[0, 1], [0, 2], [1, 2]]
    assert [pair["spearman"] for pair in agreement["pairs"]] == pytest.approx(
        [1.0, -1.0, -1.0]
    )
    assert [pair["top_overlap"] for pair in agreement["pairs"]] == [4, 4, 4]
    assert agreement["top_size"] == [4, 4, 4]


def test_the_report_configs_hold_the_score_config_and_the_stage_u_config(
    root: Path,
) -> None:
    report = read_report(run(root))
    assert set(report["configs"]) >= {
        str(config_path()),
        str(Path("configs/models") / f"{U_STEM}.yml"),
    }


def test_the_number_of_draws_comes_from_the_stage_u_config(root: Path) -> None:
    (Path("configs/models") / f"{U_STEM}.yml").write_text(
        UNLABELED_YAML.replace(f"draws: {N_DRAWS}", "draws: 2"), encoding="utf-8"
    )
    # Draw 2 would now be an extra file, which raises; without it draws 0 and 1 suffice.
    (draw_dir(root) / "draw-2.parquet").unlink()
    report = read_report(run(root))
    assert report["n_draws"] == 2


def test_two_runs_give_identical_tables_and_reports_but_for_the_time(
    root: Path,
) -> None:
    first = run(root)
    first_table = pd.read_parquet(first)
    first_report = read_report(first)
    second = run(root)
    pd.testing.assert_frame_equal(first_table, pd.read_parquet(second))
    second_report = read_report(second)
    first_report.pop("written_at")
    second_report.pop("written_at")
    assert first_report == second_report


def test_no_label_or_benchmark_file_is_read(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def refuse(*args: Any, **kwargs: Any) -> None:
        raise AssertionError("S2c asked for a benchmark label file")

    monkeypatch.setattr("platepu.io.benchmark_labels", refuse)
    run(root)
    assert not (Path.cwd() / "configs" / "benchmarks").exists()


# --- what it refuses ---------------------------------------------------------------------------


def test_a_missing_draw_file_raises_naming_its_path(root: Path) -> None:
    (draw_dir(root) / "draw-1.parquet").unlink()
    with pytest.raises((ValueError, FileNotFoundError), match=r"draw-1\.parquet"):
        run(root)


def test_an_extra_draw_file_raises(root: Path) -> None:
    write_draw(root, 3, draw_table(0, root))
    with pytest.raises(ValueError, match=r"draw-3\.parquet"):
        run(root)


def test_a_changed_unlabeled_draw_file_raises(root: Path) -> None:
    unlabeled_file(root, 1).write_bytes(b"a rebuilt draw 1")
    with pytest.raises(ValueError, match="unlabeled_sha256") as error:
        run(root)
    assert "draw 1" in str(error.value)


def test_a_draw_fitted_under_another_config_raises(root: Path) -> None:
    write_draw(root, 2, draw_table(2, root, config_sha256="d" * 64))
    with pytest.raises(ValueError, match="config_sha256"):
        run(root)


def test_a_second_positives_hash_raises(root: Path) -> None:
    write_draw(root, 2, draw_table(2, root, positives_sha256="q" * 64))
    with pytest.raises(ValueError, match="positives_sha256"):
        run(root)


def test_a_constant_draw_raises(root: Path) -> None:
    write_draw(root, 1, draw_table(1, root, scores=[5, 5, 5, 5]))
    with pytest.raises(ValueError, match="constant"):
        run(root)


def test_a_nan_score_raises(root: Path) -> None:
    write_draw(root, 0, draw_table(0, root, scores=[1, 2, np.nan, 4]))
    with pytest.raises(ValueError, match="finite"):
        run(root)


# --- the report: config hash and the overlap with P and the U draws ---------------------------------


def test_the_report_carries_the_config_hash_of_the_table(root: Path) -> None:
    report = read_report(run(root))
    assert report["config_sha256"] == config_sha256(load_pu_score_config(config_path()))


def test_the_report_counts_library_pairs_in_p_and_in_each_u_draw(root: Path) -> None:
    # P holds A1B1 (family all): 1 stereo pair, and flat (a, b1) = A1B1 and A2B1: 2 flat pairs.
    # The other-family positive A2B2 would add a stereo and two flat pairs; it is not counted.
    report = read_report(run(root))
    assert report["overlap"] == {
        "library": {
            "in_p": {"stereo": 1, "flat": 2},
            "in_u": [
                {"draw": 0, "stereo": 1, "flat": 2},
                {"draw": 1, "stereo": 2, "flat": 4},
                {"draw": 2, "stereo": 0, "flat": 0},
            ],
        }
    }


# --- the number of draws goes through unlabeled_draws -----------------------------------------------


def test_a_stage_u_config_with_a_non_integer_draws_raises_naming_draws(
    root: Path,
) -> None:
    (Path("configs/models") / f"{U_STEM}.yml").write_text(
        UNLABELED_YAML.replace(f"draws: {N_DRAWS}", "draws: many"), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="draws"):
        run(root)


def test_a_missing_stage_u_config_raises_naming_its_path(root: Path) -> None:
    (Path("configs/models") / f"{U_STEM}.yml").unlink()
    with pytest.raises(ValueError, match=rf"{U_STEM}\.yml"):
        run(root)


# --- P and F are checked against the files on disk now (Codex review item 1) ----------------------------


def test_a_positives_file_rebuilt_after_s2b_raises_naming_positives_sha256(
    root: Path,
) -> None:
    touch(positives_file(root))
    with pytest.raises(ValueError, match="positives_sha256"):
        run(root)
    assert not (root / "private" / "scores" / CLASS / f"{STEM}.parquet").exists()


def test_a_features_file_rebuilt_after_s2b_raises_naming_features_sha256(
    root: Path,
) -> None:
    touch(features_file(root))
    with pytest.raises(ValueError, match="features_sha256"):
        run(root)
    assert not (root / "private" / "scores" / CLASS / f"{STEM}.parquet").exists()


def test_the_overlap_is_not_computed_when_p_changed(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The overlap counts pairs in P; counting them in a P the draws were not made from is wrong."""
    touch(positives_file(root))
    module = importlib.import_module("score_mean_rank")

    def refuse(*args: Any, **kwargs: Any) -> None:
        raise AssertionError("overlap was computed before the P hash was checked")

    monkeypatch.setattr(module, "overlap", refuse)
    with pytest.raises(ValueError, match="positives_sha256"):
        run(root)


# --- the S2a config the draws were made under (Codex review item 2) -------------------------------


def test_a_spy_arm_run_with_one_s2a_config_hash_passes(root: Path) -> None:
    spy_path = spy_config_path()
    table = run(root)
    assert len(pd.read_parquet(table)) == 4
    expected = config_sha256(load_pu_config(spy_path))
    assert read_report(table)["spy_config_sha256"] == expected


def test_p_replaced_while_the_leakage_counts_read_it_raises_and_writes_nothing(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The overlap re-reads P after the checks; a P replaced then must stop the run (Codex)."""
    module = importlib.import_module("score_mean_rank")
    real = module.leakage

    def leakage_then_replace(*args: Any, **kwargs: Any) -> Any:
        counts = real(*args, **kwargs)
        path = root / "positives" / CLASS / "positives.parquet"
        frame = pd.read_parquet(path)
        frame.iloc[::-1].reset_index(drop=True).to_parquet(path)
        return counts

    monkeypatch.setattr(module, "leakage", leakage_then_replace)
    with pytest.raises(ValueError, match="positives_sha256"):
        run(root)
    assert not (root / "private" / "scores" / CLASS / f"{STEM}.parquet").exists()


def test_two_draws_stamped_with_different_spy_config_hashes_raise_naming_it(
    root: Path,
) -> None:
    write_draw(root, 1, draw_table(1, root, spy_config_sha256="e" * 64))
    with pytest.raises(ValueError, match="spy_config_sha256"):
        run(root)


def test_an_s2a_yaml_changed_after_s2b_raises_naming_spy_config_sha256(
    root: Path,
) -> None:
    spy_path = spy_config_path()
    spy_path.write_text(SPY_YAML.replace("spy_fraction: 0.25", "spy_fraction: 0.30"))
    with pytest.raises(ValueError, match="spy_config_sha256"):
        run(root)
    assert not (root / "private" / "scores" / CLASS / f"{STEM}.parquet").exists()


def test_a_spy_arm_run_whose_draws_carry_no_s2a_hash_raises(root: Path) -> None:
    for draw in range(N_DRAWS):
        write_draw(root, draw, draw_table(draw, root, spy_config_sha256=None))
    with pytest.raises(ValueError, match="spy_config_sha256"):
        run(root)


# --- the library is the one on disk now (Codex review item 4) -------------------------------------


def test_a_library_that_gained_a_compound_after_s2b_raises_naming_library(
    root: Path,
) -> None:
    """A third acid makes two pairs the draws never scored."""
    write_library(root, [*KEYS, ("A3", "B1"), ("A3", "B2")])
    with pytest.raises(ValueError, match="library"):
        run(root)
    assert not (root / "private" / "scores" / CLASS / f"{STEM}.parquet").exists()


def test_a_library_that_lost_a_compound_after_s2b_raises_naming_library(
    root: Path,
) -> None:
    """Without acid A2, the draws score two pairs the library no longer has."""
    write_library(root, [("A1", "B1"), ("A1", "B2")])
    with pytest.raises(ValueError, match="library"):
        run(root)


def test_a_library_row_whose_role_is_not_the_classs_raises(root: Path) -> None:
    """The cross product is built from the class's roles; a stray role is library_pairs' error."""
    library = pd.read_parquet(library_file(root))
    stray = library.iloc[[0]].assign(role="alcohol", key_stereo="AL0", key_flat="al0")
    write_parquet(library_file(root), pd.concat([library, stray], ignore_index=True))
    with pytest.raises(ValueError, match="alcohol"):
        run(root)


def test_the_report_binds_the_table_it_wrote_by_table_sha256(root: Path) -> None:
    """Stage E refuses a table whose bytes are not the ones the report was written for."""
    table = run(root)
    assert read_report(table)["table_sha256"] == sha256(table)


# --- only today's scored set (ADR 054's second stale-input hole, closed 2026-12-05) -------------


def test_a_draw_that_also_scored_a_second_set_raises_naming_the_sets(
    root: Path,
) -> None:
    """A draw of an older generation scored `validation` beside `library` (until 2026-12-05).

    The library check that follows reads only the `library` rows, so it passed on such a draw while
    the mean rank averaged a benchmark score into the plate's. An independent review found this on
    2026-12-05; before it, the mitigation was to rename the orphaned draw folders by hand.
    """
    for draw in range(N_DRAWS):
        table = draw_table(draw, root)
        write_draw(
            root,
            draw,
            pd.concat([table, table.assign(score_set="validation")], ignore_index=True),
        )
    with pytest.raises(ValueError, match="library"):
        run(root)
    assert not (root / "private" / "scores" / CLASS / f"{STEM}.parquet").exists()


def test_a_draw_that_scored_another_set_instead_raises(root: Path) -> None:
    for draw in range(N_DRAWS):
        write_draw(root, draw, draw_table(draw, root).assign(score_set="validation"))
    with pytest.raises(ValueError, match="validation"):
        run(root)


def test_the_scored_set_names_are_the_ones_read_scored_sets_builds(root: Path) -> None:
    """The constant and the reader must not drift apart; this is what makes the guard above true."""
    assert set(read_scored_sets(root, CLASS).sets) == set(SCORED_SET_NAMES)

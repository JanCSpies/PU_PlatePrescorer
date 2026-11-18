"""Tests for scripts/counts/reproduce_scores.py: refit from frozen inputs, compare by digest.

The real stage scripts run on made-up rows with real SMILES, under tiny learner settings, in a tmp
repository holding the real class and feature configs. The frozen root is built by those same stages.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from counts import reproduce_scores

REPO = Path(__file__).parents[1]
SCRIPT = REPO / "scripts" / "counts" / "reproduce_scores.py"
ACIDS = ["CC(=O)O", "CCC(=O)O", "CCCC(=O)O", "OC(=O)c1ccccc1", "OC(=O)C1CC1", "OC(=O)c1ccco1"]  # fmt: skip
AMINES = ["NCc1ccccc1", "CCN", "CCCN", "NC1CC1", "Nc1ccccc1", "C1COCCN1"]
STD = "std1"
SCORES = "private/scores/amide_coupling/HATU_DIPEA_DMF"
FEATURES = "private/features/amide_coupling/substrates.parquet"
SPY_YAML = """\
model: pair_hgb
feature_block: {block}
p_width: all
unlabeled: unlabeled_literature_k10
spy_fraction: 0.5
spy_recall: 0.5
spy_scoring: out_of_fold
n_folds: 2
learner: HistGradientBoostingClassifier
learner_params: {{max_iter: 5, early_stopping: false, min_samples_leaf: 1}}
seed: 7
"""
SCORE_YAML = """\
model: pair_hgb_{arm}
feature_block: {block}
p_width: all
unlabeled: unlabeled_literature_k10
negatives: {negatives}
learner: HistGradientBoostingClassifier
learner_params: {{max_iter: 5, early_stopping: false, min_samples_leaf: 1}}
seed: 7
"""


def _pairs(indices: list[tuple[int, int]], **columns: object) -> pd.DataFrame:
    """Pair rows with made-up keys and the real SMILES behind them."""
    return pd.DataFrame(
        {
            "key_a_stereo": [f"ACID{a}" for a, _ in indices],
            "key_b_stereo": [f"AMINE{b}" for _, b in indices],
            "key_a_flat": [f"acid{a}" for a, _ in indices],
            "key_b_flat": [f"amine{b}" for _, b in indices],
            "substrate_a": [ACIDS[a] for a, _ in indices],
            "substrate_b": [AMINES[b] for _, b in indices],
            "std_version": STD,
            **columns,
        }
    )


def _write(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(path, index=False)


def _write_inputs(root: Path) -> None:
    """Every input table a stage reads, under its real path."""
    known = [(i, i) for i in range(6)] + [(i, (i + 1) % 6) for i in range(6)]
    others = [(a, b) for a in range(6) for b in range(6) if (a, b) not in set(known)]
    _write(
        _pairs(known, family="all", licence="open"),
        root / "positives" / "amide_coupling" / "positives.parquet",
    )
    _write(
        _pairs(others, n_draws=1, licence="open"),
        root / "unlabeled" / "amide_coupling" / "unlabeled_literature_k10.parquet",
    )
    _write(
        _pairs([(0, 2), (1, 3), (2, 4), (3, 5)], licence="internal"),
        root / "private" / "unlabeled" / "amide_coupling" / "HATU_DIPEA_DMF.parquet",
    )
    _write(
        pd.DataFrame(
            {
                "key_stereo": ["ACID0", "AMINE2"],
                "key_flat": ["acid0", "amine2"],
                "smiles": [ACIDS[0], AMINES[2]],
                "role": ["acid", "amine"],
                "licence": "internal",
                "std_version": STD,
            }
        ),
        root / "private" / "library" / "amide_coupling.parquet",
    )


def _write_configs(repo: Path) -> None:
    models = repo / "configs" / "models"
    models.mkdir(parents=True)
    (repo / "configs" / "classes").mkdir()
    shutil.copy(REPO / "configs" / "features.yml", repo / "configs")
    shutil.copy(
        REPO / "configs" / "classes" / "amide_coupling.yml",
        repo / "configs" / "classes",
    )
    for block in ("morgan", "morgan_centre", "morgan_near"):
        (models / f"pu_spy_{block}.yml").write_text(SPY_YAML.format(block=block))
        (models / f"pu_score_spy_{block}.yml").write_text(
            SCORE_YAML.format(arm="spy", block=block, negatives=f"pu_spy_{block}")
        )
        (models / f"pu_score_naive_{block}.yml").write_text(
            SCORE_YAML.format(arm="naive", block=block, negatives="")
        )


@pytest.fixture(scope="module")
def world(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A tmp repository, a validation file with a label beside an unreadable test file, a frozen root."""
    base = tmp_path_factory.mktemp("world")
    _write_configs(base / "repo")
    benchmark = base / "chemlex_family"
    _write(
        _pairs(
            [(4, 0), (5, 1), (0, 3), (1, 4)],
            label=[1, 0, 1, 0],
            conversion=[90.0, 1.0, 80.0, 2.0],
            success=[True, False, True, False],
            licence="noncommercial",
        ),
        benchmark / "validation.parquet",
    )
    (benchmark / "test.parquet").write_bytes(b"not parquet: opening this fails")
    frozen = base / "frozen"
    _write_inputs(frozen)
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(base / "repo")
        reproduce_scores.refit(frozen, benchmark / "validation.parquet")
    (frozen / "private" / "benchmarks").mkdir()
    (frozen / "private" / "benchmarks" / "test.parquet").write_bytes(b"not parquet")
    return base


@pytest.fixture(autouse=True)
def in_repo(world: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The stages read configs/ from the working directory; tests may run on a dirty tree."""
    monkeypatch.chdir(world / "repo")
    monkeypatch.setattr(reproduce_scores, "git_commit", lambda: "abc123")


def _run(frozen: Path, dev: Path, world: Path) -> dict[str, dict[str, object]]:
    reproduce_scores.main(
        [str(frozen), str(dev), str(world / "chemlex_family" / "validation.parquet")]
    )
    document = json.loads((dev / "reproduce_scores.json").read_text(encoding="utf-8"))
    return {row["path"]: row for row in document["tables"]}


def test_refit_of_unchanged_inputs_finds_all_ten_tables_the_same(
    world: Path, tmp_path: Path
) -> None:
    tables = _run(world / "frozen", tmp_path / "dev", world)
    assert len(tables) == 10
    assert {FEATURES, f"{SCORES}/pu_score_spy_morgan.parquet"} < set(tables)
    assert "pu/amide_coupling/pu_spy_morgan_near.negatives.parquet" in tables
    assert all(row["same"] for row in tables.values())


def test_a_changed_score_is_a_finding_in_aggregates_only(
    world: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Exit is clean; counts per score_set, the largest difference, the column; never a key."""
    frozen = tmp_path / "frozen"
    shutil.copytree(world / "frozen", frozen)
    path = frozen / SCORES / "pu_score_spy_morgan.parquet"
    scores = pd.read_parquet(path)
    changed = scores.index[scores["score_set"] == "validation"][:2]
    scores.loc[changed, "score"] += 0.25
    scores.to_parquet(path, index=False)
    capsys.readouterr()

    row = _run(frozen, tmp_path / "dev", world)[f"{SCORES}/pu_score_spy_morgan.parquet"]

    assert row["same"] is False
    assert row["columns_differ"] == ["score"]
    assert row["rows_frozen"] == row["rows_rebuilt"] == 8
    assert row["rows_only_frozen"] == row["rows_only_rebuilt"] == 0
    assert row["score"]["inventory"]["rows_differ"] == 0
    assert row["score"]["validation"]["rows_differ"] == 2
    assert row["score"]["validation"]["max_abs_difference"] == pytest.approx(0.25)
    written = (tmp_path / "dev" / "reproduce_scores.json").read_text(encoding="utf-8")
    printed = capsys.readouterr().out
    assert "DIFFERS" in printed
    for text in (printed, written):
        assert "ACID" not in text
        assert "AMINE" not in text
        assert "c1ccc" not in text


def test_rows_on_one_side_are_counted_and_other_columns_stay_comparable(
    world: Path, tmp_path: Path
) -> None:
    frozen = tmp_path / "frozen"
    shutil.copytree(world / "frozen", frozen)
    path = frozen / FEATURES
    pq.write_table(pq.read_table(path).slice(1), path)
    row = _run(frozen, tmp_path / "dev", world)[FEATURES]
    assert row["same"] is False
    assert (row["rows_only_frozen"], row["rows_only_rebuilt"]) == (0, 1)
    assert row["columns_differ"] == []
    assert row["score"] is None


def test_a_nan_score_counts_as_different_and_never_as_a_number(
    world: Path, tmp_path: Path
) -> None:
    frozen = tmp_path / "frozen"
    shutil.copytree(world / "frozen", frozen)
    path = frozen / SCORES / "pu_score_naive_morgan.parquet"
    scores = pd.read_parquet(path)
    scores["score"] = float("nan")
    scores.to_parquet(path, index=False)
    row = _run(frozen, tmp_path / "dev", world)[
        f"{SCORES}/pu_score_naive_morgan.parquet"
    ]
    assert row["score"]["validation"] == {"rows_differ": 4, "max_abs_difference": None}


def _scores(column: str, values: list[float]) -> pa.Table:
    return pa.table({"k": [str(i) for i in range(len(values))], column: values})


def test_a_spy_score_is_sized_over_the_whole_table() -> None:
    """S2a has no score_set and names its column spy_score."""
    before, after = _scores("spy_score", [0.1, 0.2]), _scores("spy_score", [0.1, 0.7])
    assert reproduce_scores._difference(before, after, ["k"])["score"] == {
        "all": {"rows_differ": 1, "max_abs_difference": pytest.approx(0.5)}
    }


def test_nan_on_both_sides_is_no_difference_and_a_real_one_still_counts() -> None:
    nan = float("nan")
    before, after = _scores("score", [nan, 0.2]), _scores("score", [nan, 0.3])
    assert reproduce_scores._difference(before, after, ["k"])["score"]["all"] == {
        "rows_differ": 1,
        "max_abs_difference": pytest.approx(0.1),
    }


def test_a_score_column_lost_or_turned_to_text_is_a_finding_and_no_crash() -> None:
    before = _scores("score", [0.1])
    for after in (pa.table({"k": ["0"]}), pa.table({"k": ["0"], "score": ["0.1"]})):
        difference = reproduce_scores._difference(before, after, ["k"])
        assert difference["columns_differ"] == ["score"]
        assert difference["score"] is None


def test_a_repeated_key_in_the_rebuilt_table_is_a_finding_without_its_value(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    frozen, dev = tmp_path / "frozen", tmp_path / "dev"
    table = pa.table({"key_stereo": ["ACID0"]})
    for root, rows in ((frozen, table), (dev, pa.concat_tables([table, table]))):
        (root / FEATURES).parent.mkdir(parents=True)
        pq.write_table(rows, root / FEATURES)
    row = reproduce_scores._compare(frozen, dev, FEATURES, "frozen-digest")
    assert row["same"] is False
    assert row["key_refused"] is True
    assert row["digest_rebuilt"] is None
    assert "ACID" not in json.dumps(row) + capsys.readouterr().out


def _opened(source: object) -> Path:
    """The file behind a reader's argument; pandas hands pyarrow an open handle."""
    return Path(source.name if hasattr(source, "read") else source)  # type: ignore[attr-defined,arg-type]


def test_no_stage_is_handed_a_label(
    world: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every read of a file named validation.parquet, by any reader, is recorded with its columns."""
    reads: list[tuple[Path, list[str]]] = []
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def spy_pandas(path: Path, *args: object, **kwargs: object) -> pd.DataFrame:
        frame = real_pandas(path, *args, **kwargs)
        if _opened(path).name == "validation.parquet":
            reads.append((_opened(path), list(frame.columns)))
        return frame

    def spy_arrow(path: Path, *args: object, **kwargs: object) -> pa.Table:
        table = real_arrow(path, *args, **kwargs)
        if _opened(path).name == "validation.parquet":
            reads.append((_opened(path), table.column_names))
        return table

    monkeypatch.setattr(pd, "read_parquet", spy_pandas)
    monkeypatch.setattr(pq, "read_table", spy_arrow)
    _run(world / "frozen", tmp_path / "dev", world)
    assert len(reads) >= 7  # the copy, stage F, six S2b configs
    original = world / "chemlex_family" / "validation.parquet"
    assert {path for path, _ in reads} == {
        original,
        tmp_path / "dev" / "private" / "validation" / "validation.parquet",
    }
    for path, columns in reads:
        if path != original:
            assert set(columns) <= set(reproduce_scores.VALIDATION_COLUMNS)
    copy = tmp_path / "dev" / "private" / "validation" / "validation.parquet"
    assert set(pq.read_schema(copy).names) == set(reproduce_scores.VALIDATION_COLUMNS)


def test_copies_only_the_tables_the_stages_read(world: Path, tmp_path: Path) -> None:
    """The unreadable test files in both trees are neither copied nor opened."""
    reproduce_scores.copy_inputs(
        world / "frozen", tmp_path, world / "chemlex_family" / "validation.parquet"
    )
    copied = {
        path.relative_to(tmp_path).as_posix() for path in tmp_path.rglob("*.parquet")
    }
    assert copied == {
        "positives/amide_coupling/positives.parquet",
        "private/library/amide_coupling.parquet",
        "unlabeled/amide_coupling/unlabeled_literature_k10.parquet",
        "private/unlabeled/amide_coupling/HATU_DIPEA_DMF.parquet",
        "private/validation/validation.parquet",
    }


def test_a_noncommercial_row_in_an_input_is_copied_with_its_licence(
    world: Path, tmp_path: Path
) -> None:
    """ADR 040: no private tier, so a non-open row is copied like any other and keeps its label."""
    frozen = tmp_path / "frozen"
    _write_inputs(frozen)
    path = frozen / "positives/amide_coupling/positives.parquet"
    rows = pd.read_parquet(path)
    rows.loc[0, "licence"] = "noncommercial"
    rows.to_parquet(path, index=False)
    dev = tmp_path / "dev"
    reproduce_scores.copy_inputs(
        frozen, dev, world / "chemlex_family" / "validation.parquet"
    )
    copied = pd.read_parquet(dev / "positives/amide_coupling/positives.parquet")
    assert copied.loc[0, "licence"] == "noncommercial"


def test_a_read_only_frozen_input_gives_a_writable_copy(
    world: Path, tmp_path: Path
) -> None:
    frozen = tmp_path / "frozen"
    _write_inputs(frozen)
    for path in frozen.rglob("*.parquet"):
        path.chmod(0o444)
    dev = tmp_path / "dev"
    dev.mkdir()
    reproduce_scores.copy_inputs(
        frozen, dev, world / "chemlex_family" / "validation.parquet"
    )
    assert (dev / "positives/amide_coupling/positives.parquet").stat().st_mode & 0o200


@pytest.mark.parametrize("commit", ["abc123-dirty", None])
def test_refuses_a_tree_that_is_not_clean_before_any_refit(
    world: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, commit: str | None
) -> None:
    monkeypatch.setattr(reproduce_scores, "git_commit", lambda: commit)
    with pytest.raises(SystemExit, match="clean git commit"):
        _run(world / "frozen", tmp_path / "dev", world)
    assert not (tmp_path / "dev").exists()


def test_refuses_a_dev_root_that_is_not_empty(world: Path, tmp_path: Path) -> None:
    (tmp_path / "old.txt").write_text("x")
    with pytest.raises(SystemExit, match="not empty"):
        _run(world / "frozen", tmp_path, world)
    assert [path.name for path in tmp_path.iterdir()] == ["old.txt"]


def test_refuses_a_dev_root_inside_the_frozen_root(tmp_path: Path, world: Path) -> None:
    frozen = tmp_path / "frozen"
    (frozen / "dev").mkdir(parents=True)
    with pytest.raises(SystemExit, match="inside the frozen root"):
        _run(frozen, frozen / "dev", world)


def test_refuses_a_validation_file_under_another_name(
    world: Path, tmp_path: Path
) -> None:
    with pytest.raises(SystemExit, match="not a validation.parquet"):
        reproduce_scores.main(
            [
                str(world / "frozen"),
                str(tmp_path / "dev"),
                str(world / "chemlex_family" / "test.parquet"),
            ]
        )
    assert not (tmp_path / "dev").exists()


def test_a_missing_frozen_table_stops_before_any_refit(
    world: Path, tmp_path: Path
) -> None:
    frozen = tmp_path / "frozen"
    shutil.copytree(world / "frozen", frozen)
    (frozen / FEATURES).unlink()
    with pytest.raises(FileNotFoundError):
        _run(frozen, tmp_path / "dev", world)
    assert not (tmp_path / "dev").exists()


def test_a_stage_that_fails_stops_the_check_and_writes_no_result(
    world: Path, tmp_path: Path
) -> None:
    frozen = tmp_path / "frozen"
    shutil.copytree(world / "frozen", frozen)
    (frozen / "private" / "library" / "amide_coupling.parquet").write_bytes(b"broken")
    with pytest.raises(pa.ArrowInvalid):
        _run(frozen, tmp_path / "dev", world)
    assert not (tmp_path / "dev" / "reproduce_scores.json").exists()


def test_runs_as_a_script_from_the_command_line(world: Path, tmp_path: Path) -> None:
    """Run by path, without scripts/ on sys.path, where the stages live; only the commit is faked."""
    launcher = (
        "import runpy, sys, platepu.io; platepu.io.git_commit = lambda: 'abc123'; "
        "sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')"
    )
    result = subprocess.run(
        [
            sys.executable,
            "-c",
            launcher,
            str(SCRIPT),
            str(world / "frozen"),
            str(tmp_path / "dev"),
            str(world / "chemlex_family" / "validation.parquet"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert "10 of 10 tables the same" in result.stdout

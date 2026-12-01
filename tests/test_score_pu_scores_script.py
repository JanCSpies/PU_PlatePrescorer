"""Tests for scripts/score_pu_scores.py, the stage S2b entry point, on tiny hand-written rows in a tmp root.

Written in October 2026; rewritten 2026-12-01, BEFORE the code, to the per-draw interface of
docs/design/modeling.md "Stage S at full scale" items 3, 4, 5, 8 and 9 (ADR 051):

    score_pu_scores.py NAME ROOT --config PATH --draw I --validation BENCH

The fitting and the report are tested in tests/test_score_pu_scores.py; here only the script's own work
is pinned: which files it reads, which columns, where it writes, what licence the rows carry, what the
report says and what it refuses. What no longer holds and is gone: the family argument, the
``validation.parquet`` file-name guard, the inventory ``private/unlabeled/<class>/<family>.parquet``.

Every row is made up (open, hand-written; no Chemlex, Pistachio or inventory row). The substrates are
those of tests/test_score_pu_script.py: "P-like" ones share one fingerprint, "odd" ones another.
Training: 8 positives of width ``all`` (plus 4 of another family the script must not read); spy arm, an
S2a table of 10 rows of which 4 are reliable negatives; naive arm and size control, the 8 unlabeled pairs
of draw 0 (7 in draw 1, so a draw read in place of another shows). Scored: 4 distinct validation pairs,
each in two conditions plus one unscored row (so 9 label rows), and a library of 4 acids x 4 amines =
16 pairs, one of which, (PA1, PN0), is in P and must be scored all the same.

The configs are real YAML. The S2b config is passed by ``--config``. Everything the script reads by
repository path is copied from the real repository into ``tmp_path/repo``, where every test runs (the
``in_repo`` fixture): ``configs/benchmarks/*.yml`` (``io.benchmark_labels``), ``configs/classes/
amide_coupling.yml`` (the library roles) and the S2a config the spy arm points at,
``configs/models/<stem>.yml``. That is the contract: no configs-directory argument is invented.

The script is imported inside ``run`` and not at the top, so that until it exists every test fails by
itself instead of one collection error hiding them all. The hashes in the fixtures are computed with
``platepu.io.sha256`` and not with the new ``score.bound`` module, so the tests do not depend on the
code they check.
"""

import importlib
import itertools
import json
import re
import shutil
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from platepu.io import sha256, strictest_licence
from platepu.score.pu_config import (
    config_sha256,
    load_pu_config,
    load_pu_score_config,
)

REPOSITORY = Path(__file__).parents[1]
CLASS = "amide_coupling"
BENCH = "aichemeco"
OTHER_FAMILY = "other_family"
STD = "std1"
N_BITS = 8
SPY_STEM = "pu_test_spy"
P_LIKE_ACID = [1, 1, 0, 0, 0, 0, 0, 0]
P_LIKE_AMINE = [0, 0, 1, 1, 0, 0, 0, 0]
ODD_ACID = [0, 0, 0, 0, 1, 1, 0, 0]
ODD_AMINE = [0, 0, 0, 0, 0, 0, 1, 1]
COLUMNS = [
    "score_set", "key_a_stereo", "key_b_stereo", "score", "model", "feature_block", "p_width",
    "seed", "config_sha256", "std_version", "licence",
]  # fmt: skip
HASH_COLUMNS = ["positives_sha256", "features_sha256", "unlabeled_sha256"]
OUT_COLUMNS = [*COLUMNS, "draw", *HASH_COLUMNS, "spy_config_sha256"]
# The structure columns of the shared validation read (score/sets.py); `condition` is structure,
# read so stage E can check rows per condition label-free. No label is among them.
LABEL_READ = {
    "key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat", "std_version", "licence",
    "condition", "scored",
}  # fmt: skip
U_ROWS = {0: 8, 1: 7}
LIBRARY_ACIDS = ["PA1", "PA2", "OA0", "OA1"]
LIBRARY_AMINES = ["PN0", "PN2", "ON0", "ON1"]
SCORED_PAIRS = [("PA2", "ON0"), ("PA3", "ON1"), ("OA0", "PN2"), ("OA1", "PN3")]

SPY_YAML = """\
model: pair_hgb
feature_block: {block}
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
  min_samples_leaf: 1
seed: 7
"""
SCORE_YAML = """\
model: {model}
feature_block: {block}
p_width: all
unlabeled: u_stem
negatives: {negatives}
learner: HistGradientBoostingClassifier
learner_params:
  max_iter: 20
  early_stopping: false
  min_samples_leaf: 1
seed: 7
"""


@pytest.fixture(autouse=True)
def in_repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Work in tmp_path/repo, which holds a copy of the benchmark and class configs of the real
    repository and an empty configs/models/ for the S2a config the spy arm reads."""
    repo = tmp_path / "repo"
    (repo / "configs" / "models").mkdir(parents=True)
    shutil.copytree(
        REPOSITORY / "configs" / "benchmarks", repo / "configs" / "benchmarks"
    )
    (repo / "configs" / "classes").mkdir()
    shutil.copy(
        REPOSITORY / "configs" / "classes" / f"{CLASS}.yml",
        repo / "configs" / "classes" / f"{CLASS}.yml",
    )
    monkeypatch.chdir(repo)


def pair_table(pairs: list[tuple[str, str]]) -> pd.DataFrame:
    """The four pair keys; the flat key is the stereo key in lower case."""
    return pd.DataFrame(
        {
            "key_a_stereo": [a for a, _ in pairs],
            "key_b_stereo": [b for _, b in pairs],
            "key_a_flat": [a.lower() for a, _ in pairs],
            "key_b_flat": [b.lower() for _, b in pairs],
        }
    )


def substrate_table(std_version: str) -> pa.Table:
    """Eight P-like and four odd substrates, fingerprints as fixed_size_list<uint8>[8] as stage F.

    Heavy atoms: P-like acids 20, P-like amines 10, odd acids 10, odd amines 5. There is no column
    called ``size``: the size control must read ``n_heavy_atoms``.
    """
    rows = (
        [("acid", f"PA{i}", P_LIKE_ACID, 20) for i in range(4)]
        + [("amine", f"PN{i}", P_LIKE_AMINE, 10) for i in range(4)]
        + [("acid", f"OA{i}", ODD_ACID, 10) for i in range(2)]
        + [("amine", f"ON{i}", ODD_AMINE, 5) for i in range(2)]
    )
    bits = np.array([row[2] for row in rows], dtype=np.uint8)
    frame = pd.DataFrame(
        {
            "key_stereo": [row[1] for row in rows],
            "role": [row[0] for row in rows],
            "n_heavy_atoms": np.array([row[3] for row in rows], dtype="int16"),
            "std_version": std_version,
        }
    )
    centre = pa.FixedSizeListArray.from_arrays(pa.array(bits.ravel()), N_BITS)
    plain = pa.FixedSizeListArray.from_arrays(pa.array(bits.ravel() * 2), N_BITS)
    near = pa.FixedSizeListArray.from_arrays(pa.array(bits.ravel() * 3), N_BITS)
    return (
        pa.Table.from_pandas(frame, preserve_index=False)
        .append_column("morgan_centre", centre)
        .append_column("morgan", plain)
        .append_column("morgan_near", near)
    )


def with_licence(frame: pd.DataFrame, licence: str) -> pd.DataFrame:
    """All rows open except the first, which carries ``licence``."""
    frame = frame.assign(licence="open")
    frame.loc[0, "licence"] = licence
    return frame


def positives_path(root: Path) -> Path:
    return root / "positives" / CLASS / "positives.parquet"


def features_path(root: Path) -> Path:
    return root / "private" / "features" / CLASS / "substrates.parquet"


def unlabeled_path(root: Path, draw: int) -> Path:
    return root / "unlabeled" / CLASS / "u_stem" / f"draw-{draw}.parquet"


def negatives_path(root: Path, draw: int, stem: str = SPY_STEM) -> Path:
    return root / "pu" / CLASS / stem / f"draw-{draw}.negatives.parquet"


def library_path(root: Path) -> Path:
    return root / "private" / "library" / f"{CLASS}.parquet"


def labels_path(root: Path, benchmark: str = BENCH) -> Path:
    return root / "private" / "benchmarks" / benchmark / "labels.parquet"


def scores_dir(root: Path, config: Path) -> Path:
    return root / "private" / "scores" / CLASS / config.stem


def write_spy_config(block: str = "morgan_centre") -> Path:
    """The S2a config the spy arm points at, at the repository path the script reads."""
    path = Path("configs/models") / f"{SPY_STEM}.yml"
    path.write_text(SPY_YAML.format(block=block), encoding="utf-8")
    return path


def write_score_config(
    directory: Path, arm: str, block: str | None = None, name: str | None = None
) -> Path:
    """A real stage S2b YAML in ``directory``; its stem names the output folder."""
    negatives = SPY_STEM if arm == "spy" else "null"
    block = block or ("size" if arm == "size" else "morgan_centre")
    path = directory / (name or f"pu_score_test_{arm}.yml")
    path.write_text(
        SCORE_YAML.format(model=f"pair_hgb_{arm}", block=block, negatives=negatives),
        encoding="utf-8",
    )
    return path


def write_negatives(
    root: Path, draw: int, *, licence: str, std: str, block: str, cut_seed: int | None
) -> None:
    """The S2a table of draw ``draw``, bound to the files now on disk: draw, three hashes, base hash."""
    spy_config = load_pu_config(write_spy_config(block))
    if cut_seed is not None:
        spy_config = replace(spy_config, seed=cut_seed)
    p_like = list(
        itertools.product([f"PA{i}" for i in range(4)], [f"PN{i}" for i in range(4)])
    )
    odd = list(itertools.product(["OA0", "OA1"], ["ON0", "ON1"]))
    reliable = pair_table(odd).assign(in_p=False, reliable_negative=True, weight=2.0)
    unreliable = pair_table(p_like[12:16]).assign(
        in_p=False, reliable_negative=False, weight=1.0
    )
    spies = pair_table(p_like[:2]).assign(
        in_p=True, reliable_negative=False, weight=1.0
    )
    negatives = pd.concat([reliable, unreliable, spies], ignore_index=True)
    negatives = with_licence(negatives, licence).assign(
        fold=0, spy_score=0.5, threshold=0.4, model="pair_hgb", feature_block=block,
        seed=7 + draw, config_sha256=config_sha256(spy_config), std_version=std,
        draw=np.int8(draw), positives_sha256=sha256(positives_path(root)),
        features_sha256=sha256(features_path(root)),
        unlabeled_sha256=sha256(unlabeled_path(root, draw)),
    )  # fmt: skip
    path = negatives_path(root, draw)
    path.parent.mkdir(parents=True, exist_ok=True)
    negatives.to_parquet(path)


def write_labels(
    root: Path,
    *,
    licence: str,
    std: str,
    extra_pair: tuple[str, str] | None,
    extra: dict[str, list[object]] | None,
    scored_dtype: str,
    benchmark: str = BENCH,
) -> Path:
    """The label table of the validation set: each scored pair under two conditions, one unscored row.

    It carries ``label`` and ``conversion_mean``, which the script must never read, and the two
    SMILES columns it has no use for.
    """
    pairs = SCORED_PAIRS + ([extra_pair] if extra_pair else [])
    rows = [*pairs, *pairs, ("NO_A", "NO_B")]
    scored = [True] * (2 * len(pairs)) + [False]
    frame = with_licence(pair_table(rows), licence).assign(
        std_version=std, substrate_a="CC(=O)O", substrate_b="NCc1ccccc1",
        condition=["c1"] * len(pairs) + ["c2"] * len(pairs) + ["c1"],
        label=[True, False] * (len(rows) // 2) + [True],
    )  # fmt: skip
    frame["conversion_mean"] = [5.0 + i for i in range(len(rows))]
    for column, values in (extra or {}).items():
        frame[column] = values
    if scored_dtype == "bool":
        frame["scored"] = scored
    elif scored_dtype == "nullable":
        frame["scored"] = pd.array(scored[:-1] + [None], dtype="boolean")
    else:
        frame["scored"] = np.array(scored, dtype=np.int8)
    path = labels_path(root, benchmark)
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(path)
    return path


def write_inputs(
    root: Path,
    arm: str = "spy",
    *,
    draws: tuple[int, ...] = (0,),
    positives_licence: str = "open",
    negatives_licence: str = "open",
    unlabeled_licence: str = "open",
    validation_licence: str = "open",
    std: dict[str, str] | None = None,
    spy_block: str = "morgan_centre",
    table_cut_seed: int | None = None,
    extra_pair: tuple[str, str] | None = None,
    library_extra: tuple[str, str] | None = None,
    labels_extra: dict[str, list[object]] | None = None,
    scored_dtype: str = "bool",
) -> None:
    """Write every input of one arm at the designed paths.

    ``std`` overrides the std_version of one table by name. ``extra_pair`` is one more scored
    validation pair; ``library_extra`` one more library row as ``(role, key)``. The negatives are
    written last, so that their hashes are those of the files on disk. The size control and the
    naive arm read U and no negatives, and get no ``pu/`` folder at all.
    """
    std = {name: STD for name in (
        "positives", "negatives", "unlabeled", "substrates", "validation", "library"
    )} | (std or {})  # fmt: skip
    p_like = list(
        itertools.product([f"PA{i}" for i in range(4)], [f"PN{i}" for i in range(4)])
    )
    odd = list(itertools.product(["OA0", "OA1"], ["ON0", "ON1"]))
    wanted = pair_table(p_like[:8]).assign(family="all", n_reports=1)
    unwanted = pair_table(p_like[8:12]).assign(family=OTHER_FAMILY, n_reports=1)
    positives = pd.concat([wanted, unwanted], ignore_index=True)
    positives = with_licence(positives, positives_licence).assign(
        std_version=std["positives"]
    )
    library_rows = [("acid", key) for key in LIBRARY_ACIDS] + [
        ("amine", key) for key in LIBRARY_AMINES
    ]
    if library_extra:
        library_rows.append(library_extra)
    library = pd.DataFrame(
        {
            "role": [role for role, _ in library_rows],
            "key_stereo": [key for _, key in library_rows],
            "key_flat": [key.lower() for _, key in library_rows],
            "smiles": "CC",
            "std_version": std["library"],
            "licence": "internal",
        }
    )
    for path in (
        positives_path(root), features_path(root), library_path(root), labels_path(root)
    ):  # fmt: skip
        path.parent.mkdir(parents=True, exist_ok=True)
    positives.to_parquet(positives_path(root))
    pq.write_table(substrate_table(std["substrates"]), features_path(root))
    library.to_parquet(library_path(root))
    write_labels(
        root, licence=validation_licence, std=std["validation"],
        extra_pair=extra_pair, extra=labels_extra, scored_dtype=scored_dtype,
    )  # fmt: skip
    for draw in draws:
        unlabeled = pair_table((p_like[12:16] + odd)[: U_ROWS[draw]])
        unlabeled = with_licence(unlabeled, unlabeled_licence).assign(
            n_draws=1, std_version=std["unlabeled"]
        )
        unlabeled_path(root, draw).parent.mkdir(parents=True, exist_ok=True)
        unlabeled.to_parquet(unlabeled_path(root, draw))
    if arm == "spy":
        for draw in draws:
            write_negatives(
                root, draw, licence=negatives_licence, std=std["negatives"],
                block=spy_block, cut_seed=table_cut_seed,
            )  # fmt: skip


def run(root: Path, config: Path, draw: int = 0, validation: str = BENCH) -> Path:
    """Run the script (imported here, see the module docstring); return the folder it writes to."""
    module = importlib.import_module("score_pu_scores")
    module.main(
        [CLASS, str(root), "--config", str(config), "--draw", str(draw)]
        + ["--validation", validation]
    )
    return scores_dir(root, config)


def setup_and_run(
    tmp_path: Path, arm: str = "spy", draw: int = 0, **options: Any
) -> tuple[Path, Path, Path]:
    """Inputs plus config, then the run: ``(root, folder written to, config)``."""
    root = tmp_path / "derived"
    write_inputs(root, arm, draws=(draw,), **options)
    config = write_score_config(tmp_path, arm)
    return root, run(root, config, draw), config


def read_report(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def rewrite(path: Path, change: Any) -> None:
    """Read a table, change it, write it back: the file now differs from what a hash was taken of."""
    frame = pd.read_parquet(path)
    change(frame)
    frame.to_parquet(path)


def test_spy_arm_lands_at_the_designed_path_with_s1_columns_then_draw_and_hashes(
    tmp_path: Path,
) -> None:
    """The table is private/scores/<class>/<config stem>/draw-<i>.parquet with S1's eleven columns in
    S1's order, then draw (int8), the three hash columns and spy_config_sha256; 4 validation + 16 library rows; float32
    score; a valid report beside it."""
    root, out, config = setup_and_run(tmp_path, "spy")
    assert out == root / "private" / "scores" / CLASS / config.stem
    table = pq.read_table(out / "draw-0.parquet")
    assert table.column_names == OUT_COLUMNS
    assert table.schema.field("score").type == pa.float32()
    assert table.schema.field("draw").type == pa.int8()
    frame = table.to_pandas()
    assert frame["score_set"].value_counts().to_dict() == {
        "library": 16,
        "validation": 4,
    }
    assert list(frame["score_set"].drop_duplicates()) == ["validation", "library"]
    assert set(frame["model"]) == {"pair_hgb_spy"}
    assert set(frame["feature_block"]) == {"morgan_centre"}
    assert set(frame["p_width"]) == {"all"}
    assert isinstance(read_report(out / "draw-0.report.json"), dict)


def test_naive_arm_runs_in_a_tree_with_no_pu_directory(tmp_path: Path) -> None:
    """The arm that answers 'what did the spy step buy?' must run on its own: no pu/ folder anywhere,
    no S2a config for it to find, and the rows say pair_hgb_naive. It reads the U draw directly."""
    root, out, _ = setup_and_run(tmp_path, "naive")
    assert not (root / "pu").exists()
    assert not list(Path("configs/models").iterdir())
    frame = pd.read_parquet(out / "draw-0.parquet")
    assert list(frame.columns) == OUT_COLUMNS
    assert len(frame) == 20
    assert set(frame["model"]) == {"pair_hgb_naive"}


def test_size_control_runs_end_to_end_on_n_heavy_atoms_and_not_on_a_size_column(
    tmp_path: Path,
) -> None:
    """G (ADR 051 item 3): model pair_hgb_size on feature_block size. The feature table has no
    column called size, so the script must read n_heavy_atoms; the library has 16 pairs but only four
    size pairs, (20,10) (10,10) (20,5) (10,5), and each size pair gets one score. Training is P at
    (20,10) against U, 4 pairs at (20,10) and 4 at (10,5): so (20,10) scores above (10,5)."""
    root, out, _ = setup_and_run(tmp_path, "size")
    assert "size" not in pq.read_schema(features_path(root)).names
    frame = pd.read_parquet(out / "draw-0.parquet")
    assert set(frame["model"]) == {"pair_hgb_size"}
    assert set(frame["feature_block"]) == {"size"}
    library = frame[frame["score_set"] == "library"]
    size = {"PA": 20, "OA": 10, "PN": 10, "ON": 5}
    pair_size = list(
        zip(
            library["key_a_stereo"].str[:2].map(size),
            library["key_b_stereo"].str[:2].map(size),
            strict=True,
        )
    )
    scores = library.assign(pair_size=pair_size).groupby("pair_size")["score"]
    assert (scores.nunique() == 1).all()
    assert scores.first()[(20, 10)] > scores.first()[(10, 5)]


def test_the_library_is_the_cross_product_and_a_pair_in_p_is_scored_all_the_same(
    tmp_path: Path,
) -> None:
    """Item 8: the score set 'library' is library_pairs of private/library/<class>.parquet, nothing
    subtracted. (PA1, PN0) is a positive (it is in the fixture's P) and is there."""
    _, out, _ = setup_and_run(tmp_path, "naive")
    frame = pd.read_parquet(out / "draw-0.parquet")
    library = frame[frame["score_set"] == "library"]
    pairs = list(zip(library["key_a_stereo"], library["key_b_stereo"], strict=True))
    assert sorted(pairs) == sorted(itertools.product(LIBRARY_ACIDS, LIBRARY_AMINES))
    assert ("PA1", "PN0") in pairs


def test_a_library_role_outside_the_class_raises_naming_it(tmp_path: Path) -> None:
    """A role the class does not have would fall out of the cross product silently: it stops the run."""
    root = tmp_path / "derived"
    write_inputs(root, "naive", library_extra=("alcohol", "AL0"))
    with pytest.raises(ValueError, match="alcohol"):
        run(root, write_score_config(tmp_path, "naive"))
    assert not (root / "private" / "scores").exists()


def test_validation_scores_are_the_distinct_ordered_scored_pairs(
    tmp_path: Path,
) -> None:
    """The label table has 9 rows: 4 scored pairs in two conditions each, and one unscored row whose
    substrates are in no table. The validation set is the 4 distinct ordered stereo pairs; the unscored
    row is not scored and does not stop the run (item 9)."""
    _, out, _ = setup_and_run(tmp_path, "naive")
    frame = pd.read_parquet(out / "draw-0.parquet")
    validation = frame[frame["score_set"] == "validation"]
    pairs = list(
        zip(validation["key_a_stereo"], validation["key_b_stereo"], strict=True)
    )
    assert sorted(pairs) == sorted(SCORED_PAIRS)
    assert not validation.duplicated(["key_a_stereo", "key_b_stereo"]).any()


def test_the_negatives_pointer_cut_under_another_s2a_config_is_refused(
    tmp_path: Path,
) -> None:
    """The table's config_sha256 is that of an S2a config with seed 99, the YAML on disk says seed 7:
    the script stops on config_sha256 and writes nothing."""
    root = tmp_path / "derived"
    write_inputs(root, table_cut_seed=99)
    with pytest.raises(ValueError, match="config_sha256"):
        run(root, write_score_config(tmp_path, "spy"))
    assert not (root / "private" / "scores").exists()


def test_an_s2a_config_that_disagrees_on_feature_block_is_refused_naming_it(
    tmp_path: Path,
) -> None:
    """The S2a YAML (and the table's hash, which matches it) is on morgan, this run on morgan_centre:
    the error names feature_block, so the model is never fitted on a selection made for another."""
    root = tmp_path / "derived"
    write_inputs(root, spy_block="morgan")
    with pytest.raises(ValueError, match="feature_block"):
        run(root, write_score_config(tmp_path, "spy", "morgan_centre"))


def test_a_negatives_stem_with_no_s2a_config_raises_with_the_path(
    tmp_path: Path,
) -> None:
    """config.negatives names no_such_spy; configs/models/no_such_spy.yml does not exist. The error
    carries the path it looked for."""
    root = tmp_path / "derived"
    write_inputs(root)
    shutil.copytree(root / "pu" / CLASS / SPY_STEM, root / "pu" / CLASS / "no_such_spy")
    config = write_score_config(tmp_path, "spy")
    config.write_text(
        config.read_text(encoding="utf-8").replace(SPY_STEM, "no_such_spy"),
        encoding="utf-8",
    )
    with pytest.raises(
        (FileNotFoundError, ValueError),
        match=re.escape("configs/models/no_such_spy.yml"),
    ):
        run(root, config)


def test_validation_is_required(tmp_path: Path) -> None:
    """No --validation, no run: argparse exits with status 2. The control is the same call with
    --validation, which runs, so the exit is about the missing option."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_score_config(tmp_path, "spy")
    run(root, config)
    module = importlib.import_module("score_pu_scores")
    with pytest.raises(SystemExit) as refused:
        module.main([CLASS, str(root), "--config", str(config), "--draw", "0"])
    assert refused.value.code == 2


def test_draw_is_required(tmp_path: Path) -> None:
    """No --draw, no run: which fit this is cannot be guessed (ADR 051 item 2). The control is the
    same call with --draw, which runs, so the exit is about the missing option."""
    config = write_score_config(tmp_path, "spy")
    control = tmp_path / "control"
    write_inputs(control)
    run(control, config)
    root = tmp_path / "derived"
    write_inputs(root)
    module = importlib.import_module("score_pu_scores")
    with pytest.raises(SystemExit) as refused:
        module.main([CLASS, str(root), "--config", str(config), "--validation", BENCH])
    assert refused.value.code == 2
    assert not (root / "private" / "scores").exists()


def test_a_test_set_name_is_refused_before_any_table_is_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """chemlex.yml says split: test; the name is refused by io.benchmark_labels before a single
    parquet is opened (the benchmark's own table, or any other), and nothing is written."""
    root = tmp_path / "derived"
    write_inputs(root)
    write_labels(
        root, licence="open", std=STD, extra_pair=None, extra=None,
        scored_dtype="bool", benchmark="chemlex",
    )  # fmt: skip
    config = write_score_config(tmp_path, "spy")
    reads: list[str] = []
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def pandas_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        reads.append(str(path))
        return real_pandas(path, *args, **kwargs)

    def arrow_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        reads.append(str(path))
        return real_arrow(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", pandas_spy)
    monkeypatch.setattr(pq, "read_table", arrow_spy)
    with pytest.raises(ValueError, match="chemlex is a .test. set"):
        run(root, config, validation="chemlex")
    assert reads == []
    assert not (root / "private" / "scores").exists()


def test_a_benchmark_of_the_other_class_is_refused(tmp_path: Path) -> None:
    """JACS.25 is a Buchwald-Hartwig validation set, not an amide one."""
    root = tmp_path / "derived"
    write_inputs(root)
    with pytest.raises(
        ValueError, match="jacs25 is a .validation. set of buchwald_hartwig"
    ):
        run(root, write_score_config(tmp_path, "spy"), validation="jacs25")


def test_a_validation_path_is_not_a_benchmark_name(tmp_path: Path) -> None:
    """The October file-name guard is gone: --validation takes a name, and a path is refused."""
    root = tmp_path / "derived"
    write_inputs(root)
    path = str(labels_path(root))
    with pytest.raises(ValueError, match="not a benchmark name"):
        run(root, write_score_config(tmp_path, "spy"), validation=path)


@pytest.mark.parametrize("scored_dtype", ["nullable", "int"])
def test_a_scored_column_that_is_not_bool_raises(
    tmp_path: Path, scored_dtype: str
) -> None:
    """A nullable or integer mask would drop an unknown row as if it were unscored: the run stops
    naming scored, and writes nothing."""
    root = tmp_path / "derived"
    write_inputs(root, scored_dtype=scored_dtype)
    with pytest.raises(ValueError, match="scored"):
        run(root, write_score_config(tmp_path, "spy"))
    assert not (root / "private" / "scores").exists()


@pytest.mark.parametrize("arm", ["spy", "naive", "size"])
def test_the_label_table_is_read_with_exactly_the_seven_structure_columns(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, arm: str
) -> None:
    """Item 9: key_a_stereo, key_b_stereo, key_a_flat, key_b_flat, std_version, licence and scored,
    and no other: the label never enters the process. The table does hold label and conversion_mean."""
    root = tmp_path / "derived"
    write_inputs(root, arm)
    assert {"label", "conversion_mean"} <= set(pq.read_schema(labels_path(root)).names)
    config = write_score_config(tmp_path, arm)
    seen: list[Any] = []
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def pandas_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        if str(path) == str(labels_path(root)):
            seen.append(kwargs.get("columns"))
        return real_pandas(path, *args, **kwargs)

    def arrow_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        if str(path) == str(labels_path(root)):
            seen.append(kwargs.get("columns"))
        return real_arrow(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", pandas_spy)
    monkeypatch.setattr(pq, "read_table", arrow_spy)
    run(root, config)
    assert len(seen) == 1
    assert seen[0] is not None
    assert set(seen[0]) == LABEL_READ
    assert len(seen[0]) == len(LABEL_READ)


@pytest.mark.parametrize("arm", ["spy", "naive", "size"])
def test_a_label_cannot_reach_the_model_or_the_output(tmp_path: Path, arm: str) -> None:
    """Two runs whose label tables differ ONLY in the values of label and conversion_mean give
    identical scores, and neither column is in the output table or the report. A column the step
    never asked for cannot change its answer."""
    results = []
    for name, flip in (("one", False), ("two", True)):
        case = tmp_path / name
        case.mkdir()
        root = case / "derived"
        write_inputs(root, arm)
        labels = pd.read_parquet(labels_path(root))
        labels["label"] = labels["label"] != flip
        labels["conversion_mean"] = labels["conversion_mean"] * (7 if flip else 1)
        labels.to_parquet(labels_path(root))
        config = write_score_config(case, arm)
        results.append(run(root, config))
    first, second = (pd.read_parquet(out / "draw-0.parquet") for out in results)
    pd.testing.assert_frame_equal(first, second)
    assert not {"label", "conversion_mean"} & set(first.columns)
    for out in results:
        text = (out / "draw-0.report.json").read_text(encoding="utf-8")
        assert "conversion_mean" not in text
        assert '"label"' not in text


@pytest.mark.parametrize("where", ["validation", "library"])
def test_a_scored_pair_missing_from_the_feature_table_raises(
    tmp_path: Path, where: str
) -> None:
    """A validation pair (or a library compound) whose substrate is not in the feature table stops the
    run naming the key; coverage was counted at 100 %, so a miss is input we have not seen."""
    root = tmp_path / "derived"
    if where == "validation":
        write_inputs(root, extra_pair=("PA0", "NO_SUCH"))
    else:
        write_inputs(root, library_extra=("amine", "NO_SUCH"))
    with pytest.raises(ValueError, match="NO_SUCH"):
        run(root, write_score_config(tmp_path, "spy"))
    assert not (root / "private" / "scores").exists()


def test_the_rows_carry_the_draw_and_the_hashes_of_the_files_read(
    tmp_path: Path,
) -> None:
    """Constant columns draw and the sha256 of P, F and the draw-i file, in every row of both score
    sets, and the same ones the S2a table was bound to."""
    root, out, _ = setup_and_run(tmp_path, "spy", draw=1)
    frame = pd.read_parquet(out / "draw-1.parquet")
    assert set(frame["draw"]) == {1}
    assert set(frame["positives_sha256"]) == {sha256(positives_path(root))}
    assert set(frame["features_sha256"]) == {sha256(features_path(root))}
    assert set(frame["unlabeled_sha256"]) == {sha256(unlabeled_path(root, 1))}


def test_draws_zero_and_one_differ_in_the_seed_column_and_agree_on_the_config_hash(
    tmp_path: Path,
) -> None:
    """seed = config.seed + draw (7 and 8); config_sha256 is the base config's hash for both, so
    (config, draw) names a fit; each draw reads its own U file. The first table is not touched."""
    root = tmp_path / "derived"
    write_inputs(root, "naive", draws=(0, 1))
    config = write_score_config(tmp_path, "naive")
    out = run(root, config, draw=0)
    first_bytes = (out / "draw-0.parquet").read_bytes()
    run(root, config, draw=1)
    zero, one = (pd.read_parquet(out / f"draw-{draw}.parquet") for draw in (0, 1))
    assert set(zero["seed"]) == {7}
    assert set(one["seed"]) == {8}
    assert set(zero["draw"]) == {0}
    assert set(one["draw"]) == {1}
    assert set(zero["config_sha256"]) == set(one["config_sha256"])
    assert set(zero["config_sha256"]) == {config_sha256(load_pu_score_config(config))}
    assert set(zero["unlabeled_sha256"]) != set(one["unlabeled_sha256"])
    assert (out / "draw-0.parquet").read_bytes() == first_bytes


def test_the_naive_arm_reads_the_u_file_of_its_own_draw(tmp_path: Path) -> None:
    """Draw 0 holds 8 unlabeled pairs and draw 1 holds 7; the report counts the rows it read."""
    root = tmp_path / "derived"
    write_inputs(root, "naive", draws=(0, 1))
    config = write_score_config(tmp_path, "naive")
    out = run(root, config, draw=0)
    run(root, config, draw=1)
    assert read_report(out / "draw-0.report.json")["rows_in"]["unlabeled"] == 8
    assert read_report(out / "draw-1.report.json")["rows_in"]["unlabeled"] == 7


def test_the_spy_arm_reads_the_negatives_of_its_own_draw(tmp_path: Path) -> None:
    """Only draw 1's negatives exist and --draw 1 runs: the spy arm looks at draw-1.negatives, whose
    seed column is 8 and whose draw column and hashes are bound to draw 1."""
    _, out, _ = setup_and_run(tmp_path, "spy", draw=1)
    frame = pd.read_parquet(out / "draw-1.parquet")
    assert set(frame["seed"]) == {8}
    assert set(frame["draw"]) == {1}


def test_negatives_of_a_p_that_has_changed_since_s2a_are_refused(
    tmp_path: Path,
) -> None:
    """A rebuilt P meeting old negatives: the positives file now differs by one row of another
    family (the rows the model reads are the same), and the run stops naming positives_sha256."""
    root = tmp_path / "derived"
    write_inputs(root)
    positives = pd.read_parquet(positives_path(root))
    extra = positives.iloc[[0]].assign(family="another_family")
    pd.concat([positives, extra], ignore_index=True).to_parquet(positives_path(root))
    with pytest.raises(ValueError, match="positives_sha256"):
        run(root, write_score_config(tmp_path, "spy"))
    assert not (root / "private" / "scores").exists()


def test_negatives_of_features_that_have_changed_since_s2a_are_refused(
    tmp_path: Path,
) -> None:
    """Old d = 6 negatives meeting d = 5 features: the feature table now differs (one heavy-atom
    count), and the run stops naming features_sha256."""
    root = tmp_path / "derived"
    write_inputs(root)
    table = pq.read_table(features_path(root))
    changed = table.set_column(
        table.schema.get_field_index("n_heavy_atoms"),
        "n_heavy_atoms",
        pa.array([21] + table["n_heavy_atoms"].to_pylist()[1:], pa.int16()),
    )
    pq.write_table(changed, features_path(root))
    with pytest.raises(ValueError, match="features_sha256"):
        run(root, write_score_config(tmp_path, "spy"))
    assert not (root / "private" / "scores").exists()


def test_negatives_of_a_u_draw_that_has_changed_since_s2a_are_refused(
    tmp_path: Path,
) -> None:
    """The draw file is hashed although the spy arm trains on the negatives only: a draw rebuilt
    since S2a stops the run naming unlabeled_sha256."""
    root = tmp_path / "derived"
    write_inputs(root)
    unlabeled = pd.read_parquet(unlabeled_path(root, 0))
    unlabeled.assign(n_draws=unlabeled["n_draws"] + 1).to_parquet(
        unlabeled_path(root, 0)
    )
    with pytest.raises(ValueError, match="unlabeled_sha256"):
        run(root, write_score_config(tmp_path, "spy"))
    assert not (root / "private" / "scores").exists()


def test_negatives_of_another_draw_are_refused_naming_the_draw(tmp_path: Path) -> None:
    """Draw j's negatives meeting draw i's U: the file at draw-0 says draw 1 (its hashes are right),
    so the run stops on draw. The same tree with the draw column left at 0 runs, so the draw is the
    only reason."""
    config = write_score_config(tmp_path, "spy")
    good = tmp_path / "good"
    write_inputs(good)
    run(good, config, draw=0)
    root = tmp_path / "derived"
    write_inputs(root)
    negatives = pd.read_parquet(negatives_path(root, 0))
    negatives["draw"] = np.int8(1)
    negatives.to_parquet(negatives_path(root, 0))
    with pytest.raises(ValueError, match="draw"):
        run(root, config, draw=0)
    assert not (root / "private" / "scores").exists()


@pytest.mark.parametrize("column", ["draw", *HASH_COLUMNS])
def test_negatives_holding_two_values_of_a_bound_column_are_refused(
    tmp_path: Path, column: str
) -> None:
    """A table of two runs' rows has no one input behind it: the column is named."""
    root = tmp_path / "derived"
    write_inputs(root)

    def mix(frame: pd.DataFrame) -> None:
        if column == "draw":
            frame[column] = frame[column].astype("int8")
            frame.loc[0, column] = np.int8(1)
        else:
            frame.loc[0, column] = "0" * 64

    rewrite(negatives_path(root, 0), mix)
    with pytest.raises(ValueError, match=column):
        run(root, write_score_config(tmp_path, "spy"))
    assert not (root / "private" / "scores").exists()


@pytest.mark.parametrize("licence_of", ["validation", "positives", "negatives"])
def test_one_licence_per_scored_set_and_the_file_lands_under_private(
    tmp_path: Path, licence_of: str
) -> None:
    """The library carries 'internal' (library_pairs, ADR 004) and the validation rows their own
    licence, each widened by io.strictest_licence with the training side; so the two differ inside
    one table. The file is written under private/ and nowhere else."""
    options = {f"{licence_of}_licence": "noncommercial"}
    root, out, config = setup_and_run(tmp_path, "spy", **options)
    frame = pd.read_parquet(out / "draw-0.parquet")
    by_set = frame.groupby("score_set")["licence"].agg(set).to_dict()
    assert by_set == {
        "validation": {strictest_licence(["noncommercial", "open"])},
        "library": {"internal"},
    }
    assert out.is_relative_to(root / "private")
    assert not (root / "scores").exists()
    assert config.stem == out.name


def test_open_inputs_leave_validation_open_and_the_library_internal(
    tmp_path: Path,
) -> None:
    """The baseline of the tests around it: nothing restricted in, only the library internal."""
    _, out, _ = setup_and_run(tmp_path, "spy")
    frame = pd.read_parquet(out / "draw-0.parquet")
    by_set = frame.groupby("score_set")["licence"].agg(set).to_dict()
    assert by_set == {"validation": {"open"}, "library": {"internal"}}


@pytest.mark.parametrize("arm", ["spy", "naive", "size"])
def test_a_licensed_positive_widens_the_validation_set(
    tmp_path: Path, arm: str
) -> None:
    """One 'licensed' positives row, open validation: the training side widens it to 'licensed'.
    The library stays 'internal', the stricter of the two."""
    _, out, _ = setup_and_run(tmp_path, arm, positives_licence="licensed")
    frame = pd.read_parquet(out / "draw-0.parquet")
    by_set = frame.groupby("score_set")["licence"].agg(set).to_dict()
    assert by_set == {"validation": {"licensed"}, "library": {"internal"}}


def test_a_licensed_positive_over_a_noncommercial_validation_follows_the_precedence(
    tmp_path: Path,
) -> None:
    """As io/tables.py orders the licences (internal, licensed, noncommercial, open) licensed is
    stricter than noncommercial: validation becomes 'licensed'."""
    _, out, _ = setup_and_run(
        tmp_path,
        "spy",
        positives_licence="licensed",
        validation_licence="noncommercial",
    )
    frame = pd.read_parquet(out / "draw-0.parquet")
    by_set = frame.groupby("score_set")["licence"].agg(set).to_dict()
    assert by_set["validation"] == {"licensed"}


def test_a_licensed_unlabeled_row_widens_the_validation_set_in_the_naive_arm(
    tmp_path: Path,
) -> None:
    """In the naive arm U is the negative class, so its licence counts."""
    _, out, _ = setup_and_run(tmp_path, "naive", unlabeled_licence="internal")
    frame = pd.read_parquet(out / "draw-0.parquet")
    assert set(frame.loc[frame["score_set"] == "validation", "licence"]) == {"internal"}


@pytest.mark.parametrize("arm", ["spy", "naive", "size"])
def test_two_runs_give_identical_tables_and_reports(tmp_path: Path, arm: str) -> None:
    """Same inputs, same config, same draw, two roots: the tables are equal and the reports agree
    except for written_at."""
    config = write_score_config(tmp_path, arm)
    outs = []
    for name in ("first", "second"):
        root = tmp_path / name
        write_inputs(root, arm)
        outs.append(run(root, config))
    first, second = (pd.read_parquet(out / "draw-0.parquet") for out in outs)
    pd.testing.assert_frame_equal(first, second)
    reports = [read_report(out / "draw-0.report.json") for out in outs]
    for report in reports:
        report.pop("written_at")
    assert reports[0] == reports[1]


def test_the_config_stem_names_the_output_folder(tmp_path: Path) -> None:
    """Two configs that differ only in feature_block write two folders named by their stems, and the
    second run leaves the first table byte for byte as it was."""
    root = tmp_path / "derived"
    write_inputs(root, "naive")
    centre = write_score_config(
        tmp_path, "naive", "morgan_centre", "pu_score_centre.yml"
    )
    plain = write_score_config(tmp_path, "naive", "morgan", "pu_score_plain.yml")
    out = run(root, centre)
    first_bytes = (out / "draw-0.parquet").read_bytes()
    plain_out = run(root, plain)
    near_out = run(
        root, write_score_config(tmp_path, "naive", "morgan_near", "pu_score_near.yml")
    )
    assert {out.name, plain_out.name, near_out.name} == {
        "pu_score_centre", "pu_score_plain", "pu_score_near",
    }  # fmt: skip
    assert set(pd.read_parquet(near_out / "draw-0.parquet")["feature_block"]) == {
        "morgan_near"
    }
    assert (out / "draw-0.parquet").read_bytes() == first_bytes
    assert set(pd.read_parquet(plain_out / "draw-0.parquet")["feature_block"]) == {
        "morgan"
    }
    assert (out / "draw-0.report.json").exists()
    assert (plain_out / "draw-0.report.json").exists()


def test_the_table_hash_is_the_base_value_hash_and_the_report_hashes_the_spy_config(
    tmp_path: Path,
) -> None:
    """config_sha256 on every row is pu_config.config_sha256 of the S2b record as written (the base
    config, whatever the draw), the seed column is config.seed + draw, and the report's
    spy_config_sha256 is that of the S2a record the pointer was checked against."""
    _, out, config = setup_and_run(tmp_path, "spy", draw=1)
    frame = pd.read_parquet(out / "draw-1.parquet")
    report = read_report(out / "draw-1.report.json")
    assert set(frame["config_sha256"]) == {config_sha256(load_pu_score_config(config))}
    assert set(frame["seed"]) == {8}
    assert set(frame["std_version"]) == {STD}
    spy_path = Path("configs/models") / f"{SPY_STEM}.yml"
    assert report["spy_config_sha256"] == config_sha256(load_pu_config(spy_path))


@pytest.mark.parametrize("arm", ["spy", "naive"])
def test_report_counts_match_the_table(tmp_path: Path, arm: str) -> None:
    """rows_out is the table's length (20); rows_in holds each input's row count as the script reads
    it (8 positives of width 'all', not the 12 in the file; 12 substrates; 4 validation pairs; 16
    library pairs; the whole negatives table, 10 rows, in the spy arm; U, 8 rows, in the naive arm);
    n_positives and n_negatives are the training rows (spy: 8 and the 4 reliable ones; naive: 8 and
    all 8 of U)."""
    _, out, config = setup_and_run(tmp_path, arm)
    frame = pd.read_parquet(out / "draw-0.parquet")
    report = read_report(out / "draw-0.report.json")
    training = {"negatives": 10} if arm == "spy" else {"unlabeled": 8}
    assert report["rows_out"] == len(frame) == 20
    expected = {
        "positives": 8,
        **training,
        "substrates": 12,
        "validation": 4,
        "library": 16,
    }
    assert {key: report["rows_in"][key] for key in expected} == expected
    assert report["n_positives"] == 8
    assert report["n_negatives"] == (4 if arm == "spy" else 8)
    assert report["stage"] and report["class"] == CLASS
    assert "family" not in report
    assert report["config"] == str(config)
    assert report["std_version"] == STD
    assert report["negatives"] == (SPY_STEM if arm == "spy" else None)
    assert (report["spy_config_sha256"] is None) == (arm == "naive")
    assert str(config) in report["configs"]


@pytest.mark.parametrize(
    ("arm", "missing"),
    [
        ("spy", lambda root: positives_path(root)),
        ("spy", lambda root: negatives_path(root, 0)),
        ("spy", lambda root: unlabeled_path(root, 0)),
        ("naive", lambda root: unlabeled_path(root, 0)),
        ("spy", lambda root: library_path(root)),
        ("spy", lambda root: features_path(root)),
        ("spy", lambda root: labels_path(root)),
    ],
    ids=[
        "positives",
        "negatives-draw",
        "spy-needs-the-draw-file-too",
        "naive-draw",
        "library",
        "features",
        "labels",
    ],
)
def test_a_missing_input_raises_naming_it(
    tmp_path: Path, arm: str, missing: Any
) -> None:
    """Delete one input; the error carries the path that was looked for, so nobody guesses which of
    seven inputs is missing. The spy arm hashes the U draw file, so it needs it too."""
    root = tmp_path / "derived"
    write_inputs(root, arm)
    config = write_score_config(tmp_path, arm)
    target = missing(root)
    target.unlink()
    with pytest.raises((FileNotFoundError, ValueError), match=re.escape(str(target))):
        run(root, config)
    assert not (root / "private" / "scores").exists()


@pytest.mark.parametrize(
    ("arm", "where"),
    [
        ("spy", "positives"),
        ("spy", "negatives"),
        ("naive", "unlabeled"),
        ("spy", "substrates"),
        ("spy", "validation"),
        ("spy", "library"),
        ("size", "library"),
    ],
)
def test_a_mixed_std_version_raises(tmp_path: Path, arm: str, where: str) -> None:
    """One standardisation for P, the negatives (or U), the features, the validation pairs and the
    library (CLAUDE.md §6): any one of them on std2 stops the run naming std_version; nothing is
    written."""
    root = tmp_path / "derived"
    write_inputs(root, arm, std={where: "std2"})
    with pytest.raises(ValueError, match="std_version"):
        run(root, write_score_config(tmp_path, arm))
    assert not (root / "private" / "scores").exists()


# --- pr-reviewer, 2026-12-01: every scored row is read before deduplication ----------------------


def test_a_stricter_licence_on_a_duplicate_scored_row_widens_the_validation_set(
    tmp_path: Path,
) -> None:
    """Row 4 repeats the pair of row 0 under condition c2 and is noncommercial; the first kept row
    is open. The set's licence is the strictest of all scored rows, so 'noncommercial'."""
    licences = ["open"] * 4 + ["noncommercial"] + ["open"] * 4
    _, out, _ = setup_and_run(tmp_path, "spy", labels_extra={"licence": licences})
    frame = pd.read_parquet(out / "draw-0.parquet")
    assert set(frame.loc[frame["score_set"] == "validation", "licence"]) == {
        "noncommercial"
    }


def test_a_duplicate_scored_row_on_another_std_version_raises_naming_it(
    tmp_path: Path,
) -> None:
    """Row 4 repeats the pair of row 0 but was standardised under std2; deduplication would hide it."""
    root = tmp_path / "derived"
    versions = [STD] * 4 + ["std2"] + [STD] * 4
    write_inputs(root, labels_extra={"std_version": versions})
    with pytest.raises(ValueError, match="std_version"):
        run(root, write_score_config(tmp_path, "spy"))
    assert not (root / "private" / "scores").exists()


def test_the_report_hashes_the_s2b_config_the_class_config_the_benchmark_config_and_the_labels(
    tmp_path: Path,
) -> None:
    root, out, config = setup_and_run(tmp_path, "spy")
    report = read_report(out / "draw-0.report.json")
    class_config = Path(f"configs/classes/{CLASS}.yml")
    bench_config = Path(f"configs/benchmarks/{BENCH}.yml")
    for path in (config, class_config, bench_config):
        assert report["configs"][str(path)] == sha256(path)
    assert report["labels"] == {
        "path": str(labels_path(root).relative_to(root)),
        "sha256": sha256(labels_path(root)),
    }


# --- the S2a config is stamped (Codex review item 2) ----------------------------------------------------


def test_spy_arm_rows_carry_the_hash_of_the_s2a_config_by_value(tmp_path: Path) -> None:
    """spy_config_sha256 is config_sha256(load_pu_config(<negatives>.yml)), the same on every row."""
    _, out, _ = setup_and_run(tmp_path, "spy")
    frame = pd.read_parquet(out / "draw-0.parquet")
    expected = config_sha256(load_pu_config(Path("configs/models") / f"{SPY_STEM}.yml"))
    assert set(frame["spy_config_sha256"]) == {expected}


@pytest.mark.parametrize("arm", ["naive", "size"])
def test_naive_and_size_arms_carry_a_null_spy_config_hash(
    tmp_path: Path, arm: str
) -> None:
    _, out, _ = setup_and_run(tmp_path, arm)
    frame = pd.read_parquet(out / "draw-0.parquet")
    assert frame["spy_config_sha256"].isna().all()


# --- hash and read the same bytes (Codex review item 3) -------------------------------------------------


def test_a_features_file_rewritten_while_the_run_reads_it_raises_and_writes_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The stamp is taken before P, F and U are read and verified after: if reading the features
    file also rebuilds it, the rows would carry a hash of bytes the fit never saw."""
    root = tmp_path / "derived"
    write_inputs(root, "naive")
    config = write_score_config(tmp_path, "naive")
    module = importlib.import_module("score_pu_scores")
    real_read_table = module.read_table

    def read_then_rebuild(path: Path, *args: Any, **kwargs: Any) -> Any:
        table = real_read_table(path, *args, **kwargs)
        if path == features_path(root):
            whole = pq.read_table(path)
            pq.write_table(whole.replace_schema_metadata({"touched": "yes"}), path)
        return table

    monkeypatch.setattr(module, "read_table", read_then_rebuild)
    with pytest.raises(ValueError, match="features_sha256") as raised:
        run(root, config)
    assert "changed while the run read it" in str(raised.value)
    assert not (root / "private" / "scores").exists()

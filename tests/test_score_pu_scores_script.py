"""Tests for scripts/score_pu_scores.py, the stage S2b entry point, on tiny hand-written rows in a tmp root.

Written in October 2026; rewritten 2026-12-01, BEFORE the code, to the per-draw interface of
docs/design/modeling.md "Stage S at full scale" items 3, 4, 5, 8 and 9 (ADR 051):

    score_pu_scores.py NAME ROOT --config PATH --draw I

Cut down on 2026-12-05, when the validation sets left the pipeline: the library cross product is the
one scored set, no benchmark label table is read, and the tests of ``--validation``, of the
``validation`` score set, of the label-column reads and of the benchmark-name refusals went with their
subject. The test set is still never read: the run opens no benchmark file at all, which the spy test
below pins.

The fitting and the report are tested in tests/test_score_pu_scores.py; here only the script's own work
is pinned: which files it reads, which columns, where it writes, what licence the rows carry, what the
report says and what it refuses. What no longer holds and is gone: the family argument, the
``validation.parquet`` file-name guard, the inventory ``private/unlabeled/<class>/<family>.parquet``.

Every row is made up (open, hand-written; no Chemlex, Pistachio or inventory row). The substrates are
those of tests/test_score_pu_script.py: "P-like" ones share one fingerprint, "odd" ones another.
Training: 8 positives of width ``all`` (plus 4 of another family the script must not read); spy arm, an
S2a table of 10 rows of which 4 are reliable negatives; the U draw files hold 8 pairs (draw 0) and 7
(draw 1) and are only hashed, since the model trains on the negatives. Scored: a library of 4 acids x
4 amines = 16 pairs, one of which, (PA1, PN0), is in P and must be scored all the same.

The configs are real YAML. The S2b config is passed by ``--config``. Everything the script reads by
repository path is copied from the real repository into ``tmp_path/repo``, where every test runs (the
``in_repo`` fixture): ``configs/classes/amide_coupling.yml`` (the library roles) and the S2a config the spy arm points at,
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

from platepu.io import sha256
from platepu.score.pu_config import (
    config_sha256,
    load_pu_config,
    load_pu_score_config,
)

REPOSITORY = Path(__file__).parents[1]
CLASS = "amide_coupling"
OTHER_FAMILY = "other_family"
STD = "std1"
N_BITS = 8
NEAR_BITS = 2048  # configs/features.yml morgan_near.n_bits
NEAR_DISTANCE = 5  # configs/features.yml, amide_coupling
NEAR_RADIUS = 2  # configs/features.yml morgan_near.radius
# What stage F records as ``features``: the whole FeatureConfig, which check_feature_table compares
# field by field, so a changed radius is refused as surely as a changed distance.
FEATURES_BLOCK = {
    "near_radius": NEAR_RADIUS,
    "near_bits": NEAR_BITS,
    "near_distance": NEAR_DISTANCE,
}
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
U_ROWS = {0: 8, 1: 7}
LIBRARY_ACIDS = ["PA1", "PA2", "OA0", "OA1"]
LIBRARY_AMINES = ["PN0", "PN2", "ON0", "ON1"]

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
    """Work in tmp_path/repo, which holds a copy of the class config of the real repository and an
    empty configs/models/ for the S2a config the spy arm reads, plus configs/features.yml for the
    feature-table check."""
    repo = tmp_path / "repo"
    (repo / "configs" / "models").mkdir(parents=True)
    (repo / "configs" / "classes").mkdir()
    shutil.copy(
        REPOSITORY / "configs" / "features.yml", repo / "configs" / "features.yml"
    )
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
    """Eight P-like and four odd substrates as today's stage F writes them: the eleven columns of
    ``TABLE_COLUMNS`` and ``morgan_near`` as fixed_size_list<uint8>[2048].

    The eight bits that decide the fixture sit at the start of the 2048; the rest are zero, which no
    split can use, so the scores are those of an 8-bit fingerprint. The P-like substrates are in P;
    the ones named in ``LIBRARY_ACIDS`` / ``LIBRARY_AMINES`` are in the library.

    Heavy atoms: P-like acids 20, P-like amines 10, odd acids 10, odd amines 5. There is no column
    called ``size``; the size control that read ``n_heavy_atoms`` went on 2026-12-05.
    """
    rows = (
        [("acid", f"PA{i}", P_LIKE_ACID, 20) for i in range(4)]
        + [("amine", f"PN{i}", P_LIKE_AMINE, 10) for i in range(4)]
        + [("acid", f"OA{i}", ODD_ACID, 10) for i in range(2)]
        + [("amine", f"ON{i}", ODD_AMINE, 5) for i in range(2)]
    )
    bits = np.zeros((len(rows), NEAR_BITS), dtype=np.uint8)
    bits[:, :N_BITS] = [row[2] for row in rows]
    in_library = LIBRARY_ACIDS + LIBRARY_AMINES
    frame = pd.DataFrame(
        {
            "key_stereo": [row[1] for row in rows],
            "key_flat": [row[1].lower() for row in rows],
            "role": [row[0] for row in rows],
            "smiles": "CC",
            "n_smiles": 1,
            "std_version": std_version,
            "licence": "open",
            "in_positives": [row[1].startswith("P") for row in rows],
            "in_library": [row[1] in in_library for row in rows],
            "n_heavy_atoms": np.array([row[3] for row in rows], dtype="int16"),
        }
    )
    near = pa.FixedSizeListArray.from_arrays(pa.array(bits.ravel()), NEAR_BITS)
    return pa.Table.from_pandas(frame, preserve_index=False).append_column(
        "morgan_near", near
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


def scores_dir(root: Path, config: Path) -> Path:
    return root / "private" / "scores" / CLASS / config.stem


def write_spy_config(block: str = "morgan_near") -> Path:
    """The S2a config the spy arm points at, at the repository path the script reads."""
    path = Path("configs/models") / f"{SPY_STEM}.yml"
    path.write_text(SPY_YAML.format(block=block), encoding="utf-8")
    return path


def write_score_config(
    directory: Path, block: str = "morgan_near", name: str = "pu_score_test.yml"
) -> Path:
    """A real stage S2b YAML in ``directory``; its stem names the output folder."""
    path = directory / name
    path.write_text(
        SCORE_YAML.format(model="pair_hgb_spy", block=block, negatives=SPY_STEM),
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


def write_inputs(
    root: Path,
    *,
    draws: tuple[int, ...] = (0,),
    positives_licence: str = "open",
    negatives_licence: str = "open",
    unlabeled_licence: str = "open",
    std: dict[str, str] | None = None,
    table_cut_seed: int | None = None,
    library_extra: tuple[str, str] | None = None,
) -> None:
    """Write every input of the run at the designed paths.

    ``std`` overrides the std_version of one table by name. ``library_extra`` is one more library
    row as ``(role, key)``. The negatives are
    written last, so that their hashes are those of the files on disk.
    """
    std = {name: STD for name in (
        "positives", "negatives", "unlabeled", "substrates", "library"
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
    for path in (positives_path(root), features_path(root), library_path(root)):
        path.parent.mkdir(parents=True, exist_ok=True)
    positives.to_parquet(positives_path(root))
    pq.write_table(substrate_table(std["substrates"]), features_path(root))
    features_path(root).with_suffix(".report.json").write_text(
        json.dumps({"features": FEATURES_BLOCK}), encoding="utf-8"
    )
    library.to_parquet(library_path(root))
    for draw in draws:
        unlabeled = pair_table((p_like[12:16] + odd)[: U_ROWS[draw]])
        unlabeled = with_licence(unlabeled, unlabeled_licence).assign(
            n_draws=1, std_version=std["unlabeled"]
        )
        unlabeled_path(root, draw).parent.mkdir(parents=True, exist_ok=True)
        unlabeled.to_parquet(unlabeled_path(root, draw))
    for draw in draws:
        write_negatives(
            root, draw, licence=negatives_licence, std=std["negatives"],
            block="morgan_near", cut_seed=table_cut_seed,
        )  # fmt: skip


def run(root: Path, config: Path, draw: int = 0) -> Path:
    """Run the script (imported here, see the module docstring); return the folder it writes to."""
    module = importlib.import_module("score_pu_scores")
    module.main([CLASS, str(root), "--config", str(config), "--draw", str(draw)])
    return scores_dir(root, config)


def setup_and_run(
    tmp_path: Path, draw: int = 0, **options: Any
) -> tuple[Path, Path, Path]:
    """Inputs plus config, then the run: ``(root, folder written to, config)``."""
    root = tmp_path / "derived"
    write_inputs(root, draws=(draw,), **options)
    config = write_score_config(tmp_path)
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
    S1's order, then draw (int8), the three hash columns and spy_config_sha256; 16 library rows; float32
    score; a valid report beside it."""
    root, out, config = setup_and_run(tmp_path)
    assert out == root / "private" / "scores" / CLASS / config.stem
    table = pq.read_table(out / "draw-0.parquet")
    assert table.column_names == OUT_COLUMNS
    assert table.schema.field("score").type == pa.float32()
    assert table.schema.field("draw").type == pa.int8()
    frame = table.to_pandas()
    assert frame["score_set"].value_counts().to_dict() == {"library": 16}
    assert set(frame["model"]) == {"pair_hgb_spy"}
    assert set(frame["feature_block"]) == {"morgan_near"}
    assert set(frame["p_width"]) == {"all"}
    assert isinstance(read_report(out / "draw-0.report.json"), dict)


def test_the_library_is_the_cross_product_and_a_pair_in_p_is_scored_all_the_same(
    tmp_path: Path,
) -> None:
    """Item 8: the score set 'library' is library_pairs of private/library/<class>.parquet, nothing
    subtracted. (PA1, PN0) is a positive (it is in the fixture's P) and is there."""
    _, out, _ = setup_and_run(tmp_path)
    frame = pd.read_parquet(out / "draw-0.parquet")
    library = frame[frame["score_set"] == "library"]
    pairs = list(zip(library["key_a_stereo"], library["key_b_stereo"], strict=True))
    assert sorted(pairs) == sorted(itertools.product(LIBRARY_ACIDS, LIBRARY_AMINES))
    assert ("PA1", "PN0") in pairs


def test_a_library_role_outside_the_class_raises_naming_it(tmp_path: Path) -> None:
    """A role the class does not have would fall out of the cross product silently: it stops the run."""
    root = tmp_path / "derived"
    write_inputs(root, library_extra=("alcohol", "AL0"))
    with pytest.raises(ValueError, match="alcohol"):
        run(root, write_score_config(tmp_path))
    assert not (root / "private" / "scores").exists()


def test_the_negatives_pointer_cut_under_another_s2a_config_is_refused(
    tmp_path: Path,
) -> None:
    """The table's config_sha256 is that of an S2a config with seed 99, the YAML on disk says seed 7:
    the script stops on config_sha256 and writes nothing."""
    root = tmp_path / "derived"
    write_inputs(root, table_cut_seed=99)
    with pytest.raises(ValueError, match="config_sha256"):
        run(root, write_score_config(tmp_path))
    assert not (root / "private" / "scores").exists()


def test_a_negatives_stem_with_no_s2a_config_raises_with_the_path(
    tmp_path: Path,
) -> None:
    """config.negatives names no_such_spy; configs/models/no_such_spy.yml does not exist. The error
    carries the path it looked for."""
    root = tmp_path / "derived"
    write_inputs(root)
    shutil.copytree(root / "pu" / CLASS / SPY_STEM, root / "pu" / CLASS / "no_such_spy")
    config = write_score_config(tmp_path)
    config.write_text(
        config.read_text(encoding="utf-8").replace(SPY_STEM, "no_such_spy"),
        encoding="utf-8",
    )
    with pytest.raises(
        (FileNotFoundError, ValueError),
        match=re.escape("configs/models/no_such_spy.yml"),
    ):
        run(root, config)


def test_the_validation_option_is_gone(tmp_path: Path) -> None:
    """``--validation`` left on 2026-12-05. The control is the same call without it, which runs, so
    the exit is about the removed option."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_score_config(tmp_path)
    run(root, config)
    module = importlib.import_module("score_pu_scores")
    with pytest.raises(SystemExit) as refused:
        module.main(
            [CLASS, str(root), "--config", str(config), "--draw", "0"]
            + ["--validation", "aichemeco"]
        )
    assert refused.value.code == 2


def test_draw_is_required(tmp_path: Path) -> None:
    """No --draw, no run: which fit this is cannot be guessed (ADR 051 item 2). The control is the
    same call with --draw, which runs, so the exit is about the missing option."""
    config = write_score_config(tmp_path)
    control = tmp_path / "control"
    write_inputs(control)
    run(control, config)
    root = tmp_path / "derived"
    write_inputs(root)
    module = importlib.import_module("score_pu_scores")
    with pytest.raises(SystemExit) as refused:
        module.main([CLASS, str(root), "--config", str(config)])
    assert refused.value.code == 2
    assert not (root / "private" / "scores").exists()


def test_the_run_opens_no_benchmark_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The test set is never read: the run reads no file under private/benchmarks, although tables
    of a validation set (aichemeco) and of the test set (chemlex) lie there. The tables are empty
    placeholders; if the script opened one it would fail or show up in the spy."""
    root = tmp_path / "derived"
    write_inputs(root)
    for name in ("aichemeco", "chemlex"):
        folder = root / "private" / "benchmarks" / name
        folder.mkdir(parents=True)
        pd.DataFrame({"label": [True]}).to_parquet(folder / "labels.parquet")
    config = write_score_config(tmp_path)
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
    run(root, config)
    assert reads
    assert not [path for path in reads if "benchmarks" in path]


def test_the_run_needs_no_benchmark_config_or_table(tmp_path: Path) -> None:
    """No ``configs/benchmarks`` in the working folder and no ``private/benchmarks`` under the
    root: the run succeeds, so nothing names a benchmark."""
    _, out, _ = setup_and_run(tmp_path)
    assert not Path("configs/benchmarks").exists()
    assert not (tmp_path / "derived" / "private" / "benchmarks").exists()
    assert (out / "draw-0.parquet").exists()


def test_a_library_compound_missing_from_the_feature_table_raises(
    tmp_path: Path,
) -> None:
    """A library compound whose substrate is not in the feature table stops the run naming the key;
    coverage was counted at 100 %, so a miss is input we have not seen."""
    root = tmp_path / "derived"
    write_inputs(root, library_extra=("amine", "NO_SUCH"))
    with pytest.raises(ValueError, match="NO_SUCH"):
        run(root, write_score_config(tmp_path))
    assert not (root / "private" / "scores").exists()


def test_the_rows_carry_the_draw_and_the_hashes_of_the_files_read(
    tmp_path: Path,
) -> None:
    """Constant columns draw and the sha256 of P, F and the draw-i file, in every row, and the same ones the S2a table was bound to."""
    root, out, _ = setup_and_run(tmp_path, draw=1)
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
    write_inputs(root, draws=(0, 1))
    config = write_score_config(tmp_path)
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


def test_the_spy_arm_reads_the_negatives_of_its_own_draw(tmp_path: Path) -> None:
    """Only draw 1's negatives exist and --draw 1 runs: the spy arm looks at draw-1.negatives, whose
    seed column is 8 and whose draw column and hashes are bound to draw 1."""
    _, out, _ = setup_and_run(tmp_path, draw=1)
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
        run(root, write_score_config(tmp_path))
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
        run(root, write_score_config(tmp_path))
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
        run(root, write_score_config(tmp_path))
    assert not (root / "private" / "scores").exists()


def test_negatives_of_another_draw_are_refused_naming_the_draw(tmp_path: Path) -> None:
    """Draw j's negatives meeting draw i's U: the file at draw-0 says draw 1 (its hashes are right),
    so the run stops on draw. The same tree with the draw column left at 0 runs, so the draw is the
    only reason."""
    config = write_score_config(tmp_path)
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
        run(root, write_score_config(tmp_path))
    assert not (root / "private" / "scores").exists()


@pytest.mark.parametrize("licence_of", ["positives", "negatives"])
@pytest.mark.parametrize("licence", ["noncommercial", "licensed"])
def test_the_library_stays_internal_whatever_the_training_licence_and_lands_under_private(
    tmp_path: Path, licence_of: str, licence: str
) -> None:
    """The library carries 'internal' (library_pairs, ADR 004), the strictest value of
    io.strictest_licence, so a noncommercial or licensed training row cannot widen it. The file is
    written under private/ and nowhere else."""
    root, out, config = setup_and_run(tmp_path, **{f"{licence_of}_licence": licence})
    frame = pd.read_parquet(out / "draw-0.parquet")
    assert set(frame["licence"]) == {"internal"}
    assert out.is_relative_to(root / "private")
    assert not (root / "scores").exists()
    assert config.stem == out.name


def test_open_inputs_leave_the_library_internal(tmp_path: Path) -> None:
    """The baseline of the test around it: nothing restricted in, the library still internal."""
    _, out, _ = setup_and_run(tmp_path)
    frame = pd.read_parquet(out / "draw-0.parquet")
    assert frame.groupby("score_set")["licence"].agg(set).to_dict() == {
        "library": {"internal"}
    }


def test_two_runs_give_identical_tables_and_reports(tmp_path: Path) -> None:
    """Same inputs, same config, same draw, two roots: the tables are equal and the reports agree
    except for written_at."""
    config = write_score_config(tmp_path)
    outs = []
    for name in ("first", "second"):
        root = tmp_path / name
        write_inputs(root)
        outs.append(run(root, config))
    first, second = (pd.read_parquet(out / "draw-0.parquet") for out in outs)
    pd.testing.assert_frame_equal(first, second)
    reports = [read_report(out / "draw-0.report.json") for out in outs]
    for report in reports:
        report.pop("written_at")
    assert reports[0] == reports[1]


def test_the_config_stem_names_the_output_folder(tmp_path: Path) -> None:
    """Two configs that differ only in their file name write two folders named by their stems, and
    the second run leaves the first table byte for byte as it was."""
    root = tmp_path / "derived"
    write_inputs(root)
    first = run(root, write_score_config(tmp_path, "morgan_near", "pu_score_first.yml"))
    first_bytes = (first / "draw-0.parquet").read_bytes()
    second = run(
        root, write_score_config(tmp_path, "morgan_near", "pu_score_second.yml")
    )
    assert {first.name, second.name} == {"pu_score_first", "pu_score_second"}
    assert (second / "draw-0.report.json").exists()
    assert (first / "draw-0.parquet").read_bytes() == first_bytes
    assert (first / "draw-0.report.json").exists()


def test_the_table_hash_is_the_base_value_hash_and_the_report_hashes_the_spy_config(
    tmp_path: Path,
) -> None:
    """config_sha256 on every row is pu_config.config_sha256 of the S2b record as written (the base
    config, whatever the draw), the seed column is config.seed + draw, and the report's
    spy_config_sha256 is that of the S2a record the pointer was checked against."""
    _, out, config = setup_and_run(tmp_path, draw=1)
    frame = pd.read_parquet(out / "draw-1.parquet")
    report = read_report(out / "draw-1.report.json")
    assert set(frame["config_sha256"]) == {config_sha256(load_pu_score_config(config))}
    assert set(frame["seed"]) == {8}
    assert set(frame["std_version"]) == {STD}
    spy_path = Path("configs/models") / f"{SPY_STEM}.yml"
    assert report["spy_config_sha256"] == config_sha256(load_pu_config(spy_path))


def test_report_counts_match_the_table(tmp_path: Path) -> None:
    """rows_out is the table's length (16); rows_in holds each input's row count as the script reads
    it (8 positives of width 'all', not the 12 in the file; 12 substrates; 16
    library pairs; the whole negatives table, 10 rows); n_positives and n_negatives are the training
    rows (8 and the 4 reliable negatives)."""
    _, out, config = setup_and_run(tmp_path)
    frame = pd.read_parquet(out / "draw-0.parquet")
    report = read_report(out / "draw-0.report.json")
    assert report["rows_out"] == len(frame) == 16
    expected = {
        "positives": 8,
        "negatives": 10,
        "substrates": 12,
        "library": 16,
    }
    assert report["rows_in"] == expected
    assert report["n_positives"] == 8
    assert report["n_negatives"] == 4
    assert report["stage"] and report["class"] == CLASS
    assert "family" not in report
    assert report["config"] == str(config)
    assert report["std_version"] == STD
    assert report["negatives"] == SPY_STEM
    assert report["spy_config_sha256"] is not None
    assert str(config) in report["configs"]


@pytest.mark.parametrize(
    "missing",
    [
        lambda root: positives_path(root),
        lambda root: negatives_path(root, 0),
        lambda root: unlabeled_path(root, 0),
        lambda root: library_path(root),
        lambda root: features_path(root),
    ],
    ids=[
        "positives",
        "negatives-draw",
        "spy-needs-the-draw-file-too",
        "library",
        "features",
    ],
)
def test_a_missing_input_raises_naming_it(tmp_path: Path, missing: Any) -> None:
    """Delete one input; the error carries the path that was looked for, so nobody guesses which of
    seven inputs is missing. The spy arm hashes the U draw file, so it needs it too."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_score_config(tmp_path)
    target = missing(root)
    target.unlink()
    with pytest.raises((FileNotFoundError, ValueError), match=re.escape(str(target))):
        run(root, config)
    assert not (root / "private" / "scores").exists()


@pytest.mark.parametrize("where", ["positives", "negatives", "substrates", "library"])
def test_a_mixed_std_version_raises(tmp_path: Path, where: str) -> None:
    """One standardisation for P, the negatives, the features and the
    library (CLAUDE.md §6): any one of them on std2 stops the run naming std_version; nothing is
    written."""
    root = tmp_path / "derived"
    write_inputs(root, std={where: "std2"})
    with pytest.raises(ValueError, match="std_version"):
        run(root, write_score_config(tmp_path))
    assert not (root / "private" / "scores").exists()


def test_the_report_hashes_the_s2b_config_and_the_class_config_and_names_no_labels(
    tmp_path: Path,
) -> None:
    _, out, config = setup_and_run(tmp_path)
    report = read_report(out / "draw-0.report.json")
    class_config = Path(f"configs/classes/{CLASS}.yml")
    features_config = Path("configs/features.yml")  # read by the feature-table check
    assert set(report["configs"]) == {
        str(config),
        str(class_config),
        str(features_config),
    }
    for path in (config, class_config, features_config):
        assert report["configs"][str(path)] == sha256(path)
    assert "labels" not in report
    assert "validation" not in report
    assert "validation" not in report["rows_in"]


# --- the S2a config is stamped (Codex review item 2) ----------------------------------------------------


def test_spy_arm_rows_carry_the_hash_of_the_s2a_config_by_value(tmp_path: Path) -> None:
    """spy_config_sha256 is config_sha256(load_pu_config(<negatives>.yml)), the same on every row."""
    _, out, _ = setup_and_run(tmp_path)
    frame = pd.read_parquet(out / "draw-0.parquet")
    expected = config_sha256(load_pu_config(Path("configs/models") / f"{SPY_STEM}.yml"))
    assert set(frame["spy_config_sha256"]) == {expected}


# --- hash and read the same bytes (Codex review item 3) -------------------------------------------------


def test_a_features_file_rewritten_while_the_run_reads_it_raises_and_writes_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The stamp is taken before P, F and U are read and verified after: if reading the features
    file also rebuilds it, the rows would carry a hash of bytes the fit never saw."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_score_config(tmp_path)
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

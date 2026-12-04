"""Tests for scripts/score_baselines.py, the stage S1 entry point, on tiny hand-written rows in a tmp root.

Written in October 2026 for amide only; rewritten 2026-12-01, BEFORE the code, to the per-class
interface of docs/design/modeling.md "Stage S at full scale" items 5, 7, 8, 9 and 13 (ADR 051):

    score_baselines.py NAME ROOT --validation BENCH      # config: configs/models/baselines_<NAME>.yml

What still holds from October and is kept: explicit column lists and no label read, S1's eleven
columns, the licences, the ties report, two runs identical. What is gone: the family argument, the
``validation.parquet`` file-name guard, the inventory table, B3 and B8, and the second P width. New:
the model list comes from the config (B4-B6 only where it names them), B2 runs at width ``all`` on
``morgan``, the library is the full cross product (a pair in P is scored), and the report counts the
scored pairs found in P and in each U draw.

Every row is made up (open, hand-written; no Chemlex, Pistachio or inventory row). Substrates, 8-bit
fingerprints and heavy-atom counts (acids first):

    A1  11000000  8     A1s 11000000  8 (stereo variant of A1, flat key a1)    A2  00110000  9
    A3  00001100  12    N1  11000000  7   N2  00110000  6   N3  00001100  10

P (family ``all``): (A1, N1) with 3 reports and (A2, N2) with 1; one more row of family HATU,
(A3, N3) with 5 reports, which must not be read. Validation, scored: (A1, N1), (A1s, N1), (A2, N3),
each in two conditions, plus one unscored row of substrates that exist nowhere. Library: acids A1,
A1s, A2, A3 x amines N1, N2, N3, 12 pairs. U draw 0: (A2, N3), (A3, N3); draw 1: (A2, N3), (A1s, N3),
(A3, N2). The class and benchmark configs are copied from the real repository into ``tmp_path/repo``
(the ``in_repo`` fixture), which is the working folder of every test; the baselines configs are
written there too, with a test stem; the stage U config ``configs/models/u_stem.yml`` holds
``draws: 2`` (the baselines config no longer has ``n_draws``; the draws come from the U config).

The script is imported inside ``run`` so that until it is rewritten every test fails by itself.

Piece D2 (2026-12-01, BEFORE the code; modeling.md "Decided while building"; ADR 008 items 4 and 7).
The report gains ``mean_heavy_atoms`` and ``adversarial``, and the config gains ``adversarial``.
The fixture grows by four substrates that only the literature reports, in P family ``all`` and not
in the library: acids LA1, LA2 (12 heavy atoms) and amines LN1, LN2 (10), reported as the pairs (LA1,
LN1) with 2 reports and (LA2, LN2) with 1. They have no morgan bits in common with the library (their
8-bit ``morgan`` is 00000011) so B2 and B1 keep their values; P now has 4 rows of family ``all`` and
the feature table 11 substrates. The F table also holds ``morgan_near``, a block of its own (a different
pattern per substrate, so reading ``morgan`` by mistake shows), with these bit counts:

    acids   LA1 1 bit, LA2 2 bits (literature-only)   A3 3 bits (library-only)
    amines  LN1 3 bits, LN2 1 bit (literature-only)   N3 2 bits (library-only)

Literature-only is by **flat key**: P's flat keys of the role that are not the flat key of a library
compound of the role (LA1, LA2 / LN1, LN2). Library-only: library compounds whose flat key is not in
P family ``all``: A3 and N3 (their only report is under family HATU, which is not read). A1 and A1s
share the flat key a1, which is in P, so neither is library-only; that is what makes this a flat-key
case. ``platepu.score.axes.out_of_fold`` is replaced by the bit count of the block (the first eight
columns, so the appended size column is ignored) and ``MIN_PER_CLASS`` is 1, because three substrates
are too few for the real 5-fold split and the size quartiles. By hand, with that score: acids, the
library-only A3 (3) beats both literature acids (1, 2): AUC 1.0; amines, N3 (2) beats LN2 (1) and
loses to LN1 (3): AUC 0.5. Size is constant within a role, so the adjusted and the with-size AUC
equal the plain one. Mean heavy atoms: validation pairs 15, 15, 19 give 49/3; the library's twelve
sums (15 14 18 / 15 14 18 / 16 15 19 / 19 18 22) give 203/12.
"""

import importlib
import json
import math
import re
import shutil
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from platepu.io import sha256
from platepu.score import axes

REPOSITORY = Path(__file__).parents[1]
AMIDE = "amide_coupling"
BH = "buchwald_hartwig"
BENCH = {AMIDE: "aichemeco", BH: "jacs25"}
ROLES = {AMIDE: ("acid", "amine"), BH: ("electrophile", "amine")}
STD = "std1"
STEM = "u_stem"
N_BITS = 8
COLUMNS = [
    "score_set", "key_a_stereo", "key_b_stereo", "score", "model", "feature_block", "p_width",
    "seed", "config_sha256", "std_version", "licence",
]  # fmt: skip
# The structure columns of the shared validation read (score/sets.py); `condition` is structure,
# read so stage E can check rows per condition label-free. No label is among them.
LABEL_READ = {
    "key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat", "std_version", "licence",
    "condition", "scored",
}  # fmt: skip
PAIR_KEYS = {"key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"}
FLAT = {"A1s": "a1"}
ACIDS = {"A1": [1, 1, 0, 0, 0, 0, 0, 0], "A1s": [1, 1, 0, 0, 0, 0, 0, 0],
         "A2": [0, 0, 1, 1, 0, 0, 0, 0], "A3": [0, 0, 0, 0, 1, 1, 0, 0]}  # fmt: skip
AMINES = {"N1": [1, 1, 0, 0, 0, 0, 0, 0], "N2": [0, 0, 1, 1, 0, 0, 0, 0],
          "N3": [0, 0, 0, 0, 1, 1, 0, 0]}  # fmt: skip
SIZE = {"A1": 8, "A1s": 8, "A2": 9, "A3": 12, "N1": 7, "N2": 6, "N3": 10,
        "LA1": 12, "LA2": 12, "LN1": 10, "LN2": 10}  # fmt: skip
LITERATURE_ONLY = {"acid": ["LA1", "LA2"], "amine": ["LN1", "LN2"]}
LITERATURE_MORGAN = [0, 0, 0, 0, 0, 0, 1, 1]
# morgan_near, a pattern per substrate; the bit counts of the six that matter are in the docstring.
NEAR = {
    "A1": "11110000", "A1s": "11110000", "A2": "11111111", "A3": "00000111",
    "N1": "11100000", "N2": "11111110", "N3": "01000100",
    "LA1": "00000001", "LA2": "00000011", "LN1": "00010101", "LN2": "00100000",
}  # fmt: skip
NEAR_KEY = {tuple(int(bit) for bit in bits): key for key, bits in NEAR.items()}
MEAN_HEAVY_ATOMS = {"validation": 49 / 3, "library": 203 / 12}
# Cheap on purpose (2026-12-01): the real 5 / 500 are pinned in tests/test_baselines_config.py, and
# the tests that count repeats ask for their own.
ADVERSARIAL_YAML = "adversarial:\n  block: morgan_near\n  seed: 20261102\n  repeats: 1\n  resamples: 5\n"
THREE_REPEATS_YAML = "adversarial:\n  block: morgan_near\n  seed: 20261102\n  repeats: 3\n  resamples: 5\n"
SUBCLASS = {"N1": "aniline", "N2": "aliphatic_primary", "N3": "aniline"}
SCORED = [("A1", "N1"), ("A1s", "N1"), ("A2", "N3")]
DRAWS = {
    0: [("A2", "N3"), ("A3", "N3")],
    1: [("A2", "N3"), ("A1s", "N3"), ("A3", "N2")],
}
OVERLAP = {
    "validation": {
        "in_p": {"stereo": 1, "flat": 2},
        "in_u": [
            {"draw": 0, "stereo": 1, "flat": 1},
            {"draw": 1, "stereo": 1, "flat": 1},
        ],
    },
    "library": {
        "in_p": {"stereo": 2, "flat": 3},
        "in_u": [
            {"draw": 0, "stereo": 2, "flat": 2},
            {"draw": 1, "stereo": 3, "flat": 4},
        ],
    },
}
SCORES_YAML = """\
amine_subclass_scores:
  heteroaryl_amine: 0
  aniline: 1
  other: 1
  aliphatic_secondary: 2
  aliphatic_primary: 3
"""
AMIDE_MODELS = ["B0", "B1", "B2", "B4", "B5", "B6", "B7"]
BH_MODELS = ["B0", "B1", "B2", "B7"]


@pytest.fixture(autouse=True)
def cheap_axes(monkeypatch: pytest.MonkeyPatch) -> list[tuple[Any, Any, int]]:
    """``out_of_fold`` as the bit count of the block, and the calls it got: (features, source, seed)."""
    calls: list[tuple[Any, Any, int]] = []

    def bit_count(features: Any, source: Any, seed: int) -> Any:
        calls.append((features.copy(), source.copy(), seed))
        return features[:, :N_BITS].sum(axis=1).astype(np.float64)

    monkeypatch.setattr(axes, "out_of_fold", bit_count)
    monkeypatch.setattr(axes, "MIN_PER_CLASS", 1)
    return calls


@pytest.fixture(autouse=True)
def in_repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Work in tmp_path/repo: the real benchmark and class configs, an empty configs/models/."""
    repo = tmp_path / "repo"
    (repo / "configs" / "models").mkdir(parents=True)
    shutil.copytree(
        REPOSITORY / "configs" / "benchmarks", repo / "configs" / "benchmarks"
    )
    shutil.copytree(REPOSITORY / "configs" / "classes", repo / "configs" / "classes")
    monkeypatch.chdir(repo)


def pair_table(pairs: list[tuple[str, str]]) -> pd.DataFrame:
    """The four pair keys; the flat key is the stereo key in lower case, but for ``FLAT``."""
    return pd.DataFrame(
        {
            "key_a_stereo": [a for a, _ in pairs],
            "key_b_stereo": [b for _, b in pairs],
            "key_a_flat": [FLAT.get(a, a.lower()) for a, _ in pairs],
            "key_b_flat": [FLAT.get(b, b.lower()) for _, b in pairs],
        }
    )


def feature_table(name: str, std: str, subclass_columns: bool) -> pa.Table:
    """Stage F's table of the seven substrates; BH's carries no subclass columns."""
    acid_role, amine_role = ROLES[name]
    literature = [*LITERATURE_ONLY["acid"], *LITERATURE_ONLY["amine"]]
    keys = [*ACIDS, *AMINES, *literature]
    fingerprints = ACIDS | AMINES | {key: LITERATURE_MORGAN for key in literature}
    bits = np.array([fingerprints[key] for key in keys], dtype=np.uint8)
    near = np.array([[int(bit) for bit in NEAR[key]] for key in keys], dtype=np.uint8)
    frame = pd.DataFrame(
        {
            "key_stereo": keys,
            "key_flat": [FLAT.get(key, key.lower()) for key in keys],
            "role": [
                acid_role
                if key in ACIDS or key in LITERATURE_ONLY["acid"]
                else amine_role
                for key in keys
            ],
            "n_heavy_atoms": np.array([SIZE[key] for key in keys], dtype="int16"),
            "licence": "internal",
            "std_version": std,
        }
    )
    if subclass_columns:
        frame["subclass"] = [SUBCLASS.get(key) for key in keys]
        frame["n_heavy_at_2_bonds"] = np.array(
            [i % 3 for i in range(len(keys))], dtype="int16"
        )
        frame["n_ewg_on_ring"] = np.array(
            [i % 2 for i in range(len(keys))], dtype="int16"
        )
    morgan = pa.FixedSizeListArray.from_arrays(pa.array(bits.ravel()), N_BITS)
    morgan_near = pa.FixedSizeListArray.from_arrays(pa.array(near.ravel()), N_BITS)
    return (
        pa.Table.from_pandas(frame, preserve_index=False)
        .append_column("morgan", morgan)
        .append_column("morgan_near", morgan_near)
    )


def paths(root: Path, name: str) -> dict[str, Path]:
    return {
        "positives": root / "positives" / name / "positives.parquet",
        "features": root / "private" / "features" / name / "substrates.parquet",
        "library": root / "private" / "library" / f"{name}.parquet",
        "labels": root / "private" / "benchmarks" / BENCH[name] / "labels.parquet",
        "draw0": root / "unlabeled" / name / STEM / "draw-0.parquet",
        "draw1": root / "unlabeled" / name / STEM / "draw-1.parquet",
    }


def write_inputs(
    root: Path,
    name: str = AMIDE,
    *,
    std: dict[str, str] | None = None,
    validation_licence: str = "open",
    scored_dtype: str = "bool",
    subclass_columns: bool = True,
    positives_licence: str = "open",
    draw_std: str = STD,
) -> None:
    """Every input of one class at the designed paths. ``std`` overrides one table's std_version."""
    std = {key: STD for key in ("positives", "features", "validation", "library")} | (
        std or {}
    )
    where = paths(root, name)
    for path in where.values():
        path.parent.mkdir(parents=True, exist_ok=True)
    acid_role, amine_role = ROLES[name]

    positives = pd.concat(
        [
            pair_table([("A1", "N1"), ("A2", "N2"), ("LA1", "LN1"), ("LA2", "LN2")]).assign(
                family="all", n_reports=[3, 1, 2, 1]
            ),
            pair_table([("A3", "N3")]).assign(family="HATU", n_reports=5),
        ],
        ignore_index=True,
    ).assign(std_version=std["positives"], licence="open")  # fmt: skip
    positives.loc[0, "licence"] = positives_licence  # row 0 is of family all
    positives.to_parquet(where["positives"])
    pq.write_table(
        feature_table(name, std["features"], subclass_columns), where["features"]
    )

    library_rows = [(acid_role, key) for key in ACIDS] + [
        (amine_role, key) for key in AMINES
    ]
    pd.DataFrame(
        {
            "role": [role for role, _ in library_rows],
            "key_stereo": [key for _, key in library_rows],
            "key_flat": [FLAT.get(key, key.lower()) for _, key in library_rows],
            "smiles": "CC",
            "std_version": std["library"],
            "licence": "internal",
        }
    ).to_parquet(where["library"])

    rows = [*SCORED, *SCORED, ("NO_A", "NO_B")]
    labels = pair_table(rows).assign(
        licence="open",
        std_version=std["validation"],
        substrate_a="CC(=O)O",
        substrate_b="NCc1ccccc1",
        condition=["c1"] * 3 + ["c2"] * 3 + ["c1"],
        label=[True, False, True, False, True, False, True],
        conversion_mean=[5.0 + i for i in range(7)],
    )
    labels.loc[0, "licence"] = validation_licence
    scored = [True] * 6 + [False]
    labels["scored"] = (
        scored
        if scored_dtype == "bool"
        else pd.array(scored[:-1] + [None], dtype="boolean")
    )
    labels.to_parquet(where["labels"])

    for draw in (0, 1):
        pair_table(DRAWS[draw]).assign(
            n_draws=1, std_version=draw_std if draw else STD, licence="open"
        ).to_parquet(where[f"draw{draw}"])


def write_config(
    name: str = AMIDE,
    models: list[str] | None = None,
    extra: str = "",
    draws: int | None = 2,
    adversarial: str = ADVERSARIAL_YAML,
    p_width: str = "all",
) -> Path:
    """The baselines config and the stage U config it names (``draws`` None: no U config)."""
    if draws is not None:
        Path(f"configs/models/{STEM}.yml").write_text(
            f"draws: {draws}\n", encoding="utf-8"
        )
    models = models or (AMIDE_MODELS if name == AMIDE else BH_MODELS)
    has_subclass = any(model in ("B4", "B5", "B6") for model in models)
    path = Path("configs/models") / f"baselines_{name}.yml"
    path.write_text(
        f"model: baselines\nseed: 7\nmodels: [{', '.join(models)}]\n"
        f"unlabeled: {STEM}\n"
        + (SCORES_YAML if has_subclass else "")
        + adversarial
        + f"p_width: {p_width}\n"
        + extra,
        encoding="utf-8",
    )
    return path


def run(root: Path, name: str = AMIDE, validation: str | None = None) -> Path:
    """Run the script (imported here, see the module docstring); return the table it writes."""
    module = importlib.import_module("score_baselines")
    module.main([name, str(root), "--validation", validation or BENCH[name]])
    return root / "private" / "scores" / name / "baselines.parquet"


def setup_and_run(
    tmp_path: Path, name: str = AMIDE, models: list[str] | None = None, **options: Any
) -> tuple[Path, Path]:
    """Inputs plus config, then the run: ``(root, table path)``."""
    root = tmp_path / "derived"
    write_inputs(root, name, **options)
    write_config(name, models)
    return root, run(root, name)


def read_report(table: Path) -> dict[str, Any]:
    return json.loads(table.with_suffix(".report.json").read_text(encoding="utf-8"))


def score_of(
    frame: pd.DataFrame, model: str, score_set: str, pair: tuple[str, str]
) -> float:
    row = frame[
        (frame["model"] == model)
        & (frame["score_set"] == score_set)
        & (frame["key_a_stereo"] == pair[0])
        & (frame["key_b_stereo"] == pair[1])
    ]
    assert len(row) == 1
    return float(row["score"].iloc[0])


def test_the_table_lands_under_private_with_s1s_eleven_columns_in_order(
    tmp_path: Path,
) -> None:
    root, table = setup_and_run(tmp_path)
    assert table == root / "private" / "scores" / AMIDE / "baselines.parquet"
    read = pq.read_table(table)
    assert read.column_names == COLUMNS
    assert read.schema.field("score").type == pa.float32()
    assert table.with_suffix(".report.json").exists()
    assert not (root / "scores").exists()


def test_the_models_are_the_configs_in_the_configs_order(tmp_path: Path) -> None:
    _, table = setup_and_run(tmp_path)
    assert list(pd.read_parquet(table)["model"].drop_duplicates()) == AMIDE_MODELS


def test_a_model_the_config_does_not_list_is_not_run(tmp_path: Path) -> None:
    """Only B7 and B0, in that order: no B1, no subclass baseline, no B2."""
    _, table = setup_and_run(tmp_path, models=["B7", "B0"])
    assert list(pd.read_parquet(table)["model"].drop_duplicates()) == ["B7", "B0"]


def test_every_model_scores_three_validation_pairs_and_twelve_library_pairs(
    tmp_path: Path,
) -> None:
    _, table = setup_and_run(tmp_path)
    frame = pd.read_parquet(table)
    counts = frame.groupby(["model", "score_set"]).size()
    assert (counts.xs("validation", level="score_set") == 3).all()
    assert (counts.xs("library", level="score_set") == 12).all()
    assert len(frame) == 7 * 15


def test_validation_rows_are_the_distinct_scored_pairs_and_the_unscored_row_is_absent(
    tmp_path: Path,
) -> None:
    _, table = setup_and_run(tmp_path, models=["B7"])
    frame = pd.read_parquet(table)
    validation = frame[frame["score_set"] == "validation"]
    pairs = list(
        zip(validation["key_a_stereo"], validation["key_b_stereo"], strict=True)
    )
    assert sorted(pairs) == sorted(SCORED)
    assert "NO_A" not in set(frame["key_a_stereo"])


def test_the_library_is_the_full_cross_product_and_a_pair_in_p_is_scored(
    tmp_path: Path,
) -> None:
    _, table = setup_and_run(tmp_path, models=["B7"])
    frame = pd.read_parquet(table)
    library = frame[frame["score_set"] == "library"]
    pairs = list(zip(library["key_a_stereo"], library["key_b_stereo"], strict=True))
    assert len(pairs) == len(set(pairs)) == 12
    assert ("A1", "N1") in pairs
    assert {a for a, _ in pairs} == set(ACIDS)
    assert {b for _, b in pairs} == set(AMINES)


def test_b2_runs_at_width_all_on_morgan_and_every_other_model_has_null_columns(
    tmp_path: Path,
) -> None:
    _, table = setup_and_run(tmp_path)
    frame = pd.read_parquet(table)
    b2 = frame[frame["model"] == "B2"]
    assert set(b2["p_width"]) == {"all"}
    assert set(b2["feature_block"]) == {"morgan"}
    rest = frame[frame["model"] != "B2"]
    assert rest["p_width"].isna().all()
    assert rest["feature_block"].isna().all()


def test_seed_config_hash_and_std_version_are_stamped_on_every_row(
    tmp_path: Path,
) -> None:
    _, table = setup_and_run(tmp_path)
    frame = pd.read_parquet(table)
    assert set(frame["seed"]) == {7}
    assert set(frame["config_sha256"]) == {
        sha256(Path("configs/models/baselines_amide_coupling.yml"))
    }
    assert set(frame["std_version"]) == {STD}


def test_b7_scores_minus_the_heavy_atoms_of_the_pair(tmp_path: Path) -> None:
    """(A1, N1) = 8 + 7 = 15 heavy atoms, (A2, N3) = 9 + 10 = 19."""
    _, table = setup_and_run(tmp_path, models=["B7"])
    frame = pd.read_parquet(table)
    assert score_of(frame, "B7", "validation", ("A1", "N1")) == -15.0
    assert score_of(frame, "B7", "validation", ("A2", "N3")) == -19.0


def test_b1_counts_reports_of_family_all_only(tmp_path: Path) -> None:
    """(A1, N1) has 3 reports on each side: 2 ln 4. (A3, N3) is reported only under family HATU
    (5 reports), which is not read, so it scores 0. (A1s, N1) shares the flat keys of (A1, N1)."""
    _, table = setup_and_run(tmp_path, models=["B1"])
    frame = pd.read_parquet(table)
    both = 2 * math.log(4)
    assert score_of(frame, "B1", "library", ("A1", "N1")) == pytest.approx(
        both, rel=1e-6
    )
    assert score_of(frame, "B1", "library", ("A1s", "N1")) == pytest.approx(
        both, rel=1e-6
    )
    assert score_of(frame, "B1", "library", ("A3", "N3")) == 0.0


def test_b2_is_one_for_a_pair_in_p_and_ignores_the_other_family(tmp_path: Path) -> None:
    """(A1, N1) and (A2, N2) are in P: 1. (A1s, N1) has identical fingerprints: 1. (A2, N3) and
    (A3, N3) are far from every pair of family all: 0, though (A3, N3) is a HATU positive."""
    _, table = setup_and_run(tmp_path, models=["B2"])
    frame = pd.read_parquet(table)
    assert score_of(frame, "B2", "library", ("A1", "N1")) == 1.0
    assert score_of(frame, "B2", "library", ("A2", "N2")) == 1.0
    assert score_of(frame, "B2", "validation", ("A1s", "N1")) == 1.0
    assert score_of(frame, "B2", "validation", ("A2", "N3")) == 0.0
    assert score_of(frame, "B2", "library", ("A3", "N3")) == 0.0


def test_b4_scores_the_amine_subclass_from_the_config(tmp_path: Path) -> None:
    """N2 is aliphatic_primary (3), N1 and N3 are anilines (1)."""
    _, table = setup_and_run(tmp_path, models=["B4"])
    frame = pd.read_parquet(table)
    assert score_of(frame, "B4", "library", ("A3", "N2")) == 3.0
    assert score_of(frame, "B4", "library", ("A3", "N1")) == 1.0


def test_buchwald_hartwig_runs_four_models_and_no_subclass_baseline(
    tmp_path: Path,
) -> None:
    """The BH config lists B0, B1, B2, B7; its F table has no subclass columns, and the run works."""
    root, table = setup_and_run(tmp_path, BH, subclass_columns=False)
    frame = pd.read_parquet(table)
    assert table == root / "private" / "scores" / BH / "baselines.parquet"
    assert list(frame["model"].drop_duplicates()) == BH_MODELS
    assert not {"B4", "B5", "B6"} & set(frame["model"])
    assert len(frame) == 4 * 15
    assert set(frame["score_set"]) == {"validation", "library"}


def test_buchwald_hartwig_config_naming_a_subclass_baseline_raises(
    tmp_path: Path,
) -> None:
    """BH has no amine subclasses (item 7): B4 over an F table without them stops the run, naming
    the subclass, and nothing is written."""
    root = tmp_path / "derived"
    write_inputs(root, BH, subclass_columns=False)
    write_config(BH, ["B0", "B4"])
    with pytest.raises(ValueError, match="(?i)subclass"):
        run(root, BH)
    assert not (root / "private" / "scores").exists()


def test_validation_is_required(tmp_path: Path) -> None:
    root = tmp_path / "derived"
    write_inputs(root)
    write_config()
    module = importlib.import_module("score_baselines")
    with pytest.raises(SystemExit) as refused:
        module.main([AMIDE, str(root)])
    assert refused.value.code == 2


def test_a_test_set_name_is_refused_before_any_table_is_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """chemlex.yml says split: test: refused by io.benchmark_labels before a parquet is opened."""
    root = tmp_path / "derived"
    write_inputs(root)
    write_config()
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
        run(root, validation="chemlex")
    assert reads == []
    assert not (root / "private" / "scores").exists()


def test_a_scored_column_that_is_not_bool_raises(tmp_path: Path) -> None:
    root = tmp_path / "derived"
    write_inputs(root, scored_dtype="nullable")
    write_config()
    with pytest.raises(ValueError, match="scored"):
        run(root)
    assert not (root / "private" / "scores").exists()


def test_the_label_table_is_read_with_exactly_the_seven_structure_columns(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """No label and no conversion enters the process, though the table holds both."""
    root = tmp_path / "derived"
    write_inputs(root)
    write_config()
    labels = paths(root, AMIDE)["labels"]
    assert {"label", "conversion_mean"} <= set(pq.read_schema(labels).names)
    seen: list[Any] = []
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def pandas_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        if str(path) == str(labels):
            seen.append(kwargs.get("columns"))
        return real_pandas(path, *args, **kwargs)

    def arrow_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        if str(path) == str(labels):
            seen.append(kwargs.get("columns"))
        return real_arrow(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", pandas_spy)
    monkeypatch.setattr(pq, "read_table", arrow_spy)
    run(root)
    assert len(seen) == 1
    assert seen[0] is not None
    assert set(seen[0]) == LABEL_READ
    assert len(seen[0]) == len(LABEL_READ)


def test_each_u_draw_is_read_with_the_four_key_columns_and_std_version(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The draw files hold n_draws, std_version and licence as the real ones do; S1 asks for the
    keys and std_version, not n_draws or licence."""
    root = tmp_path / "derived"
    write_inputs(root)
    write_config()
    draws = {str(paths(root, AMIDE)[f"draw{i}"]): [] for i in (0, 1)}
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def pandas_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        if str(path) in draws:
            draws[str(path)].append(kwargs.get("columns"))
        return real_pandas(path, *args, **kwargs)

    def arrow_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        if str(path) in draws:
            draws[str(path)].append(kwargs.get("columns"))
        return real_arrow(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", pandas_spy)
    monkeypatch.setattr(pq, "read_table", arrow_spy)
    run(root)
    for path, seen in draws.items():
        assert len(seen) == 1, path
        assert seen[0] is not None, path
        assert set(seen[0]) == PAIR_KEYS | {"std_version"}, path


def test_a_label_cannot_reach_the_table_or_the_report(tmp_path: Path) -> None:
    """Two runs whose label tables differ only in label and conversion_mean agree on everything."""
    results = []
    for name, flip in (("one", False), ("two", True)):
        case = tmp_path / name
        case.mkdir()
        root = case / "derived"
        write_inputs(root)
        write_config()
        labels_file = paths(root, AMIDE)["labels"]
        labels = pd.read_parquet(labels_file)
        labels["label"] = labels["label"] != flip
        labels["conversion_mean"] = labels["conversion_mean"] * (7 if flip else 1)
        labels.to_parquet(labels_file)
        results.append(run(root))
    first, second = (pd.read_parquet(table) for table in results)
    pd.testing.assert_frame_equal(first, second)
    assert not {"label", "conversion_mean"} & set(first.columns)
    for table in results:
        text = table.with_suffix(".report.json").read_text(encoding="utf-8")
        assert "conversion_mean" not in text
        assert '"label"' not in text


def test_validation_rows_carry_the_strictest_licence_of_the_scored_rows_and_the_library_internal(
    tmp_path: Path,
) -> None:
    """One noncommercial scored row makes the validation score rows noncommercial (ADR 009); the
    library cross product is internal (ADR 004). Read, not written by the script."""
    _, table = setup_and_run(tmp_path, validation_licence="noncommercial")
    frame = pd.read_parquet(table)
    by_set = frame.groupby("score_set")["licence"].agg(set).to_dict()
    assert by_set == {"validation": {"noncommercial"}, "library": {"internal"}}


def test_open_inputs_leave_validation_open_and_the_library_internal(
    tmp_path: Path,
) -> None:
    _, table = setup_and_run(tmp_path)
    frame = pd.read_parquet(table)
    by_set = frame.groupby("score_set")["licence"].agg(set).to_dict()
    assert by_set == {"validation": {"open"}, "library": {"internal"}}


@pytest.mark.parametrize("where", ["positives", "features", "validation", "library"])
def test_a_mixed_std_version_raises_naming_it(tmp_path: Path, where: str) -> None:
    """One standardisation for P, F, the validation rows and the library (CLAUDE.md §6)."""
    root = tmp_path / "derived"
    write_inputs(root, std={where: "std2"})
    write_config()
    with pytest.raises(ValueError, match="std_version"):
        run(root)
    assert not (root / "private" / "scores").exists()


@pytest.mark.parametrize(
    "missing", ["positives", "features", "library", "labels", "draw0", "draw1"]
)
def test_a_missing_input_raises_naming_it(tmp_path: Path, missing: str) -> None:
    """Delete one input; the error carries the path looked for. A missing U draw is one of them:
    the report counts against every draw the config names."""
    root = tmp_path / "derived"
    write_inputs(root)
    write_config()
    target = paths(root, AMIDE)[missing]
    target.unlink()
    with pytest.raises((FileNotFoundError, ValueError), match=re.escape(str(target))):
        run(root)
    assert not (root / "private" / "scores").exists()


def test_report_counts_rows_and_ties_per_model_and_set(tmp_path: Path) -> None:
    """rows_in: 4 positives of family all (not the 5 in the file), 3 validation pairs, 12 library
    pairs, 11 substrates. rows_out is the table (105).

    ties[model][score_set] = {n_distinct_scores, largest_tie}. B7 on the validation pairs: sizes
    15, 15, 19, so 2 distinct values and a tie of 2. On the library: sums 15, 14, 18 / 15, 14, 18 /
    16, 15, 19 / 19, 18, 22 give 14 x2, 15 x3, 16, 18 x3, 19 x2, 22: 6 distinct, largest tie 3."""
    _, table = setup_and_run(tmp_path)
    report = read_report(table)
    assert report["rows_in"] == {
        "positives": 4, "validation": 3, "library": 12, "substrates": 11,
    }  # fmt: skip
    assert report["rows_out"] == len(pd.read_parquet(table)) == 105
    assert set(report["ties"]) == set(AMIDE_MODELS)
    assert report["ties"]["B7"]["validation"] == {
        "n_distinct_scores": 2,
        "largest_tie": 2,
    }
    assert report["ties"]["B7"]["library"] == {"n_distinct_scores": 6, "largest_tie": 3}
    assert set(report["ties"]["B0"]["library"]) == {"n_distinct_scores", "largest_tie"}


def test_report_counts_scored_pairs_in_p_and_in_each_u_draw(tmp_path: Path) -> None:
    """Item 13, worked out by hand (see the module docstring for the rows).

    Each count is of scored pairs (rows of the set) whose key pair is found, so a flat count can
    exceed the stereo count, as the design's 2,375 stereo and 2,922 flat library pairs in P do.

    P: validation (A1, N1) stereo; flat adds (A1s, N1). Library: stereo (A1, N1), (A2, N2); flat adds
    (A1s, N1). The HATU row (A3, N3) would add one to the library and is not read.
    U draw 1 on the library: (A2, N3), (A1s, N3), (A3, N2) are 3 stereo pairs and, with (A1, N3)
    sharing the flat pair of (A1s, N3), 4 flat pairs."""
    _, table = setup_and_run(tmp_path)
    assert read_report(table)["overlap"] == OVERLAP


def test_report_hashes_the_baselines_config_the_class_config_the_benchmark_config_and_the_labels(
    tmp_path: Path,
) -> None:
    root, table = setup_and_run(tmp_path)
    report = read_report(table)
    config = Path("configs/models/baselines_amide_coupling.yml")
    class_config = Path(f"configs/classes/{AMIDE}.yml")
    bench_config = Path(f"configs/benchmarks/{BENCH[AMIDE]}.yml")
    for path in (config, class_config, bench_config):
        assert report["configs"][str(path)] == sha256(path)
    labels = paths(root, AMIDE)["labels"]
    assert report["labels"] == {
        "path": str(labels.relative_to(root)),
        "sha256": sha256(labels),
    }


def test_two_runs_give_identical_tables_and_reports(tmp_path: Path) -> None:
    """Same inputs, same config, two roots: equal tables, reports equal but for written_at."""
    write_config()
    tables = []
    for name in ("first", "second"):
        root = tmp_path / name
        write_inputs(root)
        tables.append(run(root))
    first, second = (pd.read_parquet(table) for table in tables)
    pd.testing.assert_frame_equal(first, second)
    reports = [read_report(table) for table in tables]
    for report in reports:
        report.pop("written_at")
    assert reports[0] == reports[1]


def test_the_number_of_draws_is_the_stage_u_configs_not_the_baselines(
    tmp_path: Path,
) -> None:
    """U config says draws: 1, so draw 1 is never read (here it does not even exist)."""
    root = tmp_path / "derived"
    write_inputs(root)
    write_config(draws=1)
    paths(root, AMIDE)["draw1"].unlink()
    report = read_report(run(root))
    assert [entry["draw"] for entry in report["overlap"]["validation"]["in_u"]] == [0]


def test_a_missing_stage_u_config_raises_naming_its_path(tmp_path: Path) -> None:
    root = tmp_path / "derived"
    write_inputs(root)
    write_config(draws=None)
    with pytest.raises(
        (FileNotFoundError, ValueError), match=re.escape(f"configs/models/{STEM}.yml")
    ):
        run(root)
    assert not (root / "private" / "scores").exists()


def test_a_draw_on_another_std_version_raises_naming_it(tmp_path: Path) -> None:
    root = tmp_path / "derived"
    write_inputs(root, draw_std="std2")
    write_config()
    with pytest.raises(ValueError, match="std_version"):
        run(root)
    assert not (root / "private" / "scores").exists()


def test_report_hashes_the_positives_and_the_features_it_read(tmp_path: Path) -> None:
    root, table = setup_and_run(tmp_path)
    report = read_report(table)
    where = paths(root, AMIDE)
    assert report["positives_sha256"] == sha256(where["positives"])
    assert report["features_sha256"] == sha256(where["features"])


def test_a_noncommercial_positive_widens_the_validation_licence_but_not_the_internal_library(
    tmp_path: Path,
) -> None:
    """The scores are read against P, so each set's licence is the strictest of the set and P.
    Computed with strictest_licence; the library is internal and stays the strictest."""
    from platepu.io import strictest_licence

    _, table = setup_and_run(tmp_path, positives_licence="noncommercial")
    by_set = pd.read_parquet(table).groupby("score_set")["licence"].agg(set).to_dict()
    assert by_set == {
        "validation": {strictest_licence(["open", "noncommercial"])},
        "library": {strictest_licence(["internal", "noncommercial"])},
    }
    assert by_set["validation"] == {"noncommercial"}


def test_report_binds_the_table_it_wrote_by_table_sha256(tmp_path: Path) -> None:
    """Stage E refuses a table whose bytes are not the ones the report was written for."""
    _, table = setup_and_run(tmp_path)
    assert read_report(table)["table_sha256"] == sha256(table)


def test_report_lists_the_hash_of_each_u_draw_file_in_draw_order(
    tmp_path: Path,
) -> None:
    """The U generation S1 read for the overlap: draw 0 then draw 1, each by io.sha256."""
    root, table = setup_and_run(tmp_path)
    where = paths(root, AMIDE)
    assert read_report(table)["unlabeled_sha256"] == [
        sha256(where["draw0"]),
        sha256(where["draw1"]),
    ]


@pytest.mark.parametrize("which", ["features", "draw1", "library", "labels"])
def test_an_input_rewritten_while_the_run_reads_it_raises_and_writes_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, which: str
) -> None:
    """Codex re-check, 2026-12-01: S1's reported hashes must name the bytes the scores and the
    overlap came from. The hashes are taken before the reads and checked after; a file rebuilt
    while it is read stops the run. The library and the labels are read through ``score.sets``
    and ``io.read_table``, so the hook sits where every reader ends: ``pd.read_parquet``.
    Added 2026-12-01 (pr-reviewer): the library and the labels, which were not hashed."""
    root = tmp_path / "derived"
    write_inputs(root)
    write_config()
    target = paths(root, AMIDE)[which]
    real_read_parquet = pd.read_parquet
    done: list[bool] = []

    def read_then_rebuild(path: Any, *args: Any, **kwargs: Any) -> Any:
        table = real_read_parquet(path, *args, **kwargs)
        if str(path) == str(target) and not done:
            done.append(True)
            whole = pq.read_table(target)
            pq.write_table(whole.replace_schema_metadata({"touched": "yes"}), target)
        return table

    monkeypatch.setattr(pd, "read_parquet", read_then_rebuild)
    with pytest.raises(ValueError, match="changed while the run read it"):
        run(root)
    assert done == [True]
    assert not (root / "private" / "scores").exists()


def test_report_hashes_the_library_it_read(tmp_path: Path) -> None:
    root, table = setup_and_run(tmp_path)
    assert read_report(table)["library_sha256"] == sha256(paths(root, AMIDE)["library"])


# --- piece D2: mean heavy atoms and the adversarial AUC ---------------------------------------


def test_report_gives_the_mean_heavy_atoms_of_each_scored_set(tmp_path: Path) -> None:
    """Validation pairs 15, 15, 19: 49/3. Library, twelve sums: 203/12. Only these two sets."""
    _, table = setup_and_run(tmp_path)
    mean = read_report(table)["mean_heavy_atoms"]
    assert set(mean) == {"validation", "library"}
    assert mean["validation"] == pytest.approx(MEAN_HEAVY_ATOMS["validation"])
    assert mean["library"] == pytest.approx(MEAN_HEAVY_ATOMS["library"])


def test_the_feature_table_is_read_with_the_morgan_near_column(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = tmp_path / "derived"
    write_inputs(root)
    write_config()
    features = str(paths(root, AMIDE)["features"])
    seen: list[Any] = []
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def pandas_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        if str(path) == features:
            seen.append(kwargs.get("columns"))
        return real_pandas(path, *args, **kwargs)

    def arrow_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        if str(path) == features:
            seen.append(kwargs.get("columns"))
        return real_arrow(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", pandas_spy)
    monkeypatch.setattr(pq, "read_table", arrow_spy)
    run(root)
    assert seen
    assert all(columns is not None and "morgan_near" in columns for columns in seen)
    assert all("morgan" in columns and "n_heavy_atoms" in columns for columns in seen)


def population(call: tuple[Any, Any, int]) -> dict[str, int]:
    """Which substrate went in with which label: rows are found by their morgan_near bits."""
    features, source, _ = call
    return {
        NEAR_KEY[tuple(int(bit) for bit in row[:N_BITS])]: int(label)
        for row, label in zip(features, source, strict=True)
    }


def calls_of(calls: list[tuple[Any, Any, int]], keys: set[str]) -> list[Any]:
    return [call for call in calls if set(population(call)) == keys]


def test_adversarial_sets_literature_only_substrates_against_library_only_ones(
    tmp_path: Path, cheap_axes: list[tuple[Any, Any, int]]
) -> None:
    """Acids: LA1, LA2 (in P, not in the library) are 0; A3 (in the library, its only report under
    family HATU) is 1. A1, A1s and A2 are in both, so they are in neither. Likewise for amines."""
    setup_and_run(tmp_path)
    assert len(cheap_axes) == 4  # 2 roles x 1 repeat x (block, block + size)
    acid_calls = calls_of(cheap_axes, {"LA1", "LA2", "A3"})
    amine_calls = calls_of(cheap_axes, {"LN1", "LN2", "N3"})
    assert len(acid_calls) == len(amine_calls) == 2
    assert all(population(call) == {"LA1": 0, "LA2": 0, "A3": 1} for call in acid_calls)
    assert all(
        population(call) == {"LN1": 0, "LN2": 0, "N3": 1} for call in amine_calls
    )


def test_a_library_compound_whose_flat_key_is_in_p_is_not_library_only(
    tmp_path: Path, cheap_axes: list[tuple[Any, Any, int]]
) -> None:
    """A1s is a stereo variant of A1 (flat key a1, in P): the comparison is on flat keys."""
    setup_and_run(tmp_path)
    assert not any("A1s" in population(call) for call in cheap_axes)


def test_adversarial_uses_seed_plus_repeat_and_adds_the_heavy_atom_column(
    tmp_path: Path, cheap_axes: list[tuple[Any, Any, int]]
) -> None:
    """Repeat r uses seed 20261102 + r; the second matrix is the block plus n_heavy_atoms / 30
    (12 for the acids, 10 for the amines), the scaling of axes.with_size."""
    root = tmp_path / "derived"
    write_inputs(root)
    write_config(adversarial=THREE_REPEATS_YAML)
    run(root)
    for keys, size in (({"LA1", "LA2", "A3"}, 12), ({"LN1", "LN2", "N3"}, 10)):
        role_calls = calls_of(cheap_axes, keys)
        plain = [call for call in role_calls if call[0].shape[1] == N_BITS]
        sized = [call for call in role_calls if call[0].shape[1] == N_BITS + 1]
        expected = [20261102 + repeat for repeat in range(3)]
        assert sorted(call[2] for call in plain) == expected
        assert sorted(call[2] for call in sized) == expected
        for features, _, _ in sized:
            assert np.allclose(features[:, -1], size / 30)


def test_adversarial_settings_come_from_the_config(
    tmp_path: Path, cheap_axes: list[tuple[Any, Any, int]]
) -> None:
    root = tmp_path / "derived"
    write_inputs(root)
    write_config(
        adversarial="adversarial:\n  block: morgan_near\n  seed: 5\n  repeats: 2\n  resamples: 9\n"
    )
    run(root)
    assert len(cheap_axes) == 8  # 2 roles x 2 repeats x 2 matrices
    assert sorted({call[2] for call in cheap_axes}) == [5, 6]


def test_report_gives_the_adversarial_auc_per_role_by_hand(tmp_path: Path) -> None:
    """Acids AUC 1.0, amines 0.5 (see the docstring); sizes are constant in a role, so the
    size-adjusted and with-size AUC equal them. Counts: 2 literature-only and 1 library-only each."""
    _, table = setup_and_run(tmp_path)
    adversarial = read_report(table)["adversarial"]
    assert list(adversarial) == ["acid", "amine"]
    keys = {"auc", "adjusted_auc", "with_size_auc", "ci_low", "ci_high",
            "n_literature", "n_library"}  # fmt: skip
    for role, auc in (("acid", 1.0), ("amine", 0.5)):
        result = adversarial[role]
        assert set(result) == keys
        for name in ("auc", "adjusted_auc", "with_size_auc"):
            assert result[name] == pytest.approx(auc)
        assert 0.0 <= result["ci_low"] <= result["ci_high"] <= 1.0
        assert (result["n_literature"], result["n_library"]) == (2, 1)


def test_buchwald_hartwig_adversarial_is_keyed_by_its_two_roles(
    tmp_path: Path, cheap_axes: list[tuple[Any, Any, int]]
) -> None:
    _, table = setup_and_run(tmp_path, BH, subclass_columns=False)
    adversarial = read_report(table)["adversarial"]
    assert list(adversarial) == ["electrophile", "amine"]
    assert adversarial["electrophile"]["auc"] == pytest.approx(1.0)
    assert adversarial["amine"]["auc"] == pytest.approx(0.5)
    assert len(cheap_axes) == 4


# ADR 053 item 4 (2026-12-04): ``p_width`` of the S1 config is the family B1 and B2 read and the
# value B2 stamps. Fixture P: four rows of family all, (A3, N3) of family HATU (5 reports).
# By hand, B1 on library (A1, N1): width all 2 ln 4, width HATU 0; on (A3, N3): all 0, HATU 2 ln 6.


def run_at_width(
    tmp_path: Path, width: str, models: list[str], monkeypatch: pytest.MonkeyPatch
) -> pd.DataFrame:
    """Run S1 at one width. Family HATU gets a second pair (LA1, LN1), outside the library: without a
    literature-only substrate the provenance guard refuses the run (a ValueError naming both counts).
    The size-adjusted AUC is stubbed, as the 3-substrate fixture leaves no size quartile with both
    classes."""
    monkeypatch.setattr(axes, "size_adjusted_auc", lambda scores, source, size: 0.5)
    root = tmp_path / "derived"
    write_inputs(root)
    where = paths(root, AMIDE)["positives"]
    literature_pair = pair_table([("LA1", "LN1")]).assign(
        family="HATU", n_reports=1, std_version=STD, licence="open"
    )
    pd.concat([pd.read_parquet(where), literature_pair], ignore_index=True).to_parquet(
        where
    )
    write_config(models=models, p_width=width)
    return pd.read_parquet(run(root))


def test_width_all_gives_the_baselines_the_family_all_positives(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    frame = run_at_width(tmp_path, "all", ["B1", "B2"], monkeypatch)
    assert score_of(frame, "B1", "library", ("A1", "N1")) == pytest.approx(
        2 * math.log(4), rel=1e-6
    )
    assert score_of(frame, "B1", "library", ("A3", "N3")) == 0.0
    assert score_of(frame, "B2", "library", ("A3", "N3")) == 0.0


def test_a_condition_width_gives_the_baselines_that_family_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """At HATU the one positive is (A3, N3); the four family-all pairs are not read."""
    frame = run_at_width(tmp_path, "HATU", ["B1", "B2"], monkeypatch)
    assert score_of(frame, "B1", "library", ("A3", "N3")) == pytest.approx(
        2 * math.log(6), rel=1e-6
    )
    assert score_of(frame, "B1", "library", ("A1", "N1")) == 0.0
    assert score_of(frame, "B2", "library", ("A3", "N3")) == 1.0
    assert score_of(frame, "B2", "library", ("A1", "N1")) == 0.0


def test_b2_rows_carry_the_configured_width_and_the_others_null(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    frame = run_at_width(tmp_path, "HATU", ["B0", "B1", "B2", "B7"], monkeypatch)
    assert set(frame[frame["model"] == "B2"]["p_width"]) == {"HATU"}
    assert frame[frame["model"] != "B2"]["p_width"].isna().all()


def test_a_width_with_no_positive_rows_raises_naming_it_and_writes_nothing(
    tmp_path: Path,
) -> None:
    root = tmp_path / "derived"
    write_inputs(root)
    write_config(models=["B1", "B2"], p_width="NO_SUCH_FAMILY")
    with pytest.raises(
        ValueError, match="p_width 'NO_SUCH_FAMILY' names a family with no rows"
    ):
        run(root)
    assert not (root / "private" / "scores").exists()

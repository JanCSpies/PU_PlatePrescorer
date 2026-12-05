"""Tests for scripts/score_pu.py, the stage S2a entry point, on tiny hand-written rows in a tmp root.

Written in October 2026 for one table per config; rewritten 2026-12-01, BEFORE the code, to the
per-draw interface of docs/design/modeling.md "Stage S at full scale" items 3 and 4 (ADR 051):
``score_pu.py NAME ROOT --config PATH --draw I`` reads draw I of U from
``unlabeled/NAME/<stem>/draw-I.parquet``, writes ``pu/NAME/<config stem>/draw-I.negatives.parquet`` and
stamps ``draw`` and the sha256 of the P, F and draw files it read on every row. The chemistry (spies,
threshold, flags) is tested in tests/test_score_pu.py; here only the script's own work is pinned:
which files it reads, which columns, where it writes, what the report says, and what it refuses.

Every row is made up (open, hand-written; no Chemlex, Pistachio or inventory row). The builders are
this file's own, in the shape of tests/test_score_pu.py: "P-like" substrates share one fingerprint,
"odd" ones share another, so a pair of odd substrates looks like no positive. The config is a real
YAML written into ``tmp_path`` and read by ``load_pu_config``, because reading it is part of the job.

Fixture sizes: 8 positives of width ``all`` (0.25 of them is 2 spies) plus 4 positives of another
family that the script must not read, 8 unlabeled pairs in draw 0 and 7 in draw 1 (the draws differ,
so a draw read in place of another shows), so the draw-0 table holds 8 + 2 = 10 rows.
"""

import hashlib
import importlib
import itertools
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from score_pu import main as score_pu

from platepu.io import sha256
from platepu.score.pu_config import config_sha256, load_pu_config

CLASS = "amide_coupling"
STD = "std1"
OTHER_FAMILY = "HATU_DIPEA_DMF"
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
P_LIKE_ACID = [1, 1, 0, 0, 0, 0, 0, 0]
P_LIKE_AMINE = [0, 0, 1, 1, 0, 0, 0, 0]
ODD_ACID = [0, 0, 0, 0, 1, 1, 0, 0]
ODD_AMINE = [0, 0, 0, 0, 0, 0, 1, 1]
TABLE_COLUMNS = [
    "key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat",
    "in_p", "weight", "fold", "spy_score", "reliable_negative", "threshold",
    "model", "feature_block", "seed", "config_sha256", "std_version", "licence",
]  # fmt: skip
HASH_COLUMNS = ["positives_sha256", "features_sha256", "unlabeled_sha256"]
HEX64 = re.compile(r"[0-9a-f]{64}")
U_ROWS = {0: 8, 1: 7}

CONFIG_YAML = """\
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


def substrate_table() -> pa.Table:
    """Eight P-like and four odd substrates as today's stage F writes them: the eleven columns of
    ``TABLE_COLUMNS`` and ``morgan_near`` as fixed_size_list<uint8>[2048].

    The eight bits that decide the fixture sit at the start of the 2048; the rest are zero, which no
    split can use, so the scores are those of an 8-bit fingerprint. Only the P-like substrates are
    in P; none is in the library.
    """
    rows = (
        [("acid", f"PA{i}", P_LIKE_ACID, 20) for i in range(4)]
        + [("amine", f"PN{i}", P_LIKE_AMINE, 10) for i in range(4)]
        + [("acid", f"OA{i}", ODD_ACID, 10) for i in range(2)]
        + [("amine", f"ON{i}", ODD_AMINE, 5) for i in range(2)]
    )
    bits = np.zeros((len(rows), NEAR_BITS), dtype=np.uint8)
    bits[:, :N_BITS] = [row[2] for row in rows]
    frame = pd.DataFrame(
        {
            "key_stereo": [row[1] for row in rows],
            "key_flat": [row[1].lower() for row in rows],
            "role": [row[0] for row in rows],
            "smiles": "CC",
            "n_smiles": 1,
            "std_version": STD,
            "licence": "open",
            "in_positives": [row[1].startswith("P") for row in rows],
            "in_library": False,
            "n_heavy_atoms": np.array([row[3] for row in rows], dtype="int16"),
        }
    )
    near = pa.FixedSizeListArray.from_arrays(pa.array(bits.ravel()), NEAR_BITS)
    return pa.Table.from_pandas(frame, preserve_index=False).append_column(
        "morgan_near", near
    )


def unlabeled_path(root: Path, draw: int, stem: str = "u_stem") -> Path:
    """Where draw ``draw`` of U lives, written out in full so the test pins the layout."""
    return root / "unlabeled" / CLASS / stem / f"draw-{draw}.parquet"


def write_inputs(
    root: Path,
    *,
    positives_licence: str = "open",
    positives_std: str = STD,
    unlabeled_std: str = STD,
    substrates_std: str = STD,
    unlabeled_stem: str = "u_stem",
    with_substrates: bool = True,
    draws: tuple[int, ...] = (0, 1),
) -> None:
    """Write the three inputs under ``root`` at the designed paths; no benchmark file anywhere."""
    p_like = list(
        itertools.product([f"PA{i}" for i in range(4)], [f"PN{i}" for i in range(4)])
    )
    odd = list(itertools.product(["OA0", "OA1"], ["ON0", "ON1"]))
    wanted = pair_table(p_like[:8]).assign(family="all", n_reports=1)
    unwanted = pair_table(p_like[8:12]).assign(family=OTHER_FAMILY, n_reports=1)
    positives = pd.concat([wanted, unwanted], ignore_index=True).assign(
        std_version=positives_std, licence="open"
    )
    positives.loc[0, "licence"] = positives_licence
    positives_dir = root / "positives" / CLASS
    features_dir = root / "private" / "features" / CLASS
    for folder in (positives_dir, features_dir):
        folder.mkdir(parents=True)
    positives.to_parquet(positives_dir / "positives.parquet")
    for draw in draws:
        unlabeled = pair_table((p_like[12:16] + odd)[: U_ROWS[draw]]).assign(
            n_draws=1, std_version=unlabeled_std, licence="open"
        )
        path = unlabeled_path(root, draw, unlabeled_stem)
        path.parent.mkdir(parents=True, exist_ok=True)
        unlabeled.to_parquet(path)
    if with_substrates:
        table = substrate_table()
        table = table.set_column(
            table.schema.get_field_index("std_version"),
            "std_version",
            pa.array([substrates_std] * table.num_rows),
        )
        pq.write_table(table, features_dir / "substrates.parquet")
        (features_dir / "substrates.report.json").write_text(
            json.dumps({"features": FEATURES_BLOCK}), encoding="utf-8"
        )


def write_config(
    directory: Path, name: str = "pu_test.yml", block: str = "morgan_near"
) -> Path:
    """A real stage S2 YAML in ``directory``."""
    path = directory / name
    path.write_text(CONFIG_YAML.format(block=block), encoding="utf-8")
    return path


def run(root: Path, config: Path, draw: int = 0) -> Path:
    """Run the script for one draw; return the folder it writes to."""
    score_pu([CLASS, str(root), "--config", str(config), "--draw", str(draw)])
    return root / "pu" / CLASS / config.stem


def read_report(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def test_negatives_land_at_the_designed_path_with_the_designed_columns(
    tmp_path: Path,
) -> None:
    """The table is pu/<class>/<config stem>/draw-<i>.negatives.parquet outside private/ (every row
    is open), with the S2a columns, one row per U pair plus one per spy (8 + 2), the draw as int8 and
    the three hash columns; and a valid report beside it."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_config(tmp_path)
    out = run(root, config)
    assert out == root / "pu" / CLASS / "pu_test"
    table = pq.read_table(out / "draw-0.negatives.parquet")
    old = [name for name in table.column_names if name not in {"draw", *HASH_COLUMNS}]
    assert old == TABLE_COLUMNS
    assert set(table.column_names) == {*TABLE_COLUMNS, "draw", *HASH_COLUMNS}
    assert table.schema.field("draw").type == pa.int8()
    frame = table.to_pandas()
    assert len(frame) == 10
    assert int(frame["in_p"].sum()) == 2
    assert set(frame["licence"]) == {"open"}
    assert not (root / "private" / "pu").exists()
    assert isinstance(read_report(out / "draw-0.negatives.report.json"), dict)


def test_the_unlabeled_rows_are_the_table_and_the_other_family_is_not_read(
    tmp_path: Path,
) -> None:
    """Every U pair of the draw appears once, not in P. The 4 positives of another family are not P:
    read as P there would be 12 positives, 3 spies and 11 rows. The 2 spies come from the 8 of width
    'all'."""
    root = tmp_path / "derived"
    write_inputs(root)
    out = run(root, write_config(tmp_path))
    frame = pd.read_parquet(out / "draw-0.negatives.parquet")
    unlabeled = pd.read_parquet(unlabeled_path(root, 0))
    positives = pd.read_parquet(root / "positives" / CLASS / "positives.parquet")
    keys = ["key_a_stereo", "key_b_stereo"]
    in_u = frame.loc[~frame["in_p"], keys].apply(tuple, axis=1)
    assert sorted(in_u) == sorted(unlabeled[keys].apply(tuple, axis=1))
    spies = frame.loc[frame["in_p"], keys].apply(tuple, axis=1)
    wanted = positives.loc[positives["family"] == "all", keys].apply(tuple, axis=1)
    assert set(spies) <= set(wanted)


def test_draw_one_reads_the_draw_one_file_and_not_draw_zero(tmp_path: Path) -> None:
    """Draw 1 holds 7 unlabeled pairs where draw 0 holds 8: the table has 7 + 2 rows, and its U
    rows are those of draw-1.parquet."""
    root = tmp_path / "derived"
    write_inputs(root)
    out = run(root, write_config(tmp_path), draw=1)
    frame = pd.read_parquet(out / "draw-1.negatives.parquet")
    assert len(frame) == 9
    keys = ["key_a_stereo", "key_b_stereo"]
    unlabeled = pd.read_parquet(unlabeled_path(root, 1))
    in_u = frame.loc[~frame["in_p"], keys].apply(tuple, axis=1)
    assert sorted(in_u) == sorted(unlabeled[keys].apply(tuple, axis=1))
    assert not (out / "draw-0.negatives.parquet").exists()


def test_it_reads_no_benchmark_at_all(tmp_path: Path) -> None:
    """S2a cannot read a label even by accident (ADR 008 item 6): the tree holds no benchmark folder
    anywhere and the run succeeds; and the parser has no benchmark argument, so handing it one is
    refused (argparse exits with status 2)."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_config(tmp_path)
    assert not (root / "private" / "benchmarks").exists()
    run(root, config)
    with pytest.raises(SystemExit) as refused:
        score_pu(
            [CLASS, str(root), "--config", str(config), "--draw", "0"]
            + ["--validation", "x"]
        )
    assert refused.value.code == 2


def test_every_table_is_read_with_an_explicit_column_list(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A column the step did not ask for cannot arrive: no parquet is read whole."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_config(tmp_path)
    calls: list[tuple[str, Any]] = []
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def pandas_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        calls.append((str(path), kwargs.get("columns")))
        return real_pandas(path, *args, **kwargs)

    def arrow_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        calls.append((str(path), kwargs.get("columns")))
        return real_arrow(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", pandas_spy)
    monkeypatch.setattr(pq, "read_table", arrow_spy)
    run(root, config)
    assert len(calls) >= 3
    assert all(columns is not None for _, columns in calls)


def test_config_is_required(tmp_path: Path) -> None:
    """No --config, no run: the choices are in the file and nowhere else (CLAUDE.md §6). The control
    is the same call with --config, which runs, so the exit is about the missing option."""
    root = tmp_path / "derived"
    write_inputs(root)
    run(root, write_config(tmp_path))
    with pytest.raises(SystemExit) as refused:
        score_pu([CLASS, str(root), "--draw", "0"])
    assert refused.value.code == 2


def test_draw_is_required(tmp_path: Path) -> None:
    """No --draw, no run: which of the eight fits this is cannot be guessed (ADR 051 item 2). The
    control is the same call with --draw, which runs, so the exit is about the missing option."""
    control = tmp_path / "control"
    write_inputs(control)
    config = write_config(tmp_path)
    run(control, config)
    root = tmp_path / "derived"
    write_inputs(root)
    with pytest.raises(SystemExit) as refused:
        score_pu([CLASS, str(root), "--config", str(config)])
    assert refused.value.code == 2
    assert not (root / "pu").exists()


def test_a_licensed_positive_is_written_under_pu(tmp_path: Path) -> None:
    """ADR 040: one 'licensed' positives row makes the whole table 'licensed' (strictest of P and
    U), and write_table no longer refuses it. The script writes under pu/, so the table and its
    report appear there with the licence column intact."""
    root = tmp_path / "derived"
    write_inputs(root, positives_licence="licensed")
    run(root, write_config(tmp_path))
    tables = list((root / "pu").rglob("*.parquet"))
    assert tables
    for table in tables:
        assert set(pd.read_parquet(table)["licence"]) == {"licensed"}


def test_two_runs_give_equal_tables_and_reports(tmp_path: Path) -> None:
    """Same inputs, same config, same draw, two roots: the tables are identical and the reports
    agree except for written_at."""
    config = write_config(tmp_path)
    outs = []
    for name in ("first", "second"):
        root = tmp_path / name
        write_inputs(root)
        outs.append(run(root, config))
    first, second = (pd.read_parquet(out / "draw-0.negatives.parquet") for out in outs)
    pd.testing.assert_frame_equal(first, second)
    reports = [read_report(out / "draw-0.negatives.report.json") for out in outs]
    for report in reports:
        report.pop("written_at")
    assert reports[0] == reports[1]


def test_both_config_hashes_are_recorded_and_differ(tmp_path: Path) -> None:
    """Luka's decision of 2026-11-02: the table's config_sha256 hashes the config's VALUES
    (pu_config.config_sha256), of the base config whatever the draw (ADR 051 item 2); write_report
    hashes the config FILE. Both are 64 hex characters and they are different strings."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_config(tmp_path)
    out = run(root, config, draw=1)
    frame = pd.read_parquet(out / "draw-1.negatives.parquet")
    report = read_report(out / "draw-1.negatives.report.json")
    (of_values,) = set(frame["config_sha256"])
    assert of_values == config_sha256(load_pu_config(config))
    of_file = report["configs"][str(config)]
    assert of_file == sha256(config)
    assert HEX64.fullmatch(of_values)
    assert HEX64.fullmatch(of_file)
    assert of_values != of_file
    assert of_values != hashlib.sha256(config.read_bytes()).hexdigest()


def test_draws_zero_and_one_differ_in_seed_and_agree_on_the_config_hash(
    tmp_path: Path,
) -> None:
    """The run uses seed + draw (7 and 8) and stamps it; config_sha256 stays the base config's, so
    (config, draw) names a fit. Both files sit side by side and the first is not touched."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_config(tmp_path)
    out = run(root, config, draw=0)
    first_path = out / "draw-0.negatives.parquet"
    first_bytes = first_path.read_bytes()
    run(root, config, draw=1)
    zero = pd.read_parquet(first_path)
    one = pd.read_parquet(out / "draw-1.negatives.parquet")
    assert set(zero["seed"]) == {7}
    assert set(one["seed"]) == {8}
    assert set(zero["config_sha256"]) == set(one["config_sha256"])
    assert first_path.read_bytes() == first_bytes


def test_the_table_and_report_carry_the_draw_and_the_hashes_of_the_files_read(
    tmp_path: Path,
) -> None:
    """Bound inputs (item 4): constant columns draw (int8) and the sha256 of the bytes of the P, F
    and draw-i files; the report says the same. Draw 1 hashes draw-1.parquet, not draw-0."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_config(tmp_path)
    expected = {
        "positives_sha256": sha256(root / "positives" / CLASS / "positives.parquet"),
        "features_sha256": sha256(
            root / "private" / "features" / CLASS / "substrates.parquet"
        ),
    }
    for draw in (0, 1):
        out = run(root, config, draw=draw)
        frame = pd.read_parquet(out / f"draw-{draw}.negatives.parquet")
        report = read_report(out / f"draw-{draw}.negatives.report.json")
        wanted = {**expected, "unlabeled_sha256": sha256(unlabeled_path(root, draw))}
        assert set(frame["draw"]) == {draw}
        assert report["draw"] == draw
        for column, digest in wanted.items():
            assert set(frame[column]) == {digest}
            assert report[column] == digest
    assert sha256(unlabeled_path(root, 0)) != sha256(unlabeled_path(root, 1))


def test_the_config_stem_names_the_output(tmp_path: Path) -> None:
    """Two configs that differ only in their file name write two tables, named by their stems, and
    the second run leaves the first table byte for byte as it was."""
    root = tmp_path / "derived"
    write_inputs(root)
    out = run(root, write_config(tmp_path, "pu_first.yml"))
    first_path = out / "draw-0.negatives.parquet"
    first_bytes = first_path.read_bytes()
    second_out = run(root, write_config(tmp_path, "pu_second.yml"))
    assert {out.name, second_out.name} == {"pu_first", "pu_second"}
    assert first_path.read_bytes() == first_bytes
    second = pd.read_parquet(second_out / "draw-0.negatives.parquet")
    assert set(second["feature_block"]) == {"morgan_near"}
    assert (out / "draw-0.negatives.report.json").exists()
    assert (second_out / "draw-0.negatives.report.json").exists()


def test_a_missing_draw_file_raises_with_the_path(tmp_path: Path) -> None:
    """Only draw 0 was written and --draw 1 is asked for: the error carries the path of the draw file
    it looked for, and nothing is written."""
    root = tmp_path / "derived"
    write_inputs(root, draws=(0,))
    missing = unlabeled_path(root, 1)
    with pytest.raises((FileNotFoundError, ValueError), match=re.escape(str(missing))):
        run(root, write_config(tmp_path), draw=1)
    assert not (root / "pu").exists()


def test_a_u_stem_that_names_no_folder_raises_with_the_path(tmp_path: Path) -> None:
    """The config names u_stem, only another_stem/ exists: the error carries the path it looked for,
    so nobody has to guess which of three inputs is missing."""
    root = tmp_path / "derived"
    write_inputs(root, unlabeled_stem="another_stem")
    missing = unlabeled_path(root, 0)
    with pytest.raises((FileNotFoundError, ValueError), match=re.escape(str(missing))):
        run(root, write_config(tmp_path))


def test_a_missing_feature_table_raises_with_the_path(tmp_path: Path) -> None:
    """No private/features/<class>/substrates.parquet: the error names that path."""
    root = tmp_path / "derived"
    write_inputs(root, with_substrates=False)
    missing = root / "private" / "features" / CLASS / "substrates.parquet"
    with pytest.raises((FileNotFoundError, ValueError), match=re.escape(str(missing))):
        run(root, write_config(tmp_path))


def features_table_path(root: Path) -> Path:
    return root / "private" / "features" / CLASS / "substrates.parquet"


def test_a_feature_table_from_before_the_pruning_is_refused_naming_stage_f(
    tmp_path: Path,
) -> None:
    """The old stage F also wrote morgan, morgan_centre and subclass; a subset check would pass it
    and the run would bind features_sha256 to those bytes. Every column it still has is right."""
    root = tmp_path / "derived"
    write_inputs(root)
    path = features_table_path(root)
    table = pq.read_table(path)
    for old in ("morgan", "morgan_centre", "subclass"):
        table = table.append_column(old, pa.array([0] * table.num_rows))
    pq.write_table(table, path)
    with pytest.raises(ValueError, match="re-run stage F") as raised:
        run(root, write_config(tmp_path))
    assert "morgan_centre" in str(raised.value)
    assert not (root / "pu").exists()


def test_a_1024_wide_fingerprint_is_refused_naming_stage_f(tmp_path: Path) -> None:
    """The configured width is 2048; a table built at 1024 has every column and the wrong bits."""
    root = tmp_path / "derived"
    write_inputs(root)
    path = features_table_path(root)
    table = pq.read_table(path)
    narrow = pa.FixedSizeListArray.from_arrays(
        pa.array(np.zeros(table.num_rows * 1024, dtype=np.uint8)), 1024
    )
    column = table.schema.get_field_index("morgan_near")
    pq.write_table(table.set_column(column, "morgan_near", narrow), path)
    with pytest.raises(ValueError, match="re-run stage F"):
        run(root, write_config(tmp_path))
    assert not (root / "pu").exists()


def test_a_feature_table_without_its_report_is_refused_naming_stage_f(
    tmp_path: Path,
) -> None:
    """The report is the only record of the distance; without it the table cannot be trusted."""
    root = tmp_path / "derived"
    write_inputs(root)
    features_table_path(root).with_suffix(".report.json").unlink()
    with pytest.raises(ValueError, match="re-run stage F"):
        run(root, write_config(tmp_path))
    assert not (root / "pu").exists()


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("near_distance", NEAR_DISTANCE - 1),
        ("near_radius", NEAR_RADIUS + 1),
        ("near_bits", NEAR_BITS * 2),
    ],
)
def test_a_feature_table_built_with_other_settings_is_refused_naming_stage_f(
    tmp_path: Path, field: str, value: int
) -> None:
    """Amide is configured at radius 2, 2,048 bits, distance 5.

    Each of the three leaves the schema and the fixed-size list untouched while changing every
    fingerprint in the table, so the report's ``features`` block is the only place the drift shows.
    The radius case is the one an earlier version of the guard let through: it checked the distance
    alone (found by an independent review, 2026-12-05).
    """
    root = tmp_path / "derived"
    write_inputs(root)
    report = features_table_path(root).with_suffix(".report.json")
    report.write_text(
        json.dumps({"features": FEATURES_BLOCK | {field: value}}), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="re-run stage F"):
        run(root, write_config(tmp_path))
    assert not (root / "pu").exists()


def test_a_stage_f_report_of_the_old_shape_is_refused_naming_stage_f(
    tmp_path: Path,
) -> None:
    """A report that records only ``near_distance`` is a stage F older than this guard.

    Every report on the cluster is of that shape, so this is what the re-run from stage 7a will
    meet if stage F is not re-run first; it has to stop, not pass.
    """
    root = tmp_path / "derived"
    write_inputs(root)
    features_table_path(root).with_suffix(".report.json").write_text(
        json.dumps({"near_distance": NEAR_DISTANCE}), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="re-run stage F"):
        run(root, write_config(tmp_path))
    assert not (root / "pu").exists()


@pytest.mark.parametrize("where", ["positives", "unlabeled", "substrates"])
def test_a_mixed_std_version_raises(tmp_path: Path, where: str) -> None:
    """One standardisation for P, U and the features (CLAUDE.md §6): any one of the three on std2
    stops the run with pair_matrix's error naming std_version, and nothing is written."""
    root = tmp_path / "derived"
    write_inputs(root, **{f"{where}_std": "std2"})
    with pytest.raises(ValueError, match="std_version"):
        run(root, write_config(tmp_path))
    assert not list((root / "pu").rglob("*.parquet"))


def test_report_counts_match_the_table(tmp_path: Path) -> None:
    """rows_out is the table's length (10); rows_in holds each input's row count as the script reads
    it: 8 positives of width 'all' (not the 12 in the file), 8 unlabeled of draw 0, 12 substrates;
    n_reliable_negatives is the table's reliable_negative sum; the report also names the class, the
    config path and the std_version."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_config(tmp_path)
    out = run(root, config)
    frame = pd.read_parquet(out / "draw-0.negatives.parquet")
    report = read_report(out / "draw-0.negatives.report.json")
    assert report["rows_out"] == len(frame) == 10
    assert report["rows_in"] == {"positives": 8, "unlabeled": 8, "substrates": 12}
    assert report["n_reliable_negatives"] == int(frame["reliable_negative"].sum())
    assert report["class"] == CLASS
    assert report["config"] == str(config)
    assert report["std_version"] == STD
    assert "stage" in report


# --- hash and read the same bytes (Codex review item 3) -------------------------------------------------


def test_a_features_file_rewritten_while_the_run_reads_it_raises_and_writes_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The stamp is taken before P, F and U are read and verified after: if reading the features
    file also rebuilds it, the rows would carry a hash of bytes the fit never saw."""
    root = tmp_path / "derived"
    write_inputs(root)
    config = write_config(tmp_path)
    features = root / "private" / "features" / CLASS / "substrates.parquet"
    module = importlib.import_module("score_pu")
    real_read_table = module.read_table

    def read_then_rebuild(path: Path, *args: Any, **kwargs: Any) -> Any:
        table = real_read_table(path, *args, **kwargs)
        if path == features:
            whole = pq.read_table(features)
            pq.write_table(whole.replace_schema_metadata({"touched": "yes"}), features)
        return table

    monkeypatch.setattr(module, "read_table", read_then_rebuild)
    with pytest.raises(ValueError, match="features_sha256") as raised:
        run(root, config)
    assert "changed while the run read it" in str(raised.value)
    assert not (root / "pu").exists()


def test_a_stage_f_report_that_is_not_readable_json_names_stage_f(
    tmp_path: Path,
) -> None:
    """A half-written or hand-edited report must name stage F, not leak a JSONDecodeError.

    The report is the only record of the fingerprint distance, so a report that cannot be read is
    the same fault as one that records the wrong distance: the run cannot tell whether the table
    matches the config, and the message has to say which stage to run again.
    """
    root = tmp_path / "derived"
    write_inputs(root)
    features_table_path(root).with_suffix(".report.json").write_text(
        "{not json", encoding="utf-8"
    )
    with pytest.raises(ValueError, match="re-run stage F"):
        run(root, write_config(tmp_path))
    assert not (root / "pu").exists()


def test_a_stage_f_report_that_is_a_list_names_stage_f(tmp_path: Path) -> None:
    """Valid JSON that is not an object has no ``features`` block to read; same message."""
    root = tmp_path / "derived"
    write_inputs(root)
    features_table_path(root).with_suffix(".report.json").write_text(
        "[5]", encoding="utf-8"
    )
    with pytest.raises(ValueError, match="re-run stage F"):
        run(root, write_config(tmp_path))
    assert not (root / "pu").exists()

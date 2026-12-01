"""Stage E: the validation read. Every model's primary measure, and whether the spy arm beats G.

The only step that reads a validation label (ADR 051 item 5; modeling.md "Stage S at full scale",
item 11). The validation set is named and resolved through ``io.benchmark_labels``, which refuses a
test set. The labels file's bytes are snapshotted first, but **no label is parsed until** every
score table has passed its label-free checks (one finite score per scored pair, the config's hash,
one P/F/U generation); only then are the outcomes parsed from the snapshot, with exactly seven
columns.
Every run of this script is a validation read and gets a dated line in ``LAB_JOURNAL.md`` with its
reason (ADR 046 point 7).

Usage:
    uv run python scripts/evaluate.py amide_coupling ROOT --validation aichemeco
"""

import argparse
import hashlib
import io
import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

from platepu.evaluate.checks import (
    STEREO,
    check_inputs,
    check_label_generation,
    check_labels,
    check_models,
    check_rows,
    check_scores,
)
from platepu.evaluate.config import EvaluateConfig, load_evaluate_config
from platepu.evaluate.summary import evaluation
from platepu.io import benchmark_labels, read_table, sha256, write_report
from platepu.score.baselines import load_baselines_config
from platepu.score.pu_config import config_sha256, load_pu_score_config
from platepu.score.sets import read_validation_pairs

CONFIG = Path("configs/evaluate.yml")
SCORE_COLUMNS = ["score_set", *STEREO, "score", "model", "config_sha256"]
LABEL_COLUMNS = [*STEREO, "key_a_flat", "key_b_flat", "condition", "label", "scored"]


@dataclass(frozen=True)
class Scores:
    """Every compared model's checked validation scores, and what identifies each table."""

    by_model: dict[str, pd.Series]
    tables: dict[str, dict[str, str]]
    inputs: dict[str, object]
    s1: dict[str, object]


def read_report(path: Path, what: str) -> dict[str, object]:
    """A stage report beside its table, or a ValueError naming what is missing."""
    if not path.exists():
        raise ValueError(f"{what}: no report at {path}")
    report: dict[str, object] = json.loads(path.read_text(encoding="utf-8"))
    return report


def read_bound(path: Path, report: dict[str, object], name: str) -> pd.DataFrame:
    """A score table, refused unless its bytes before and after the read are its report's.

    Raises:
        ValueError: naming the table and ``table_sha256``, when the report lacks it or the file is
            not, or did not stay, the table the report was written for.
    """
    expected = report.get("table_sha256")
    if not path.exists():
        raise ValueError(f"{name}: no score table at {path}")
    if sha256(path) != expected:
        raise ValueError(
            f"{name}: {path} is not the table its report's table_sha256 names"
        )
    table = read_table(path, SCORE_COLUMNS, f"the scores of {name}")
    if sha256(path) != expected:
        raise ValueError(f"{name}: table_sha256 changed while the run read {path}")
    return table


def read_scores(
    root: Path, name: str, config: EvaluateConfig, pairs: set[tuple[str, str]]
) -> Scores:
    """The S2c stems, then each S1 baseline by name: checked, label-free, before any label read."""
    folder = root / "private" / "scores" / name
    by_model, tables, reports = {}, {}, {}
    for stem in (config.primary, config.control, *config.reported):
        path = folder / f"{stem}.parquet"
        expected = config_sha256(
            load_pu_score_config(Path(f"configs/models/{stem}.yml"))
        )
        reports[stem] = read_report(path.with_suffix(".report.json"), stem)
        table = read_bound(path, reports[stem], stem)
        by_model[stem] = check_scores(table, stem, pairs, expected)
        tables[stem] = {
            "config_sha256": expected,
            "sha256": str(reports[stem]["table_sha256"]),
        }
    baselines_config = Path(f"configs/models/baselines_{name}.yml")
    path = folder / "baselines.parquet"
    s1 = read_report(path.with_suffix(".report.json"), "baselines")
    baselines = read_bound(path, s1, "baselines")
    check_models(
        set(baselines["model"]), load_baselines_config(baselines_config).models
    )
    for model, table in baselines.groupby("model", sort=False):
        by_model[str(model)] = check_scores(
            table, str(model), pairs, sha256(baselines_config)
        )
    tables["baselines"] = {
        "config_sha256": sha256(baselines_config),
        "sha256": str(s1["table_sha256"]),
    }
    return Scores(by_model, tables, check_inputs(reports, s1), s1)


def row_keys(rows: pd.DataFrame) -> pd.MultiIndex:
    """A scored row's identity: its ordered stereo pair and its condition."""
    keys = rows[[*STEREO, "condition"]].astype(str)
    return pd.MultiIndex.from_frame(keys)


def amine_strata(
    root: Path, name: str, column: str, rows: pd.DataFrame, features_sha256: object
) -> pd.Series:
    """The F ``column`` of each scored row's role-B substrate, by row key, read label-free.

    The F file must be the one every score table was made from, before and after this read.

    Raises:
        ValueError: F is not the scores' generation (``features_sha256``), a scored role-B
            substrate is not in F, or its ``column`` is null; each naming what failed.
    """
    path = root / "private" / "features" / name / "substrates.parquet"
    if not path.exists() or sha256(path) != features_sha256:
        raise ValueError(f"{path} is not the features_sha256 the scores were made from")
    features = pq.read_table(path, columns=["key_stereo", column]).to_pandas()
    if sha256(path) != features_sha256:
        raise ValueError(f"{path}: features_sha256 changed while the run read it")
    known = features.set_index("key_stereo")[column]
    missing = sorted(set(rows["key_b_stereo"]) - set(known.index))
    if missing:
        raise ValueError(f"scored role-B substrates not in {path}: {missing[:5]}")
    values = rows["key_b_stereo"].map(known)
    empty = sorted(set(rows.loc[values.isna().to_numpy(), "key_b_stereo"]))
    if empty:
        raise ValueError(f"{column} is null for scored role-B substrates {empty[:5]}")
    return pd.Series(values.astype(str).to_numpy(), index=row_keys(rows))


def row_strata(rows: pd.DataFrame, by_row: pd.Series | None) -> pd.Series | None:
    """The stratum of each labelled row, found by its pair and condition in the structure read."""
    if by_row is None:
        return None
    return by_row.reindex(row_keys(rows)).reset_index(drop=True)


def read_labels(path: Path, structure: pd.DataFrame, snapshot: bytes) -> pd.DataFrame:
    """The scored label rows, parsed from the bytes snapshotted at the start of the run.

    The outcomes therefore come from exactly the bytes the report's labels hash names. The file on
    disk must still hold those bytes after the read, and the rows must be the ones the structure
    read checked.
    """
    labels = pq.read_table(io.BytesIO(snapshot), columns=LABEL_COLUMNS).to_pandas()
    rows = labels[labels["scored"].to_numpy(dtype=bool)].reset_index(drop=True)
    check_labels(rows, structure)
    if path.read_bytes() != snapshot:
        raise ValueError(f"{path} changed while the run read it; run it again")
    return rows.assign(label=rows["label"].astype(bool))


def main(argv: Sequence[str] | None = None) -> None:
    """Check the scores label-free, then read the labels and write the evaluation report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--validation", required=True, help="the validation set, by name"
    )
    args = parser.parse_args(argv)

    labels_path = benchmark_labels(args.root, args.validation, args.name, "validation")
    config = load_evaluate_config(CONFIG)
    if args.validation not in config.measure:
        raise ValueError(f"{CONFIG} names no measure for {args.validation!r}")
    within = config.measure[args.validation] == "within_condition"
    if not labels_path.exists():
        raise ValueError(f"{args.validation}: no labels at {labels_path}")
    # One snapshot of the labels: its hash is reported and the outcomes are parsed from it.
    snapshot = labels_path.read_bytes()
    digest = hashlib.sha256(snapshot).hexdigest()
    validation = read_validation_pairs(args.root, args.name, args.validation, snapshot)
    if labels_path.read_bytes() != snapshot:
        raise ValueError(f"{labels_path} changed while the run read it; run it again")
    check_rows(validation.rows, within)
    pairs = set(validation.pairs[STEREO].itertuples(index=False, name=None))
    scores = read_scores(args.root, args.name, config, pairs)
    column = config.strata.get(args.name)
    by_stratum = (
        None
        if column is None
        else amine_strata(
            args.root,
            args.name,
            column,
            validation.rows,
            scores.inputs["features_sha256"],
        )
    )
    # The benchmark's report holds outcome-derived shares, so it is opened after the label-free
    # checks; its table_sha256 must name the snapshot.
    left_out = read_report(labels_path.with_suffix(".report.json"), args.validation)
    check_label_generation(left_out, scores.s1, digest, args.validation)
    # Every check above is label-free; the label is parsed only from here on.
    rows = read_labels(labels_path, validation.rows, snapshot)
    report = {
        "stage": "evaluate",
        "class": args.name,
        "validation": args.validation,
        "labels": {
            "path": str(labels_path.relative_to(args.root)),
            "sha256": digest,
        },
        "measure": config.measure[args.validation],
        "rows": len(rows),
        "pairs": len(pairs),
        "rows_left_out_for_test_substrate": left_out[
            "rows_left_out_for_test_substrate"
        ],
        "scores": scores.tables,
        "inputs": scores.inputs,
        "overlap": scores.s1["overlap"]["validation"],  # type: ignore[index]
        "mean_heavy_atoms": scores.s1["mean_heavy_atoms"],
        "adversarial": scores.s1["adversarial"],
        **evaluation(
            rows, scores.by_model, config, within, row_strata(rows, by_stratum)
        ),
    }
    out = (
        args.root
        / "private"
        / "evaluation"
        / args.name
        / f"{args.validation}.report.json"
    )
    write_report(out, report, [CONFIG, *validation.configs])
    print(
        f"{args.name} {args.validation}: beats {config.control}: {report['beat']} -> {out}"
    )


if __name__ == "__main__":
    main()

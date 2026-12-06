"""Stage S: rank the pairs of one space with the spy method (docs/design/modeling.md, "Stage S").

Reads the positives, every reported pair of the class, the space's substrate table and its stage F
table. Writes one row per unlabeled pair with its score, the known pairs as rejected rows, and the
report. No benchmark outcome is opened: the stage scores pairs and computes no metric.

Usage:
    uv run python scripts/score.py amide_coupling ROOT --space library --config configs/models/pu_spy.yml
"""

import argparse
from collections.abc import Mapping, Sequence
from dataclasses import asdict
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from platepu.classify.engine import load_class
from platepu.features.substrate import SIZE, TABLE_COLUMNS, load_feature_config
from platepu.io import (
    features_path,
    positives_path,
    read_table,
    rejected_path,
    report_path,
    reported_path,
    scores_path,
    sha256,
    space_path,
    vouched_report,
    write_report,
    write_table,
)
from platepu.library.pairs import FLAT_KEYS, PAIR_KEYS, SPACE_COLUMNS, space_grid
from platepu.positives.width import check_p_width, declared_families
from platepu.score.config import load_spy_config
from platepu.score.pairs import (
    check_reported,
    pair_heavy_atoms,
    pair_matrix,
    positives_in_grid,
    positives_to_fit,
    split_grid,
)
from platepu.score.spy import SpyRun, run_spy, spy_report

FEATURES_CONFIG = Path("configs/features.yml")
PAIR_COLUMNS = [*PAIR_KEYS, "substrate_a", "substrate_b"]
SCORE_COLUMNS = [
    *PAIR_COLUMNS,
    "spy_score",
    "reliable_negative",
    "score",
    "std_version",
    "licence",
]
KNOWN_REASONS = ("pair_in_p", "pair_reported")


def check_feature_table(path: Path, wanted: Mapping[str, Any]) -> None:
    """Refuse a stage F table that today's stage F would not have written for this run (ADR 056).

    The schema must be exactly ``TABLE_COLUMNS`` and the fingerprint a fixed-size list of uint8
    counts of the configured width. What the table was built from leaves no trace in it, so the
    report beside it must vouch for the table's bytes and agree with ``wanted`` field by field: the class, the space, the feature
    settings, the hashes of the positives and of the space table, and the hash of the class config.
    A table left over from other positives, another space or another class rule is therefore
    refused instead of being fitted on.

    Raises:
        ValueError: any of the above fails, or the table or its report is missing or unreadable.
            Every message names the path and ends in the stage to re-run.
    """
    if not path.exists():
        raise ValueError(
            f"the feature table is missing: no file at {path}; run stage F"
        )
    schema = pq.read_schema(path)
    missing = [name for name in TABLE_COLUMNS if name not in schema.names]
    unexpected = [name for name in schema.names if name not in TABLE_COLUMNS]
    if missing or unexpected:
        raise ValueError(
            f"{path} is not a stage F table of this code: missing column(s) {missing}, "
            f"unexpected column(s) {unexpected}; re-run stage F"
        )
    near_bits = wanted["features"]["near_bits"]
    if schema.field("morgan_near").type != pa.list_(pa.uint8(), near_bits):
        raise ValueError(
            f"{path} holds morgan_near as {schema.field('morgan_near').type}, not as {near_bits} "
            "uint8 counts; re-run stage F"
        )
    report = vouched_report(path, "stage F")
    try:
        written = {key: report[key] for key in wanted}
    except KeyError as error:
        raise ValueError(
            f"{report_path(path)} does not record {sorted(wanted)} ({error}); re-run stage F"
        ) from error
    differing = sorted(key for key in wanted if written[key] != wanted[key])
    if differing:
        raise ValueError(
            f"{path} was not built for this run; {differing} differ: it records "
            f"{ {key: written[key] for key in differing}!r}, the run has "
            f"{ {key: wanted[key] for key in differing}!r}; re-run stage F"
        )


def input_paths(root: Path, name: str, space: str) -> dict[str, Path]:
    """The four files one run reads."""
    return {
        "positives": positives_path(root, name),
        "reported": reported_path(root, name),
        "space": space_path(root, name, space),
        "features": features_path(root, name, space),
    }


def check_inputs(
    paths: dict[str, Path], args: argparse.Namespace, class_path: Path
) -> dict[str, str]:
    """Refuse files that do not belong to one run; return the sha256 of each of the four.

    Raises:
        ValueError: the reported table is not the one stage 7a wrote with the positives, or the
            stage F table was not built for this run (``check_feature_table``).
    """
    hashes = {name: sha256(paths[name]) for name in ("positives", "reported", "space")}
    # The two stage 7a tables must be one run's: a reported table from another run would let a
    # pair that somebody reported into U as if nobody had.
    vouched = vouched_report(paths["positives"], "stage 7a")
    if vouched.get("reported_sha256") != hashes["reported"]:
        raise ValueError(
            f"{paths['reported']} is not the table stage 7a wrote with {paths['positives']}; "
            "re-run stage 7a"
        )
    check_feature_table(
        paths["features"],
        {
            "class": args.name,
            "space": args.space,
            "features": asdict(load_feature_config(FEATURES_CONFIG, args.name)),
            "inputs_sha256": {name: hashes[name] for name in ("positives", "space")},
            "class_config_sha256": sha256(class_path),
        },
    )
    hashes["features"] = sha256(paths["features"])
    return hashes


def read_inputs(paths: dict[str, Path]) -> dict[str, pd.DataFrame]:
    """The four tables, each with an explicit column list; the positives of every family."""
    return {
        "positives": read_table(
            paths["positives"],
            [*PAIR_KEYS, "family", "std_version", "licence"],
            "the positives",
        ),
        "reported": read_table(
            paths["reported"], [*FLAT_KEYS, "std_version"], "the reported pairs"
        ),
        "space": read_table(
            paths["space"], SPACE_COLUMNS, "the space's substrate table"
        ),
        "features": read_table(
            paths["features"],
            ["key_stereo", "morgan_near", SIZE, "std_version"],
            "the stage F table",
        ),
    }


def score_table(
    unlabeled: pd.DataFrame, run: SpyRun, stamp: dict[str, str]
) -> pd.DataFrame:
    """The table stage S writes: every unlabeled pair with what the spy run said about it."""
    return unlabeled.assign(
        spy_score=run.spy_score,
        reliable_negative=run.reliable_negative,
        score=run.score,
        **stamp,
    )[SCORE_COLUMNS]


def run_report(
    args: argparse.Namespace,
    tables: dict[str, pd.DataFrame],
    grid: pd.DataFrame,
    known: pd.DataFrame,
) -> dict[str, object]:
    """Who ran, on what, and how the grid split; the spy numbers are added by the caller."""
    return {
        "stage": "score",
        "class": args.name,
        "space": args.space,
        "config": str(args.config),
        "rows_in": {
            # The rows of the file, every family; the report's n_positives is what was fitted.
            "positives": len(tables["positives"]),
            "reported": len(tables["reported"]),
            "space_a": int(grid["key_a_stereo"].nunique()),
            "space_b": int(grid["key_b_stereo"].nunique()),
            "substrates": len(tables["features"]),
        },
        "grid_pairs": len(grid),
        "known": {
            reason: int((known["reason"] == reason).sum()) for reason in KNOWN_REASONS
        },
    }


def write_outputs(
    out: Path, tables: dict[str, pd.DataFrame], report: dict[str, object], root: Path
) -> None:
    """The scores, the known pairs, then the report, which names the score table by its bytes.

    The report is written last and carries ``table_sha256``. A run that dies between the tables
    leaves an older report beside a newer table, and the hash is how a reader tells.
    """
    write_table(
        pa.Table.from_pandas(tables["scores"], preserve_index=False), out, root=root
    )
    write_table(
        pa.Table.from_pandas(tables["known"], preserve_index=False),
        rejected_path(out),
        root=root,
    )
    # The plate step reads both tables and the model config again; these three hashes are how it
    # knows they are the ones of this run.
    report["table_sha256"] = sha256(out)
    report["known_sha256"] = sha256(rejected_path(out))
    report["config_sha256"] = sha256(Path(str(report["config"])))
    configs = [
        Path(str(report["config"])),
        Path(str(report["class_config"])),
        FEATURES_CONFIG,
    ]
    write_report(report_path(out), report, configs)


def read_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    """The class, the data root, the space to rank and the model config."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--space", required=True)
    parser.add_argument("--config", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> None:
    """Rank one space under one config; write the scores, the known pairs and the report."""
    args = read_arguments(argv)
    config = load_spy_config(args.config)
    class_path = Path(f"configs/classes/{args.name}.yml")
    check_p_width(config.p_width, declared_families(class_path))
    rule = load_class(class_path)

    # Check the inputs, then read them.
    paths = input_paths(args.root, args.name, args.space)
    hashes = check_inputs(paths, args, class_path)
    tables = read_inputs(paths)
    check_reported(tables["positives"], tables["reported"])

    # Build the pairs: P, the grid of the space, and U, the grid without the known pairs.
    positives, stamp = positives_to_fit(tables, config.p_width)
    grid = space_grid(tables["space"], rule.role_a, rule.role_b)
    unlabeled, known = split_grid(grid, positives, tables["reported"])
    rows = pd.concat([positives[PAIR_KEYS], unlabeled[PAIR_KEYS]], ignore_index=True)
    print(
        f"{args.name} {args.space}: fitting on {len(rows):,} pairs ({len(unlabeled):,} unlabeled)",
        flush=True,
    )

    # Run the spy method on the pair matrix, P first and U after it.
    in_grid = positives_in_grid(positives, grid)
    run = run_spy(pair_matrix(rows, tables["features"]), in_grid, config)
    scores = score_table(unlabeled, run, stamp)

    # Write the scores, the known pairs and the report.
    sizes = pair_heavy_atoms(unlabeled, tables["features"])
    report = run_report(args, tables, grid, known) | {
        "class_config": str(class_path),
        "p_width": config.p_width,
        "std_version": stamp["std_version"],
        "inputs_sha256": hashes,
        "rows_out": len(scores),
        **spy_report(run, in_grid, sizes, config),
    }
    out = scores_path(args.root, args.name, args.space, args.config.stem)
    write_outputs(
        out, {"scores": scores, "known": known.assign(**stamp)}, report, args.root
    )
    print(
        f"{report['n_reliable_negatives']:,} reliable negatives of {len(scores):,} -> {out}"
    )


if __name__ == "__main__":
    main()

"""The plate step: a model-picked, a random and a popularity plate from one ranked space (ADR 065).

Reads the stage S score table of a space, its known pairs and the positives the model was fitted
on; writes the three plates as one table of wells and a report. No outcome exists yet for these
wells: the plates are what the laboratory runs.

Usage:
    uv run python scripts/plate.py amide_coupling ROOT --space library --config configs/models/pu_spy_hatu.yml
"""

import argparse
import json
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa

from platepu.io import (
    read_table,
    rejected_path,
    report_path,
    sha256,
    write_report,
    write_table,
)
from platepu.positives.width import at_width
from platepu.score.plate import (
    A,
    B,
    arm_summary,
    grid_pairs,
    load_plate_config,
    pick_model,
    pick_random,
    plate_wells,
    popularity_scores,
    utility_matrix,
)

PLATE_CONFIG = Path("configs/plate.yml")
FLAT = ["key_a_flat", "key_b_flat"]
PAIR = [
    A,
    B,
    "key_a_flat",
    "key_b_flat",
    "substrate_a",
    "substrate_b",
    "std_version",
    "licence",
]


def main(argv: Sequence[str] | None = None) -> None:
    """Pick the three plates and write them with their report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--space", required=True)
    parser.add_argument("--config", type=Path, required=True, help="the model config")
    args = parser.parse_args(argv)

    plate = load_plate_config(PLATE_CONFIG)
    stem = args.config.stem
    scores_path = (
        args.root / "private" / "scores" / args.name / args.space / f"{stem}.parquet"
    )
    score_report = json.loads(report_path(scores_path).read_text(encoding="utf-8"))
    if score_report.get("table_sha256") != sha256(scores_path):
        raise ValueError(
            f"{scores_path} is not the table its report describes; re-run stage S"
        )
    scores = read_table(scores_path, [*PAIR, "score"], "the stage S table")
    known = read_table(rejected_path(scores_path), [*PAIR, "reason"], "the known pairs")

    positives_path = args.root / "positives" / args.name / "positives.parquet"
    positives = at_width(
        read_table(positives_path, [*FLAT, "family"], "the positives"),
        score_report["p_width"],
    ).drop_duplicates(FLAT)

    pairs = grid_pairs(scores, known)
    matrix = utility_matrix(pairs)
    arms = {
        "model": pick_model(matrix, plate.n_a, plate.n_b),
        "random": pick_random(matrix, plate.n_a, plate.n_b, plate.seed),
        "popular": pick_model(
            utility_matrix(grid_pairs(popularity_scores(scores, positives), known)),
            plate.n_a,
            plate.n_b,
        ),
    }
    wells = {arm: plate_wells(pairs, arm, *keys) for arm, keys in arms.items()}
    table = pd.concat(wells.values(), ignore_index=True)
    out = args.root / "private" / "plates" / args.name / args.space / f"{stem}.parquet"
    write_table(pa.Table.from_pandas(table, preserve_index=False), out, root=args.root)
    cells = {
        arm: set(zip(rows[A], rows[B], strict=True)) for arm, rows in wells.items()
    }
    report = {
        "stage": "plate",
        "class": args.name,
        "space": args.space,
        "config": str(args.config),
        "p_width": score_report["p_width"],
        "plate": {"n_a": plate.n_a, "n_b": plate.n_b, "seed": plate.seed},
        "inputs_sha256": {
            "scores": sha256(scores_path),
            "known": sha256(rejected_path(scores_path)),
            "positives": sha256(positives_path),
        },
        "bottles": {"role_a": matrix.shape[0], "role_b": matrix.shape[1]},
        "arms": {arm: arm_summary(rows, pairs) for arm, rows in wells.items()},
        "wells_shared": {
            "model_random": len(cells["model"] & cells["random"]),
            "model_popular": len(cells["model"] & cells["popular"]),
        },
        "table_sha256": sha256(out),
    }
    write_report(report_path(out), report, [PLATE_CONFIG, args.config])
    print(f"{args.name} {args.space}: three {plate.n_a} x {plate.n_b} plates -> {out}")


if __name__ == "__main__":
    main()

"""The plate step: a model-picked, a random and a popularity plate from one ranked space (ADR 065).

Reads the stage S score table of a space, its known pairs and the positives the model was fitted
on; writes the three plates as one table of wells and a report. No outcome exists yet for these
wells: the plates are what the laboratory runs.

Usage:
    uv run python scripts/plate.py amide_coupling ROOT --space library --config configs/models/pu_spy_hatu.yml
"""

import argparse
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow as pa

from platepu.io import (
    check_same_inputs,
    plates_path,
    positives_path,
    read_table,
    rejected_path,
    report_path,
    scores_path,
    sha256,
    vouched_report,
    write_report,
    write_table,
)
from platepu.library.pairs import FLAT_KEYS, PAIR_KEYS, STEREO_KEYS
from platepu.positives.width import at_width
from platepu.score.plate import (
    arm_summary,
    load_plate_config,
    pair_utilities,
    pick_model,
    pick_random,
    plate_wells,
    popularity_scores,
    utility_matrix,
)

PLATE_CONFIG = Path("configs/plate.yml")
# What is read of a pair, from the score table and from the known pairs alike.
PAIR_COLUMNS = [*PAIR_KEYS, "substrate_a", "substrate_b", "std_version", "licence"]


def read_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    """The class, the data root, the space and the model config whose ranking is plated."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--space", required=True)
    parser.add_argument("--config", type=Path, required=True, help="the model config")
    return parser.parse_args(argv)


def input_paths(args: argparse.Namespace) -> dict[str, Path]:
    """The four files the plate is picked from: scores, known pairs, positives, model config."""
    scores = scores_path(args.root, args.name, args.space, args.config.stem)
    return {
        "scores": scores,
        "positives": positives_path(args.root, args.name),
        "config": args.config,
        "known": rejected_path(scores),
    }


def fitted_run(paths: dict[str, Path]) -> dict[str, Any]:
    """The stage S report, once the four files in ``paths`` are the ones of that run.

    The plate is picked from the scores, the known pairs and the positives together, under one
    model config. Any of them replaced since stage S ran would put wells on the plate that the
    model never ranked, or count popularity on positives it was not fitted on.

    Raises:
        ValueError: the score table is not the one its report describes, or the known pairs, the
            positives or the model config differ from what the report recorded.
    """
    report = vouched_report(paths["scores"], "stage S")
    check_same_inputs(report, {"positives": paths["positives"]}, "stage S")
    for name in ("known", "config"):
        if report.get(f"{name}_sha256") != sha256(paths[name]):
            raise ValueError(
                f"{paths[name]} is not the file stage S recorded as its {name}; re-run stage S"
            )
    return report


def read_inputs(
    paths: dict[str, Path], p_width: str
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """``(scores, known, positives)``; the positives as the model was fitted on them.

    That is the positives of the run's width, one row per flat pair: the popularity plate counts
    how often a bottle is used in exactly the pairs the model saw.
    """
    scores = read_table(paths["scores"], [*PAIR_COLUMNS, "score"], "the stage S table")
    known = read_table(paths["known"], [*PAIR_COLUMNS, "reason"], "the known pairs")
    positives = read_table(paths["positives"], [*FLAT_KEYS, "family"], "the positives")
    return scores, known, at_width(positives, p_width).drop_duplicates(FLAT_KEYS)


def wells_shared(wells: dict[str, pd.DataFrame]) -> dict[str, int]:
    """How many wells the model plate has in common with each of the two control plates."""
    a_key, b_key = STEREO_KEYS
    cells = {
        arm: set(zip(rows[a_key], rows[b_key], strict=True))
        for arm, rows in wells.items()
    }
    return {
        "model_random": len(cells["model"] & cells["random"]),
        "model_popular": len(cells["model"] & cells["popular"]),
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Pick the three plates and write them with their report."""
    args = read_arguments(argv)
    plate = load_plate_config(PLATE_CONFIG)
    paths = input_paths(args)
    score_report = fitted_run(paths)
    scores, known, positives = read_inputs(paths, score_report["p_width"])

    # Every pair of the space gets a utility; a plate is picked from the matrix of utilities.
    pairs = pair_utilities(scores, known)
    matrix = utility_matrix(pairs)
    by_popularity = pair_utilities(popularity_scores(scores, positives), known)
    bottles = {
        "model": pick_model(matrix, plate.n_a, plate.n_b),
        "random": pick_random(matrix, plate.n_a, plate.n_b, plate.seed),
        "popular": pick_model(utility_matrix(by_popularity), plate.n_a, plate.n_b),
    }
    # The wells of all three plates carry the model's score, whoever picked them.
    wells = {arm: plate_wells(pairs, arm, *keys) for arm, keys in bottles.items()}

    table = pd.concat(wells.values(), ignore_index=True)
    out = plates_path(args.root, args.name, args.space, args.config.stem)
    write_table(pa.Table.from_pandas(table, preserve_index=False), out, root=args.root)
    report = {
        "stage": "plate",
        "class": args.name,
        "space": args.space,
        "config": str(args.config),
        "p_width": score_report["p_width"],
        "plate": {"n_a": plate.n_a, "n_b": plate.n_b, "seed": plate.seed},
        "inputs_sha256": {
            name: sha256(paths[name]) for name in ("scores", "known", "positives")
        },
        "bottles": {"role_a": matrix.shape[0], "role_b": matrix.shape[1]},
        "arms": {arm: arm_summary(rows, pairs) for arm, rows in wells.items()},
        "wells_shared": wells_shared(wells),
        "table_sha256": sha256(out),
    }
    write_report(report_path(out), report, [PLATE_CONFIG, args.config])
    print(f"{args.name} {args.space}: three {plate.n_a} x {plate.n_b} plates -> {out}")


if __name__ == "__main__":
    main()

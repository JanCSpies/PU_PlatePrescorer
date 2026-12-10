"""The plate step: a model-picked and a random plate from one ranked space.

Reads the stage S score table of a space and its known pairs; writes the two plates as one table of
wells and a report. No outcome exists yet for these wells: the plates are what the laboratory runs.

Usage:
    uv run python scripts/plate.py amide_coupling ROOT --space library --config configs/models/pu_hgb_hatu.yml
"""

import argparse
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow as pa

from platepu.io import (
    plates_path,
    read_table,
    rejected_path,
    report_path,
    scores_path,
    sha256,
    vouched_report,
    write_report,
    write_table,
)
from platepu.library.pairs import PAIR_KEYS, STEREO_KEYS
from platepu.score.plate import (
    arm_summary,
    load_plate_config,
    pair_utilities,
    pick_model,
    pick_random,
    plate_wells,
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
    """The three files the plate is picked from: scores, known pairs, model config."""
    scores = scores_path(args.root, args.name, args.space, args.config.stem)
    return {
        "scores": scores,
        "config": args.config,
        "known": rejected_path(scores),
    }


def fitted_run(paths: dict[str, Path]) -> dict[str, Any]:
    """The stage S report, once the three files in ``paths`` are the ones of that run.

    The plate is picked from the scores and the known pairs together, under one model config.
    Either replaced since stage S ran would put wells on the plate that the model never ranked.

    Raises:
        ValueError: the score table is not the one its report describes, or the known pairs or
            the model config differ from what the report recorded.
    """
    report = vouched_report(paths["scores"], "stage S")
    for name in ("known", "config"):
        if report.get(f"{name}_sha256") != sha256(paths[name]):
            raise ValueError(
                f"{paths[name]} is not the file stage S recorded as its {name}; re-run stage S"
            )
    return report


def read_inputs(paths: dict[str, Path]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """``(scores, known)``: the ranked pairs and the known pairs of the space."""
    scores = read_table(paths["scores"], [*PAIR_COLUMNS, "score"], "the stage S table")
    known = read_table(paths["known"], [*PAIR_COLUMNS, "reason"], "the known pairs")
    return scores, known


def wells_shared(wells: dict[str, pd.DataFrame]) -> int:
    """How many wells the two plates have in common; a shared well counts in both."""
    cells = [
        set(zip(*(rows[key] for key in STEREO_KEYS), strict=True))
        for rows in wells.values()
    ]
    return len(cells[0] & cells[1])


def main(argv: Sequence[str] | None = None) -> None:
    """Pick the two plates and write them with their report."""
    args = read_arguments(argv)
    plate = load_plate_config(PLATE_CONFIG)
    paths = input_paths(args)
    score_report = fitted_run(paths)
    scores, known = read_inputs(paths)

    # Every pair of the space gets a utility; a plate is picked from the matrix of utilities.
    pairs = pair_utilities(scores, known)
    matrix = utility_matrix(pairs)
    bottles = {
        "model": pick_model(matrix, plate.n_a, plate.n_b),
        "random": pick_random(matrix, plate.n_a, plate.n_b, plate.seed),
    }
    # The wells of both plates carry the model's score, whoever picked them.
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
        "inputs_sha256": {name: sha256(paths[name]) for name in ("scores", "known")},
        "bottles": {"role_a": matrix.shape[0], "role_b": matrix.shape[1]},
        "arms": {arm: arm_summary(rows, pairs) for arm, rows in wells.items()},
        "wells_shared": wells_shared(wells),
        "table_sha256": sha256(out),
    }
    write_report(report_path(out), report, [PLATE_CONFIG, args.config])
    print(f"{args.name} {args.space}: two {plate.n_a} x {plate.n_b} plates -> {out}")


if __name__ == "__main__":
    main()

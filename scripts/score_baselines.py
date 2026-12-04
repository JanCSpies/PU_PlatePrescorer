"""Stage S1: score the scored validation pairs and the library with one class's baselines.

Reads the stage F features, the positives of positives of the run's ``p_width``, the two scored sets of
``score/sets.py`` -- the scored pairs of the class's named validation set and the full cross product
of its library -- and writes one table under ``private/`` with a score per pair and baseline
(modeling.md "Stage S at full scale", items 7 and 8; ADR 051). The baselines run are the ones
``configs/models/baselines_<class>.yml`` lists. No metric is computed here (that is stage E) and no
label is read. The report counts the scored pairs found in P and in each U draw (item 13).

Usage:
    uv run python scripts/score_baselines.py amide_coupling ROOT --validation aichemeco
"""

import argparse
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa

from platepu.classify.engine import load_class
from platepu.io import (
    benchmark_labels,
    read_table,
    sha256,
    strictest_licence,
    write_report,
    write_table,
)
from platepu.score.axes import library_provenance
from platepu.score.baselines import (
    MORGAN,
    SUBCLASS_MODELS,
    BaselinesConfig,
    load_baselines_config,
    nearest_pair_scores,
    popularity_scores,
    random_scores,
    rank_sum,
    size_scores,
    subclass_scores,
)
from platepu.score.bound import unlabeled_draw_path, unlabeled_draws
from platepu.score.pairs import pair_features
from platepu.score.pu_scores import one_std_version
from platepu.score.sets import ScoredSets, mean_heavy_atoms, overlap, read_scored_sets

PAIR_KEYS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]
POSITIVE_COLUMNS = [*PAIR_KEYS, "family", "n_reports", "std_version", "licence"]
FEATURE_COLUMNS = ["key_stereo", "key_flat", MORGAN, "n_heavy_atoms", "std_version"]
# Read only when a subclass baseline is listed; BH's feature table has none of them.
SUBCLASS_COLUMNS = ["subclass", "n_heavy_at_2_bonds", "n_ewg_on_ring"]
COLUMNS = [
    "score_set",
    "key_a_stereo",
    "key_b_stereo",
    "score",
    "model",
    "feature_block",
    "p_width",
    "seed",
    "config_sha256",
    "std_version",
    "licence",
]
# B2 is the one baseline that reads the positives as pairs and a fingerprint, block `morgan`
# (ADR 030 item 4). Its width is the run's own `p_width`, never a literal, so the opponent reads
# exactly what the model reads (ADR 053 item 4). Every other row carries null for both.
READS_BLOCK = {"B2": MORGAN}


def at_width(positives: pd.DataFrame, p_width: str) -> pd.DataFrame:
    """The positives of the run's width.

    An empty frame stops the run. A mistyped family would otherwise score every pair against no
    evidence at all and write a report that looks ordinary (CLAUDE.md §5: errors never pass
    silently).

    Raises:
        ValueError: ``p_width`` names a family the positives table does not hold.
    """
    rows = positives[positives["family"] == p_width]
    if rows.empty:
        present = sorted(positives["family"].unique())
        raise ValueError(
            f"p_width {p_width!r} names a family with no rows in the positives table; "
            f"present: {present}"
        )
    return rows


def baseline(
    model: str,
    positives: pd.DataFrame,
    substrates: pd.DataFrame,
    config: BaselinesConfig,
) -> Callable[[pd.DataFrame, str], np.ndarray]:
    """The scoring function of one baseline, taking the paired rows and the set's name."""
    subclass = config.amine_subclass_scores or {}

    def b4(paired: pd.DataFrame) -> np.ndarray:
        return subclass_scores(paired, "b", subclass)

    def sterics(paired: pd.DataFrame) -> np.ndarray:
        return -paired["b_n_heavy_at_2_bonds"].to_numpy(dtype=np.float64)

    def electronics(paired: pd.DataFrame) -> np.ndarray:
        return -paired["b_n_ewg_on_ring"].to_numpy(dtype=np.float64)

    functions: dict[str, Callable[[pd.DataFrame, str], np.ndarray]] = {
        "B0": lambda paired, name: random_scores(paired, config.seed, name),
        "B1": lambda paired, _: popularity_scores(paired, positives),
        "B2": lambda paired, _: nearest_pair_scores(
            paired, positives, substrates, MORGAN
        ),
        "B4": lambda paired, _: b4(paired),
        "B5": lambda paired, _: rank_sum(b4(paired), sterics(paired)),
        "B6": lambda paired, _: rank_sum(
            b4(paired), sterics(paired), electronics(paired)
        ),
        "B7": lambda paired, _: size_scores(paired),
    }
    return functions[model]


def feature_columns(config: BaselinesConfig) -> list[str]:
    """The F columns S1 reads: the baselines', the adversarial block, subclass ones only for B4-B6."""
    columns = [*FEATURE_COLUMNS, config.adversarial.block]
    if any(model in SUBCLASS_MODELS for model in config.models):
        return [*columns, *SUBCLASS_COLUMNS]
    return columns


def ties(scores: np.ndarray) -> dict[str, int]:
    """How coarse a baseline is: distinct values, and how many pairs share the commonest one."""
    counts = pd.Series(scores).value_counts()
    return {"n_distinct_scores": len(counts), "largest_tie": int(counts.iloc[0])}


def score_sets(
    scored: ScoredSets,
    positives: pd.DataFrame,
    substrates: pd.DataFrame,
    config: BaselinesConfig,
) -> tuple[pd.DataFrame, dict[str, dict[str, dict[str, int]]]]:
    """Every listed baseline on every scored set: the rows without their constant columns, and ties."""
    tables, structure = [], {model: {} for model in config.models}
    for name, pairs in scored.sets.items():
        paired = pair_features(pairs, substrates)
        for model in config.models:
            scores = baseline(model, positives, substrates, config)(paired, name)
            block = READS_BLOCK.get(model)
            width = config.p_width if model in READS_BLOCK else None
            tables.append(
                pd.DataFrame(
                    {
                        "score_set": name,
                        "key_a_stereo": paired["key_a_stereo"].to_numpy(),
                        "key_b_stereo": paired["key_b_stereo"].to_numpy(),
                        "score": scores.astype(np.float32),
                        "model": model,
                        "feature_block": block,
                        "p_width": width,
                        # Widened by P, which B1 and B2 read, as S2b widens by its training side.
                        "licence": strictest_licence(
                            [*pairs["licence"], *positives["licence"]]
                        ),
                    }
                )
            )
            structure[model][name] = ties(scores)
    return pd.concat(tables, ignore_index=True), structure


@dataclass(frozen=True)
class Inputs:
    """Every table S1 reads, with the files they came from (hashed in the report)."""

    config_path: Path
    config: BaselinesConfig
    scored: ScoredSets
    substrates: pd.DataFrame
    positives: pd.DataFrame
    draws: list[pd.DataFrame]
    hashes: dict[str, str]
    unlabeled: list[str]
    labels_sha256: str


def input_files(args: argparse.Namespace, stem: str, n_draws: int) -> dict[str, Path]:
    """Every data file S1 reads, named as their hashes are reported: P, F, library, labels, U."""
    files = {
        "labels": benchmark_labels(args.root, args.validation, args.name, "validation"),
        "library": args.root / "private" / "library" / f"{args.name}.parquet",
        "positives": args.root / "positives" / args.name / "positives.parquet",
        "features": args.root
        / "private"
        / "features"
        / args.name
        / "substrates.parquet",
    }
    for index in range(n_draws):
        files[f"draw {index}"] = unlabeled_draw_path(args.root, args.name, stem, index)
    return files


def stamp(files: dict[str, Path]) -> dict[str, str]:
    """The sha256 of every input file, taken before the reads and checked again after them."""
    for path in files.values():
        if not path.exists():
            raise ValueError(f"an input of the run is missing: no file at {path}")
    return {name: sha256(path) for name, path in files.items()}


def read_inputs(args: argparse.Namespace) -> Inputs:
    """All of S1's reading, each table with an explicit column list, between a stamp and its check.

    Raises:
        ValueError: an input changed while it was read, so the reported hashes would name bytes
            the scores and the overlap were not computed from.
    """
    config_path = Path(f"configs/models/baselines_{args.name}.yml")
    config = load_baselines_config(config_path)
    unlabeled_config = Path(f"configs/models/{config.unlabeled}.yml")
    n_draws = unlabeled_draws(config.unlabeled)
    files = input_files(args, config.unlabeled, n_draws)
    before = stamp(files)
    scored = read_scored_sets(args.root, args.name, args.validation)
    positives = read_table(files["positives"], POSITIVE_COLUMNS, "the positives table")
    substrates = read_table(
        files["features"], feature_columns(config), "the feature table"
    )
    draws = [
        read_table(
            files[f"draw {index}"], [*PAIR_KEYS, "std_version"], f"U draw {index}"
        )
        for index in range(n_draws)
    ]
    changed = sorted(
        name for name, digest in stamp(files).items() if digest != before[name]
    )
    if changed:
        raise ValueError(f"{changed} changed while the run read it; run it again")
    return Inputs(
        config_path=config_path,
        config=config,
        scored=ScoredSets(
            scored.sets,
            scored.checked,
            scored.labels,
            [*scored.configs, unlabeled_config],
        ),
        substrates=substrates,
        positives=at_width(positives, config.p_width),
        draws=draws,
        hashes={
            "positives_sha256": before["positives"],
            "features_sha256": before["features"],
            "library_sha256": before["library"],
        },
        labels_sha256=before["labels"],
        unlabeled=[before[f"draw {index}"] for index in range(n_draws)],
    )


def run_report(
    args: argparse.Namespace, inputs: Inputs, table: pd.DataFrame, std_version: str
) -> dict[str, object]:
    """What S1 read and wrote; the ties are added by the caller."""
    labels = inputs.scored.labels
    return {
        "stage": "score_baselines",
        "class": args.name,
        "validation": args.validation,
        "labels": {
            "path": str(labels.relative_to(args.root)),
            "sha256": inputs.labels_sha256,
        },
        **inputs.hashes,
        # The U draws the overlap was counted against, so stage E can refuse another generation.
        "unlabeled_sha256": inputs.unlabeled,
        "seed": inputs.config.seed,
        "rows_in": {
            "positives": len(inputs.positives),
            **{name: len(pairs) for name, pairs in inputs.scored.sets.items()},
            "substrates": len(inputs.substrates),
        },
        "rows_out": len(table),
        "std_version": std_version,
        "overlap": overlap(inputs.scored.sets, inputs.positives, inputs.draws),
        "mean_heavy_atoms": mean_heavy_atoms(inputs.scored.sets, inputs.substrates),
        "adversarial": library_provenance(
            inputs.positives,
            inputs.scored.checked["library"],
            inputs.substrates,
            load_class(Path(f"configs/classes/{args.name}.yml")),
            inputs.config.adversarial,
        ),
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Score both sets with the class's baselines and write one table and its report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--validation", required=True, help="the validation set, by name"
    )
    args = parser.parse_args(argv)

    inputs = read_inputs(args)
    checked = {"positives": inputs.positives, "substrates": inputs.substrates}
    draws = {f"draw {index}": draw for index, draw in enumerate(inputs.draws)}
    std_version = one_std_version(checked | inputs.scored.checked | draws)
    rows, structure = score_sets(
        inputs.scored, inputs.positives, inputs.substrates, inputs.config
    )
    table = rows.assign(
        seed=inputs.config.seed,
        config_sha256=sha256(inputs.config_path),
        std_version=std_version,
    )[COLUMNS]
    out = args.root / "private" / "scores" / args.name / "baselines.parquet"
    report = run_report(args, inputs, table, std_version) | {"ties": structure}
    write_table(pa.Table.from_pandas(table, preserve_index=False), out, root=args.root)
    # The bytes just written, so stage E can refuse a table that is not this report's.
    report["table_sha256"] = sha256(out)
    configs = [inputs.config_path, *inputs.scored.configs]
    write_report(out.with_suffix(".report.json"), report, configs)
    print(f"{args.name}: {len(table):,} baseline scores -> {out}")


if __name__ == "__main__":
    main()

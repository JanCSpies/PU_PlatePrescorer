"""Stage S2b: score the validation pairs and the library with one PU model, on one U draw.

Reads the stage F features, the positives at the config's width, the negative class the config's
``negatives`` key points at -- the S2a table of this draw for the spy arm, the U draw itself for the
naive arm and the size control G -- and two scored sets: the scored pairs of the class's named
validation set and the full cross product of the library (ADR 051). It writes stage S1's eleven
columns plus ``draw`` and the three input hashes, so the mean-rank step can check every draw.

No metric is computed here and no label is read: the validation set is named, resolved through
``io.benchmark_labels`` (which refuses a test set) and read with an explicit column list that holds
no label. The spy arm refuses negatives cut from another P, F or U draw (``score/bound.py``).

Usage:
    uv run python scripts/score_pu_scores.py amide_coupling ROOT \
        --config configs/models/pu_score_spy_morgan_near.yml --draw 0 --validation aichemeco
"""

import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa

from platepu.features.blocks import SIZE, SIZE_BLOCK
from platepu.io import (
    read_table,
    sha256,
    write_report,
    write_table,
)
from platepu.score.bound import HASH_COLUMNS, Draw, check_bound
from platepu.score.pu_config import (
    PuScoreConfig,
    config_sha256,
    draw_config,
    load_pu_config,
    load_pu_score_config,
)
from platepu.score.pu_scores import (
    check_negatives_pointer,
    negative_source,
    one_std_version,
    pair_scores,
    scored_licences,
    training_rows,
)
from platepu.score.sets import read_scored_sets

# Repo-relative, resolved from the working directory and never from this file's location, exactly as
# stage S1 reads `configs/models/baselines_<class>.yml`: a run is reproducible from the repository it is run
# in, and a test can put a fixture config tree in front of it.
CONFIGS = Path("configs/models")
PAIR_KEYS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]
PAIR_COLUMNS = [*PAIR_KEYS, "licence"]
POSITIVE_COLUMNS = [*PAIR_KEYS, "family", "std_version", "licence"]
NEGATIVE_COLUMNS = [
    *PAIR_KEYS,
    "reliable_negative",
    "weight",
    "config_sha256",
    "std_version",
    "licence",
    "draw",
    *HASH_COLUMNS,
]
UNLABELED_COLUMNS = [*PAIR_KEYS, "n_draws", "std_version", "licence"]
# Stage S1's eleven columns in stage S1's order (docs/design/modeling.md, "Stage S — scores").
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
OUT_COLUMNS = [*COLUMNS, "draw", *HASH_COLUMNS, "spy_config_sha256"]


def negative_class(
    draw: Draw, config: PuScoreConfig, stamp: dict[str, int | str]
) -> tuple[pd.DataFrame, str | None]:
    """The negative class and the S2a hash behind it, which is the arm (ADR 028 item 2).

    The spy arm's table is **checked and not trusted**: the S2a config it names must agree on every
    shared key and be the one the table was cut under, and the table must have been cut from this
    draw of the very P, F and U files read now (``check_bound``).
    """
    if negative_source(config) == "unlabeled":
        return read_table(
            draw.unlabeled(config.unlabeled),
            UNLABELED_COLUMNS,
            f"draw {draw.draw} of the unlabeled table the config names ({config.unlabeled!r})",
        ), None
    path = draw.negatives(f"{config.negatives}")
    negatives = read_table(
        path,
        NEGATIVE_COLUMNS,
        f"draw {draw.draw} of the negatives the config's `negatives` key names "
        f"({config.negatives!r}); run scripts/score_pu.py for that config and draw first",
    )
    spy_path = CONFIGS / f"{config.negatives}.yml"
    if not spy_path.exists():
        raise ValueError(
            f"the config's `negatives` key names {config.negatives!r}, but there is no stage S2a "
            f"config at {spy_path}"
        )
    spy_config = load_pu_config(spy_path)
    check_negatives_pointer(config, spy_config, negatives)
    hashes = {column: str(stamp[column]) for column in HASH_COLUMNS}
    check_bound(negatives, hashes, draw.draw, str(path))
    return negatives, config_sha256(spy_config)


def score_table(inputs: "Inputs", scores: dict[str, np.ndarray]) -> pd.DataFrame:
    """Stage S1's eleven columns in its order, then ``draw`` and the input hashes, per scored set.

    ``seed`` is the draw's, ``seed + draw``, and ``config_sha256`` the base config's, the same for
    all eight draws (ADR 051 item 2). The layout is S1's so that stage E reads one table for
    baselines and PU models alike; there is no rank column, because a rank is derived and its
    meaning depends on a tie convention.
    """
    config, stamp = inputs.config, inputs.stamp
    licences = scored_licences(inputs.scored, inputs.positives, inputs.negatives)
    return pd.concat(
        [
            pd.DataFrame(
                {
                    "score_set": name,
                    "key_a_stereo": pairs["key_a_stereo"].to_numpy(),
                    "key_b_stereo": pairs["key_b_stereo"].to_numpy(),
                    "score": scores[name],
                    "model": config.model,
                    "feature_block": config.feature_block,
                    "p_width": config.p_width,
                    "seed": draw_config(config, int(stamp["draw"])).seed,
                    "config_sha256": config_sha256(config),
                    "std_version": inputs.std_version,
                    "licence": licences[name],
                    "draw": np.int8(stamp["draw"]),
                    **{column: stamp[column] for column in HASH_COLUMNS},
                    # The S2a config the negatives were cut under (null for naive and G), so
                    # S2c can refuse draws whose negatives came from two S2a configs.
                    "spy_config_sha256": inputs.spy_hash,
                }
            )
            for name, pairs in inputs.scored.items()
        ],
        ignore_index=True,
    )[OUT_COLUMNS]


@dataclass(frozen=True)
class Inputs:
    """Every table this stage reads, and the facts derived while reading them.

    ``negatives_key`` names the *table* read -- ``negatives`` for the spy arm, ``unlabeled`` for the
    naive arm and G -- and not the rows used: the spy arm reads the whole S2a table and keeps only
    its flagged rows. ``stamp`` is the draw and the hashes of the P, F and U-draw files read;
    ``labels`` the validation labels file and ``configs`` every config file the run read.
    """

    config: PuScoreConfig
    substrates: pd.DataFrame
    positives: pd.DataFrame
    negatives: pd.DataFrame
    negatives_key: str
    scored: dict[str, pd.DataFrame]
    spy_hash: str | None
    std_version: str
    stamp: dict[str, int | str]
    labels: Path
    configs: list[Path]


def read_inputs(args: argparse.Namespace) -> Inputs:
    """All of this stage's reading, each table with an explicit column list."""
    config = load_pu_score_config(args.config)
    scored = read_scored_sets(args.root, args.name, args.validation)
    draw = Draw(args.root, args.name, args.draw)
    # Stamped before the reads and verified after, so the hashes are those of the bytes read.
    stamp = draw.stamp(config.unlabeled)
    substrates = read_table(
        draw.features,
        ["key_stereo", *feature_columns(config), "std_version"],
        f"the feature table, read for block {config.feature_block!r}",
    )
    positives = read_table(draw.positives, POSITIVE_COLUMNS, "the positives table")
    positives = positives[positives["family"] == config.p_width]
    negatives, spy_hash = negative_class(draw, config, stamp)
    draw.verify(stamp, config.unlabeled)
    negatives_key = "unlabeled" if config.negatives is None else "negatives"
    checked = {
        "positives": positives,
        negatives_key: negatives,
        "substrates": substrates,
    }
    return Inputs(
        config=config,
        substrates=substrates,
        positives=positives,
        negatives=negatives,
        negatives_key=negatives_key,
        scored=scored.sets,
        spy_hash=spy_hash,
        std_version=one_std_version(checked | scored.checked),
        stamp=stamp,
        labels=scored.labels,
        configs=[args.config, *scored.configs],
    )


def feature_columns(config: PuScoreConfig) -> list[str]:
    """The F columns the fit reads: the block's, and ``n_heavy_atoms`` for the report and for G."""
    if config.feature_block == SIZE_BLOCK:
        return [SIZE]
    return [config.feature_block, SIZE]


def run_report(
    args: argparse.Namespace, inputs: Inputs, table: pd.DataFrame
) -> dict[str, Any]:
    """The run's own fields, which go beside the fit's report from ``pair_scores``."""
    return {
        "stage": "score_pu_scores",
        "class": args.name,
        "config": str(args.config),
        "negatives": inputs.config.negatives,
        "spy_config_sha256": inputs.spy_hash,
        "validation": args.validation,
        # Relative to the root, so two roots holding the same bytes give the same report.
        "labels": {
            "path": str(inputs.labels.relative_to(args.root)),
            "sha256": sha256(inputs.labels),
        },
        **inputs.stamp,
        "rows_in": {
            "positives": len(inputs.positives),
            inputs.negatives_key: len(inputs.negatives),
            "substrates": len(inputs.substrates),
            **{name: len(pairs) for name, pairs in inputs.scored.items()},
        },
        "rows_out": len(table),
        "std_version": inputs.std_version,
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Fit one arm on one U draw, score both sets and write the table and its report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--draw", type=int, required=True)
    parser.add_argument(
        "--validation", required=True, help="the validation set, by name"
    )
    args = parser.parse_args(argv)

    inputs = read_inputs(args)
    train = training_rows(inputs.positives, inputs.negatives, inputs.config)
    scores, report = pair_scores(
        train, inputs.scored, inputs.substrates, inputs.config, draw=args.draw
    )
    table = score_table(inputs, scores)
    out = Draw(args.root, args.name, args.draw).scores(args.config.stem)
    report |= run_report(args, inputs, table)
    write_table(pa.Table.from_pandas(table, preserve_index=False), out, root=args.root)
    write_report(out.with_suffix(".report.json"), report, inputs.configs)
    print(
        f"{args.name} {args.config.stem} draw {args.draw}: {len(table):,} scores "
        f"({report['n_positives']:,} P against {report['n_negatives']:,} "
        f"{report['negative_source']}) -> {out}"
    )


if __name__ == "__main__":
    main()

"""Stage S2b: score the library's pairs with the PU model, on one U draw.

Reads the stage F features, the positives at the config's width, the reliable negatives the config's
``negatives`` key points at (the S2a table of this draw), and the one scored set: the full cross
product of the library (ADR 051 item 8). It writes stage S1's eleven columns plus ``draw`` and the
three input hashes, so the mean-rank step can check every draw.

**No benchmark is read at all since 2026-12-05.** The validation set was the second scored set until
the model comparisons were removed; nothing read those scores afterwards, so the stage no longer
opens a label table and ``--validation`` is gone. The fit refuses negatives cut from another P, F or
U draw (``score/bound.py``).

Usage:
    uv run python scripts/score_pu_scores.py amide_coupling ROOT \
        --config configs/models/pu_score_spy_morgan_near.yml --draw 0
"""

import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa

from platepu.features.substrate import SIZE, load_feature_config
from platepu.io import (
    read_table,
    write_report,
    write_table,
)
from platepu.positives.width import at_width, check_p_width, declared_families
from platepu.score.bound import (
    HASH_COLUMNS,
    Draw,
    check_bound,
    check_feature_table,
)
from platepu.score.pu_config import (
    PuScoreConfig,
    config_sha256,
    draw_config,
    load_pu_config,
    load_pu_score_config,
)
from platepu.score.pu_scores import (
    check_negatives_pointer,
    one_std_version,
    pair_scores,
    scored_licences,
    training_rows,
)
from platepu.score.sets import read_scored_sets

FEATURES_CONFIG = Path("configs/features.yml")

# Repo-relative, resolved from the working directory and never from this file's location, as every
# stage script reads `configs/`: a run is reproducible from the repository it is run in, and a test
# can put a fixture config tree in front of it.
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
) -> tuple[pd.DataFrame, str]:
    """The reliable negatives and the S2a hash behind them (ADR 028 item 2).

    The table is **checked and not trusted**: the S2a config it names must agree on every shared
    key and be the one the table was cut under, and the table must have been cut from this draw of
    the very P, F and U files read now (``check_bound``).
    """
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
    all eight draws (ADR 051 item 2). The layout is the one the deleted stage S1 shared, kept
    because S2c reads it; there is no rank column, because a rank is derived and its meaning
    depends on a tie convention.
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
                    # The S2a config the negatives were cut under, so S2c can refuse draws whose
                    # negatives came from two S2a configs. Never null: one arm is left, and it cuts
                    # its negatives with the spy step (the naive arm and the size control G were
                    # the nullable callers, both deleted on 2026-12-05).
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

    The whole S2a table is read and only its flagged rows are used. ``stamp`` is the draw and the
    hashes of the P, F and U-draw files read; ``configs`` every config file the run read.
    """

    config: PuScoreConfig
    substrates: pd.DataFrame
    positives: pd.DataFrame
    negatives: pd.DataFrame
    scored: dict[str, pd.DataFrame]
    spy_hash: str
    std_version: str
    stamp: dict[str, int | str]
    configs: list[Path]


def read_inputs(args: argparse.Namespace) -> Inputs:
    """All of this stage's reading, each table with an explicit column list."""
    config = load_pu_score_config(args.config)
    check_p_width(
        config.p_width, declared_families(Path(f"configs/classes/{args.name}.yml"))
    )
    scored = read_scored_sets(args.root, args.name)
    draw = Draw(args.root, args.name, args.draw)
    # Before the stamp: the hashes bind the run to the bytes it read, which is not the same as the
    # bytes being the right ones (score/bound.py, `check_feature_table`).
    features_config = load_feature_config(FEATURES_CONFIG, args.name)
    check_feature_table(draw.features, features_config)
    # Stamped before the reads and verified after, so the hashes are those of the bytes read.
    stamp = draw.stamp(config.unlabeled)
    substrates = read_table(
        draw.features,
        ["key_stereo", *feature_columns(config), "std_version"],
        f"the feature table, read for block {config.feature_block!r}",
    )
    positives = read_table(draw.positives, POSITIVE_COLUMNS, "the positives table")
    positives = at_width(positives, config.p_width)
    negatives, spy_hash = negative_class(draw, config, stamp)
    draw.verify(stamp, config.unlabeled)
    checked = {
        "positives": positives,
        "negatives": negatives,
        "substrates": substrates,
    }
    return Inputs(
        config=config,
        substrates=substrates,
        positives=positives,
        negatives=negatives,
        scored=scored.sets,
        spy_hash=spy_hash,
        std_version=one_std_version(checked | scored.checked),
        stamp=stamp,
        configs=[args.config, *scored.configs],
    )


def feature_columns(config: PuScoreConfig) -> list[str]:
    """The F columns the fit reads: the block's, and ``n_heavy_atoms`` for the report."""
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
        **inputs.stamp,
        "rows_in": {
            "positives": len(inputs.positives),
            "negatives": len(inputs.negatives),
            "substrates": len(inputs.substrates),
            **{name: len(pairs) for name, pairs in inputs.scored.items()},
        },
        "rows_out": len(table),
        "std_version": inputs.std_version,
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Fit the model on one U draw, score the library and write the table and its report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--draw", type=int, required=True)
    args = parser.parse_args(argv)

    inputs = read_inputs(args)
    train = training_rows(inputs.positives, inputs.negatives)
    scores, report = pair_scores(
        train, inputs.scored, inputs.substrates, inputs.config, draw=args.draw
    )
    table = score_table(inputs, scores)
    out = Draw(args.root, args.name, args.draw).scores(args.config.stem)
    report |= run_report(args, inputs, table)
    write_table(pa.Table.from_pandas(table, preserve_index=False), out, root=args.root)
    write_report(
        out.with_suffix(".report.json"), report, [*inputs.configs, FEATURES_CONFIG]
    )
    print(
        f"{args.name} {args.config.stem} draw {args.draw}: {len(table):,} scores "
        f"({report['n_positives']:,} P against {report['n_negatives']:,} "
        f"reliable negatives) -> {out}"
    )


if __name__ == "__main__":
    main()

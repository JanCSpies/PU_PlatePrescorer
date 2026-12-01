"""Stage S2a: cut the reliable negatives for one PU config (docs/design/modeling.md "Stage S2").

Reads the positives at the config's width, the stage U table the config names and the stage F
features, and writes one row per unlabeled pair and per spy with its score and its flag, plus the
audit report that is the point of the sub-step. No metric is computed here (that is stage E).

**This is the one stage that cannot read a label even by accident.** It opens no benchmark file at
all -- not a validation split, not a labels table, and never a `test.parquet` -- so there is no
argument through which one could be handed to it, and `tests/test_score_pu_script.py` runs it in a
tree where no such file exists.

One run cuts from **one** U draw (ADR 051 item 2): ``--draw I`` reads
``unlabeled/<class>/<stem>/draw-I.parquet``, fits under ``seed + I``, and stamps the draw and the
sha256 of the P, F and draw files it read on every row, so that S2b can refuse negatives cut from
other inputs (``score/bound.py``).

Usage:
    uv run python scripts/score_pu.py amide_coupling ROOT \
        --config configs/models/pu_spy_morgan_near.yml --draw 0
"""

import argparse
from collections.abc import Sequence
from pathlib import Path

import pyarrow as pa

from platepu.features.blocks import SIZE
from platepu.io import read_table, write_report, write_table
from platepu.score.bound import HASH_COLUMNS, Draw
from platepu.score.pu import reliable_negatives
from platepu.score.pu_config import load_pu_config

PAIR_KEYS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]
# Explicit column lists, as stage S1 reads its inputs: a column the step did not ask for cannot
# arrive. `family` is read only to select the config's width, and is not carried into the output.
POSITIVE_COLUMNS = [*PAIR_KEYS, "family", "std_version", "licence"]
# `n_draws` is the draw weight every fit needs (ADR 029); `score/pu.py` refuses a table without it.
UNLABELED_COLUMNS = [*PAIR_KEYS, "n_draws", "std_version", "licence"]


def main(argv: Sequence[str] | None = None) -> None:
    """Cut the reliable negatives of one U draw under one config; write the table and its report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--draw", type=int, required=True)
    args = parser.parse_args(argv)

    config = load_pu_config(args.config)
    draw = Draw(args.root, args.name, args.draw)
    # Stamped before the reads and verified after, so the hashes are those of the bytes read.
    stamp = draw.stamp(config.unlabeled)
    positives = read_table(draw.positives, POSITIVE_COLUMNS, "the positives table")
    positives = positives[positives["family"] == config.p_width]
    unlabeled = read_table(
        draw.unlabeled(config.unlabeled),
        UNLABELED_COLUMNS,
        f"draw {args.draw} of the unlabeled table the config names ({config.unlabeled!r})",
    )
    substrates = read_table(
        draw.features,
        ["key_stereo", config.feature_block, SIZE, "std_version"],
        f"the feature table, read for block {config.feature_block!r}",
    )
    draw.verify(stamp, config.unlabeled)

    negatives, report = reliable_negatives(
        positives, unlabeled, substrates, config, draw=args.draw
    )
    # `draw` is already on the rows, as int8, from `reliable_negatives`; the hashes are added here.
    negatives = negatives.assign(**{column: stamp[column] for column in HASH_COLUMNS})
    out = draw.negatives(args.config.stem)
    report |= {
        "stage": "score_pu",
        "class": args.name,
        "config": str(args.config),
        "p_width": config.p_width,
        "unlabeled": config.unlabeled,
        **stamp,
        "rows_in": {
            "positives": len(positives),
            "unlabeled": len(unlabeled),
            "substrates": len(substrates),
        },
        "rows_out": len(negatives),
        # One value by construction: `pair_matrix` refuses a mixed std_version across the inputs.
        "std_version": min(set(negatives["std_version"])),
    }
    # The licence travels with the rows and `write_table` enforces the path from it (ADR 040 keeps
    # no private tier, so every licence is written; the label is provenance).
    write_table(
        pa.Table.from_pandas(negatives, preserve_index=False), out, root=args.root
    )
    write_report(out.with_suffix(".report.json"), report, [args.config])
    print(
        f"{args.name} {args.config.stem} draw {args.draw}: {len(negatives):,} rows, "
        f"{report['n_reliable_negatives']:,} reliable negatives -> {out}"
    )


if __name__ == "__main__":
    main()

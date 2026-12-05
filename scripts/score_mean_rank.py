"""Stage S2c: combine the eight per-draw scores of one PU config into one score by mean rank.

Reads ``private/scores/<class>/<stem>/draw-<i>.parquet`` for every draw of the stage U table the
config names, checks that they can be combined (``score/mean_rank.check_draws``, and each draw's U
file unchanged since S2b), and writes ``private/scores/<class>/<stem>.parquet`` with stage S1's
eleven columns, ``score`` the mean rank (modeling.md "Stage S at full scale", item 6; ADR 051 item 2).
The report carries how much the draws agree on the library. No label and no benchmark is read.

Usage:
    uv run python scripts/score_mean_rank.py amide_coupling ROOT \\
        --config configs/models/pu_score_spy_morgan_near.yml
"""

import argparse
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa

from platepu.io import read_table, sha256, write_report, write_table
from platepu.positives.width import at_width, check_p_width, declared_families
from platepu.score.bound import HASH_COLUMNS, Draw, unlabeled_draws
from platepu.score.mean_rank import COLUMNS, check_draws, draw_agreement, mean_rank
from platepu.score.pu_config import (
    PuScoreConfig,
    config_sha256,
    load_pu_config,
    load_pu_score_config,
)
from platepu.score.sets import SCORED_SET_NAMES, overlap, read_library_pairs

DRAW_COLUMNS = [*COLUMNS, "draw", *HASH_COLUMNS, "spy_config_sha256"]
PAIR_KEYS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]
STEREO = ["key_a_stereo", "key_b_stereo"]
# The plate is 96 wells; how many of the top 96 two draws share is the stability ADR 046 item 2 asks.
TOP = 96


def read_draws(root: Path, name: str, stem: str, n_draws: int) -> list[pd.DataFrame]:
    """The S2b tables of draws 0..n-1, refusing an extra draw file or a changed U draw file."""
    folder = root / "private" / "scores" / name / stem
    extra = sorted(
        path.name
        for path in folder.glob("draw-*.parquet")
        if path.name not in {f"draw-{index}.parquet" for index in range(n_draws)}
    )
    if extra:
        raise ValueError(
            f"{folder} holds draw files beyond the {n_draws} expected: {extra}"
        )
    tables = []
    for index in range(n_draws):
        draw = Draw(root, name, index)
        table = read_table(
            draw.scores(stem), DRAW_COLUMNS, f"the S2b scores of draw {index}"
        )
        tables.append(table)
    return tables


def check_unlabeled(
    tables: list[pd.DataFrame], root: Path, name: str, stem: str
) -> list[str]:
    """Each draw's ``unlabeled_sha256`` against its U draw file now on disk; the hashes, in order."""
    hashes = []
    for index, table in enumerate(tables):
        now = sha256(Draw(root, name, index).unlabeled(stem))
        if sorted(set(table["unlabeled_sha256"])) != [now]:
            raise ValueError(
                f"draw {index}: unlabeled_sha256 is not the hash of its U draw file now; "
                f"re-run stages S2a and S2b for that draw"
            )
        hashes.append(now)
    return hashes


def leakage(
    table: pd.DataFrame, root: Path, name: str, config: PuScoreConfig, n_draws: int
) -> dict[str, object]:
    """The combined table's scored pairs in P and in each U draw, on stereo and flat keys (item 13).

    The flat keys come from the stage F table, so no benchmark file is opened here.
    """
    draw = Draw(root, name, 0)
    flat = read_table(draw.features, ["key_stereo", "key_flat"], "the feature table")
    flat_of = flat.set_index("key_stereo")["key_flat"]
    keyed = table.assign(
        key_a_flat=table["key_a_stereo"].map(flat_of),
        key_b_flat=table["key_b_stereo"].map(flat_of),
    )
    positives = read_table(
        draw.positives, [*PAIR_KEYS, "family"], "the positives table"
    )
    draws = [
        read_table(
            Draw(root, name, index).unlabeled(config.unlabeled),
            PAIR_KEYS,
            f"U draw {index}",
        )
        for index in range(n_draws)
    ]
    sets = {set_name: rows for set_name, rows in keyed.groupby("score_set", sort=False)}
    return overlap(sets, at_width(positives, config.p_width), draws)


def check_current(
    tables: list[pd.DataFrame], root: Path, name: str, config: PuScoreConfig
) -> None:
    """The draws against what is on disk now: P, F, the S2a config, and the library's pairs.

    ``check_draws`` makes the draws agree with each other; this makes them agree with the inputs a
    plate would be picked from today, so a whole generation of stale draws is refused too.
    """
    draw = Draw(root, name, 0)
    for column, path in (
        ("positives_sha256", draw.positives),
        ("features_sha256", draw.features),
    ):
        if sorted({value for table in tables for value in table[column]}) != [
            sha256(path)
        ]:
            raise ValueError(f"{column} of the draws is not the hash of {path} now")
    stamped = {value for table in tables for value in table["spy_config_sha256"]}
    expected = config_sha256(
        load_pu_config(Path(f"configs/models/{config.negatives}.yml"))
    )
    if stamped != {expected}:
        raise ValueError(
            f"spy_config_sha256 of the draws is {sorted(map(str, stamped))}, not {expected!r}"
        )
    # Before the pairs: a draw of an older generation scored a second set (`validation` until
    # 2026-12-05), and the subset check below would pass on its `library` rows while the mean rank
    # averaged benchmark scores into the plate's (ADR 054's second stale-input hole).
    found = sorted({value for table in tables for value in table["score_set"]})
    if found != sorted(SCORED_SET_NAMES):
        raise ValueError(
            f"the draws scored the set(s) {found}, not {sorted(SCORED_SET_NAMES)}; re-run stage S2b"
        )
    library_rows, _ = read_library_pairs(root, name)
    expected_pairs = set(library_rows[STEREO].itertuples(index=False, name=None))
    scored = tables[0].loc[tables[0]["score_set"] == "library", STEREO]
    if set(scored.itertuples(index=False, name=None)) != expected_pairs:
        raise ValueError(
            "the library scored by the draws is not the library's cross product now"
        )


def main(argv: Sequence[str] | None = None) -> None:
    """Check the draws, combine them by mean rank, and write the table and its report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args(argv)

    config = load_pu_score_config(args.config)
    check_p_width(
        config.p_width, declared_families(Path(f"configs/classes/{args.name}.yml"))
    )
    unlabeled_config = Path(f"configs/models/{config.unlabeled}.yml")
    n_draws = unlabeled_draws(config.unlabeled)
    tables = read_draws(args.root, args.name, args.config.stem, n_draws)
    unlabeled = check_unlabeled(tables, args.root, args.name, config.unlabeled)
    check_draws(tables, n_draws, config_sha256(config))
    check_current(tables, args.root, args.name, config)
    table = mean_rank(tables)
    out = args.root / "private" / "scores" / args.name / f"{args.config.stem}.parquet"
    report = {
        "stage": "score_mean_rank",
        "class": args.name,
        "config": str(args.config),
        "config_sha256": config_sha256(config),
        # The S2a config the spy draws' negatives were cut under, checked above against the file
        # now, so two spy runs under one S2b config stay apart. Never null since 2026-12-05: the
        # two arms that cut no negatives with the spy step were deleted.
        "spy_config_sha256": tables[0]["spy_config_sha256"].iloc[0],
        "n_draws": n_draws,
        "positives_sha256": str(tables[0]["positives_sha256"].iloc[0]),
        "features_sha256": str(tables[0]["features_sha256"].iloc[0]),
        "unlabeled_sha256": unlabeled,
        "rows_out": len(table),
        "agreement": draw_agreement(tables, "library", TOP),
        "overlap": leakage(table, args.root, args.name, config, n_draws),
    }
    # The leakage counts re-read P, F and U: check them again, so the report cannot pair the
    # stamped hashes with counts taken from files replaced in between.
    check_unlabeled(tables, args.root, args.name, config.unlabeled)
    check_current(tables, args.root, args.name, config)
    write_table(pa.Table.from_pandas(table, preserve_index=False), out, root=args.root)
    # The bytes just written, so a later step -- the candidate list -- can refuse a table that is
    # not this report's.
    report["table_sha256"] = sha256(out)
    write_report(
        out.with_suffix(".report.json"), report, [args.config, unlabeled_config]
    )
    print(
        f"{args.name} {args.config.stem}: {len(table):,} mean ranks over {n_draws} draws -> {out}"
    )


if __name__ == "__main__":
    main()

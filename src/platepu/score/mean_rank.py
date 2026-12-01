"""Stage S2c: one score per pair from the eight U draws, by mean rank (ADR 051 item 2).

Each draw's fit gives scores on its own scale, so they are not averaged as numbers. Within one
``score_set`` and one draw, the scores are ranked (rank 1 is the lowest, ties share the average
rank) and the ranks are averaged over the draws. A tie therefore stays a tie, and no draw weighs
more than another. Before anything is combined, ``check_draws`` refuses tables that were not made
from one config, one P and one F, or that do not score the same pairs once each.

Pure functions: tables in, tables and numbers out. The script reads and writes the files.
"""

from itertools import combinations

import numpy as np
import pandas as pd

from platepu.io import strictest_licence

KEYS = ["score_set", "key_a_stereo", "key_b_stereo"]
# Stage S1's eleven columns (modeling.md, "Stage S -- scores").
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
# Columns every draw must carry the same single value of, so the combined row can carry it too.
SHARED = ["model", "feature_block", "p_width", "std_version"]


def check_draws(
    tables: list[pd.DataFrame], n_draws: int, expected_config_sha256: str
) -> None:
    """Refuse draws that cannot be combined, naming why (modeling.md item 6).

    Raises:
        ValueError: not exactly draws 0 to ``n_draws - 1``, one per table; another config hash;
            more than one P or F hash across the draws; a duplicate or non-finite score; draws
            scoring different pairs; or a draw constant within a ``score_set`` (a failed fit).
    """
    _check_provenance(tables, n_draws, expected_config_sha256)
    key_sets = [(_draw(table), _rows(table)) for table in tables]
    for draw, keys in key_sets[1:]:
        if keys != key_sets[0][1]:
            raise ValueError(
                f"draw {draw} scores other keys than draw {key_sets[0][0]}"
            )
    for table in tables:
        distinct = table.groupby("score_set")["score"].nunique()
        if (distinct < 2).any():
            raise ValueError(
                f"draw {_draw(table)} is constant within "
                f"{sorted(distinct[distinct < 2].index)}"
            )


def _draw(table: pd.DataFrame) -> int:
    return int(table["draw"].iloc[0])


def _check_provenance(
    tables: list[pd.DataFrame], n_draws: int, expected_config_sha256: str
) -> None:
    """Draws 0..n-1 once each, the expected config, and one P and one F behind all of them."""
    draws = [sorted(set(table["draw"])) for table in tables]
    if sorted(map(tuple, draws)) != [(draw,) for draw in range(n_draws)]:
        raise ValueError(
            f"draws found {draws}, expected one table each of 0..{n_draws - 1}"
        )
    for column in SHARED:
        if len({value for table in tables for value in table[column]}) != 1:
            raise ValueError(f"the draws disagree on {column}")
    found = sorted({value for table in tables for value in table["config_sha256"]})
    if found != [expected_config_sha256]:
        raise ValueError(f"config_sha256 is {found}, not [{expected_config_sha256!r}]")
    for column in ("positives_sha256", "features_sha256"):
        found = sorted({value for table in tables for value in table[column]})
        if len(found) != 1:
            raise ValueError(f"{column} differs across the draws: {found}")


def _rows(table: pd.DataFrame) -> set[tuple[str, str, str]]:
    """The draw's keys, after refusing a duplicate key or a non-finite score."""
    if table.duplicated(KEYS).any():
        raise ValueError(f"draw {_draw(table)} holds a duplicate (score_set, pair) row")
    if not np.isfinite(table["score"].to_numpy(dtype=np.float64)).all():
        raise ValueError(f"draw {_draw(table)} holds a score that is not finite")
    return set(table[KEYS].itertuples(index=False, name=None))


def mean_rank(tables: list[pd.DataFrame]) -> pd.DataFrame:
    """S1's eleven columns, ``score`` the mean over the draws of each draw's within-set rank.

    Call ``check_draws`` first: it guarantees one key set and one set of shared values, which this
    relies on. Each row's licence is the strictest its score set carries in any draw, because S2b
    widens it by that draw's negatives.
    """
    ordered = sorted(tables, key=lambda table: int(table["draw"].iloc[0]))
    first = ordered[0]
    ranks = [
        table.set_index(KEYS)
        .groupby(level="score_set")["score"]
        .rank(method="average")
        .rename(f"rank_{index}")
        for index, table in enumerate(ordered)
    ]
    mean = pd.concat(ranks, axis=1).mean(axis=1)
    keys = pd.MultiIndex.from_frame(first[KEYS])
    every = pd.concat(ordered, ignore_index=True)
    licence = {
        name: strictest_licence(list(group["licence"]))
        for name, group in every.groupby("score_set")
    }
    return first.assign(
        score=mean.reindex(keys).to_numpy(dtype=np.float32),
        seed=int(first["seed"].iloc[0]),
        licence=first["score_set"].map(licence),
    )[COLUMNS].reset_index(drop=True)


def draw_agreement(
    tables: list[pd.DataFrame], score_set: str, top: int
) -> dict[str, object]:
    """How much the draws agree on ``score_set``: Spearman and top-``top`` overlap per draw pair.

    A tie group crossing the ``top``-th place is taken whole (ADR 031 item 4: an arbitrary order
    within a tie would be an uncontrolled parameter), so a top set can be larger than ``top``.
    """
    ordered = sorted(tables, key=lambda table: int(table["draw"].iloc[0]))
    scores = [
        table.loc[table["score_set"] == score_set].set_index(
            ["key_a_stereo", "key_b_stereo"]
        )["score"]
        for table in ordered
    ]
    tops = [_top_set(series, top) for series in scores]
    pairs = []
    for i, j in combinations(range(len(scores)), 2):
        aligned = pd.concat([scores[i], scores[j]], axis=1, join="inner")
        rho = aligned.iloc[:, 0].corr(aligned.iloc[:, 1], method="spearman")
        pairs.append(
            {
                "draws": [i, j],
                "spearman": float(rho),
                "top_overlap": len(tops[i] & tops[j]),
            }
        )
    return {"pairs": pairs, "top_size": [len(chosen) for chosen in tops]}


def _top_set(scores: pd.Series, top: int) -> set[tuple[str, str]]:
    """The ``top`` highest-scored keys, plus every key tied with the ``top``-th score."""
    if len(scores) <= top:
        return set(scores.index)
    cutoff = scores.sort_values(ascending=False).iloc[top - 1]
    return set(scores.index[scores >= cutoff])

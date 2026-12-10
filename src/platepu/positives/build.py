"""Positives per class and condition family.

Input: stage-6 rows of one class joined to their records, one row per (stage-6 row, record). One
reaction is reported by many records, and one reaction can hold more than one substrate pair, so
every filter runs on that row and a pair counts each record once. Each row's first failing
reason comes from ``reasons.reject_reasons``. A pair is positive when one of its records passes.

``build_reported`` lists every pair the class holds, whatever its filters, labelled ``positive``,
``negative`` or ``unlabeled``. Stage S takes every one of them out of the unlabeled space.
"""

from collections import Counter

import numpy as np
import pandas as pd

from platepu.classify.graph import CHEMISTRY_VERDICTS
from platepu.io import strictest_licence
from platepu.positives.config import PositivesConfig, load_positives_config
from platepu.positives.reasons import BELOW_MIN, YIELD_REASONS, usable
from platepu.positives.width import CLASS_WIDTH
from platepu.standardise.molecule import in_family

__all__ = [
    "PositivesConfig",
    "build_positives",
    "build_reported",
    "load_positives_config",
    "pair_sizes",
]

PAIR = ["class", "family", "key_a_stereo", "key_b_stereo"]
STEREO_PAIR = ["key_a_stereo", "key_b_stereo"]


def build_positives(
    rows: pd.DataFrame,
    reason: np.ndarray,
    config: PositivesConfig,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Assign families and deduplicate pairs.

    Args:
        rows: Stage-6 rows of one class × records.
        reason: ``reject_reasons`` of ``rows``.
        config: The class's positives settings.

    Returns:
        The positives (one row per class, family and pair), the rejected records (one row per
        distinct ``record_id``, ``rsmi_hash``, ``reason``).

    Raises:
        ValueError: The rows come from more than one ``std_version``; their keys would not agree,
            so pairs could split or merge silently.
    """
    versions = sorted(set(rows["std_version"]))
    if len(versions) > 1:
        raise ValueError(f"reactions mix std_version values {versions}")
    pairs = _pairs(_families(rows[reason == ""], config), rows[reason == BELOW_MIN])
    rejected = (
        rows.loc[reason != "", ["record_id", "rsmi_hash"]]
        .assign(reason=reason[reason != ""])
        .drop_duplicates()
        .reset_index(drop=True)
    )
    return pairs, rejected


def pairs_per_family(pairs: pd.DataFrame, config: PositivesConfig) -> dict[str, int]:
    """Pairs per family, with an explicit ``0`` for every family the class declares.

    A plain ``Counter`` over the rows would leave an empty family absent from the report, which reads as
    "never declared" and not as "declared, and this corpus holds none of it". Zero is not an error
    and is not refused here: a corpus in which one real EDC/HOBt coupling is not a HATU coupling is
    honest input. The hazard is *training* on an empty selection, which ``width.at_width`` refuses
    wherever a width is selected. The two family declarations that no
    data could make right are refused when the class YAML is loaded (``positives/config.py``).

    Args:
        pairs: The positives of one class, with the ``family`` column.
        config: The class's positives settings, whose ``families`` are what was declared.

    Returns:
        Family name → number of pairs, holding the class width ``all`` and every declared family.
    """
    counts = dict.fromkeys([CLASS_WIDTH, *config.families], 0)
    return counts | dict(Counter(pairs["family"]))


def pair_sizes(
    rows: pd.DataFrame, reason: np.ndarray, config: PositivesConfig
) -> dict[str, dict[str, int]]:
    """Pairs per family at yield cut-offs none, 10 and 20 %, for choosing ``min_yield_pct``.

    Every row whose reason is "" or a yield reason passed every other filter, so only the yield
    test is redone per cut-off. With no cut-off a missing yield is kept; an impossible one never is.
    """
    yields = rows["yield_pct"]
    other_filters_pass = np.isin(reason, ("", *YIELD_REASONS))
    sizes: dict[str, dict[str, int]] = {}
    for cut in (None, 10.0, 20.0):
        if cut is None:
            keep = other_filters_pass & ~(yields.notna() & ~usable(yields)).to_numpy()
        else:
            keep = other_filters_pass & (usable(yields) & (yields >= cut)).to_numpy()
        per_family = _families(rows[keep], config).drop_duplicates(PAIR)
        counts = per_family["family"].value_counts()
        sizes[f"min_yield_{cut or 0:g}"] = {str(k): int(n) for k, n in counts.items()}
    return sizes


# What says a row is not a reaction of the class at all (build_reported): no Pd, Cu or Ni, or a
# product check whose verdict is chemistry. A mapping or parsing failure says nothing about the
# chemistry, so such a row is still a report.
NOT_THE_CLASS = ("no_required_element", "excluded_element")


def build_reported(
    rows: pd.DataFrame, reason: np.ndarray, config: PositivesConfig
) -> pd.DataFrame:
    """Every pair the class holds, labelled by what its records support (Stage 7a point 6).

    Stage S takes **every** pair here out of the unlabeled space, not only P: each is a reported
    reaction of the class, so leaving it unlabeled would seed U with a known reaction
    (``score.pairs.split_grid``). A row rejected for ``NOT_THE_CLASS`` reasons, or by a product
    check whose verdict is chemistry (``classify.graph.CHEMISTRY_VERDICTS``), is no report of the class -- no Pd,
    Cu/Ni, or another product: another chemistry (decided 2026-12-09) -- so a pair seen only in
    such rows is not here and stays unlabeled.

    Returns:
        One row per ``(key_a_stereo, key_b_stereo)`` with ``label``: ``positive`` when a record
        passes every filter; ``negative`` when every record fails on ``below_min_yield``, which comes
        after every other filter, so one missing or impossible yield or any other failure among the
        class's own rows keeps a pair out of the negatives; ``unlabeled`` otherwise.
        ``max_yield`` is the largest **usable** yield.

    Raises:
        ValueError: ``config.min_yield_pct`` is None, which leaves every label undefined.
    """
    if config.min_yield_pct is None:
        raise ValueError(
            "a labelled table needs min_yield_pct, and the class config leaves it null"
        )
    of_class = ~(
        np.isin(reason, NOT_THE_CLASS)
        | (
            (reason == "graph_not_confirmed")
            & rows["graph_status"].isin(CHEMISTRY_VERDICTS).to_numpy()
        )
    )
    rows, reason = rows[of_class], reason[of_class]
    labelled = rows.assign(
        usable_yield=rows["yield_pct"].where(usable(rows["yield_pct"])),
        passes=reason == "",
        below=reason == BELOW_MIN,
    )
    reported = (
        labelled.groupby(STEREO_PAIR, sort=False)
        .agg(
            key_a_flat=("key_a_flat", "first"),
            key_b_flat=("key_b_flat", "first"),
            substrate_a=("substrate_a", "first"),
            substrate_b=("substrate_b", "first"),
            n_reports=("record_id", "nunique"),
            max_yield=("usable_yield", "max"),
            licence=("licence", strictest_licence),
            std_version=("std_version", "first"),
            any_passes=("passes", "any"),
            all_below=("below", "all"),
        )
        .reset_index()
    )
    reported["label"] = np.select(
        [reported["any_passes"], reported["all_below"]],
        ["positive", "negative"],
        "unlabeled",
    )
    return reported.drop(columns=["any_passes", "all_below"])


def _families(kept: pd.DataFrame, config: PositivesConfig) -> pd.DataFrame:
    """The kept rows once as family ``all`` and once more per condition family they belong to."""
    per_family = [kept.assign(family="all")]
    for name, members in config.families.items():
        member = [in_family(key, members) for key in kept["condition_key"]]
        per_family.append(kept[np.array(member, dtype=bool)].assign(family=name))
    return pd.concat(per_family, ignore_index=True)


def _pairs(kept: pd.DataFrame, below: pd.DataFrame) -> pd.DataFrame:
    """One row per (class, family, pair) with where and how often it was reported.

    ``n_below_min`` counts the pair's records below the cut-off under any condition, also on a
    family row: a low yield under other conditions is still worth seeing beside the pair.
    """
    pairs = (
        kept.groupby(PAIR, sort=False)
        .agg(
            substrate_a=("substrate_a", "first"),
            substrate_b=("substrate_b", "first"),
            key_a_flat=("key_a_flat", "first"),
            key_b_flat=("key_b_flat", "first"),
            n_reports=("record_id", "nunique"),
            n_sources=("source", "nunique"),
            sources=("source", lambda s: sorted(set(s))),
            record_ids=("record_id", lambda s: sorted(set(s))),
            first_year=("year", "min"),
            max_yield=("yield_pct", "max"),
            licence=("licence", strictest_licence),
            std_version=(
                "std_version",
                "first",
            ),  # one value, checked in build_positives
        )
        .reset_index()
    )
    n_below = below.groupby(STEREO_PAIR)["record_id"].nunique().rename("n_below_min")
    pairs = pairs.merge(n_below, left_on=STEREO_PAIR, right_index=True, how="left")
    pairs["n_below_min"] = pairs["n_below_min"].fillna(0).astype(int)
    return pairs

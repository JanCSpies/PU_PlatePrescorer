"""Positives per class and condition family (docs/design/rebuild.md, Stage 7a at full scale; ADR 002).

Input: stage-6 rows of one class joined to their records, one row per (stage-6 row, record). One
reaction is reported by many records, and one reaction can hold more than one substrate pair, so
every filter runs on that row and a pair counts each record once. The first failing reason, in
order: a record from a paper the benchmark was built from, dynamic bonds not allowed, not exactly
one product, a product check that did not confirm the reaction, the element rule on the raw reagent
side, a substrate with more than one group of its role or any of the other role, and a yield outside
``(0, 100]``, below the cut-off or missing. A pair is positive when one of its records passes.

Leakage against the benchmark keys is **counted and returned**, never written onto a row and never
used to drop one (ADR 010): a per-row boolean derived from a CC BY-NC-ND benchmark has no place in a
table licensed ``open``, and dropping by it would let the test set choose the training set.

``build_reported`` lists every pair the class holds, whatever its filters, labelled ``positive``,
``negative`` or ``unlabeled``. Stage S takes every one of them out of the unlabeled space.
"""

from collections import Counter

import numpy as np
import pandas as pd

from platepu.classify.engine import ClassRule
from platepu.classify.groups import single_site_role
from platepu.io import strictest_licence
from platepu.positives.config import PositivesConfig, load_positives_config
from platepu.positives.leakage import count_leakage
from platepu.positives.width import CLASS_WIDTH
from platepu.standardise.molecule import in_family

__all__ = [
    "PositivesConfig",
    "build_positives",
    "build_reported",
    "group_fails",
    "load_positives_config",
    "pair_sizes",
    "reject_reasons",
    "substrates_removed_by_groups",
]

PAIR = ["class", "family", "key_a_stereo", "key_b_stereo"]
STEREO_PAIR = ["key_a_stereo", "key_b_stereo"]
BELOW_MIN = "below_min_yield"
YIELD_REASONS = ("yield_out_of_range", BELOW_MIN, "no_yield")
# A yield is evidence only inside this interval. Outside it the number says nothing either way:
# above 100 it is not a yield, and a reported 0 is far more often an empty field than a measurement.
MIN_USABLE_YIELD = 0.0
MAX_USABLE_YIELD = 100.0


def reject_reasons(
    rows: pd.DataFrame, rule: ClassRule, config: PositivesConfig
) -> np.ndarray:
    """The first reason that applies to each row, or "" when it is kept (rebuild.md, Stage 7a point 2).

    Computed once per run and passed to the builders: the group filter matches SMARTS on every
    distinct substrate, which is the slow part at full scale.
    """
    never = pd.Series(False, index=rows.index)
    checked = rule.exact_product_check or rule.formed_bond_smarts is not None
    elements = rows["reagent_elements"]
    named = bool(config.required_elements or config.excluded_elements)
    yields, minimum = rows["yield_pct"], config.min_yield_pct
    reasons = {
        # First: a record from a test paper is out entirely, never a known negative (point 4).
        "dynamic_bonds": ~rows["n_dynamic_bonds"].isin(rule.allowed_dynamic_bonds),
        "n_products": rows["n_products"] != 1,
        # A missing status fails too: "not checked" is not "confirmed".
        "graph_not_confirmed": (
            rows["graph_status"].ne("confirmed").fillna(True) if checked else never
        ),
        # Null means a reagent could not be read: neither "no Pd" nor "Pd present" is known.
        "unreadable_reagents": elements.isna() if named else never,
        "no_required_element": elements.map(
            lambda found: (
                found is not None and not config.required_elements <= set(found)
            )
        ),
        "excluded_element": elements.map(
            lambda found: (
                found is not None and bool(config.excluded_elements & set(found))
            )
        ),
        "multiple_groups": group_fails(rows, rule)
        if config.single_reactive_group
        else never,
        # Before the cut-off: 56,524,596 % is not "at least 20 %", it is a mass in the percent field.
        "yield_out_of_range": yields.notna() & ~_usable(yields),
        BELOW_MIN: yields.notna() & (yields < minimum)
        if minimum is not None
        else never,
        "no_yield": yields.isna() if minimum is not None else never,
    }
    masks = [np.asarray(mask, dtype=bool) for mask in reasons.values()]
    return np.select(masks, list(reasons), default="")


def build_positives(
    rows: pd.DataFrame,
    reason: np.ndarray,
    config: PositivesConfig,
    benchmark: pd.DataFrame | None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, int]]:
    """Assign families, deduplicate pairs and count the benchmark overlap.

    Args:
        rows: Stage-6 rows of one class × records (rebuild.md, Stage 7a point 1).
        reason: ``reject_reasons`` of ``rows``.
        config: The class's positives settings.
        benchmark: Benchmark pairs as ``key_a_flat``, ``key_b_flat``; ``None`` for a class with no
            test set, which counts no overlap (``count_leakage``).

    Returns:
        The positives (one row per class, family and pair), the rejected records (one row per
        distinct ``record_id``, ``rsmi_hash``, ``reason``) and the counts of ``count_leakage``.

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
    return pairs, rejected, count_leakage(pairs, benchmark)


def pairs_per_family(pairs: pd.DataFrame, config: PositivesConfig) -> dict[str, int]:
    """Pairs per family, with an explicit ``0`` for every family the class declares.

    A plain ``Counter`` over the rows left an empty family absent from the report, which reads as
    "never declared" and not as "declared, and this corpus holds none of it" (survey 4.1 and 4.9:
    counted as 0 must not be indistinguishable from never measured). Zero is not an error and is not
    refused here: a corpus in which one real EDC/HOBt coupling is not a HATU coupling is honest
    input, and the hazard of survey 4.1 is *training* on an empty selection, which ``width.at_width``
    refuses at each of the seven places a width is selected. The two family declarations that no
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
            keep = other_filters_pass & ~(yields.notna() & ~_usable(yields)).to_numpy()
        else:
            keep = other_filters_pass & (_usable(yields) & (yields >= cut)).to_numpy()
        per_family = _families(rows[keep], config).drop_duplicates(PAIR)
        counts = per_family["family"].value_counts()
        sizes[f"min_yield_{cut or 0:g}"] = {str(k): int(n) for k, n in counts.items()}
    return sizes


def build_reported(
    rows: pd.DataFrame, reason: np.ndarray, config: PositivesConfig
) -> pd.DataFrame:
    """Every pair the class holds, labelled by what its records support (Stage 7a point 6).

    Stage S takes **every** pair here out of the unlabeled space, not only P: each is a reported
    reaction of the class, so leaving it unlabeled would seed U with a known reaction
    (``score.pairs.split_grid``).

    Returns:
        One row per ``(key_a_stereo, key_b_stereo)`` with ``label``: ``positive`` when a record
        passes every filter; ``negative`` when every record fails on ``below_min_yield``, which comes
        after every other filter, so one missing or impossible yield, a record from an excluded paper
        or any other failure keeps a pair out of the negatives; ``unlabeled`` otherwise.
        ``max_yield`` is the largest **usable** yield.

    Raises:
        ValueError: ``config.min_yield_pct`` is None, which leaves every label undefined.
    """
    if config.min_yield_pct is None:
        raise ValueError(
            "a labelled table needs min_yield_pct, and the class config leaves it null"
        )
    labelled = rows.assign(
        usable_yield=rows["yield_pct"].where(_usable(rows["yield_pct"])),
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


def substrates_removed_by_groups(
    rows: pd.DataFrame, reason: np.ndarray, rule: ClassRule
) -> dict[str, int]:
    """Distinct substrates per role whose rows fail ``multiple_groups`` (Stage 7a point 8)."""
    failed = rows[reason == "multiple_groups"]
    return {
        "a": sum(
            single_site_role(s, rule) != rule.role_a for s in set(failed["substrate_a"])
        ),
        "b": sum(
            single_site_role(s, rule) != rule.role_b for s in set(failed["substrate_b"])
        ),
    }


def _usable(yield_pct: pd.Series) -> pd.Series:
    """Whether each yield lies in ``(0, 100]``, the range in which it means anything."""
    return (yield_pct > MIN_USABLE_YIELD) & (yield_pct <= MAX_USABLE_YIELD)


def group_fails(rows: pd.DataFrame, rule: ClassRule) -> pd.Series:
    """Whether a row's substrates fail the single-group rule; each molecule is counted once.

    The one place the rule lives: stage 7a filters with it and the one benchmark read selects its rows with it.
    """
    roles = {
        smiles: single_site_role(smiles, rule)
        for smiles in set(rows["substrate_a"]) | set(rows["substrate_b"])
    }
    fails_a = rows["substrate_a"].map(lambda smiles: roles[smiles] != rule.role_a)
    fails_b = rows["substrate_b"].map(lambda smiles: roles[smiles] != rule.role_b)
    return (fails_a | fails_b).astype(bool)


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

"""Why a stage-6 row is not a positive: the first failing reason of each row (Stage 7a point 2).

One function decides, in order: dynamic bonds not allowed, not exactly one product, a product
check that did not confirm the reaction, the element rule on the raw reagent side, a substrate
with more than one group of its role or any of the other role, and a yield outside ``(0, 100]``,
below the cut-off or missing. The tables built from these reasons are in ``build``.
"""

import numpy as np
import pandas as pd

from platepu.classify.engine import ClassRule
from platepu.classify.groups import single_site_role
from platepu.positives.config import PositivesConfig

BELOW_MIN = "below_min_yield"
YIELD_REASONS = ("yield_out_of_range", BELOW_MIN, "no_yield")
# A yield is evidence only inside this interval. Outside it the number says nothing either way:
# above 100 it is not a yield, and a reported 0 is far more often an empty field than a measurement.
MIN_USABLE_YIELD = 0.0
MAX_USABLE_YIELD = 100.0


def reject_reasons(
    rows: pd.DataFrame, rule: ClassRule, config: PositivesConfig
) -> np.ndarray:
    """The first reason that applies to each row, or "" when it is kept.

    Computed once per run and passed to the builders: the group filter matches SMARTS on every
    distinct substrate, which is the slow part at full scale.
    """
    never = pd.Series(False, index=rows.index)
    checked = rule.exact_product_check or rule.formed_bond_smarts is not None
    elements = rows["reagent_elements"]
    named = bool(config.required_elements or config.excluded_elements)
    yields, minimum = rows["yield_pct"], config.min_yield_pct
    reasons = {
        "dynamic_bonds": ~rows["n_dynamic_bonds"].isin(rule.allowed_dynamic_bonds),
        "n_products": rows["n_products"] != 1,
        # A missing status fails too: "not checked" is not "confirmed".
        "graph_not_confirmed": (
            rows["graph_status"].ne("confirmed").fillna(True) if checked else never
        ),
        # Null means a reagent could not be read: neither "no Pd" nor "Pd present" is known.
        "unreadable_reagents": elements.isna() if named else never,
        "no_required_element": elements.map(
            lambda found: not config.required_elements <= set(found),
            na_action="ignore",
        ).eq(True)
        if named
        else never,
        "excluded_element": elements.map(
            lambda found: bool(config.excluded_elements & set(found)),
            na_action="ignore",
        ).eq(True)
        if named
        else never,
        "multiple_groups": group_fails(rows, rule)
        if config.single_reactive_group
        else never,
        # Before the cut-off: 56,524,596 % is not "at least 20 %", it is a mass in the percent field.
        "yield_out_of_range": yields.notna() & ~usable(yields),
        BELOW_MIN: yields.notna() & (yields < minimum)
        if minimum is not None
        else never,
        "no_yield": yields.isna() if minimum is not None else never,
    }
    masks = [np.asarray(mask, dtype=bool) for mask in reasons.values()]
    return np.select(masks, list(reasons), default="")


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


def usable(yield_pct: pd.Series) -> pd.Series:
    """Whether each yield lies in ``(0, 100]``, the range in which it means anything."""
    return (yield_pct > MIN_USABLE_YIELD) & (yield_pct <= MAX_USABLE_YIELD)


def group_fails(rows: pd.DataFrame, rule: ClassRule) -> pd.Series:
    """Whether a row's substrates fail the single-group rule; each molecule is counted once.

    The one place the rule lives; stage 7a filters with it.
    """
    roles = {
        smiles: single_site_role(smiles, rule)
        for smiles in set(rows["substrate_a"]) | set(rows["substrate_b"])
    }
    fails_a = rows["substrate_a"].map(lambda smiles: roles[smiles] != rule.role_a)
    fails_b = rows["substrate_b"].map(lambda smiles: roles[smiles] != rule.role_b)
    return (fails_a | fails_b).astype(bool)

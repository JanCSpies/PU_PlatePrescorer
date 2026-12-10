"""The deciding intervals and the outcome of the plate read's one step.

Wells of one row share a role-A bottle and wells of one column a role-B bottle, so the 96 wells of
an arm are not 96 independent tries. The deciding interval treats the bottles as random effects
(``plate_stats``). The hits come from ``readout.well_hits``.
"""

import itertools
from collections.abc import Mapping

import pandas as pd

from platepu.library.pairs import STEREO_KEYS
from platepu.score.plate_stats import (
    ArmVariance,
    NotEstimableError,
    arm_variance,
    difference_interval,
)
from platepu.score.readout import ARMS

A_STEREO, B_STEREO = STEREO_KEYS


def arm_estimate(rows: pd.DataFrame) -> ArmVariance | None:
    """The hit rate and variance of one arm's counted, measured wells; None if not estimable."""
    rows = rows[rows["counted"] & rows["hit"].notna()]
    try:
        return arm_variance(
            rows["hit"].to_numpy(dtype=float),
            pd.factorize(rows[A_STEREO])[0],
            pd.factorize(rows[B_STEREO])[0],
        )
    except NotEstimableError:
        return None


def arm_variances(hits: pd.DataFrame) -> dict[str, ArmVariance | None]:
    """Per arm, ``arm_estimate`` of its measured unlabeled wells."""
    return {arm: arm_estimate(hits[hits["arm"] == arm]) for arm in ARMS}


def filled(hits: pd.DataFrame, fill: Mapping[str, float]) -> pd.DataFrame:
    """The wells with each arm's missing wells set to ``fill[arm]`` (1 hit, 0 miss)."""
    return hits.assign(hit=hits["hit"].fillna(hits["arm"].map(fill)))


def _interval(
    first: ArmVariance | None, second: ArmVariance | None
) -> list[float] | None:
    """The deciding interval of ``first - second``, or None when an arm is not estimable."""
    return (
        None
        if first is None or second is None
        else list(difference_interval(first, second))
    )


def contrast(hits: pd.DataFrame, pair: tuple[str, str]) -> dict[str, object]:
    """``first`` minus ``second``: point, deciding intervals, and the result.

    The step passes when the interval over measured wells lies above 0 and so does every one of
    four completions of the missing wells: each arm's missing wells all misses or all hits
    (decided 2026-12-09). A fill changes the spread as well as the rates, so no single
    fill is the worst for every plate. ``ci95_worst_case`` is the completion with the lowest bound,
    named by ``worst_fill`` (None when neither arm has a missing well: nothing was filled). A well
    on both plates is filled per arm, so one physical well may be a hit for one arm and a miss for
    the other: conservative. None of the step's numbers is available when an arm is not
    estimable; the step is then ``None``, not failed.
    """
    first, second = pair
    ci95 = _interval(*(arm_estimate(hits[hits["arm"] == arm]) for arm in pair))
    worst, worst_fill = None, None
    for a_fill, b_fill in itertools.product((0.0, 1.0), repeat=2):
        fill = {first: a_fill, second: b_fill}
        done = filled(hits, fill)
        interval = _interval(*(arm_estimate(done[done["arm"] == arm]) for arm in pair))
        if interval is None:
            worst, worst_fill = None, None
            break
        if worst is None or interval[0] < worst[0]:
            worst = interval
            worst_fill = {
                arm: "hit" if value else "miss" for arm, value in fill.items()
            }
    in_pair = hits[hits["arm"].isin(pair) & hits["counted"]]
    if not in_pair["hit"].isna().any():
        worst_fill = None
    measured = hits[hits["counted"] & hits["hit"].notna()].groupby("arm")["hit"].mean()
    passed = None
    if ci95 is not None and worst is not None:
        passed = bool(ci95[0] > 0 and worst[0] > 0)
    return {
        "point": (
            float(measured[first] - measured[second])
            if first in measured and second in measured
            else None
        ),
        "ci95": ci95,
        "ci95_worst_case": worst,
        "worst_fill": worst_fill,
        "passed": passed,
    }


def verdict(hits: pd.DataFrame) -> dict[str, object]:
    """Determine whether the model plate has a higher hit rate than the random plate.

    ``success``: the step passes. ``failure``: it does not. ``inconclusive``: an arm whose
    measured wells, or one completion of its missing wells, cannot be estimated.
    """
    step = contrast(hits, ("model", "random"))
    outcome = "inconclusive"
    if step["passed"] is not None:
        outcome = "success" if step["passed"] else "failure"
    return {"outcome": outcome, "model_minus_random": step}

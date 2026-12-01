"""The beat rule: Owen's pigeonhole bootstrap of (model - control) on the primary measure.

Fixed before the first validation read (ADR 051 item 4; modeling.md "Stage S at full scale",
item 11). Each replicate draws the role-A flat keys and the role-B flat keys with replacement,
independently, as many as each role has; a row's weight is the product of its two keys' draw
counts, and the same weights serve the model and the control, so the difference is paired. The
conditions of a within-condition measure are fixed once on the full data (Q); in a replicate a
condition left without both outcomes is skipped, and a replicate with no usable measure is
discarded and counted. The interval is the 2.5th and 97.5th percentile; the model beats the
control only when the lower end is strictly above 0.
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd

from platepu.evaluate.auc import weighted_auc, within_condition_auc


@dataclass(frozen=True)
class Panel:
    """The labelled rows a measure is taken on, coded for resampling."""

    positive: np.ndarray
    a_index: np.ndarray
    b_index: np.ndarray
    condition: np.ndarray | None
    conditions: tuple[str, ...] | None


@dataclass(frozen=True)
class Interval:
    """(model - control): observed at unit weights, the 95 % interval, replicates kept/discarded."""

    observed: float
    low: float
    high: float
    kept: int
    discarded: int


def panel(labelled: pd.DataFrame, within_condition: bool) -> Panel:
    """Code ``labelled`` (key_a_flat, key_b_flat, label, condition) for the measure and resampling.

    Q, the conditions holding both outcomes on the full data, is fixed here, once.
    """
    positive = labelled["label"].to_numpy(dtype=bool)
    _, a_index = np.unique(labelled["key_a_flat"].to_numpy(), return_inverse=True)
    _, b_index = np.unique(labelled["key_b_flat"].to_numpy(), return_inverse=True)
    if not within_condition:
        return Panel(positive, a_index, b_index, None, None)
    condition = labelled["condition"].to_numpy()
    outcomes = labelled.groupby("condition")["label"].nunique()
    conditions = tuple(sorted(str(name) for name in outcomes[outcomes == 2].index))
    return Panel(positive, a_index, b_index, condition, conditions)


def measure(panel: Panel, scores: np.ndarray, weight: np.ndarray) -> tuple[float, int]:
    """The primary measure under ``weight``: within-condition mean over Q, or the pooled AUC."""
    if panel.conditions is not None and panel.condition is not None:
        return within_condition_auc(
            panel.positive, scores, weight, panel.condition, panel.conditions
        )
    if (weight * panel.positive).sum() <= 0 or (weight * ~panel.positive).sum() <= 0:
        return float("nan"), 0
    return weighted_auc(panel.positive, scores, weight), 1


def pigeonhole_weights(panel: Panel, generator: np.random.Generator) -> np.ndarray:
    """One replicate's row weights: role-A draw count times role-B draw count (A drawn first)."""
    n_a, n_b = int(panel.a_index.max()) + 1, int(panel.b_index.max()) + 1
    count_a = np.bincount(generator.integers(0, n_a, n_a), minlength=n_a)
    count_b = np.bincount(generator.integers(0, n_b, n_b), minlength=n_b)
    return (count_a[panel.a_index] * count_b[panel.b_index]).astype(np.float64)


def paired_interval(
    panel: Panel, model: np.ndarray, control: np.ndarray, resamples: int, seed: int
) -> Interval:
    """The paired pigeonhole interval of (model - control) on the panel's measure."""
    unit = np.ones(len(panel.positive))
    observed = measure(panel, model, unit)[0] - measure(panel, control, unit)[0]
    generator = np.random.default_rng(seed)
    differences = []
    for _ in range(resamples):
        weight = pigeonhole_weights(panel, generator)
        mine, theirs = (
            measure(panel, model, weight)[0],
            measure(panel, control, weight)[0],
        )
        if not (np.isnan(mine) or np.isnan(theirs)):
            differences.append(mine - theirs)
    if not differences:
        raise ValueError(
            f"all {resamples} replicates were discarded; no interval exists"
        )
    low, high = np.percentile(differences, [2.5, 97.5])
    return Interval(
        observed=float(observed),
        low=float(low),
        high=float(high),
        kept=len(differences),
        discarded=resamples - len(differences),
    )


def beats(interval: Interval) -> bool:
    """The model beats the control when the interval's lower end is strictly above 0."""
    return interval.low > 0

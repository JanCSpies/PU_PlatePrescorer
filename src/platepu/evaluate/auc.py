"""ROC-AUC with a weight per row, pooled or within condition (modeling.md "Stage S at full scale",
item 11).

One weighted AUC serves the observed measure and every bootstrap replicate: a replicate is the same
rows under other weights, so nothing is copied or dropped. A tied positive-negative pair counts one
half, as in Mann-Whitney (ADR 031 item 3). This replaces the two October copies of
``weighted_auc`` in the count scripts, which are pinned at ``dccab9c``.
"""

from collections.abc import Sequence

import numpy as np


def weighted_auc(positive: np.ndarray, scores: np.ndarray, weight: np.ndarray) -> float:
    """Sum over (positive i, negative j) of w_i w_j [s_i > s_j + 1/2 (s_i = s_j)], normalised.

    Raises:
        ValueError: the positive or the negative rows carry no weight, so no pair exists.
    """
    positive = positive.astype(bool)
    weight = weight.astype(np.float64)
    positive_weight = weight * positive
    negative_weight = weight * ~positive
    if positive_weight.sum() <= 0 or negative_weight.sum() <= 0:
        raise ValueError("an AUC needs weight on both outcomes")
    _, group = np.unique(scores, return_inverse=True)
    negatives_at = np.bincount(
        group, weights=negative_weight, minlength=group.max() + 1
    )
    below = np.cumsum(negatives_at) - negatives_at
    wins = positive_weight * (below[group] + 0.5 * negatives_at[group])
    return float(wins.sum() / (positive_weight.sum() * negative_weight.sum()))


def within_condition_auc(
    positive: np.ndarray,
    scores: np.ndarray,
    weight: np.ndarray,
    condition: np.ndarray,
    conditions: Sequence[str],
) -> tuple[float, int]:
    """The plain mean of each listed condition's AUC, over those still holding both outcomes.

    Each condition counts once whatever its size (rebuild.md "AIChemEco" item 7). Returns the mean
    and how many conditions it averages; ``(nan, 0)`` when no listed condition is usable.
    """
    values = []
    for name in conditions:
        rows = condition == name
        held = weight[rows]
        outcome = positive[rows].astype(bool)
        if (held * outcome).sum() > 0 and (held * ~outcome).sum() > 0:
            values.append(weighted_auc(outcome, scores[rows], held))
    if not values:
        return float("nan"), 0
    return float(np.mean(values)), len(values)

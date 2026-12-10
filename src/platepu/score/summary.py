"""What one stage S run did, in numbers that need no label."""

import math
from typing import Any

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from platepu.score.size import effective_size, size_bin_edges, size_weights

# The top of a ranking the fold check looks at: the best 1 % of U, where a plate is picked from.
TOP_SHARE = 0.01


def score_report(
    scores: np.ndarray,
    fold: np.ndarray,
    positive_in_grid: np.ndarray,
    pair_size: np.ndarray,
    min_positives: int,
) -> dict[str, Any]:
    """The report keys of the fit, for a run whose rows are P first and U after.

    Args:
        scores: The out-of-fold score of every row.
        fold: The fold that scored every row.
        positive_in_grid: One flag per positive: its pair is a pair of the space's grid. Its
            length says where P ends.
        pair_size: Summed heavy atoms of every row.
        min_positives: The config's ``size_bin_min_positives``.
    """
    n_p = len(positive_in_grid)
    positive, unlabeled = scores[:n_p], scores[n_p:]
    ties = np.unique(unlabeled, return_counts=True)[1]
    by_size = pd.Series(unlabeled).corr(pd.Series(pair_size[n_p:]), method="spearman")
    return {
        "n_positives": n_p,
        "n_positives_in_grid": int(positive_in_grid.sum()),
        "n_unlabeled_flat": len(unlabeled),
        "positive_score_deciles": deciles(positive),
        "score_deciles": deciles(unlabeled),
        "n_distinct_scores": len(ties),
        "largest_tie": int(ties.max()),
        "spearman_heavy_atoms": None if math.isnan(by_size) else float(by_size),
        "in_grid_positive_auc": in_grid_auc(positive[positive_in_grid], unlabeled),
        "folds": fold_balance(unlabeled, fold[:n_p], fold[n_p:]),
        "size_weights": weight_summary(pair_size, n_p, min_positives),
    }


def in_grid_auc(in_grid_scores: np.ndarray, unlabeled: np.ndarray) -> float | None:
    """Where the known shelf positives land among U: the rank AUC of the in-grid P over U.

    These pairs are made of the space's own bottles, the closest thing to a positive hidden in U
    that the literature holds; 0.5 means the model ranks them like any unlabeled pair.
    """
    if not len(in_grid_scores):
        return None
    target = np.r_[np.ones(len(in_grid_scores)), np.zeros(len(unlabeled))]
    return float(roc_auc_score(target, np.r_[in_grid_scores, unlabeled]))


def fold_balance(
    unlabeled: np.ndarray, positive_fold: np.ndarray, unlabeled_fold: np.ndarray
) -> list[dict[str, Any]]:
    """Per fold: its rows, and its share of the best 1 % of U.

    The ranking joins the scores of several fold models. A model that scores higher overall would
    fill the top with its own fold; each share should then sit near 1 / n_folds.
    """
    n_top = max(1, int(TOP_SHARE * len(unlabeled)))
    top = np.argsort(-unlabeled, kind="stable")[:n_top]
    return [
        {
            "fold": int(number),
            "n_positives": int((positive_fold == number).sum()),
            "n_unlabeled": int((unlabeled_fold == number).sum()),
            "share_of_top": float((unlabeled_fold[top] == number).mean()),
            "median_score": float(np.median(unlabeled[unlabeled_fold == number])),
        }
        for number in np.unique(unlabeled_fold)
    ]


def weight_summary(
    pair_size: np.ndarray, n_p: int, min_positives: int
) -> dict[str, Any]:
    """The size weights on all rows: the bins, the extreme weights and the positives they are worth.

    Each fold builds its own weights from its training rows; these are the same rule on every row,
    the description of what the folds share.
    """
    target = np.r_[np.ones(n_p, dtype=int), np.zeros(len(pair_size) - n_p, dtype=int)]
    weight = size_weights(pair_size, target, min_positives)[:n_p]
    edges = size_bin_edges(pair_size[n_p:], pair_size[:n_p], min_positives)
    return {
        "bin_edges": [float(edge) for edge in edges],
        "weight_min": float(weight.min()),
        "weight_max": float(weight.max()),
        "effective_positives": effective_size(weight),
    }


def deciles(scores: np.ndarray) -> list[float]:
    """The nine decile cut points, ascending: the shape of a score distribution in a report."""
    return [float(value) for value in np.quantile(scores, np.arange(1, 10) / 10)]

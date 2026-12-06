"""The spy method (Liu et al., ICML 2002) on one pair matrix (docs/design/modeling.md, "Stage S").

Some known positives are hidden among the unlabeled pairs as **spies**. A classifier is fitted on
the remaining positives against everything unlabeled, spies included, and the threshold is put
where nearly all the spies score above it. An unlabeled pair below that threshold is a **reliable
negative**: the classifier ranks it under almost every pair known to work. The final model is
fitted on all of P against the reliable negatives, and its probability ranks the unlabeled pairs.

The threshold is only as good as the spies' resemblance to the positives hidden in U. The report
carries the recall of the spies that lie in the grid for that reason.
"""

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from platepu.score.config import SpyConfig
from platepu.score.fit import fit, out_of_fold_scores, probability

# How far a product of a config fraction and a count may sit from a whole number and still be read
# as it. Without this, 0.95 * 20 = 19.000000000000004 would round up to 20 and recall every spy,
# and 0.58 * 50 = 28.999999999999996 would round down to 28 spies.
TIE_SLACK = 1e-9


@dataclass(frozen=True)
class SpyRun:
    """What one spy run produced.

    Attributes:
        spy: Which positives were hidden, one flag per positive.
        positive_spy_score: The out-of-fold score of every positive; the spies' are the ones the
            threshold is cut from.
        threshold: The score ``spy_recall`` of the spies reach.
        spy_score: The out-of-fold score of every unlabeled pair.
        reliable_negative: Which unlabeled pairs score strictly below the threshold.
        score: The final model's probability for every unlabeled pair.
    """

    spy: np.ndarray
    positive_spy_score: np.ndarray
    threshold: float
    spy_score: np.ndarray
    reliable_negative: np.ndarray
    score: np.ndarray


def pick_spies(candidate: np.ndarray, spy_fraction: float, seed: int) -> np.ndarray:
    """Which positives are hidden: ``spy_fraction`` of the candidates, rounded down, drawn with ``seed``.

    This is the one function that decides who the spies are.

    Args:
        candidate: One flag per positive: it may be a spy.
        spy_fraction: The share of the candidates to hide.
        seed: For the draw.

    Raises:
        ValueError: the fraction rounds down to no spy; a threshold cannot be cut from none.
    """
    eligible = np.flatnonzero(candidate)
    n_spies = math.floor(spy_fraction * len(eligible) + TIE_SLACK)
    if n_spies < 1:
        raise ValueError(
            f"spy_fraction {spy_fraction} of {len(eligible)} candidate positives rounds down "
            "to no spy"
        )
    spy = np.zeros(len(candidate), dtype=bool)
    spy[np.random.default_rng(seed).choice(eligible, size=n_spies, replace=False)] = (
        True
    )
    return spy


def spy_threshold(spy_scores: np.ndarray, spy_recall: float) -> float:
    """The k-th largest spy score, with k = ceil(``spy_recall`` x number of spies).

    A spy counts as recalled at ``>=`` the threshold and an unlabeled pair is a reliable negative
    only strictly below it. So the realised recall is never under the configured one, and a tie
    never moves the threshold: every spy level with the k-th is recalled too.

    Raises:
        ValueError: ``spy_recall`` is outside (0, 1), or there are no spies.
    """
    if not 0.0 < spy_recall < 1.0:
        raise ValueError(
            f"spy_recall must lie strictly between 0 and 1, not {spy_recall}"
        )
    count = spy_scores.size
    if count == 0:
        raise ValueError(
            "no spies: a threshold cannot be cut from an empty score array"
        )
    recalled = min(count, max(1, math.ceil(spy_recall * count - TIE_SLACK)))
    return float(np.sort(spy_scores)[count - recalled])


def run_spy(
    features: np.ndarray, positive_in_grid: np.ndarray, config: SpyConfig
) -> SpyRun:
    """The whole method on one matrix whose first rows are P and the rest U.

    Args:
        features: The pair matrix, P first.
        positive_in_grid: One flag per positive: its pair is a pair of the space's grid. Its
            length says where P ends, and with ``spy_source: in_grid`` it says who may be a spy.
        config: The run's choices.

    Raises:
        ValueError: there is no unlabeled row, or none of them falls below the threshold, in which
            case the final fit would have one class and return a constant.
    """
    n_positives = len(positive_in_grid)
    if len(features) <= n_positives:
        raise ValueError("no unlabeled pair: there is nothing to rank")
    is_positive = np.arange(len(features)) < n_positives
    candidate = (
        positive_in_grid
        if config.spy_source == "in_grid"
        else np.ones(n_positives, dtype=bool)
    )
    spy = pick_spies(candidate, config.spy_fraction, config.seed)
    # What the first model is told: a spy is hidden, so it is labelled like an unlabeled pair.
    labelled_positive = is_positive.copy()
    labelled_positive[:n_positives] = ~spy
    target = labelled_positive.astype(int)
    out_of_fold = out_of_fold_scores(
        features, target, config.n_folds, config.learner_params, config.seed
    )
    threshold = spy_threshold(out_of_fold[:n_positives][spy], config.spy_recall)
    reliable_negative = out_of_fold[n_positives:] < threshold
    if not reliable_negative.any():
        raise ValueError(
            f"no unlabeled pair scores below the spy threshold {threshold}: no reliable negative"
        )
    train = is_positive.copy()
    train[n_positives:] = reliable_negative
    model = fit(
        features[train],
        is_positive[train].astype(int),
        config.learner_params,
        config.seed,
    )
    return SpyRun(
        spy=spy,
        positive_spy_score=out_of_fold[:n_positives],
        threshold=threshold,
        spy_score=out_of_fold[n_positives:],
        reliable_negative=reliable_negative,
        score=probability(model, features[n_positives:]),
    )


def spy_report(
    run: SpyRun,
    positive_in_grid: np.ndarray,
    pair_heavy_atoms: np.ndarray,
    config: SpyConfig,
) -> dict[str, Any]:
    """What the run did, in numbers that need no label.

    Args:
        run: The run.
        positive_in_grid: One flag per positive: its pair is a pair of the space's grid.
        pair_heavy_atoms: The summed heavy atoms of every unlabeled pair, for the size check.
        config: For the configured recall.
    """
    spy_scores = run.positive_spy_score[run.spy]
    in_grid = run.positive_spy_score[run.spy & positive_in_grid]
    ties = np.unique(run.score, return_counts=True)[1]
    by_size = pd.Series(run.score).corr(pd.Series(pair_heavy_atoms), method="spearman")
    return {
        "n_positives": len(run.spy),
        "spy_source": config.spy_source,
        "n_spies": int(run.spy.sum()),
        "spy_recall_configured": config.spy_recall,
        "spy_recall_realised": float((spy_scores >= run.threshold).mean()),
        "threshold": run.threshold,
        "n_reliable_negatives": int(run.reliable_negative.sum()),
        "reliable_negative_share": float(run.reliable_negative.mean()),
        "spy_score_deciles": deciles(spy_scores),
        "unlabeled_spy_score_deciles": deciles(run.spy_score),
        "n_spies_in_grid": len(in_grid),
        "in_grid_spy_recall": float((in_grid >= run.threshold).mean())
        if len(in_grid)
        else None,
        "score_deciles": deciles(run.score),
        "n_distinct_scores": len(ties),
        "largest_tie": int(ties.max()),
        "spearman_heavy_atoms": None if math.isnan(by_size) else float(by_size),
    }


def deciles(scores: np.ndarray) -> list[float]:
    """The nine decile cut points, ascending: the shape of a score distribution in a report."""
    return [float(value) for value in np.quantile(scores, np.arange(1, 10) / 10)]

"""The one place stage S fits its learner, a gradient-boosted classifier on pair fingerprints."""

from collections.abc import Mapping
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold


def fit(
    features: np.ndarray, target: np.ndarray, params: Mapping[str, Any], seed: int
) -> HistGradientBoostingClassifier:
    """Fit the classifier on ``features`` against the 0/1 ``target``."""
    model = HistGradientBoostingClassifier(random_state=seed, **params)
    model.fit(features, target)
    return model


def probability(
    model: HistGradientBoostingClassifier, features: np.ndarray
) -> np.ndarray:
    """The positive-class probability, as float32: the type the score table stores.

    A threshold cut from these scores is then a number the stored scores compare against exactly.
    """
    scores: np.ndarray = model.predict_proba(features)[:, 1]
    return scores.astype(np.float32)


def out_of_fold_scores(
    features: np.ndarray,
    target: np.ndarray,
    n_folds: int,
    params: Mapping[str, Any],
    seed: int,
) -> np.ndarray:
    """One score per row, from the fold model that was not fitted on that row.

    A spy sits in the training set labelled 0. Scored by a model that saw it, a flexible learner
    partly memorises that label; scored out of fold, the question does not arise. The folds are
    stratified on ``target`` and shuffled with ``seed``.

    Raises:
        ValueError: a class has fewer rows than there are folds. scikit-learn only warns then, and
            a fold fitted on one class returns a probability that means nothing.
    """
    smallest = int(np.bincount(np.asarray(target, dtype=int), minlength=2).min())
    if smallest < n_folds:
        raise ValueError(
            f"the smaller class has {smallest} row(s), fewer than the {n_folds} folds: "
            "a fold would be fitted on one class"
        )
    scores = np.empty(len(target), dtype=np.float32)
    splitter = StratifiedKFold(n_splits=n_folds, shuffle=True, random_state=seed)
    for train, held_out in splitter.split(features, target):
        model = fit(features[train], target[train], params, seed)
        scores[held_out] = probability(model, features[held_out])
    return scores

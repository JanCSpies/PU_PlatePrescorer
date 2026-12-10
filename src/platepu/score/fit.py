"""The one place stage S fits its learner, a gradient-boosted classifier on pair fingerprints."""

from collections.abc import Mapping
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold

from platepu.score.config import ScoreConfig
from platepu.score.size import size_weights


def fit(
    features: np.ndarray,
    target: np.ndarray,
    params: Mapping[str, Any],
    seed: int,
    weight: np.ndarray | None = None,
) -> HistGradientBoostingClassifier:
    """Fit the classifier on ``features`` against the 0/1 ``target``, each row weighted by ``weight``."""
    model = HistGradientBoostingClassifier(random_state=seed, **params)
    model.fit(features, target, sample_weight=weight)
    return model


def probability(
    model: HistGradientBoostingClassifier, features: np.ndarray
) -> np.ndarray:
    """The positive-class probability, as float32: the type the score table stores."""
    scores: np.ndarray = model.predict_proba(features)[:, 1]
    return scores.astype(np.float32)


def out_of_fold_scores(
    features: np.ndarray,
    target: np.ndarray,
    config: ScoreConfig,
    pair_size: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """One score per row from the fold model that was not fitted on it, and that fold's number.

    An unlabeled pair sits in the training set labelled 0. Scored by a model that saw it, a
    flexible learner partly memorises that label; scored out of fold, the question does not arise.
    The folds are stratified on ``target`` and shuffled with the seed. Every row is one flat pair,
    so a pair and its stereoisomers are never on both sides of a fold.

    The size weights are built from each fold's training rows alone: the held-out rows never shape
    the bins of the model that scores them.

    Raises:
        ValueError: a class has fewer rows than there are folds (scikit-learn only warns, and a fold
            fitted on one class returns a probability that means nothing).
    """
    smallest = int(np.bincount(np.asarray(target, dtype=int), minlength=2).min())
    if smallest < config.n_folds:
        raise ValueError(
            f"the smaller class has {smallest} row(s), fewer than the {config.n_folds} folds: "
            "a fold would be fitted on one class"
        )
    scores = np.empty(len(target), dtype=np.float32)
    fold = np.empty(len(target), dtype=np.int8)
    splitter = StratifiedKFold(
        n_splits=config.n_folds, shuffle=True, random_state=config.seed
    )
    for number, (train, held_out) in enumerate(splitter.split(features, target)):
        weight = size_weights(
            pair_size[train], target[train], config.size_bin_min_positives
        )
        model = fit(
            features[train], target[train], config.learner_params, config.seed, weight
        )
        scores[held_out] = probability(model, features[held_out])
        fold[held_out] = number
    return scores, fold

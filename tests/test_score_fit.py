"""Tests for platepu.score.fit: the learner and its out-of-fold scores (docs/design/modeling.md, ADR 063).

Written 2026-12-06 before the code. The data are 40 random binary rows with a random target, made up
here: a flexible learner memorises them, so a score from a model that saw the row would show.
"""

import numpy as np
import pytest
from sklearn.model_selection import StratifiedKFold

from platepu.score.fit import fit, out_of_fold_scores, probability

PARAMS = {"max_iter": 20, "early_stopping": False, "min_samples_leaf": 1}
SEED = 5
N_FOLDS = 4


def noise() -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(0)
    features = rng.integers(0, 2, size=(40, 6)).astype(np.float64)
    target = np.tile([0, 1], 20)
    return features, target


def test_each_row_is_scored_by_the_fold_model_that_did_not_train_on_it() -> None:
    """Fold 1 by hand with the same splitter: fit on its training rows, score its held-out rows."""
    features, target = noise()
    splitter = StratifiedKFold(n_splits=N_FOLDS, shuffle=True, random_state=SEED)
    train, held_out = next(iter(splitter.split(features, target)))
    model = fit(features[train], target[train], PARAMS, SEED)
    by_hand = probability(model, features[held_out])
    scores = out_of_fold_scores(features, target, N_FOLDS, PARAMS, SEED)
    assert np.array_equal(scores[held_out], by_hand)


def test_out_of_fold_scores_are_less_sure_than_in_sample_scores_on_noise() -> None:
    """On a random target the fitted model learns the training rows by heart; held out, it cannot."""
    features, target = noise()
    in_sample = probability(fit(features, target, PARAMS, SEED), features)
    scores = out_of_fold_scores(features, target, N_FOLDS, PARAMS, SEED)
    assert np.abs(in_sample - target).mean() < np.abs(scores - target).mean()


def test_scores_are_float32_one_per_row() -> None:
    features, target = noise()
    scores = out_of_fold_scores(features, target, N_FOLDS, PARAMS, SEED)
    assert scores.dtype == np.float32
    assert scores.shape == (40,)
    assert (
        probability(fit(features, target, PARAMS, SEED), features).dtype == np.float32
    )


def test_the_same_seed_gives_the_same_scores() -> None:
    features, target = noise()
    first = out_of_fold_scores(features, target, N_FOLDS, PARAMS, SEED)
    second = out_of_fold_scores(features, target, N_FOLDS, PARAMS, SEED)
    assert np.array_equal(first, second)


def test_probability_is_the_positive_class() -> None:
    """Fitted on a column that equals the target, a row of 1 scores above a row of 0."""
    features = np.array([[0.0], [0.0], [0.0], [1.0], [1.0], [1.0]])
    target = np.array([0, 0, 0, 1, 1, 1])
    model = fit(features, target, PARAMS, SEED)
    low, high = probability(model, np.array([[0.0], [1.0]]))
    assert high > 0.5 > low


def test_a_learner_param_reaches_the_model() -> None:
    features, target = noise()
    model = fit(features, target, PARAMS, SEED)
    assert model.max_iter == 20
    with pytest.raises(TypeError):
        fit(features, target, {"max_iter": 20, "not_a_param": 1}, SEED)


def test_a_class_with_fewer_rows_than_folds_is_refused() -> None:
    """3 positives against 37 negatives and 4 folds: a fold would be fitted without a positive."""
    features, _ = noise()
    target = np.zeros(40, dtype=int)
    target[:3] = 1
    with pytest.raises(ValueError, match="fewer than the 4 folds"):
        out_of_fold_scores(features, target, N_FOLDS, PARAMS, SEED)


def test_a_class_with_exactly_as_many_rows_as_folds_is_scored() -> None:
    features, _ = noise()
    target = np.zeros(40, dtype=int)
    target[:N_FOLDS] = 1
    scores = out_of_fold_scores(features, target, N_FOLDS, PARAMS, SEED)
    assert scores.shape == (40,)


def test_a_target_of_one_class_only_is_refused() -> None:
    features, _ = noise()
    with pytest.raises(ValueError, match="0 row"):
        out_of_fold_scores(features, np.ones(40, dtype=int), N_FOLDS, PARAMS, SEED)

"""Tests for platepu.score.fit: the learner and its out-of-fold scores (docs/design/methods.md).

The data are 40 random binary rows with a random target, made up here: a flexible learner
memorises them, so a score from a model that saw the row would show.
"""

import numpy as np
import pytest
from sklearn.model_selection import StratifiedKFold

from platepu.score.config import ScoreConfig
from platepu.score.fit import fit, out_of_fold_scores, probability
from platepu.score.size import size_weights

PARAMS = {"max_iter": 20, "early_stopping": False, "min_samples_leaf": 1}
SEED = 5
N_FOLDS = 4


def config(min_positives: int = 3) -> ScoreConfig:
    return ScoreConfig(
        p_width="all", size_bin_min_positives=min_positives, n_folds=N_FOLDS,
        learner_params=PARAMS, seed=SEED,
    )  # fmt: skip


def noise() -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(0)
    features = rng.integers(0, 2, size=(40, 6)).astype(np.float64)
    target = np.tile([0, 1], 20)
    return features, target


def sizes() -> np.ndarray:
    return np.random.default_rng(3).integers(10, 40, 40).astype(float)


def test_each_row_is_scored_by_the_fold_model_that_did_not_train_on_it() -> None:
    """Fold 1 by hand with the same splitter: size weights built on its training rows alone, the
    fit, then its held-out rows scored; the run agrees."""
    features, target = noise()
    pair_size = sizes()
    splitter = StratifiedKFold(n_splits=N_FOLDS, shuffle=True, random_state=SEED)
    train, held_out = next(iter(splitter.split(features, target)))
    weight = size_weights(pair_size[train], target[train], 3)
    model = fit(features[train], target[train], PARAMS, SEED, weight)
    scores, fold = out_of_fold_scores(features, target, config(), pair_size)
    assert np.array_equal(scores[held_out], probability(model, features[held_out]))
    assert set(fold[held_out]) == {0}


def test_a_size_weight_reaches_the_learner() -> None:
    """Weighted and unweighted fits on the same rows give different scores."""
    features, target = noise()
    weight = size_weights(sizes(), target, 3)
    weighted = probability(fit(features, target, PARAMS, SEED, weight), features)
    plain = probability(fit(features, target, PARAMS, SEED), features)
    assert not np.array_equal(weighted, plain)


def test_a_weight_of_zero_is_a_row_left_out() -> None:
    features, target = noise()
    weight = np.ones(40)
    weight[:6] = 0.0
    zeroed = probability(fit(features, target, PARAMS, SEED, weight), features)
    removed = probability(fit(features[6:], target[6:], PARAMS, SEED), features)
    assert np.allclose(zeroed, removed, atol=1e-6)


def test_out_of_fold_scores_are_less_sure_than_in_sample_scores_on_noise() -> None:
    """On a random target the fitted model learns the training rows by heart; held out, it cannot."""
    features, target = noise()
    in_sample = probability(fit(features, target, PARAMS, SEED), features)
    scores, _ = out_of_fold_scores(features, target, config(), sizes())
    assert np.abs(in_sample - target).mean() < np.abs(scores - target).mean()


def test_scores_are_float32_one_per_row_and_every_row_has_a_fold() -> None:
    features, target = noise()
    scores, fold = out_of_fold_scores(features, target, config(), sizes())
    assert scores.dtype == np.float32
    assert scores.shape == fold.shape == (40,)
    assert sorted(set(fold)) == list(range(N_FOLDS))


def test_the_same_seed_gives_the_same_scores() -> None:
    features, target = noise()
    first, _ = out_of_fold_scores(features, target, config(), sizes())
    second, _ = out_of_fold_scores(features, target, config(), sizes())
    assert np.array_equal(first, second)


def test_probability_is_the_positive_class() -> None:
    """Fitted on a column that equals the target, a row of 1 scores above a row of 0."""
    features = np.array([[0.0], [0.0], [0.0], [1.0], [1.0], [1.0]])
    target = np.array([0, 0, 0, 1, 1, 1])
    low, high = probability(
        fit(features, target, PARAMS, SEED), np.array([[0.0], [1.0]])
    )
    assert high > 0.5 > low


def test_a_learner_param_reaches_the_model() -> None:
    features, target = noise()
    assert fit(features, target, PARAMS, SEED).max_iter == 20
    with pytest.raises(TypeError):
        fit(features, target, {"max_iter": 20, "not_a_param": 1}, SEED)


def test_a_class_with_fewer_rows_than_folds_is_refused() -> None:
    """3 positives against 37 negatives and 4 folds: a fold would be fitted without a positive."""
    features, _ = noise()
    target = np.zeros(40, dtype=int)
    target[:3] = 1
    with pytest.raises(ValueError, match="fewer than the 4 folds"):
        out_of_fold_scores(features, target, config(), sizes())


def test_a_target_of_one_class_only_is_refused() -> None:
    features, _ = noise()
    with pytest.raises(ValueError, match="0 row"):
        out_of_fold_scores(features, np.ones(40, dtype=int), config(), sizes())

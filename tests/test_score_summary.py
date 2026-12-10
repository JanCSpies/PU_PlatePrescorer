"""Tests for platepu.score.summary: the label-free numbers of a stage S run."""

import numpy as np
import pytest

from platepu.score.summary import fold_balance, in_grid_auc, score_report


def test_in_grid_positives_above_every_unlabeled_pair_give_an_auc_of_one() -> None:
    assert in_grid_auc(np.array([0.9, 0.8]), np.array([0.1, 0.2, 0.3])) == 1.0


def test_in_grid_positives_ranked_like_u_give_one_half() -> None:
    assert in_grid_auc(np.array([0.5]), np.array([0.5, 0.5])) == pytest.approx(0.5)


def test_without_in_grid_positives_the_auc_is_null() -> None:
    assert in_grid_auc(np.array([]), np.array([0.1, 0.2])) is None


def test_a_fold_that_scores_higher_fills_the_top() -> None:
    """Fold 1 scores every pair above fold 0: the best 1 % is all fold 1."""
    unlabeled = np.r_[np.full(100, 0.1), np.full(100, 0.9)]
    fold = np.r_[np.zeros(100, dtype=int), np.ones(100, dtype=int)]
    balance = fold_balance(unlabeled, np.array([0, 1]), fold)
    assert [row["share_of_top"] for row in balance] == [0.0, 1.0]
    assert [row["n_unlabeled"] for row in balance] == [100, 100]


def test_the_report_counts_p_and_u_and_describes_the_weights() -> None:
    rng = np.random.default_rng(0)
    scores = rng.random(60).astype(np.float32)
    fold = np.tile([0, 1], 30)
    in_grid = np.zeros(20, dtype=bool)
    in_grid[:3] = True
    size = rng.integers(10, 40, 60).astype(float)
    report = score_report(scores, fold, in_grid, size, 5)
    assert (
        report["n_positives"],
        report["n_positives_in_grid"],
        report["n_unlabeled_flat"],
    ) == (20, 3, 40)
    assert report["size_weights"]["effective_positives"] <= 20
    assert len(report["folds"]) == 2

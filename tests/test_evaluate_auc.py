"""Tests for ``platepu.evaluate.auc``: the weighted ROC-AUC and the within-condition mean.

Written 2026-12-01, BEFORE the code (docs/design/modeling.md "Stage S at full scale" item 11, stage
E, piece D1). Everything is made up; the October reference is ``weighted_auc`` in
``scripts/counts/count_pu_aucs.py`` (retired, kept at ``dccab9c``), whose behaviour these tests restate and do not import.

``weighted_auc`` is the Mann-Whitney statistic with a weight per row: a tied positive-negative pair
counts one half. ``within_condition_auc`` is the AIChemEco primary measure (rebuild.md "AIChemEco"
item 7): the plain mean over the conditions that still hold both outcomes, each condition once.
"""

import math

import numpy as np
import pytest
from sklearn.metrics import roc_auc_score

from platepu.evaluate.auc import weighted_auc, within_condition_auc


def arrays(
    positive: list[bool], scores: list[float], weight: list[float] | None = None
):
    weight = [1.0] * len(positive) if weight is None else weight
    return (
        np.array(positive),
        np.array(scores, dtype=float),
        np.array(weight, dtype=float),
    )


@pytest.mark.parametrize("seed", range(5))
def test_weighted_auc_equals_sklearn_with_sample_weight(seed: int) -> None:
    generator = np.random.default_rng(seed)
    positive = generator.random(60) < 0.4
    scores = generator.integers(0, 8, 60).astype(float)  # few values: many ties
    weight = generator.random(60) + 0.1
    expected = roc_auc_score(positive, scores, sample_weight=weight)
    assert weighted_auc(positive, scores, weight) == pytest.approx(expected)


def test_tied_positive_negative_pair_counts_one_half() -> None:
    # positives 2, 1; negatives 1, 0: pairs 2>1, 2>0, 1=1 (half), 1>0 -> 3.5 of 4
    positive, scores, weight = arrays([True, True, False, False], [2, 1, 1, 0])
    assert weighted_auc(positive, scores, weight) == pytest.approx(0.875)


def test_all_scores_equal_is_one_half() -> None:
    positive, scores, weight = arrays([True, False, False, True, False], [7] * 5)
    assert weighted_auc(positive, scores, weight) == pytest.approx(0.5)


def test_perfect_and_reversed_ranking() -> None:
    positive = np.array([True, True, False, False])
    weight = np.ones(4)
    assert weighted_auc(positive, np.array([4.0, 3.0, 2.0, 1.0]), weight) == 1.0
    assert weighted_auc(positive, np.array([1.0, 2.0, 3.0, 4.0]), weight) == 0.0


def test_integer_weights_equal_row_repetition() -> None:
    positive, scores, _ = arrays(
        [True, False, True, False, False], [0.9, 0.9, 0.2, 0.5, 0.1]
    )
    weight = np.array([2.0, 1.0, 3.0, 2.0, 1.0])
    repeated = np.repeat(np.arange(5), weight.astype(int))
    by_weight = weighted_auc(positive, scores, weight)
    by_repetition = weighted_auc(
        positive[repeated], scores[repeated], np.ones(len(repeated))
    )
    assert by_weight == pytest.approx(by_repetition)


def test_row_with_weight_zero_is_as_if_absent() -> None:
    positive, scores, weight = arrays(
        [True, False, True, False], [0.9, 0.5, 0.1, 0.8], [1, 1, 0, 1]
    )
    kept = np.array([True, True, False, True])
    assert weighted_auc(positive, scores, weight) == pytest.approx(
        weighted_auc(positive[kept], scores[kept], np.ones(3))
    )


def test_no_positive_weight_raises() -> None:
    positive, scores, weight = arrays([True, False, False], [1, 2, 3], [0, 1, 1])
    with pytest.raises(ValueError):
        weighted_auc(positive, scores, weight)


def test_no_negative_weight_raises() -> None:
    positive, scores, weight = arrays([True, True, False], [1, 2, 3], [1, 1, 0])
    with pytest.raises(ValueError):
        weighted_auc(positive, scores, weight)


# --- within_condition_auc -------------------------------------------------------------------
#
# c1: positives 3 and 1, negatives 2 and 0     -> pairs 3>2 3>0 1<2 1>0           = 3/4
# c2: one positive and one negative, tied      -> 1/2
# c3: positives only                           -> skipped, not counted
# c4: six rows, perfectly separated            -> 1  (counts once, like the two-row c2)
# c5: reversed, but not listed in `conditions` -> ignored
CONDITION = np.array(["c1"] * 4 + ["c2"] * 2 + ["c3"] * 2 + ["c4"] * 6 + ["c5"] * 4)
POSITIVE = np.array(
    [True, True, False, False]
    + [True, False]
    + [True, True]
    + [True, True, True, False, False, False]
    + [True, True, False, False]
)
SCORES = np.array(
    [3.0, 1.0, 2.0, 0.0]
    + [1.0, 1.0]
    + [5.0, 4.0]
    + [9.0, 8.0, 7.0, 3.0, 2.0, 1.0]
    + [0.0, 1.0, 8.0, 9.0]
)


def test_within_condition_mean_is_written_by_hand() -> None:
    value, count = within_condition_auc(
        POSITIVE, SCORES, np.ones(len(SCORES)), CONDITION, ["c1", "c2", "c3", "c4"]
    )
    assert (value, count) == (pytest.approx((0.75 + 0.5 + 1.0) / 3), 3)


def test_condition_with_one_outcome_is_skipped_and_not_counted() -> None:
    value, count = within_condition_auc(
        POSITIVE, SCORES, np.ones(len(SCORES)), CONDITION, ["c3", "c4"]
    )
    assert (value, count) == (1.0, 1)


def test_condition_outside_the_list_is_ignored() -> None:
    listed, _ = within_condition_auc(
        POSITIVE, SCORES, np.ones(len(SCORES)), CONDITION, ["c1", "c2"]
    )
    assert listed == pytest.approx(0.625)  # c5 (AUC 0) would drag it down if it counted


def test_each_condition_counts_once_whatever_its_size() -> None:
    # c4 has six rows and c2 two: a pooled mean would not be the plain mean of 1.0 and 0.5
    value, count = within_condition_auc(
        POSITIVE, SCORES, np.ones(len(SCORES)), CONDITION, ["c2", "c4"]
    )
    assert (value, count) == (pytest.approx(0.75), 2)


def test_condition_whose_negatives_have_no_weight_is_skipped() -> None:
    weight = np.ones(len(SCORES))
    weight[CONDITION == "c2"] = np.where(POSITIVE[CONDITION == "c2"], 1.0, 0.0)
    value, count = within_condition_auc(
        POSITIVE, SCORES, weight, CONDITION, ["c1", "c2"]
    )
    assert (value, count) == (pytest.approx(0.75), 1)


def test_no_condition_with_both_outcomes_gives_nan_and_zero() -> None:
    value, count = within_condition_auc(
        POSITIVE, SCORES, np.ones(len(SCORES)), CONDITION, ["c3"]
    )
    assert math.isnan(value)
    assert count == 0

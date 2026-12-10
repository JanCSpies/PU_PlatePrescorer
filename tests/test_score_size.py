"""Tests for platepu.score.size: the positives weighted to U's pair-size distribution.

Every size array is written by hand, so each bin and weight can be checked on paper.
"""

import numpy as np
import pytest

from platepu.score.size import effective_size, size_bin_edges, size_weights


def rows(
    positive_size: list[int], unlabeled_size: list[int]
) -> tuple[np.ndarray, np.ndarray]:
    size = np.array([*positive_size, *unlabeled_size], dtype=float)
    target = np.r_[
        np.ones(len(positive_size), dtype=int), np.zeros(len(unlabeled_size), dtype=int)
    ]
    return size, target


def test_a_positive_in_a_bin_u_fills_twice_as_much_as_p_weighs_two() -> None:
    """U: half small (10), half large (30). P: a quarter small, three quarters large, 4 per bin
    at least. Small positives weigh 0.5 / 0.25 = 2, large ones 0.5 / 0.75 = 2/3."""
    size, target = rows([10] * 4 + [30] * 12, [10] * 50 + [30] * 50)
    weight = size_weights(size, target, min_positives=4)
    assert np.allclose(weight[:4], 2.0)
    assert np.allclose(weight[4:16], 2 / 3)
    assert np.allclose(weight[16:], 1.0)


def test_the_weights_of_the_positives_average_one() -> None:
    rng = np.random.default_rng(0)
    size, target = rows(
        list(rng.integers(15, 50, 300)), list(rng.integers(8, 35, 1000))
    )
    weight = size_weights(size, target, min_positives=20)
    assert weight[target == 1].mean() == pytest.approx(1.0)


def test_a_bin_short_of_positives_is_merged_with_its_neighbour() -> None:
    """U deciles give edges between 10 and 30; only 2 positives are small, fewer than 3, so the
    small bin merges into the large one and every positive weighs 1."""
    size, target = rows([10] * 2 + [30] * 10, [10] * 50 + [30] * 50)
    assert len(size_bin_edges(size[12:], size[:12], 3)) == 0
    assert np.allclose(size_weights(size, target, min_positives=3), 1.0)


def test_the_last_bin_short_of_positives_merges_to_the_left() -> None:
    size, _ = rows([10] * 10 + [30] * 2, [10] * 50 + [30] * 50)
    edges = size_bin_edges(size[12:], size[:12], 3)
    assert len(edges) == 0


def test_every_bin_keeps_at_least_the_minimum_of_positives() -> None:
    rng = np.random.default_rng(1)
    positive = rng.integers(15, 60, 500).astype(float)
    unlabeled = rng.integers(5, 40, 2000).astype(float)
    edges = size_bin_edges(unlabeled, positive, 50)
    counts = np.bincount(np.searchsorted(edges, positive, side="right"))
    assert counts.min() >= 50
    assert (
        np.bincount(
            np.searchsorted(edges, unlabeled, side="right"), minlength=len(counts)
        ).min()
        > 0
    )


def test_too_few_positives_for_one_bin_are_refused() -> None:
    size, target = rows([10, 30], [10] * 50)
    with pytest.raises(ValueError, match="size_bin_min_positives"):
        size_weights(size, target, min_positives=3)


def test_a_pair_without_a_size_is_refused() -> None:
    size, target = rows([10] * 4, [10] * 10)
    size[0] = np.nan
    with pytest.raises(ValueError, match="no size"):
        size_weights(size, target, min_positives=2)


def test_without_an_unlabeled_pair_there_is_nothing_to_weight_to() -> None:
    size, target = rows([10] * 4, [])
    with pytest.raises(ValueError, match="no unlabeled pair"):
        size_weights(size, target, min_positives=2)


def test_equal_weights_are_worth_their_number() -> None:
    assert effective_size(np.ones(40)) == pytest.approx(40)
    assert effective_size(np.array([1.0, 1.0, 1.0, 9.0])) < 4


def test_positives_smaller_than_every_unlabeled_pair_are_not_weighted_zero() -> None:
    """U's smallest size, 20, is also its first decile: the bin below 20 holds 5 positives and no
    U pair. It is merged upwards, so no positive weighs 0."""
    size, target = rows([12] * 5 + [30] * 5, [20] * 30 + [25, 26, 27, 28, 29, 30, 31])
    weight = size_weights(size, target, min_positives=2)
    assert weight[target == 1].min() > 0
    assert weight[target == 1].mean() == pytest.approx(1.0)

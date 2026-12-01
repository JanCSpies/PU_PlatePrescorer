"""Tests for ``platepu.evaluate.bootstrap``: the panel, the measure and the paired pigeonhole interval.

Written 2026-12-01, BEFORE the code (modeling.md "Stage S at full scale" item 11, the beat rule).
The October reference is ``pigeonhole_interval`` in ``scripts/counts/count_pu_aucs.py`` (retired, at ``dccab9c``). Everything
is made up.

The rule being pinned: each replicate draws the role-A flat keys and the role-B flat keys with
replacement, independently, as many as the role has (A first, then B, from one
``numpy.random.default_rng(seed)``); a row's weight is the product of the two keys' draw counts; the
same weights serve the model and the control; a replicate with no measure for either is discarded and
counted; the interval is ``numpy.percentile(differences, [2.5, 97.5])``; the model beats the control
when the lower end is strictly above 0.

The toy AIChemEco panel (10 rows, 2 acids x 2 amines, 3 conditions) is the one the hand-written
numbers refer to. Row order, condition: pair -> label
    c1  rows 0-3  a1b1 T, a1b2 T, a2b1 F, a2b2 F
    c2  rows 4-7  a1b1 T, a2b2 T, a2b1 F, a1b2 F
    c3  rows 8-9  a1b1 T, a2b2 T            (one outcome: not in Q)
and the score of a pair is 4 (a1b1), 3 (a1b2), 2 (a2b2), 1 (a2b1). Then c1 has AUC 1 and c2 has
pairs 4>1, 4>3, 2>1, 2<3 = 3/4, so the within-condition mean is 7/8 over 2 conditions.
"""

import dataclasses
import math

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import roc_auc_score

from platepu.evaluate.bootstrap import (
    Interval,
    Panel,
    beats,
    measure,
    paired_interval,
    panel,
    pigeonhole_weights,
)

ROWS = [
    ("c1", "a1", "b1", True), ("c1", "a1", "b2", True),
    ("c1", "a2", "b1", False), ("c1", "a2", "b2", False),
    ("c2", "a1", "b1", True), ("c2", "a2", "b2", True),
    ("c2", "a2", "b1", False), ("c2", "a1", "b2", False),
    ("c3", "a1", "b1", True), ("c3", "a2", "b2", True),
]  # fmt: skip
PAIR_SCORE = {
    ("a1", "b1"): 4.0,
    ("a1", "b2"): 3.0,
    ("a2", "b2"): 2.0,
    ("a2", "b1"): 1.0,
}


def toy_frame() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "condition": [row[0] for row in ROWS],
            "key_a_flat": [row[1] for row in ROWS],
            "key_b_flat": [row[2] for row in ROWS],
            "label": [row[3] for row in ROWS],
        }
    )


def toy_scores() -> np.ndarray:
    return np.array([PAIR_SCORE[(row[1], row[2])] for row in ROWS])


def grid_frame(n_a: int = 8, n_b: int = 8) -> pd.DataFrame:
    """A pooled panel: every acid with every amine once, positive when (i + j) is even."""
    pairs = [(i, j) for i in range(n_a) for j in range(n_b)]
    return pd.DataFrame(
        {
            "condition": "only",
            "key_a_flat": [f"a{i}" for i, _ in pairs],
            "key_b_flat": [f"b{j}" for _, j in pairs],
            "label": [(i + j) % 2 == 0 for i, j in pairs],
        }
    )


def grid_scores(frame: pd.DataFrame, seed: int = 3) -> tuple[np.ndarray, np.ndarray]:
    """(perfect, random): the first is the label, the second made-up numbers."""
    perfect = frame["label"].to_numpy().astype(float)
    return perfect, np.random.default_rng(seed).random(len(frame))


# --- panel ----------------------------------------------------------------------------------


def test_panel_fixes_q_on_the_full_data() -> None:
    toy = panel(toy_frame(), within_condition=True)
    assert set(toy.conditions) == {"c1", "c2"}  # c3 holds one outcome
    assert toy.positive.dtype == bool
    assert len(toy.positive) == 10


def test_panel_codes_flat_keys_from_zero_per_role() -> None:
    toy = panel(toy_frame(), within_condition=True)
    assert sorted(set(toy.a_index.tolist())) == [0, 1]
    assert sorted(set(toy.b_index.tolist())) == [0, 1]
    # one code per key: rows with the same key share it, rows with another do not
    keys = toy_frame()["key_a_flat"].to_numpy()
    assert (toy.a_index[keys == "a1"] == toy.a_index[keys == "a1"][0]).all()
    assert toy.a_index[keys == "a1"][0] != toy.a_index[keys == "a2"][0]


def test_pooled_panel_has_no_conditions() -> None:
    assert panel(grid_frame(), within_condition=False).conditions is None


def test_panel_is_frozen() -> None:
    toy = panel(toy_frame(), within_condition=True)
    with pytest.raises(dataclasses.FrozenInstanceError):
        toy.conditions = None  # type: ignore[misc]


# --- measure --------------------------------------------------------------------------------


def test_within_condition_measure_is_the_hand_written_mean() -> None:
    toy = panel(toy_frame(), within_condition=True)
    value, count = measure(toy, toy_scores(), np.ones(10))
    assert (value, count) == (pytest.approx(0.875), 2)


def test_condition_that_loses_its_positives_leaves_the_mean() -> None:
    toy = panel(toy_frame(), within_condition=True)
    weight = np.ones(10)
    weight[[4, 5]] = 0  # the two positives of c2
    assert measure(toy, toy_scores(), weight) == (pytest.approx(1.0), 1)


def test_no_condition_left_gives_nan_and_zero() -> None:
    toy = panel(toy_frame(), within_condition=True)
    weight = np.ones(10)
    weight[[0, 1, 4, 5]] = 0  # every positive of c1 and c2
    value, count = measure(toy, toy_scores(), weight)
    assert math.isnan(value)
    assert count == 0


def test_pooled_measure_is_the_weighted_auc_and_one() -> None:
    frame = grid_frame()
    _, scores = grid_scores(frame)
    value, count = measure(
        panel(frame, within_condition=False), scores, np.ones(len(frame))
    )
    assert count == 1
    assert value == pytest.approx(roc_auc_score(frame["label"], scores))


def test_pooled_measure_with_one_class_weightless_is_nan_and_zero() -> None:
    frame = grid_frame()
    _, scores = grid_scores(frame)
    weight = np.where(frame["label"], 0.0, 1.0)
    value, count = measure(panel(frame, within_condition=False), scores, weight)
    assert math.isnan(value)
    assert count == 0


# --- pigeonhole_weights ---------------------------------------------------------------------


class PlantedDraws:
    """A stand-in generator that returns the draws it was given, role A first, then role B."""

    def __init__(self, *draws: list[int]) -> None:
        self.draws = [np.array(draw) for draw in draws]

    def integers(self, low, high=None, size=None, **_):
        draw = self.draws.pop(0)
        assert size == len(draw)
        return draw

    def choice(self, population, size=None, replace=True, **_):
        draw = self.draws.pop(0)
        assert size == len(draw) and replace
        return draw


def cross_panel(n_a: int, n_b: int) -> Panel:
    frame = grid_frame(n_a, n_b)
    return panel(frame, within_condition=False)


def test_a_key_drawn_twice_doubles_its_rows_weight() -> None:
    # acids a0..a2, amines b0..b1, rows a0b0 a0b1 a1b0 a1b1 a2b0 a2b1.
    # Acid draws 0, 0, 2: a0 twice, a1 never, a2 once. Amine draws 1, 1: b1 twice, b0 never.
    weight = pigeonhole_weights(cross_panel(3, 2), PlantedDraws([0, 0, 2], [1, 1]))
    assert weight.tolist() == [0, 4, 0, 0, 0, 2]


def test_weights_are_the_product_of_draw_counts_and_sum_to_n_a_times_n_b() -> None:
    for seed in range(20):
        weight = pigeonhole_weights(cross_panel(5, 4), np.random.default_rng(seed))
        grid = weight.reshape(5, 4)
        assert grid.sum() == 20  # (sum of acid counts) x (sum of amine counts) = 5 x 4
        assert np.linalg.matrix_rank(grid) == 1  # an outer product of two count vectors


def test_pigeonhole_draws_acids_first_then_amines_from_the_given_generator() -> None:
    seeded = np.random.default_rng(11)
    acids = np.bincount(seeded.integers(0, 5, 5), minlength=5)
    amines = np.bincount(seeded.integers(0, 4, 4), minlength=4)
    weight = pigeonhole_weights(cross_panel(5, 4), np.random.default_rng(11))
    assert weight.reshape(5, 4).tolist() == np.outer(acids, amines).tolist()


# --- paired_interval and beats ----------------------------------------------------------------


def test_fixed_seed_gives_identical_intervals_twice() -> None:
    frame = grid_frame()
    perfect, scores = grid_scores(frame)
    pooled = panel(frame, within_condition=False)
    first = paired_interval(pooled, perfect, scores, resamples=200, seed=5)
    second = paired_interval(pooled, perfect, scores, resamples=200, seed=5)
    assert first == second
    assert isinstance(first, Interval)


def test_another_seed_gives_another_interval() -> None:
    frame = grid_frame()
    perfect, scores = grid_scores(frame)
    pooled = panel(frame, within_condition=False)
    first = paired_interval(pooled, perfect, scores, resamples=200, seed=5)
    other = paired_interval(pooled, perfect, scores, resamples=200, seed=6)
    assert (first.low, first.high) != (other.low, other.high)


def test_perfect_model_against_random_control_beats() -> None:
    frame = grid_frame()
    perfect, scores = grid_scores(frame)
    interval = paired_interval(
        panel(frame, within_condition=False), perfect, scores, resamples=200, seed=5
    )
    assert interval.observed == pytest.approx(
        1.0 - roc_auc_score(frame["label"], scores)
    )
    assert interval.low > 0
    assert beats(interval)


def test_model_equal_to_control_has_a_zero_interval_and_does_not_beat() -> None:
    frame = grid_frame()
    _, scores = grid_scores(frame)
    interval = paired_interval(
        panel(frame, within_condition=False), scores, scores, resamples=100, seed=5
    )
    assert (interval.observed, interval.low, interval.high) == (0.0, 0.0, 0.0)
    assert not beats(interval)


def test_beats_needs_the_lower_end_strictly_above_zero() -> None:
    def interval(low: float) -> Interval:
        return Interval(observed=0.1, low=low, high=0.2, kept=10, discarded=0)

    assert not beats(interval(0.0))
    assert not beats(interval(-0.01))
    assert beats(interval(1e-9))


def test_interval_is_frozen() -> None:
    interval = Interval(observed=0.1, low=0.0, high=0.2, kept=10, discarded=0)
    with pytest.raises(dataclasses.FrozenInstanceError):
        interval.low = 1.0  # type: ignore[misc]


def test_interval_is_the_percentiles_of_the_paired_differences() -> None:
    # Re-derived from the public pieces: one generator, one pair of draws per replicate, the same
    # weights for model and control, nan replicates dropped, numpy.percentile with its default.
    frame = grid_frame()
    perfect, scores = grid_scores(frame)
    pooled = panel(frame, within_condition=False)
    generator = np.random.default_rng(5)
    differences = []
    for _ in range(150):
        weight = pigeonhole_weights(pooled, generator)
        differences.append(
            measure(pooled, perfect, weight)[0] - measure(pooled, scores, weight)[0]
        )
    expected = np.percentile(differences, [2.5, 97.5])
    interval = paired_interval(pooled, perfect, scores, resamples=150, seed=5)
    assert (interval.low, interval.high) == (expected[0], expected[1])
    assert (interval.kept, interval.discarded) == (150, 0)


def test_replicates_that_lose_a_class_are_discarded_and_counted() -> None:
    # One positive pair of four: a replicate needs both a0 and b0 drawn to keep it (about half do).
    frame = pd.DataFrame(
        {
            "condition": "only",
            "key_a_flat": ["a0", "a0", "a1", "a1"],
            "key_b_flat": ["b0", "b1", "b0", "b1"],
            "label": [True, False, False, False],
        }
    )
    pooled = panel(frame, within_condition=False)
    model = np.array([4.0, 3.0, 2.0, 1.0])
    control = np.array([1.0, 2.0, 3.0, 4.0])
    interval = paired_interval(pooled, model, control, resamples=200, seed=9)
    assert interval.kept + interval.discarded == 200
    assert 40 < interval.discarded < 160
    assert interval.observed == pytest.approx(1.0)
    # the kept replicates are exactly those with a positive and a negative left
    generator = np.random.default_rng(9)
    lost = 0
    for _ in range(200):
        weight = pigeonhole_weights(pooled, generator)
        lost += int(
            not ((weight * frame["label"]).any() and (weight * ~frame["label"]).any())
        )
    assert interval.discarded == lost


def test_within_condition_interval_uses_q_fixed_on_the_full_data() -> None:
    toy = panel(toy_frame(), within_condition=True)
    control = np.full(10, 1.0)  # every condition 0.5
    interval = paired_interval(toy, toy_scores(), control, resamples=100, seed=2)
    assert interval.observed == pytest.approx(0.875 - 0.5)
    assert interval.kept + interval.discarded == 100
    assert interval.kept > 0

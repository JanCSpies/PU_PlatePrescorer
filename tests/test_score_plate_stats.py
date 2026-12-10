"""Tests for platepu.score.plate_stats: the variance of a plate's hit rate and the difference interval.

On a full matrix Henderson's estimate reduces to the textbook two-way ANOVA result
``(MS_row + MS_column - MS_error) / (R C)``; that is checked against a hand computation. The error
rate of the interval is checked by a small simulation of two 8 x 12 plates with no true difference.
"""

import numpy as np
import pytest
from scipy.special import expit

from platepu.score.plate_stats import (
    NotEstimableError,
    arm_variance,
    difference_interval,
)


def full_grid(values: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n_rows, n_columns = values.shape
    row, column = np.meshgrid(np.arange(n_rows), np.arange(n_columns), indexing="ij")
    return values.ravel().astype(float), row.ravel(), column.ravel()


def test_on_a_full_matrix_the_variance_is_the_two_way_anova_formula() -> None:
    rng = np.random.default_rng(0)
    values = (rng.random((8, 12)) < 0.4).astype(float)
    grand = values.mean()
    rows, columns = values.mean(axis=1), values.mean(axis=0)
    ms_row = 12 * ((rows - grand) ** 2).sum() / 7
    ms_column = 8 * ((columns - grand) ** 2).sum() / 11
    residual = values - rows[:, None] - columns[None, :] + grand
    ms_error = (residual**2).sum() / (7 * 11)
    expected = (ms_row + ms_column - ms_error) / 96
    assert arm_variance(*full_grid(values)).variance == pytest.approx(expected)


def test_the_floor_is_the_independent_well_variance_at_the_add_one_rate() -> None:
    """2 hits of 6: add-one rate 3 / 8, floor (3/8)(5/8)/6."""
    values = np.zeros((2, 3))
    values[0, :2] = 1.0
    result = arm_variance(*full_grid(values))
    assert result.rate == pytest.approx(1 / 3)
    assert result.floor == pytest.approx((3 / 8) * (5 / 8) / 6)


def test_a_row_that_hits_everywhere_makes_the_variance_larger_than_its_floor() -> None:
    """Hits concentrated in rows: the rows, not the wells, carry the information."""
    values = np.zeros((8, 12))
    values[:3] = 1.0
    result = arm_variance(*full_grid(values))
    assert result.used == result.variance > 3 * result.floor


def test_an_arm_with_no_hit_still_has_a_variance_above_zero() -> None:
    """Without the add-one floor, 0 of 96 against 5 of 96 would be an interval of width zero on
    one side and could pass on noise."""
    none = arm_variance(*full_grid(np.zeros((8, 12))))
    assert none.rate == 0.0 and none.used > 0.0


def test_a_checkerboard_has_a_negative_unbiased_variance_but_uses_its_well_term() -> (
    None
):
    """A checkerboard: no row or column effect, so Henderson's value is negative. Its well term
    alone (0.00325) is above the floor (0.00260), so the interval uses the sum of the floored parts,
    which is that well term, and the degrees of freedom are Satterthwaite over it."""
    checker = arm_variance(*full_grid((np.add.outer(np.arange(8), np.arange(12)) % 2).astype(float)))  # fmt: skip
    assert checker.variance < 0
    assert sum(checker.parts) > checker.floor
    assert checker.used == pytest.approx(sum(checker.parts))
    row, column, well = checker.parts
    denominator = (row + well) ** 2 / 7 + (column + well) ** 2 / 11 + well**2 / 77
    assert checker.df == pytest.approx(sum(checker.parts) ** 2 / denominator)


def a_plate_with_a_negative_column_term() -> np.ndarray:
    """8 x 12 wells at hit probability 0.4 (seed 0). Henderson's estimate of the column term is
    negative here, so the floored parts sum to more than the unbiased variance."""
    return (np.random.default_rng(0).random((8, 12)) < 0.4).astype(float)


def test_used_variance_is_the_sum_of_the_floored_parts() -> None:
    """Decided 2026-12-09: the interval uses the sum of the three floored terms, never below the
    independent-well floor; the unbiased value is still reported."""
    arm = arm_variance(*full_grid(a_plate_with_a_negative_column_term()))
    assert arm.parts[1] == 0.0  # the column term was negative and is floored
    assert sum(arm.parts) > arm.floor
    assert arm.used == pytest.approx(sum(arm.parts))
    assert arm.variance == pytest.approx(
        0.0037160105519480516
    )  # unchanged, reported as before


def test_a_negative_component_never_narrows_the_interval() -> None:
    arm = arm_variance(*full_grid(a_plate_with_a_negative_column_term()))
    assert arm.used > arm.variance


def test_df_is_satterthwaite_over_the_floored_parts() -> None:
    """96 wells, 8 rows, 12 columns: the well term has 96 - 8 - 12 + 1 = 77 degrees of freedom."""
    arm = arm_variance(*full_grid(a_plate_with_a_negative_column_term()))
    row, column, well = arm.parts
    denominator = (row + well) ** 2 / 7 + (column + well) ** 2 / 11 + well**2 / 77
    assert arm.df == pytest.approx(sum(arm.parts) ** 2 / denominator)


def test_df_is_n_minus_1_when_the_floor_is_used() -> None:
    """An arm with no hit has no row, column or well term: the parts sum to 0, below the floor."""
    none = arm_variance(*full_grid(np.zeros((8, 12))))
    assert sum(none.parts) == 0.0
    assert none.used == none.floor
    assert none.df == 95.0


def test_each_arm_is_floored_before_the_two_are_summed() -> None:
    """The checkerboard's negative unbiased variance must not cancel the other arm's."""
    checker = arm_variance(*full_grid((np.add.outer(np.arange(8), np.arange(12)) % 2).astype(float)))  # fmt: skip
    rows = np.zeros((8, 12))
    rows[0] = 1.0
    one_row = arm_variance(*full_grid(rows))
    low, high = difference_interval(checker, one_row)
    half = (high - low) / 2
    assert half**2 > (checker.floor + one_row.used) * 1.9**2


@pytest.mark.parametrize(
    ("row", "column"),
    [([0, 0, 0], [0, 1, 2]), ([0, 1, 2], [0, 0, 0]), ([0, 1, 2], [0, 1, 2]),
     (list(range(6)), list(range(6))), (list(range(10)), [i % 5 for i in range(10)])],
    ids=["one row", "one column", "a diagonal", "a diagonal of six", "one well per row"],
)  # fmt: skip
def test_wells_that_cannot_separate_rows_from_columns_are_not_estimable(
    row: list[int], column: list[int]
) -> None:
    """Round-off keeps the larger diagonals from being exactly singular; the rank still is 1."""
    hit = (np.arange(len(row)) % 2).astype(float)
    with pytest.raises(NotEstimableError):
        arm_variance(hit, np.array(row), np.array(column))


def test_a_well_given_twice_is_refused() -> None:
    with pytest.raises(ValueError, match="twice"):
        arm_variance(
            np.array([1.0, 0.0, 1.0, 0.0, 1.0]),
            np.array([0, 0, 1, 1, 1]),
            np.array([0, 1, 0, 1, 1]),
        )


def test_an_incomplete_matrix_is_accepted() -> None:
    hit, row, column = full_grid((np.arange(96).reshape(8, 12) % 3 == 0).astype(float))
    keep = np.ones(96, dtype=bool)
    keep[[0, 13, 50, 95]] = False
    result = arm_variance(hit[keep], row[keep], column[keep])
    assert result.n_wells == 92 and np.isfinite(result.variance)


def test_identical_arms_give_an_interval_around_zero() -> None:
    values = (np.arange(96).reshape(8, 12) % 4 == 0).astype(float)
    arm = arm_variance(*full_grid(values))
    low, high = difference_interval(arm, arm)
    assert low < 0 < high and low == pytest.approx(-high)


def plate(rng: np.random.Generator, mu: float, spread: float) -> np.ndarray:
    row, column = rng.normal(0, spread, 8), rng.normal(0, spread, 12)
    return (rng.random((8, 12)) < expit(mu + row[:, None] + column[None, :])).astype(
        float
    )


@pytest.mark.parametrize("spread", [0.5, 1.0])
def test_with_no_true_difference_the_interval_misses_zero_about_five_percent_of_the_time(
    spread: float,
) -> None:
    """600 pairs of 8 x 12 plates at a 40 % hit rate, bottle spread 0.5 and 1.0 on the logit
    scale. The pigeonhole bootstrap rejected 1.3 % and 2.7 % here; this interval must be near 5 %."""
    rng = np.random.default_rng(20261207)
    rejected = 0
    for _ in range(600):
        first = arm_variance(*full_grid(plate(rng, -0.45, spread)))
        second = arm_variance(*full_grid(plate(rng, -0.45, spread)))
        low, high = difference_interval(first, second)
        rejected += low > 0 or high < 0
    assert 0.025 <= rejected / 600 <= 0.08

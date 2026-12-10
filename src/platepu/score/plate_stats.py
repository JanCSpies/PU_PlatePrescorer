"""The interval of a hit-rate difference between two plates, with bottles as random effects.

A plate arm is a crossed design: every well shares its row's role-A bottle and its column's role-B
bottle. Its hit rate is a mean whose variance is ``s_row^2 * sum(r_i^2)/n^2 + s_col^2 * sum(c_j^2)/n^2
+ s_err^2 / n`` (``r_i``, ``c_j`` wells per row and column, ``n`` wells). The three components are
estimated by Henderson's method of moments from the row, column and total sums of squares around
the arm's mean, which is exact for an incomplete matrix (known or failed wells left out).

Each arm's variance is floored, before two arms are combined, at the variance of independent wells
taken at the add-one rate ``(hits + 1) / (n + 2)``: an arm with no hit, or only hits, still carries
the uncertainty of its well count instead of an interval of width zero. The degrees of freedom are
each arm's own (Satterthwaite over its row, column and well terms, or ``n - 1`` when the floor
holds), combined by Welch-Satterthwaite.

I used the moment estimator because resampling rows and columns counted the well-level term
about three times. In simulations of 8 x 12 plates, that yielded false positive rates of
0.3-2.7 % at a nominal 5 % level (counted 2026-12-07).
"""

from dataclasses import dataclass

import numpy as np
from scipy.stats import t as t_dist


class NotEstimableError(ValueError):
    """An arm's measured wells cover too few rows or columns to estimate its variance."""


@dataclass(frozen=True)
class ArmVariance:
    """One arm's hit rate and the pieces of its variance.

    Attributes:
        rate: Hits over wells.
        variance: Henderson's unbiased variance of ``rate`` (may be negative by chance).
        floor: The independent-well variance at the add-one rate.
        parts: The row, column and well terms, each floored at 0; their sum is what ``used`` takes.
        n_wells: Wells counted.
        n_rows: Rows with at least one counted well.
        n_columns: Columns with at least one counted well.
    """

    rate: float
    variance: float
    floor: float
    parts: tuple[float, float, float]
    n_wells: int
    n_rows: int
    n_columns: int

    @property
    def used(self) -> float:
        """The variance the interval uses: the floored parts summed, never below the floor.

        The same parts as ``df`` (decided 2026-12-09): a component estimated below 0 by
        chance counts as 0, so ``used`` is never below the unbiased ``variance``.
        """
        return max(sum(self.parts), self.floor)

    @property
    def df(self) -> float:
        """Degrees of freedom of ``used``: Satterthwaite over the three parts, or ``n - 1``."""
        row_part, column_part, error_part = self.parts
        df_error = max(self.n_wells - self.n_rows - self.n_columns + 1.0, 1.0)
        denominator = (
            (row_part + error_part) ** 2 / (self.n_rows - 1)
            + (column_part + error_part) ** 2 / (self.n_columns - 1)
            + error_part**2 / df_error
        )
        if sum(self.parts) <= self.floor or denominator == 0:
            return self.n_wells - 1.0
        return max(sum(self.parts) ** 2 / denominator, 1.0)


def _moments(row: np.ndarray, column: np.ndarray, n: int) -> np.ndarray:
    """Henderson's 3 x 3 system: expected row, column and total sums of squares per component."""
    row_count = np.bincount(row).astype(float)
    column_count = np.bincount(column).astype(float)
    sr2, sr3 = (row_count**2).sum(), (row_count**3).sum()
    sc2, sc3 = (column_count**2).sum(), (column_count**3).sum()
    filled = np.zeros((len(row_count), len(column_count)))
    filled[row, column] = 1.0
    cross = float(((filled - np.outer(row_count, column_count) / n) ** 2).sum())
    return np.array(
        [
            [sr2 - 2 * sr3 / n + sr2**2 / n**2, cross, n - sr2 / n],
            [cross, sc2 - 2 * sc3 / n + sc2**2 / n**2, n - sc2 / n],
            [n - sr2 / n, n - sc2 / n, n - 1.0],
        ]
    )


def arm_variance(hit: np.ndarray, row: np.ndarray, column: np.ndarray) -> ArmVariance:
    """The hit rate of one arm and its variance, from one value per counted well.

    Args:
        hit: 1 or 0 per well.
        row: Row index (0..) of each well.
        column: Column index (0..) of each well.

    Raises:
        NotEstimableError: fewer than two rows or two columns hold a well, or the wells lie so
            that the three components cannot be told apart (a diagonal, for one).
        ValueError: a (row, column) well is given twice.
    """
    n, n_rows, n_columns = len(hit), len(set(row)), len(set(column))
    if n_rows < 2 or n_columns < 2:
        raise NotEstimableError(f"{n_rows} rows and {n_columns} columns hold a well")
    rate = float(hit.mean())
    residual = hit - rate
    sums = [
        float((np.bincount(row, residual) ** 2).sum()),
        float((np.bincount(column, residual) ** 2).sum()),
        float((residual**2).sum()),
    ]
    if len(set(zip(row.tolist(), column.tolist(), strict=True))) < n:
        raise ValueError("a well appears twice")
    design = _moments(row, column, n)
    # Round-off keeps a rank-deficient design (a diagonal) from being exactly singular, so the
    # rank is tested, not left to ``solve``.
    if np.linalg.matrix_rank(design) < 3:
        raise NotEstimableError("the wells do not separate rows from columns")
    components = np.linalg.solve(design, sums)
    weights = (
        (np.bincount(row) ** 2).sum() / n**2,
        (np.bincount(column) ** 2).sum() / n**2,
        1.0 / n,
    )
    smoothed = (hit.sum() + 1.0) / (n + 2.0)
    return ArmVariance(
        rate=rate,
        variance=float(np.dot(weights, components)),
        floor=smoothed * (1.0 - smoothed) / n,
        parts=(
            float(weights[0] * max(0.0, components[0])),
            float(weights[1] * max(0.0, components[1])),
            float(weights[2] * max(0.0, components[2])),
        ),
        n_wells=n,
        n_rows=n_rows,
        n_columns=n_columns,
    )


def difference_interval(
    first: ArmVariance, second: ArmVariance, level: float = 0.95
) -> tuple[float, float]:
    """The two-sided interval of ``first.rate - second.rate``.

    The variance of the difference is the sum of the two arms' floored variances. Arms that share
    bottles or wells are positively correlated, so the sum overstates the variance of their
    difference: the interval is then conservative, never too narrow. Degrees of freedom by
    Welch-Satterthwaite over the two arms' own.
    """
    variance = first.used + second.used
    df = variance**2 / (first.used**2 / first.df + second.used**2 / second.df)
    half = float(t_dist.ppf(0.5 + level / 2, df)) * float(np.sqrt(variance))
    difference = first.rate - second.rate
    return difference - half, difference + half

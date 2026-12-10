"""Two plates from one ranked space: the model's pick and a random pick.

A plate is a full matrix, ``n_a`` role-A bottles by ``n_b`` role-B bottles, because every well of
a row shares one stock solution and every well of a column another. The best pairs of a ranking
are not a matrix (the 96 best amide pairs are 96 acids with 3 amines), so the model plate is the
matrix whose wells rank best together.

A well whose pair is already known (in P, or reported for the class) stays on the plate, because
the bottles are there anyway, but it counts for nothing when the plate is chosen and is not part of
the hit rate. Selection is over one bottle per flat key: two stereoisomers get the same score, and
a plate with both would spend a row on one compound.

The plate asks whether picking with the model gives more working reactions than chance.
"""

from collections.abc import Iterator
from dataclasses import dataclass, fields
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from platepu.io import check_exact_keys
from platepu.library.pairs import STEREO_KEYS

# A bottle is one stereo key: role A gives the rows of a plate, role B its columns.
A_STEREO, B_STEREO = STEREO_KEYS
WELL_COLUMNS = [
    "arm",
    "well",
    A_STEREO,
    B_STEREO,
    "key_a_flat",
    "key_b_flat",
    "substrate_a",
    "substrate_b",
    "score",
    "known_reason",
    "std_version",
    "licence",
]


@dataclass(frozen=True)
class PlateConfig:
    """The shape of a plate and the seed of its random arm.

    Attributes:
        n_a: Role-A bottles on a plate: its rows.
        n_b: Role-B bottles on a plate: its columns.
        seed: For the random plate.
    """

    n_a: int
    n_b: int
    seed: int


def load_plate_config(path: Path) -> PlateConfig:
    """Read the plate config: exactly the ``PlateConfig`` keys, the three sizes whole numbers."""
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    check_exact_keys(path, raw, {field.name for field in fields(PlateConfig)})
    sizes = ("n_a", "n_b", "seed")
    if any(isinstance(raw[k], bool) or not isinstance(raw[k], int) for k in sizes):
        raise ValueError(f"{path}: n_a, n_b and seed must be whole numbers")
    if not 1 <= raw["n_a"] <= 26 or raw["n_b"] < 1:
        raise ValueError(
            f"{path}: n_a must be 1 to 26 (rows are lettered) and n_b at least 1"
        )
    return PlateConfig(raw["n_a"], raw["n_b"], raw["seed"])


def pair_utilities(scores: pd.DataFrame, known: pd.DataFrame) -> pd.DataFrame:
    """Every pair of the space, ranked or known, with the utility the model plate is chosen by.

    ``utility`` is the pair's percentile rank among the unlabeled pairs (ties share their mean
    rank) and 0 for a known pair.

    Raises:
        ValueError: a pair is in both tables or twice in one, a score is not finite, or the two
            tables together are not the full cross product of their substrates.
    """
    if not np.isfinite(scores["score"]).all():
        raise ValueError("the score table holds a score that is not a finite number")
    ranked = scores.assign(utility=scores["score"].rank(pct=True), known_reason=None)
    pairs = pd.concat(
        [ranked, known.rename(columns={"reason": "known_reason"}).assign(utility=0.0)],
        ignore_index=True,
    )
    if pairs.duplicated(STEREO_KEYS).any():
        raise ValueError(
            "a pair is in the score table and the known pairs, or twice in one"
        )
    if len(pairs) != pairs[A_STEREO].nunique() * pairs[B_STEREO].nunique():
        raise ValueError("the score table and the known pairs are not a full grid")
    return pairs


def utility_matrix(pairs: pd.DataFrame) -> pd.DataFrame:
    """Utility as a matrix, rows role A and columns role B, one bottle per flat key, keys sorted."""
    first_a = pairs.sort_values(A_STEREO).drop_duplicates("key_a_flat")[A_STEREO]
    first_b = pairs.sort_values(B_STEREO).drop_duplicates("key_b_flat")[B_STEREO]
    kept = pairs[pairs[A_STEREO].isin(first_a) & pairs[B_STEREO].isin(first_b)]
    return (
        kept.pivot(index=A_STEREO, columns=B_STEREO, values="utility")
        .sort_index()
        .sort_index(axis=1)
    )


def _best(values: np.ndarray, count: int) -> np.ndarray:
    """Positions of the ``count`` largest values, the earlier position first among equals."""
    return np.sort(np.argsort(-values, kind="stable")[:count])


def pick_model(matrix: pd.DataFrame, n_a: int, n_b: int) -> tuple[list[str], list[str]]:
    """The model plate: the best matrix found by starting once from every bottle of either role.

    From a role-B bottle: take the ``n_a`` role-A bottles that rank best with it, then the ``n_b``
    role-B bottles that rank best with those. From a role-A bottle, the same the other way round.
    Keep the matrix with the largest summed utility; among equals the first found (role-B starts
    first, then role-A, each in key order). One pass per start and no iteration, so the same table
    always gives the same plate. (Counted 2026-12-06 on three rankings: iterating to a fixed point
    from every start gains at most 0.0003 in mean rank. Role-A starts were added 2026-12-09: a block
    of good wells reachable only from a row was missed by column starts alone.)

    Raises:
        ValueError: the space has fewer bottles than the plate needs.
    """
    values = matrix.to_numpy()
    if values.shape[0] < n_a or values.shape[1] < n_b:
        raise ValueError(
            f"the space has {values.shape[0]} x {values.shape[1]} bottles, fewer than the "
            f"{n_a} x {n_b} plate"
        )
    best_total = -1.0
    best_rows = best_columns = np.empty(0, dtype=int)
    for rows, columns in _starts(values, n_a, n_b):
        total = float(values[np.ix_(rows, columns)].sum())
        if total > best_total:
            best_total, best_rows, best_columns = total, rows, columns
    return list(matrix.index[best_rows]), list(matrix.columns[best_columns])


def _starts(
    values: np.ndarray, n_a: int, n_b: int
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """The one-pass matrix from every role-B start, then from every role-A start."""
    for start in range(values.shape[1]):
        rows = _best(values[:, start], n_a)
        yield rows, _best(values[rows].sum(axis=0), n_b)
    for start in range(values.shape[0]):
        columns = _best(values[start], n_b)
        yield _best(values[:, columns].sum(axis=1), n_a), columns


def pick_random(
    matrix: pd.DataFrame, n_a: int, n_b: int, seed: int
) -> tuple[list[str], list[str]]:
    """The random plate: ``n_a`` role-A and ``n_b`` role-B bottles drawn uniformly, in key order."""
    rng = np.random.default_rng(seed)
    rows = np.sort(rng.choice(matrix.shape[0], size=n_a, replace=False))
    columns = np.sort(rng.choice(matrix.shape[1], size=n_b, replace=False))
    return list(matrix.index[rows]), list(matrix.columns[columns])


def plate_wells(
    pairs: pd.DataFrame, arm: str, a_keys: list[str], b_keys: list[str]
) -> pd.DataFrame:
    """The wells of one plate: rows lettered by role A, columns numbered by role B, in key order."""
    letter = {key: chr(ord("A") + row) for row, key in enumerate(a_keys)}
    number = {key: column + 1 for column, key in enumerate(b_keys)}
    wells = pairs[pairs[A_STEREO].isin(a_keys) & pairs[B_STEREO].isin(b_keys)]
    wells = wells.assign(
        arm=arm,
        row=wells[A_STEREO].map(letter),
        column=wells[B_STEREO].map(number),
    ).sort_values(["row", "column"])
    wells["well"] = wells["row"] + wells["column"].astype(str)
    return wells[WELL_COLUMNS].reset_index(drop=True)


def arm_summary(wells: pd.DataFrame, pairs: pd.DataFrame) -> dict[str, object]:
    """What one plate holds, in numbers that need no outcome."""
    utility = wells.merge(pairs[[*STEREO_KEYS, "utility"]], on=STEREO_KEYS)["utility"]
    unknown = wells["known_reason"].isna()
    return {
        "wells": len(wells),
        "unlabeled_wells": int(unknown.sum()),
        "known_wells": wells.loc[~unknown, "known_reason"].value_counts().to_dict(),
        "mean_rank_of_unlabeled_wells": float(utility[unknown.to_numpy()].mean()),
        "lowest_rank_of_unlabeled_wells": float(utility[unknown.to_numpy()].min()),
    }

"""Three plates from one ranked space: the model's pick, a random pick, and popularity's pick.

A plate is a full matrix, ``n_a`` role-A bottles by ``n_b`` role-B bottles, because every well of
a row shares one stock solution and every well of a column another. The best pairs of a ranking
are not a matrix (the 96 best amide pairs are 96 acids with 3 amines), so the model plate is the
matrix whose wells rank best together.

A well whose pair is already known (in P, or reported for the class) stays on the plate, because
the bottles are there anyway, but it counts for nothing when the plate is chosen and is not part of
the hit rate. Selection is over one bottle per flat key: two stereoisomers get the same score, and
a plate with both would spend a row on one compound.
"""

from dataclasses import dataclass, fields
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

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
    """The shape of a plate and the seed of its random arm (``configs/plate.yml``).

    Attributes:
        n_a: Role-A bottles on a plate: its rows.
        n_b: Role-B bottles on a plate: its columns.
        seed: For the random plate.
    """

    n_a: int
    n_b: int
    seed: int


def load_plate_config(path: Path) -> PlateConfig:
    """Read the plate config; it must hold exactly the ``PlateConfig`` keys, as whole numbers."""
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    wanted = {field.name for field in fields(PlateConfig)}
    if not isinstance(raw, dict) or set(raw) != wanted:
        raise ValueError(f"{path} must hold exactly the keys {sorted(wanted)}")
    if any(isinstance(raw[k], bool) or not isinstance(raw[k], int) for k in wanted):
        raise ValueError(f"{path}: every value must be a whole number")
    if not 1 <= raw["n_a"] <= 26 or raw["n_b"] < 1:
        raise ValueError(
            f"{path}: n_a must be 1 to 26 (rows are lettered) and n_b at least 1"
        )
    return PlateConfig(**raw)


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
    """The model plate: the best matrix found by starting once from every role-B bottle.

    For each role-B bottle in turn: take the ``n_a`` role-A bottles that rank best with it, then
    the ``n_b`` role-B bottles that rank best with those. Keep the matrix with the largest summed
    utility; among equals the first found, in key order. One pass per start and no iteration, so
    the same table always gives the same plate. (Counted 2026-12-06 on three rankings: iterating
    to a fixed point from every start gains at most 0.0003 in mean rank.)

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
    for start in range(values.shape[1]):
        rows = _best(values[:, start], n_a)
        columns = _best(values[rows].sum(axis=0), n_b)
        total = float(values[np.ix_(rows, columns)].sum())
        if total > best_total:
            best_total, best_rows, best_columns = total, rows, columns
    return list(matrix.index[best_rows]), list(matrix.columns[best_columns])


def pick_random(
    matrix: pd.DataFrame, n_a: int, n_b: int, seed: int
) -> tuple[list[str], list[str]]:
    """The random plate: ``n_a`` role-A and ``n_b`` role-B bottles drawn uniformly, in key order."""
    rng = np.random.default_rng(seed)
    rows = np.sort(rng.choice(matrix.shape[0], size=n_a, replace=False))
    columns = np.sort(rng.choice(matrix.shape[1], size=n_b, replace=False))
    return list(matrix.index[rows]), list(matrix.columns[columns])


def popularity_scores(scores: pd.DataFrame, positives: pd.DataFrame) -> pd.DataFrame:
    """The score table with the model's score replaced by a count: the popularity ranking.

    The model plate turned out to be made of bottles the literature uses often (ADR 065). A random
    plate cannot tell "the model knows which pairs work" from "popular building blocks work". A
    plate picked from this table by the model plate's own rule can: it is what counting alone
    would pick, and like the model plate it avoids the known pairs.

    A pair's score is (positive pairs of its role-A compound + 1) x (positive pairs of its role-B
    compound + 1), counted on flat keys. The + 1 keeps a pair with one unused bottle ordered by
    its other bottle instead of collapsing to zero.

    Args:
        scores: The stage S score table: the unlabeled pairs of the space.
        positives: The positives the model was fitted on, one row per flat pair.
    """
    uses_a = scores["key_a_flat"].map(positives["key_a_flat"].value_counts()).fillna(0)
    uses_b = scores["key_b_flat"].map(positives["key_b_flat"].value_counts()).fillna(0)
    return scores.assign(score=(uses_a + 1.0) * (uses_b + 1.0))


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

"""Pair rows for stage S, in the order the stage uses them.

Which positives are fitted (``positives_to_fit``), which grid pairs are unlabeled (``split_grid``),
and the matrix a pair model is fitted on (``pair_matrix``). The key columns of a pair
(``STEREO_KEYS``, ``FLAT_KEYS``) are defined once, in ``library.pairs``.
"""

import numpy as np
import pandas as pd

from platepu.classify.engine import ClassRule
from platepu.features.blocks import block_matrix
from platepu.features.substrate import SIZE
from platepu.io import strictest_licence
from platepu.library.pairs import FLAT_KEYS, STEREO_KEYS
from platepu.library.select import OVER_CAP, Campaign, over_cap
from platepu.positives.width import at_width

# Rows filled per step, so the temporary beside the matrix stays near 1 GB.
ROWS_PER_CHUNK = 65_536


def positives_to_fit(
    tables: dict[str, pd.DataFrame], p_width: str
) -> tuple[pd.DataFrame, dict[str, str]]:
    """P of this run, one row per flat pair, and the two values every output row is stamped with.

    One row per flat pair because the fingerprints do not see stereochemistry: two stereoisomers
    of a pair in two folds would let a pair be scored by a model that saw its twin.

    Returns:
        The positives of the config's width, and ``std_version`` and ``licence``: the one
        standardisation of the inputs, and the strictest licence of P and the space.
    """
    at_this_width = at_width(tables["positives"], p_width)
    stamp = {
        "std_version": one_std_version(tables),
        # Before the pairs are reduced to one row each: the row dropped may be the stricter one.
        "licence": strictest_licence(
            [*at_this_width["licence"], *tables["space"]["licence"]]
        ),
    }
    return at_this_width.drop_duplicates(FLAT_KEYS).reset_index(drop=True), stamp


# Why a grid pair is known, not unlabeled: a positive of this run, reported for the class, or a
# product the assay cannot measure.
IN_P, REPORTED = "pair_in_p", "pair_reported"
KNOWN_REASONS = (IN_P, REPORTED, OVER_CAP)


def split_grid(
    grid: pd.DataFrame, positives: pd.DataFrame, reported: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """``(unlabeled, known)``: the grid pairs nobody reported, and the ones somebody did.

    A pair is matched on its flat keys, because the fingerprints do not see stereochemistry: a
    stereoisomer of a reported pair is the same input to the model. A known pair carries a
    ``reason``: ``pair_in_p`` when it is a positive of this run, ``pair_reported`` when it was
    reported for the class but is not in this run's P (another condition family, a low or missing
    yield). Known pairs are never unlabeled, so they are neither trained as negatives nor ranked.

    Both frames keep the grid's columns and row order.
    """
    pairs = pd.MultiIndex.from_frame(grid[FLAT_KEYS])
    in_p = pairs.isin(pd.MultiIndex.from_frame(positives[FLAT_KEYS]))
    is_known = in_p | pairs.isin(pd.MultiIndex.from_frame(reported[FLAT_KEYS]))
    reason = np.where(in_p, IN_P, REPORTED)[is_known]
    known = grid[is_known].assign(reason=reason).reset_index(drop=True)
    return grid[~is_known].reset_index(drop=True), known


def cut_over_cap(
    tables: tuple[pd.DataFrame, pd.DataFrame],
    space: pd.DataFrame,
    rule: ClassRule,
    campaign: Campaign | None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """``(unlabeled, known)`` after the campaign's product-mass cap; unchanged without a campaign.

    Every pair over the cap is known with the reason ``product_over_cap``, a known one too: its
    product cannot be measured, so its well is not run, whatever made it known.
    """
    unlabeled, known = tables
    if campaign is None:
        return unlabeled, known
    cap = campaign.max_product_mass
    heavy = over_cap(unlabeled, space, rule, cap)
    known = known.assign(
        reason=known["reason"].where(~over_cap(known, space, rule, cap), OVER_CAP)
    )
    over = unlabeled[heavy].assign(reason=OVER_CAP)
    return (
        unlabeled[~heavy].reset_index(drop=True),
        pd.concat([known, over], ignore_index=True),
    )


def check_reported(positives: pd.DataFrame, reported: pd.DataFrame) -> None:
    """Refuse a reported table that is not the companion of these positives.

    Stage 7a writes both in one run, and every positive pair of every family is a reported pair
    (counted 2026-12-06: none of 123,870 amide and none of 17,321 Buchwald-Hartwig flat pairs is
    missing). A mismatched or empty reported table could let a pair that worked
    under another condition family into U, where it is fitted as a negative and ranked.

    Args:
        positives: The positives of **every** family, not only the run's width.
        reported: Every pair anybody reported for the class.

    Raises:
        ValueError: a flat key is missing in either table (it would match no grid pair), or a
            positive pair is not in the reported table.
    """
    for name, table in (("positives", positives), ("reported", reported)):
        if table[FLAT_KEYS].isna().to_numpy().any():
            raise ValueError(f"the {name} table has a row without a flat key")
    absent = ~pd.MultiIndex.from_frame(positives[FLAT_KEYS]).isin(
        pd.MultiIndex.from_frame(reported[FLAT_KEYS])
    )
    if absent.any():
        raise ValueError(
            f"{int(absent.sum())} positive row(s) are not in the reported table: the two are not "
            "from the same stage 7a run; re-run stage 7a"
        )


def positives_in_grid(positives: pd.DataFrame, grid: pd.DataFrame) -> np.ndarray:
    """One flag per positive: its flat pair is a pair of the space's grid."""
    return pd.MultiIndex.from_frame(positives[FLAT_KEYS]).isin(
        pd.MultiIndex.from_frame(grid[FLAT_KEYS])
    )


def pair_heavy_atoms(pairs: pd.DataFrame, substrates: pd.DataFrame) -> np.ndarray:
    """The summed heavy atoms of every pair: the size weights and the report's size check use it."""
    sizes = substrates.set_index("key_stereo")[SIZE]
    pair_size = pairs["key_a_stereo"].map(sizes) + pairs["key_b_stereo"].map(sizes)
    return pair_size.to_numpy(dtype=float)


def pair_matrix(pairs: pd.DataFrame, substrates: pd.DataFrame) -> np.ndarray:
    """The fingerprint of side A then of side B, one float64 row per pair in the pairs' own order.

    The model sees this and nothing else: no size, no hand-written descriptor. float64 because the
    learner converts to it anyway, and a narrower matrix would then exist twice.

    Raises:
        ValueError: a ``key_stereo`` is repeated in the feature table (a lookup would silently keep
            one of the rows), a pair key is missing from it, or the pairs carry a ``std_version``
            that is not the feature table's.
    """
    keys = substrates["key_stereo"]
    repeated = sorted(set(keys[keys.duplicated()]), key=str)
    if repeated:
        raise ValueError(
            f"key_stereo repeated in the feature table: {repeated[:5]}; one row per substrate"
        )
    for column in STEREO_KEYS:
        missing = sorted(set(pairs[column]) - set(keys))
        if missing:
            raise ValueError(f"{column} not in the feature table: {missing[:5]}")
    if "std_version" in pairs.columns:
        one_std_version({"pairs": pairs, "features": substrates})
    row_of = pd.Series(np.arange(len(keys)), index=keys.to_numpy())
    # Side A first, then side B: the order their fingerprints sit in the matrix.
    rows = [row_of.loc[pairs[column]].to_numpy() for column in STEREO_KEYS]
    counts = block_matrix(substrates, "morgan_near")
    width = counts.shape[1]
    matrix = np.empty((len(pairs), 2 * width), dtype=np.float64)
    for start in range(0, len(pairs), ROWS_PER_CHUNK):
        stop = start + ROWS_PER_CHUNK
        for side, picked in enumerate(rows):
            matrix[start:stop, side * width : (side + 1) * width] = counts[
                picked[start:stop]
            ]
    return matrix


def one_std_version(tables: dict[str, pd.DataFrame]) -> str:
    """The one standardisation every table was written under.

    A key written under one standardisation can be absent from, or mean another molecule in, a
    table built under another.

    Raises:
        ValueError: a row has no ``std_version``, or the tables hold more than one, naming which
            table holds which.
    """
    for name, table in tables.items():
        if table["std_version"].isna().any() or (table["std_version"] == "").any():
            raise ValueError(f"{name} has a row without a std_version")
    found = {name: sorted(set(table["std_version"])) for name, table in tables.items()}
    versions = {version for values in found.values() for version in values}
    if len(versions) != 1:
        raise ValueError(f"the inputs disagree on std_version: {found}")
    return str(versions.pop())

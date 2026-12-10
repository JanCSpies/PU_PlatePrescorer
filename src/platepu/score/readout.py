"""The pre-registered read of a measured plate: hit rates per arm and the one step.

Written, tested and committed before any well of the plate is run, so the read cannot be chosen
after the hit rates are seen. A hit is a confirmed product at or above the configured yield. A
known well (pair in P, or reported) is out of every rate; a well whose measurement failed is
missing, never a miss, and the report bounds what the missing wells could change. The intervals
and the outcome of the step are drawn from these hits in ``verdict``.
"""

from dataclasses import dataclass, fields
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from platepu.io import check_exact_keys
from platepu.library.pairs import STEREO_KEYS
from platepu.library.select import OVER_CAP

OUTCOME_COLUMNS = [*STEREO_KEYS, "status", "product_confirmed", "yield_pct"]
# measured: a yield and a product check exist. failed_assay: the well ran and could not be read.
STATUSES = ("measured", "failed_assay")
ARMS = ("model", "random")


@dataclass(frozen=True)
class ReadoutConfig:
    """What a hit is (``configs/plate_read.yml``).

    Attributes:
        hit_min_yield_pct: Lowest yield, in % of the limiting substrate, that counts as a hit.
    """

    hit_min_yield_pct: float


def load_readout_config(path: Path) -> ReadoutConfig:
    """Read the readout config; exactly the ``ReadoutConfig`` keys, a number only."""
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    check_exact_keys(path, raw, {field.name for field in fields(ReadoutConfig)})
    cut = raw["hit_min_yield_pct"]
    if isinstance(cut, bool) or not isinstance(cut, int | float) or not 0 < cut <= 100:
        raise ValueError(f"{path}: hit_min_yield_pct must be a number in (0, 100]")
    return ReadoutConfig(float(cut))


def _check_outcomes(outcomes: pd.DataFrame) -> pd.Series:
    """Refuse an outcome table the read cannot trust; return the mask of measured rows.

    A measured row needs a true boolean product check and a finite yield in [0, 100]: a string
    ``"false"`` is truthy and a yield of 101 % is a typing error, and either would become a hit.

    Raises:
        ValueError: a pair has two outcomes, a status is unknown, or a measured row's product
            check is not a boolean or its yield not a number in [0, 100].
    """
    if outcomes.duplicated(STEREO_KEYS).any():
        raise ValueError("a pair has two outcomes; a shared well is run once")
    unknown = set(outcomes["status"]) - set(STATUSES)
    if unknown:
        raise ValueError(
            f"unknown status {sorted(unknown, key=repr)}; allowed {list(STATUSES)}"
        )
    measured = outcomes["status"] == "measured"
    confirmed = outcomes.loc[measured, "product_confirmed"]
    if not confirmed.map(lambda v: isinstance(v, bool | np.bool_)).all():
        raise ValueError("a measured well's product check is not true or false")
    yields = outcomes.loc[measured, "yield_pct"]
    numeric = yields.map(
        lambda v: (
            isinstance(v, int | float | np.integer | np.floating)
            and not isinstance(v, bool | np.bool_)
        )
    )
    if not numeric.all() or not yields.astype(float).between(0.0, 100.0).all():
        raise ValueError("a measured well's yield is not a number from 0 to 100")
    return measured


# Known wells that are never run: the assay cannot measure their product. Every other
# well of the matrix is run, known or not, because a row and a column share one stock solution.
NOT_RUN = (OVER_CAP,)


def well_hits(
    wells: pd.DataFrame, outcomes: pd.DataFrame, config: ReadoutConfig
) -> pd.DataFrame:
    """The plate's wells with ``hit`` (1, 0, or NaN when missing) and ``counted`` (not known).

    One outcome per pair: a well picked by two arms was run once and counts in both.

    Raises:
        ValueError: a well appears twice in one arm, the plate's arms are not ``ARMS``, an arm
            has no unlabeled well, a plate pair that is run has no outcome, an outcome is for a
            pair not on the plate or for a well that is not run, or an outcome is refused by
            ``_check_outcomes``.
    """
    if wells.duplicated(["arm", *STEREO_KEYS]).any():
        raise ValueError("a well appears twice in one arm")
    if set(wells["arm"]) != set(ARMS):
        raise ValueError(
            f"the plate's arms are {sorted(set(wells['arm']))}, not {ARMS}"
        )
    unlabeled = wells[wells["known_reason"].isna()].groupby("arm").size()
    if unlabeled.reindex(list(ARMS), fill_value=0).min() == 0:
        raise ValueError("an arm has no unlabeled well; it has no hit rate")
    measured = _check_outcomes(outcomes)
    hit = pd.Series(np.nan, index=outcomes.index)
    rows = outcomes[measured]
    hit[measured] = (
        rows["product_confirmed"].astype(bool)
        & (rows["yield_pct"].astype(float) >= config.hit_min_yield_pct)
    ).astype(float)
    scored = outcomes[STEREO_KEYS].assign(hit=hit)
    not_run = wells["known_reason"].isin(NOT_RUN)
    run = wells[~not_run]
    merged = run.merge(scored, on=STEREO_KEYS, how="outer", indicator=True)
    if (merged["_merge"] == "left_only").any():
        raise ValueError("a plate well has no outcome")
    if (merged["_merge"] == "right_only").any():
        if scored.merge(wells[not_run], on=STEREO_KEYS).shape[0]:
            raise ValueError(
                "an outcome is for a well that is not run (its product is over the assay's "
                "mass cap)"
            )
        raise ValueError("an outcome is for a pair not on the plate")
    merged = pd.concat(
        [merged.drop(columns="_merge"), wells[not_run].assign(hit=np.nan)],
        ignore_index=True,
    )
    return merged.assign(counted=merged["known_reason"].isna())


def arm_rates(hits: pd.DataFrame) -> dict[str, dict[str, float | int | None]]:
    """Per arm: wells, known, missing, measured, hits, the hit rate and its two missing bounds."""
    rates = {}
    for arm, rows in hits.groupby("arm", sort=True):
        counted = rows[rows["counted"]]
        missing = int(counted["hit"].isna().sum())
        n_hits = int(counted["hit"].sum())
        measured = len(counted) - missing
        rates[str(arm)] = {
            "wells": len(rows),
            "known_wells": int((~rows["counted"]).sum()),
            "missing_wells": missing,
            "measured_wells": measured,
            "hits": n_hits,
            "hit_rate": n_hits / measured if measured else None,
            "hit_rate_missing_as_miss": n_hits / len(counted),
            "hit_rate_missing_as_hit": (n_hits + missing) / len(counted),
        }
    return rates

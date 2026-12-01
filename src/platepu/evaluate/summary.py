"""Stage E's numbers from the labelled rows and the checked scores (modeling.md item 11).

Values in, values out: the script reads and checks, this computes. An undefined measure (no
condition holding both outcomes) is reported as None, never NaN, so the report stays valid JSON.
"""

import math

import numpy as np
import pandas as pd

from platepu.evaluate.bootstrap import Interval, beats, measure, paired_interval, panel
from platepu.evaluate.checks import STEREO
from platepu.evaluate.config import EvaluateConfig
from platepu.evaluate.secondary import pair_level, strata


def defined(value: float) -> float | None:
    """``value``, or None when the measure is undefined (nan)."""
    return None if math.isnan(value) else value


def interval_report(interval: Interval) -> dict[str, object]:
    return {
        "observed": interval.observed,
        "low": interval.low,
        "high": interval.high,
        "kept": interval.kept,
        "discarded": interval.discarded,
    }


def evaluation(
    rows: pd.DataFrame,
    scores: dict[str, pd.Series],
    config: EvaluateConfig,
    within: bool,
    stratum: pd.Series | None,
) -> dict[str, object]:
    """The measure of every model, the paired intervals against the control, and beside them the
    pair-level AUC (within-condition sets) and the strata (``stratum`` per row, or None)."""
    coded = panel(rows, within_condition=within)
    keys = pd.MultiIndex.from_frame(rows[STEREO])
    aligned = {
        name: series.reindex(keys).to_numpy(dtype=np.float64)
        for name, series in scores.items()
    }
    unit = np.ones(len(rows))
    models = {}
    for name, values in aligned.items():
        value, count = measure(coded, values, unit)
        models[name] = {"value": defined(value), "n_conditions": count}

    def against_control(stem: str) -> Interval:
        return paired_interval(
            coded, aligned[stem], aligned[config.control], config.resamples, config.seed
        )

    primary = against_control(config.primary)
    result: dict[str, object] = {
        "models": models,
        "beat": {
            "model": config.primary,
            "control": config.control,
            **interval_report(primary),
            "beats": beats(primary),
        },
        "reported": {
            stem: interval_report(against_control(stem)) for stem in config.reported
        },
    }
    if coded.conditions is not None:
        in_q = sorted(coded.conditions)
        skipped = sorted({str(name) for name in rows["condition"]} - set(in_q))
        result["conditions"] = {"used": len(in_q), "in_q": in_q, "skipped": skipped}
        result["pair_level"] = pair_level(rows, aligned)
    if stratum is not None:
        result["strata"] = strata(rows, stratum, aligned, within)
    return result

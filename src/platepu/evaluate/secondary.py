"""What stage E reports beside the primary measure (ADR 008 item 7; modeling.md item 11).

Neither decides anything: the pair-level AUC is AIChemEco's secondary number (rebuild.md
"AIChemEco" item 7), and the strata show whether one amine subclass carries the result.
"""

import numpy as np
import pandas as pd

from platepu.evaluate.auc import weighted_auc
from platepu.evaluate.bootstrap import measure, panel
from platepu.evaluate.checks import STEREO


def pair_level(
    rows: pd.DataFrame, scores: dict[str, np.ndarray]
) -> dict[str, float | None]:
    """Pooled AUC over the scored pairs; a pair is positive when any of its conditions is.

    ``scores`` are aligned with ``rows``; a pair's score is the same on each of its rows.
    """
    frame = rows[STEREO].assign(label=rows["label"].to_numpy(dtype=bool))
    for name, values in scores.items():
        frame[name] = values
    pairs = frame.groupby(STEREO, sort=False).agg(
        {"label": "any", **{name: "first" for name in scores}}
    )
    positive = pairs["label"].to_numpy(dtype=bool)
    if positive.all() or not positive.any():
        # Every pair on one side of the any-condition label: the secondary AUC is undefined, and
        # that must not stop the primary measure from being reported.
        return dict.fromkeys(scores)
    unit = np.ones(len(pairs))
    return {
        name: weighted_auc(positive, pairs[name].to_numpy(dtype=np.float64), unit)
        for name in scores
    }


def strata(
    rows: pd.DataFrame,
    stratum: pd.Series,
    scores: dict[str, np.ndarray],
    within_condition: bool,
) -> dict[str, dict[str, object]]:
    """The primary measure inside each stratum, with its rows and pairs (ADR 008 item 7.2).

    ``stratum`` labels each row (aligned with ``rows``); Q is fixed within each stratum on its own
    full data, as it is for the whole set.
    """
    result: dict[str, dict[str, object]] = {}
    for name in sorted(set(stratum)):
        keep = (stratum == name).to_numpy()
        part = rows[keep].reset_index(drop=True)
        coded = panel(part, within_condition=within_condition)
        unit = np.ones(len(part))
        models = {}
        for model, values in scores.items():
            value, count = measure(coded, values[keep], unit)
            models[model] = {
                "value": None if np.isnan(value) else value,
                "n_conditions": count,
            }
        result[str(name)] = {
            "rows": len(part),
            "pairs": len(part.drop_duplicates(STEREO)),
            "models": models,
        }
    return result

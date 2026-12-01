"""Tests for ``platepu.evaluate.summary.evaluation``, the measure of every model on the scored rows.

Written 2026-12-01, BEFORE the code (pr-reviewer, moment (a)): the function moves out of
``scripts/evaluate.py`` into ``src``, with the same contract. ``evaluation(rows, scores, config,
within_condition, stratum)`` takes the scored label rows, ``scores`` = {model: Series indexed by
(key_a_stereo, key_b_stereo)}, and returns ``models``, ``beat``, ``reported`` and, only where they
apply, ``conditions`` and ``pair_level`` (within-condition sets) and ``strata`` (a stratum given).

The toy AIChemEco panel is the one of tests/test_evaluate_bootstrap.py (10 rows, 2 acids x 2 amines,
3 conditions; c3 holds one outcome). Stereo keys equal the flat keys. Pair scores: a1b1 4, a1b2 3,
a2b2 2, a2b1 1 for the spy; the size control is constant; the naive arm is 5 minus the spy.
Within condition: c1 AUC 1 and c2 AUC 3/4 for the spy, so 7/8 over 2 conditions; size 1/2; naive 1/8.
Pooled, over all ten rows: six positives (4 3 4 2 4 2) against four negatives (1 2 1 3), 20.5 wins of
24 pairs, 41/48 (checked with sklearn once); size 1/2; naive 7/48.
Strata by the amine: b1 rows c1 a1b1 T, a2b1 F; c2 the same; c3 a1b1 T (Q = c1, c2): spy 1, size 1/2,
naive 0. b2 rows c1 a1b2 T, a2b2 F; c2 a2b2 T, a1b2 F; c3 a2b2 T: spy 1/2, size 1/2, naive 1/2.
"""

import numpy as np
import pandas as pd
import pytest

from platepu.evaluate.config import EvaluateConfig
from platepu.evaluate.summary import evaluation

SPY, SIZE, NAIVE = "spy", "size", "naive"
RESAMPLES = 40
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
AMINE_SUBCLASS = {"b1": "aniline", "b2": "aliphatic_primary"}


def toy_rows() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "condition": [row[0] for row in ROWS],
            "key_a_stereo": [row[1] for row in ROWS],
            "key_b_stereo": [row[2] for row in ROWS],
            "key_a_flat": [row[1] for row in ROWS],
            "key_b_flat": [row[2] for row in ROWS],
            "label": [row[3] for row in ROWS],
        }
    )


def by_pair(score_of: dict[tuple[str, str], float]) -> pd.Series:
    return pd.Series(score_of, index=pd.MultiIndex.from_tuples(list(score_of)))


def toy_scores() -> dict[str, pd.Series]:
    return {
        SPY: by_pair(PAIR_SCORE),
        SIZE: by_pair({pair: 1.0 for pair in PAIR_SCORE}),
        NAIVE: by_pair({pair: 5.0 - score for pair, score in PAIR_SCORE.items()}),
    }


def toy_config() -> EvaluateConfig:
    return EvaluateConfig(
        primary=SPY, control=SIZE, reported=(NAIVE,), resamples=RESAMPLES,
        seed=11, measure={}, strata={},
    )  # fmt: skip


def within(stratum: pd.Series | None = None) -> dict[str, object]:
    return evaluation(toy_rows(), toy_scores(), toy_config(), True, stratum)


def test_within_condition_measure_of_every_model_by_hand() -> None:
    models = within()["models"]
    assert models[SPY] == {"value": pytest.approx(7 / 8), "n_conditions": 2}  # type: ignore[index]
    assert models[SIZE] == {"value": pytest.approx(0.5), "n_conditions": 2}  # type: ignore[index]
    assert models[NAIVE] == {"value": pytest.approx(1 / 8), "n_conditions": 2}  # type: ignore[index]


def test_scores_are_matched_to_rows_by_their_stereo_pair_not_by_position() -> None:
    """The same scores listed in the reverse order give the same measure."""
    scores = {name: series.iloc[::-1] for name, series in toy_scores().items()}
    result = evaluation(toy_rows(), scores, toy_config(), True, None)
    assert result["models"][SPY]["value"] == pytest.approx(7 / 8)  # type: ignore[index]


def test_beat_is_the_primary_against_the_control_with_its_interval() -> None:
    beat = within()["beat"]
    assert isinstance(beat, dict)
    assert (beat["model"], beat["control"]) == (SPY, SIZE)
    assert beat["observed"] == pytest.approx(7 / 8 - 0.5)
    assert beat["kept"] + beat["discarded"] == RESAMPLES
    assert beat["low"] <= beat["high"]
    assert beat["beats"] is bool(beat["low"] > 0)


def test_the_reported_arm_has_an_interval_against_the_control_and_no_verdict() -> None:
    reported = within()["reported"]
    assert isinstance(reported, dict)
    assert set(reported) == {NAIVE}
    assert "beats" not in reported[NAIVE]
    assert reported[NAIVE]["observed"] == pytest.approx(1 / 8 - 0.5)
    assert reported[NAIVE]["kept"] + reported[NAIVE]["discarded"] == RESAMPLES


def test_the_same_seed_gives_the_same_intervals() -> None:
    assert within()["beat"] == within()["beat"]


def test_a_condition_with_one_outcome_is_left_out_of_q_and_named() -> None:
    assert within()["conditions"] == {
        "used": 2,
        "in_q": ["c1", "c2"],
        "skipped": ["c3"],
    }


def test_within_condition_result_carries_the_pair_level_auc_by_hand() -> None:
    """Pairs a1b1, a1b2, a2b2 are positive on some condition, a2b1 on none."""
    pair_level = within()["pair_level"]
    assert pair_level == {
        SPY: pytest.approx(1.0),
        SIZE: pytest.approx(0.5),
        NAIVE: pytest.approx(0.0),
    }


def test_no_stratum_given_means_no_strata_key() -> None:
    assert "strata" not in within()


def test_strata_are_reported_per_stratum_with_rows_pairs_and_every_model() -> None:
    by_amine = toy_rows()["key_b_stereo"].map(AMINE_SUBCLASS)
    strata = within(by_amine)["strata"]
    assert isinstance(strata, dict)
    assert set(strata) == {"aniline", "aliphatic_primary"}
    assert (strata["aniline"]["rows"], strata["aniline"]["pairs"]) == (5, 2)
    assert strata["aniline"]["models"][SPY] == {
        "value": pytest.approx(1.0),
        "n_conditions": 2,
    }
    assert strata["aniline"]["models"][NAIVE] == {
        "value": pytest.approx(0.0),
        "n_conditions": 2,
    }
    for model in (SPY, SIZE, NAIVE):
        assert strata["aliphatic_primary"]["models"][model] == {
            "value": pytest.approx(0.5),
            "n_conditions": 2,
        }


def test_pooled_measure_is_one_auc_over_all_rows() -> None:
    result = evaluation(toy_rows(), toy_scores(), toy_config(), False, None)
    models = result["models"]
    assert models[SPY] == {"value": pytest.approx(41 / 48), "n_conditions": 1}  # type: ignore[index]
    assert models[SIZE] == {"value": pytest.approx(0.5), "n_conditions": 1}  # type: ignore[index]
    assert models[NAIVE] == {"value": pytest.approx(7 / 48), "n_conditions": 1}  # type: ignore[index]
    assert result["beat"]["observed"] == pytest.approx(41 / 48 - 0.5)  # type: ignore[index]


def test_pooled_result_has_no_conditions_and_no_pair_level() -> None:
    result = evaluation(toy_rows(), toy_scores(), toy_config(), False, None)
    assert "conditions" not in result
    assert "pair_level" not in result
    assert set(result) == {"models", "beat", "reported"}


def test_scores_are_not_changed_by_the_call() -> None:
    scores = toy_scores()
    before = {name: series.copy() for name, series in scores.items()}
    evaluation(toy_rows(), scores, toy_config(), True, None)
    for name, series in scores.items():
        pd.testing.assert_series_equal(series, before[name])
    assert np.isfinite(scores[SPY].to_numpy()).all()

"""Tests for ``platepu.evaluate.secondary``: the pair-level AUC and the strata.

Written 2026-12-01, BEFORE the code was moved and tested directly (pr-reviewer, moment (a)); the
functions exist in the working tree. Everything is made up: the toy AIChemEco panel of
tests/test_evaluate_bootstrap.py (10 rows, 2 acids x 2 amines, 3 conditions, c3 holds one outcome),
stereo keys equal to flat keys, scores as arrays aligned with the rows.

Pair level: a1b1 (T, T, T), a1b2 (T, F), a2b2 (F, T, T), a2b1 (F, F), so three pairs are positive on
some condition and a2b1 on none. The spy scores a1b1 4, a1b2 3, a2b2 2, a2b1 1 (all positives above
the negative: 1); a constant scores 1/2 (ties count one half); the reverse scores 0. Another order,
a1b1 1, a1b2 4, a2b2 3, a2b1 2: 4 and 3 beat 2, 1 loses to it, so 2/3. A pair that is positive on
*all* its conditions would be a1b1 alone, and that would give 0, so "any" is pinned.
Strata by the amine (b1 aniline, b2 aliphatic_primary): the aniline rows are c1 a1b1 T, a2b1 F; c2 the
same; c3 a1b1 T (5 rows, 2 pairs, Q = c1, c2): spy 1, constant 1/2, reverse 0. The aliphatic_primary
rows are c1 a1b2 T, a2b2 F; c2 a2b2 T, a1b2 F; c3 a2b2 T (5 rows, 2 pairs): spy 1/2, constant 1/2,
reverse 1/2.
"""

import numpy as np
import pandas as pd
import pytest

from platepu.evaluate.secondary import pair_level, strata

ROWS = [
    ("c1", "a1", "b1", True), ("c1", "a1", "b2", True),
    ("c1", "a2", "b1", False), ("c1", "a2", "b2", False),
    ("c2", "a1", "b1", True), ("c2", "a2", "b2", True),
    ("c2", "a2", "b1", False), ("c2", "a1", "b2", False),
    ("c3", "a1", "b1", True), ("c3", "a2", "b2", True),
]  # fmt: skip
SPY_ORDER = {("a1", "b1"): 4.0, ("a1", "b2"): 3.0, ("a2", "b2"): 2.0, ("a2", "b1"): 1.0}
OTHER_ORDER = {
    ("a1", "b1"): 1.0,
    ("a1", "b2"): 4.0,
    ("a2", "b2"): 3.0,
    ("a2", "b1"): 2.0,
}
AMINE = {"b1": "aniline", "b2": "aliphatic_primary"}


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


def aligned(score_of: dict[tuple[str, str], float]) -> np.ndarray:
    return np.array([score_of[(row[1], row[2])] for row in ROWS])


def toy_scores() -> dict[str, np.ndarray]:
    return {
        "spy": aligned(SPY_ORDER),
        "constant": np.ones(len(ROWS)),
        "reverse": -aligned(SPY_ORDER),
    }


def by_amine() -> pd.Series:
    return toy_rows()["key_b_stereo"].map(AMINE)


# --- pair_level -------------------------------------------------------------------------------


def test_pair_level_auc_by_hand() -> None:
    assert pair_level(toy_rows(), toy_scores()) == {
        "spy": pytest.approx(1.0),
        "constant": pytest.approx(0.5),
        "reverse": pytest.approx(0.0),
    }


def test_pair_level_calls_a_pair_positive_when_any_condition_is_not_when_all() -> None:
    result = pair_level(toy_rows(), {"other": aligned(OTHER_ORDER)})
    assert result["other"] == pytest.approx(2 / 3)


def test_pair_level_counts_each_pair_once_whatever_its_number_of_conditions() -> None:
    """Dropping c3 (a1b1 and a2b2 once each less) leaves the same four pairs and the same labels."""
    rows = toy_rows()
    keep = (rows["condition"] != "c3").to_numpy()
    kept = {name: values[keep] for name, values in aligned_scores().items()}
    assert pair_level(rows[keep].reset_index(drop=True), kept) == pair_level(
        rows, aligned_scores()
    )


def aligned_scores() -> dict[str, np.ndarray]:
    return {"spy": aligned(SPY_ORDER), "other": aligned(OTHER_ORDER)}


def test_pair_level_has_one_number_per_model_and_nothing_else() -> None:
    assert list(pair_level(toy_rows(), toy_scores())) == ["spy", "constant", "reverse"]


# --- strata -----------------------------------------------------------------------------------


def test_strata_are_the_distinct_labels_with_their_rows_and_pairs() -> None:
    result = strata(toy_rows(), by_amine(), toy_scores(), within_condition=True)
    assert set(result) == {"aniline", "aliphatic_primary"}
    for name in result:
        assert (result[name]["rows"], result[name]["pairs"]) == (5, 2)


def test_aniline_stratum_measure_by_hand() -> None:
    models = strata(toy_rows(), by_amine(), toy_scores(), True)["aniline"]["models"]
    assert models == {  # type: ignore[comparison-overlap]
        "spy": {"value": pytest.approx(1.0), "n_conditions": 2},
        "constant": {"value": pytest.approx(0.5), "n_conditions": 2},
        "reverse": {"value": pytest.approx(0.0), "n_conditions": 2},
    }


def test_aliphatic_primary_stratum_measure_by_hand() -> None:
    """c1 and c2 point opposite ways on this stratum, so the spy is 1 and 0: mean 1/2."""
    models = strata(toy_rows(), by_amine(), toy_scores(), True)["aliphatic_primary"][
        "models"
    ]
    for model in ("spy", "constant", "reverse"):
        assert models[model] == {"value": pytest.approx(0.5), "n_conditions": 2}  # type: ignore[index]


def test_strata_come_out_in_sorted_order() -> None:
    assert list(strata(toy_rows(), by_amine(), toy_scores(), True)) == [
        "aliphatic_primary",
        "aniline",
    ]


def test_q_is_fixed_inside_each_stratum_on_its_own_rows() -> None:
    """With c3's a2b2 a failure, c3 holds both outcomes over the whole set (3 conditions). Cut by
    amine, c3 has a1b1 (aniline) or a2b2 (aliphatic_primary) alone, so each stratum has 2."""
    rows = toy_rows()
    rows.loc[9, "label"] = False  # c3, a2b2
    result = strata(rows, by_amine(), toy_scores(), True)
    for name in ("aniline", "aliphatic_primary"):
        assert result[name]["models"]["spy"]["n_conditions"] == 2  # type: ignore[index]


def test_a_stratum_with_no_condition_holding_both_outcomes_counts_zero_conditions() -> (
    None
):
    rows = toy_rows().assign(label=lambda t: t["label"] & (t["key_b_stereo"] != "b2"))
    result = strata(rows, by_amine(), toy_scores(), True)
    assert result["aliphatic_primary"]["models"]["spy"]["n_conditions"] == 0  # type: ignore[index]
    assert result["aniline"]["models"]["spy"]["n_conditions"] == 2  # type: ignore[index]


def test_pooled_strata_use_one_auc_per_stratum() -> None:
    """Pooled aniline rows: positives a1b1 x3 (4), negatives a2b1 x2 (1): AUC 1; the reverse 0."""
    result = strata(toy_rows(), by_amine(), toy_scores(), within_condition=False)
    models = result["aniline"]["models"]
    assert models["spy"] == {"value": pytest.approx(1.0), "n_conditions": 1}  # type: ignore[index]
    assert models["reverse"] == {"value": pytest.approx(0.0), "n_conditions": 1}  # type: ignore[index]


# --- an undefined pair-level AUC is None, not an error (Codex review, 2026-12-01) --------------


def test_pair_level_is_none_when_every_pair_is_positive_on_some_condition() -> None:
    """The toy panel with a2b1 positive on c1: all four pairs positive, no negative to rank."""
    rows = toy_rows().assign(
        label=lambda t: (
            t["label"] | ((t["condition"] == "c1") & (t["key_b_stereo"] == "b1"))
        )
    )
    assert pair_level(rows, toy_scores()) == {
        "spy": None,
        "constant": None,
        "reverse": None,
    }


def test_pair_level_is_none_when_no_pair_is_positive_on_any_condition() -> None:
    rows = toy_rows().assign(label=False)
    assert pair_level(rows, toy_scores()) == {
        "spy": None,
        "constant": None,
        "reverse": None,
    }

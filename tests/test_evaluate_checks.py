"""Tests for ``platepu.evaluate.checks``: stage E's refusals, each called directly.

Written 2026-12-01 (pr-reviewer, moment (a)); the functions exist in the working tree, and
tests/test_evaluate_script.py exercises them end to end. Here each one sees one wrong thing at a
time. Everything is made up: two scored pairs (a1, b1) and (a2, b2), a model's score table with its
validation rows and one library row, and the three input hashes every S2c report and the S1 report
carry.
"""

import numpy as np
import pandas as pd
import pytest

from platepu.evaluate.checks import (
    check_inputs,
    check_labels,
    check_models,
    check_rows,
    check_scores,
)

CONFIG_HASH = "c" * 64
PAIRS = {("a1", "b1"), ("a2", "b2")}


def score_table(**changes: object) -> pd.DataFrame:
    """Two validation rows and one library row, all under one config hash."""
    table = pd.DataFrame(
        {
            "score_set": ["validation", "validation", "library"],
            "key_a_stereo": ["a1", "a2", "a1"],
            "key_b_stereo": ["b1", "b2", "b2"],
            "score": [2.0, 1.0, 7.0],
            "config_sha256": CONFIG_HASH,
        }
    )
    return table.assign(**changes)


# --- check_scores -----------------------------------------------------------------------------


def test_check_scores_returns_the_validation_scores_by_ordered_stereo_pair() -> None:
    scores = check_scores(score_table(), "spy", PAIRS, CONFIG_HASH)
    assert scores.to_dict() == {("a1", "b1"): 2.0, ("a2", "b2"): 1.0}
    assert scores.dtype == np.float64
    assert list(scores.index.names) == ["key_a_stereo", "key_b_stereo"]


def test_check_scores_leaves_the_library_rows_out() -> None:
    assert len(check_scores(score_table(), "spy", PAIRS, CONFIG_HASH)) == 2


def test_check_scores_with_another_config_hash_raises_naming_the_model() -> None:
    with pytest.raises(ValueError, match="spy"):
        check_scores(score_table(), "spy", PAIRS, "d" * 64)


def test_check_scores_with_two_config_hashes_raises_naming_the_model() -> None:
    table = score_table(config_sha256=[CONFIG_HASH, CONFIG_HASH, "d" * 64])
    with pytest.raises(ValueError, match="spy"):
        check_scores(table, "spy", PAIRS, CONFIG_HASH)


def test_check_scores_with_a_null_config_hash_raises_naming_the_model() -> None:
    table = score_table(config_sha256=[CONFIG_HASH, CONFIG_HASH, None])
    with pytest.raises(ValueError, match="spy"):
        check_scores(table, "spy", PAIRS, CONFIG_HASH)


def test_check_scores_missing_a_scored_pair_raises_naming_the_model() -> None:
    with pytest.raises(ValueError, match="spy"):
        check_scores(score_table().drop(index=1), "spy", PAIRS, CONFIG_HASH)


def test_check_scores_with_a_pair_that_was_not_scored_raises_naming_the_model() -> None:
    table = score_table(score_set=["validation", "validation", "validation"])
    with pytest.raises(ValueError, match="spy"):
        check_scores(table, "spy", PAIRS, CONFIG_HASH)


def test_check_scores_with_a_pair_twice_raises_naming_the_model() -> None:
    table = pd.concat([score_table(), score_table().iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="spy"):
        check_scores(table, "spy", PAIRS, CONFIG_HASH)


@pytest.mark.parametrize(
    "bad", [float("nan"), float("inf"), float("-inf"), "high", None]
)
def test_check_scores_with_a_validation_score_that_is_not_finite_raises_naming_the_model(
    bad: object,
) -> None:
    table = score_table(score=pd.Series([bad, 1.0, 7.0], dtype=object))
    with pytest.raises(ValueError, match="spy"):
        check_scores(table, "spy", PAIRS, CONFIG_HASH)


# --- check_models -----------------------------------------------------------------------------


def test_check_models_accepts_exactly_the_listed_models() -> None:
    check_models({"B1", "B7"}, ["B7", "B1"])


def test_check_models_missing_a_listed_model_raises_naming_it() -> None:
    with pytest.raises(ValueError, match="B7"):
        check_models({"B1"}, ["B1", "B7"])


def test_check_models_with_a_model_not_listed_raises_naming_it() -> None:
    with pytest.raises(ValueError, match="B0"):
        check_models({"B0", "B1", "B7"}, ["B1", "B7"])


def test_check_models_of_an_empty_table_raises() -> None:
    with pytest.raises(ValueError, match="B1"):
        check_models(set(), ["B1"])


# --- check_inputs -----------------------------------------------------------------------------


def generation() -> dict[str, object]:
    return {
        "positives_sha256": "1" * 64,
        "features_sha256": "2" * 64,
        "unlabeled_sha256": ["3" * 64, "4" * 64],
    }


def test_check_inputs_returns_the_common_hashes_of_one_generation() -> None:
    s2c = {"spy": generation(), "size": generation()}
    assert check_inputs(s2c, generation()) == generation()


def test_check_inputs_returns_only_the_three_input_hashes() -> None:
    s2c = {"spy": generation() | {"table_sha256": "5" * 64}}
    assert set(check_inputs(s2c, generation() | {"overlap": {}})) == {
        "positives_sha256",
        "features_sha256",
        "unlabeled_sha256",
    }


@pytest.mark.parametrize(
    "key", ["positives_sha256", "features_sha256", "unlabeled_sha256"]
)
def test_check_inputs_with_an_s2c_report_of_another_generation_names_the_stem_and_the_hash(
    key: str,
) -> None:
    other: object = ["9" * 64] if key == "unlabeled_sha256" else "9" * 64
    s2c = {"spy": generation(), "size": generation() | {key: other}}
    with pytest.raises(ValueError, match=r"(?s)(?=.*size)(?=.*" + "9" * 64 + ")"):
        check_inputs(s2c, generation())


@pytest.mark.parametrize(
    "key", ["positives_sha256", "features_sha256", "unlabeled_sha256"]
)
def test_check_inputs_with_an_s1_report_of_another_generation_names_baselines_and_the_hash(
    key: str,
) -> None:
    other: object = ["9" * 64] if key == "unlabeled_sha256" else "9" * 64
    with pytest.raises(ValueError, match=r"(?s)(?=.*baselines)(?=.*" + "9" * 64 + ")"):
        check_inputs({"spy": generation()}, generation() | {key: other})


def test_check_inputs_with_the_u_draws_in_another_order_raises() -> None:
    reversed_draws = generation() | {"unlabeled_sha256": ["4" * 64, "3" * 64]}
    with pytest.raises(ValueError, match="baselines"):
        check_inputs({"spy": generation()}, reversed_draws)


# --- check_rows -------------------------------------------------------------------------------


def scored_rows(*rows: tuple[str, str, str]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["key_a_stereo", "key_b_stereo", "condition"])


def test_check_rows_accepts_a_pair_in_two_conditions_when_measured_within_condition() -> (
    None
):
    check_rows(scored_rows(("a1", "b1", "c1"), ("a1", "b1", "c2")), True)


def test_check_rows_refuses_a_pair_twice_in_one_condition_naming_the_condition() -> (
    None
):
    rows = scored_rows(("a1", "b1", "c1"), ("a1", "b1", "c1"), ("a2", "b2", "c1"))
    with pytest.raises(ValueError, match="c1"):
        check_rows(rows, True)


def test_check_rows_refuses_a_pair_in_two_conditions_when_pooled() -> None:
    with pytest.raises(ValueError, match="pair"):
        check_rows(scored_rows(("a1", "b1", "c1"), ("a1", "b1", "c2")), False)


def test_check_rows_accepts_distinct_pairs_when_pooled() -> None:
    check_rows(scored_rows(("a1", "b1", "one"), ("a2", "b2", "one")), False)


def test_check_rows_swapped_roles_are_another_pair() -> None:
    """(a1, b1) and (b1, a1) are two ordered pairs, not a repeat."""
    check_rows(scored_rows(("a1", "b1", "c1"), ("b1", "a1", "c1")), True)


# --- check_labels -----------------------------------------------------------------------------


def structure() -> pd.DataFrame:
    """The scored rows with the flat keys the structure read carries (equal to the stereo keys)."""
    return scored_rows(("a1", "b1", "c1"), ("a2", "b2", "c1")).assign(
        key_a_flat=["a1", "a2"], key_b_flat=["b1", "b2"]
    )


def labelled(label: object, rows: pd.DataFrame | None = None) -> pd.DataFrame:
    rows = structure() if rows is None else rows
    return rows.assign(label=label)


def test_check_labels_accepts_the_rows_of_the_structure_with_bool_outcomes() -> None:
    check_labels(labelled([True, False]), structure())


def test_check_labels_accepts_a_nullable_boolean_outcome_without_nulls() -> None:
    check_labels(labelled(pd.array([True, False], dtype="boolean")), structure())


def test_check_labels_accepts_the_same_rows_in_another_order() -> None:
    check_labels(labelled([False, True]).iloc[::-1], structure())


@pytest.mark.parametrize(
    "label",
    [
        pd.array([True, None], dtype="boolean"),
        [1.0, np.nan],
        [1, 0],
        ["True", "False"],
    ],
    ids=["null", "float with NaN", "int 0/1", "text"],
)
def test_check_labels_with_a_null_or_not_bool_outcome_raises_naming_label(
    label: object,
) -> None:
    with pytest.raises(ValueError, match=r"\blabel\b"):
        check_labels(labelled(label), structure())


def test_check_labels_with_a_condition_renamed_raises() -> None:
    rows = structure().assign(condition=["c1", "c9"])
    with pytest.raises(ValueError, match="structure"):
        check_labels(labelled([True, False], rows), structure())


def test_check_labels_with_a_scored_row_missing_raises() -> None:
    with pytest.raises(ValueError, match="structure"):
        check_labels(labelled([True], structure().iloc[[0]]), structure())


def test_check_labels_with_a_row_more_than_the_structure_raises() -> None:
    extra = pd.concat([structure(), structure().iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="structure"):
        check_labels(labelled([True, False, True], extra), structure())


@pytest.mark.parametrize("column", ["key_a_flat", "key_b_flat"])
def test_check_labels_with_a_flat_key_that_differs_from_the_structure_raises(
    column: str,
) -> None:
    """Stereo keys and conditions agree; only the flat key of one row moved."""
    rows = structure().assign(**{column: ["a1", "other"]})
    with pytest.raises(ValueError, match="structure"):
        check_labels(labelled([True, False], rows), structure())

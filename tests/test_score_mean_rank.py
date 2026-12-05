"""Tests for platepu.score.mean_rank, the pure part of stage S2c (mean rank over the U draws).

Written BEFORE the module exists (2026-12-01): until src/platepu/score/mean_rank.py is written this
file fails with ImportError, and that is intended. Rule: docs/design/modeling.md "Stage S at full
scale, and stage E" item 6 and Verification item 6; ADR 051 item 2; ADR 031 item 4 (a top-k figure is
tie-aware: a tie group crossing the cutoff is taken whole).

Every table is made up and has S2b's shape: S1's eleven columns, then ``draw`` and the three input
hashes. The planted case has three draws, one score_set ``library`` of four keys with ties, and a
second score_set ``validation`` of two keys; the mean ranks are worked out by hand below.

    key   draw 0 score -> rank   draw 1 score -> rank   draw 2 score -> rank   mean rank
    k1        1 -> 1                 5 -> 2.5               3 -> 3              (1+2.5+3)/3   = 13/6
    k2        2 -> 2                 5 -> 2.5               1 -> 1              (2+2.5+1)/3   = 11/6
    k3        3 -> 3                 1 -> 1                 3 -> 3              (3+1+3)/3     = 7/3
    k4        4 -> 4                 9 -> 4                 3 -> 3              (4+4+3)/3     = 11/3

(Draw 1: k3 lowest = rank 1, k1 and k2 tied for ranks 2 and 3 = 2.5, k4 = 4. Draw 2: k2 lowest = 1,
k1, k3, k4 tied for ranks 2, 3, 4 = 3.) The four means add to 10, the sum of ranks 1..4.
"""

import numpy as np
import pandas as pd
import pytest

from platepu.score.mean_rank import check_draws, draw_agreement, mean_rank

CONFIG = "c" * 64
POSITIVES = "p" * 64
FEATURES = "f" * 64
BASE_SEED = 100
COLUMNS = [
    "score_set", "key_a_stereo", "key_b_stereo", "score", "model", "feature_block", "p_width",
    "seed", "config_sha256", "std_version", "licence",
]  # fmt: skip
LIBRARY_KEYS = [("A1", "B1"), ("A1", "B2"), ("A2", "B1"), ("A2", "B2")]
VALIDATION_KEYS = [("V1", "W1"), ("V2", "W2")]
LIBRARY_SCORES = {
    0: [1.0, 2.0, 3.0, 4.0],
    1: [5.0, 5.0, 1.0, 9.0],
    2: [3.0, 1.0, 3.0, 3.0],
}
VALIDATION_SCORES = {0: [0.1, 0.9], 1: [0.2, 0.3], 2: [0.5, 0.6]}
HAND_MEAN_RANKS = [13 / 6, 11 / 6, 7 / 3, 11 / 3]


def draw_table(
    draw: int,
    library: list[float],
    validation: list[float] | None = None,
    *,
    positives: str = POSITIVES,
    config: str = CONFIG,
) -> pd.DataFrame:
    """One S2b draw table: the library, then the validation set when scores are given."""
    parts = [("library", LIBRARY_KEYS, library)]
    if validation is not None:
        parts.append(("validation", VALIDATION_KEYS, validation))
    rows = [
        {
            "score_set": name,
            "key_a_stereo": a,
            "key_b_stereo": b,
            "score": np.float32(score),
            "model": "pair_hgb_spy",
            "feature_block": "morgan_near",
            "p_width": "all",
            "seed": BASE_SEED + draw,
            "config_sha256": config,
            "std_version": "std1",
            "licence": "open",
            "draw": np.int8(draw),
            "positives_sha256": positives,
            "features_sha256": FEATURES,
            "unlabeled_sha256": f"{draw}" * 64,
        }
        for name, keys, scores in parts
        for (a, b), score in zip(keys, scores, strict=True)
    ]
    return pd.DataFrame(rows)


def planted() -> list[pd.DataFrame]:
    return [draw_table(i, LIBRARY_SCORES[i], VALIDATION_SCORES[i]) for i in range(3)]


# --- check_draws: a good set passes, each fault raises ------------------------------------------


def test_three_good_draws_pass() -> None:
    check_draws(planted(), 3, CONFIG)


def test_a_missing_draw_raises() -> None:
    with pytest.raises(ValueError, match="draw"):
        check_draws(planted()[:2], 3, CONFIG)


def test_draw_numbers_not_zero_to_n_minus_one_raise() -> None:
    tables = planted()
    tables[2]["draw"] = np.int8(1)
    with pytest.raises(ValueError, match="draw"):
        check_draws(tables, 3, CONFIG)


def test_two_tables_for_one_draw_number_raise() -> None:
    tables = planted()
    tables[2] = draw_table(0, LIBRARY_SCORES[2], VALIDATION_SCORES[2])
    with pytest.raises(ValueError, match="draw"):
        check_draws(tables, 3, CONFIG)


def test_a_table_with_two_draw_numbers_raises() -> None:
    tables = planted()
    tables[1].loc[0, "draw"] = np.int8(2)
    with pytest.raises(ValueError, match="draw"):
        check_draws(tables, 3, CONFIG)


def test_config_hash_other_than_the_expected_one_raises() -> None:
    with pytest.raises(ValueError, match="config_sha256"):
        check_draws(planted(), 3, "d" * 64)


def test_a_draw_fitted_under_another_config_raises() -> None:
    tables = planted()
    tables[1]["config_sha256"] = "d" * 64
    with pytest.raises(ValueError, match="config_sha256"):
        check_draws(tables, 3, CONFIG)


def test_a_second_positives_hash_across_draws_raises() -> None:
    tables = planted()
    tables[2]["positives_sha256"] = "q" * 64
    with pytest.raises(ValueError, match="positives_sha256"):
        check_draws(tables, 3, CONFIG)


def test_a_second_features_hash_inside_one_draw_raises() -> None:
    tables = planted()
    tables[0].loc[0, "features_sha256"] = "q" * 64
    with pytest.raises(ValueError, match="features_sha256"):
        check_draws(tables, 3, CONFIG)


def test_different_unlabeled_hashes_per_draw_are_allowed() -> None:
    tables = planted()
    assert len({t["unlabeled_sha256"].iloc[0] for t in tables}) == 3
    check_draws(tables, 3, CONFIG)


def test_a_duplicate_pair_raises() -> None:
    tables = planted()
    tables[1] = pd.concat([tables[1], tables[1].iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="duplicate"):
        check_draws(tables, 3, CONFIG)


def test_the_same_pair_in_two_score_sets_is_not_a_duplicate() -> None:
    tables = planted()
    for i, table in enumerate(tables):
        other = table[table["score_set"] == "library"].iloc[[0]].copy()
        other["score_set"] = "validation"
        other["score"] = np.float32(0.0 + i)
        tables[i] = pd.concat([table, other], ignore_index=True)
    # Pair (A1, B1) now sits in both sets; each set still holds it once. The extra validation row
    # makes draw scores 0.1/0.9/0.0 etc., so no set is constant.
    check_draws(tables, 3, CONFIG)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_a_score_that_is_not_finite_raises(bad: float) -> None:
    tables = planted()
    tables[2].loc[1, "score"] = np.float32(bad)
    with pytest.raises(ValueError, match="finite"):
        check_draws(tables, 3, CONFIG)


def test_draws_holding_different_keys_raise() -> None:
    tables = planted()
    tables[1].loc[3, "key_b_stereo"] = "B9"
    with pytest.raises(ValueError, match="keys"):
        check_draws(tables, 3, CONFIG)


def test_a_draw_missing_a_row_raises() -> None:
    tables = planted()
    tables[2] = tables[2].iloc[:-1].reset_index(drop=True)
    with pytest.raises(ValueError, match="keys"):
        check_draws(tables, 3, CONFIG)


def test_a_constant_draw_in_one_score_set_raises() -> None:
    tables = planted()
    tables[1].loc[tables[1]["score_set"] == "validation", "score"] = np.float32(0.5)
    with pytest.raises(ValueError, match="constant"):
        check_draws(tables, 3, CONFIG)


def test_a_constant_library_draw_raises() -> None:
    tables = planted()
    tables[0]["score"] = np.float32(0.25)
    with pytest.raises(ValueError, match="constant"):
        check_draws(tables, 3, CONFIG)


# --- mean_rank ---------------------------------------------------------------------------------


def test_planted_three_draws_with_ties_give_the_hand_mean_ranks() -> None:
    result = mean_rank(planted())
    library = result[result["score_set"] == "library"]
    assert library["score"].to_list() == pytest.approx(HAND_MEAN_RANKS, rel=1e-6)
    assert library["key_a_stereo"].to_list() == [a for a, _ in LIBRARY_KEYS]
    assert library["key_b_stereo"].to_list() == [b for _, b in LIBRARY_KEYS]


def test_each_score_set_is_ranked_on_its_own() -> None:
    # Validation: draw 0 ranks V2 above V1, draws 1 and 2 too -> ranks (1, 2) each draw; the library
    # scores must not push them to 5 and 6.
    result = mean_rank(planted())
    validation = result[result["score_set"] == "validation"]
    assert validation["score"].to_list() == [1.0, 2.0]


def test_the_mean_ranks_of_a_set_add_to_the_sum_of_ranks() -> None:
    result = mean_rank(planted())
    library = result[result["score_set"] == "library"]
    assert library["score"].astype("float64").sum() == pytest.approx(10.0)


def test_score_is_float32_and_exact_for_multiples_of_one_over_two_n() -> None:
    # n = 2 draws: ties give half ranks, means are multiples of 1/4, exact in float32.
    first = draw_table(0, [1.0, 1.0, 2.0, 3.0])
    second = draw_table(1, [4.0, 3.0, 2.0, 2.0])
    # ranks draw 0: 1.5, 1.5, 3, 4; draw 1: 4, 3, 1.5, 1.5 -> means 2.75, 2.25, 2.25, 2.75
    result = mean_rank([first, second])
    assert result["score"].dtype == np.float32
    assert result["score"].to_list() == [2.75, 2.25, 2.25, 2.75]


def test_result_has_s1_columns_in_order_and_the_base_seed() -> None:
    result = mean_rank(planted())
    assert list(result.columns) == COLUMNS
    assert set(result["seed"]) == {BASE_SEED}
    assert set(result["p_width"]) == {"all"}
    assert set(result["config_sha256"]) == {CONFIG}
    assert set(result["model"]) == {"pair_hgb_spy"}
    assert set(result["feature_block"]) == {"morgan_near"}
    assert set(result["std_version"]) == {"std1"}
    assert set(result["licence"]) == {"open"}


def test_rows_follow_draw_zeros_order_whatever_the_other_draws_order() -> None:
    tables = planted()
    tables[0] = tables[0].iloc[::-1].reset_index(drop=True)
    tables[1] = tables[1].sample(frac=1.0, random_state=3).reset_index(drop=True)
    result = mean_rank(tables)
    expected = tables[0][["score_set", "key_a_stereo", "key_b_stereo"]]
    assert result[["score_set", "key_a_stereo", "key_b_stereo"]].equals(expected)
    library = result[result["score_set"] == "library"].set_index(
        ["key_a_stereo", "key_b_stereo"]
    )
    for key, hand in zip(LIBRARY_KEYS, HAND_MEAN_RANKS, strict=True):
        assert library.loc[key, "score"] == pytest.approx(hand, rel=1e-6)


def test_one_row_per_key() -> None:
    result = mean_rank(planted())
    assert len(result) == 4 + 2


# --- draw_agreement ----------------------------------------------------------------------------


def test_identical_draws_agree_fully_and_reversed_draws_disagree_fully() -> None:
    tables = [
        draw_table(0, [1.0, 2.0, 3.0, 4.0]),
        draw_table(1, [10.0, 20.0, 30.0, 40.0]),
        draw_table(2, [4.0, 3.0, 2.0, 1.0]),
    ]
    agreement = draw_agreement(tables, "library", 2)
    assert [pair["draws"] for pair in agreement["pairs"]] == [[0, 1], [0, 2], [1, 2]]
    assert [pair["spearman"] for pair in agreement["pairs"]] == pytest.approx(
        [1.0, -1.0, -1.0]
    )
    assert [pair["top_overlap"] for pair in agreement["pairs"]] == [2, 0, 0]
    assert agreement["top_size"] == [2, 2, 2]


def test_spearman_of_one_swap_in_four_is_point_eight_and_is_aligned_by_key() -> None:
    # ranks 1,2,3,4 against 1,2,4,3: d^2 sum = 2, rho = 1 - 6 * 2 / (4 * 15) = 0.8
    first = draw_table(0, [1.0, 2.0, 3.0, 4.0])
    second = draw_table(1, [1.0, 2.0, 4.0, 3.0]).iloc[::-1].reset_index(drop=True)
    agreement = draw_agreement([first, second], "library", 2)
    assert agreement["pairs"][0]["spearman"] == pytest.approx(0.8)


def test_a_tie_group_crossing_the_cutoff_is_taken_whole() -> None:
    # top = 2. Draw 0: scores 6, 5, 5, 1: the 2nd-highest score 5 is shared by keys 2 and 3, so the
    # top set is {k1, k2, k3} (size 3). Draw 1: 6, 5, 1, 0: top set {k1, k2} (size 2).
    first = draw_table(0, [6.0, 5.0, 5.0, 1.0])
    second = draw_table(1, [6.0, 5.0, 1.0, 0.0])
    agreement = draw_agreement([first, second], "library", 2)
    assert agreement["top_size"] == [3, 2]
    assert agreement["pairs"][0]["top_overlap"] == 2


def test_a_tie_group_wholly_inside_the_cutoff_adds_nothing() -> None:
    # top = 3, scores 6, 5, 5, 1: the 3rd-highest score is 5, whose group {k2, k3} ends exactly at
    # the cutoff, so the set is {k1, k2, k3}, size 3.
    first = draw_table(0, [6.0, 5.0, 5.0, 1.0])
    second = draw_table(1, [1.0, 2.0, 3.0, 4.0])
    agreement = draw_agreement([first, second], "library", 3)
    assert agreement["top_size"] == [3, 3]
    assert agreement["pairs"][0]["top_overlap"] == 2  # {k1,k2,k3} and {k4,k3,k2}


def test_a_top_larger_than_the_set_takes_every_key() -> None:
    tables = [draw_table(0, [1.0, 2.0, 3.0, 4.0]), draw_table(1, [4.0, 3.0, 2.0, 1.0])]
    agreement = draw_agreement(tables, "library", 96)
    assert agreement["top_size"] == [4, 4]
    assert agreement["pairs"][0]["top_overlap"] == 4


def test_agreement_reads_only_the_named_score_set() -> None:
    tables = planted()
    agreement = draw_agreement(tables, "validation", 1)
    assert agreement["top_size"] == [1, 1, 1]
    # Draw 0 ranks V2 first, draw 1 V2 first, draw 2 V2 first.
    assert [pair["top_overlap"] for pair in agreement["pairs"]] == [1, 1, 1]


# --- check_draws refuses draws that disagree on a shared column; mean_rank no longer does ----------


@pytest.mark.parametrize("column", ["model", "feature_block", "p_width", "std_version"])
def test_draws_that_disagree_on_a_shared_column_raise_naming_it(column: str) -> None:
    tables = planted()
    tables[1] = tables[1].assign(**{column: "other"})
    with pytest.raises(ValueError, match=column):
        check_draws(tables, 3, CONFIG)


def test_mean_rank_leaves_the_shared_column_check_to_check_draws() -> None:
    tables = planted()
    tables[1] = tables[1].assign(model="other")
    assert set(mean_rank(tables)["model"]) == {"pair_hgb_spy"}


# --- the licence of a row is the strictest of its score_set over all draws -------------------------


def test_the_licence_is_the_strictest_over_all_draws_of_that_score_set() -> None:
    tables = planted()
    # Draw 0 is open everywhere; draw 1's library rows are noncommercial; draw 2's validation rows
    # are internal. Draw 1 and draw 2 each hold the stricter value in one score_set only.
    library = tables[1]["score_set"] == "library"
    tables[1].loc[library, "licence"] = "noncommercial"
    validation = tables[2]["score_set"] == "validation"
    tables[2].loc[validation, "licence"] = "internal"
    result = mean_rank(tables)
    assert set(result.loc[result["score_set"] == "library", "licence"]) == {
        "noncommercial"
    }
    assert set(result.loc[result["score_set"] == "validation", "licence"]) == {
        "internal"
    }

"""Tests for platepu.benchmarks.statistic: the numbers of the one benchmark read (ADR 059, 064).

Written 2026-12-06 from the module docstrings and docs/decisions/064. Every table is invented (keys
are strings like ``a1`` for an acid and ``b1`` for an amine, scores and labels are chosen so each
number can be counted by hand); no benchmark row is used. A comparison is one (positive, negative)
pair of measured pairs that share the amine.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from platepu.benchmarks.statistic import (
    STEREO,
    A,
    B,
    attach_labels,
    blind_panel,
    group_wins,
    load_read_rule,
    pigeonhole_interval,
    pooled_auc,
    random_hits,
    same_stratum,
    top_k_hits,
    within_amine,
)

CHEMLEX_YAML = Path(__file__).parents[1] / "configs" / "benchmarks" / "chemlex.yml"


def panel_of(rows: list[tuple[str, str, float, bool]]) -> pd.DataFrame:
    """A panel of (acid, amine, score, positive) rows."""
    return pd.DataFrame(rows, columns=[A, B, "score", "label"])


def worked_panel() -> pd.DataFrame:
    """Amine b1: positive a1 (5) against a2 (3, a win) and a3 (5, a tie). Amine b2: positive a1
    (1) against a2 (2), a loss. Won 1 + 0.5 + 0 = 1.5 of 3 comparisons."""
    return panel_of(
        [
            ("a1", "b1", 5.0, True),
            ("a2", "b1", 3.0, False),
            ("a3", "b1", 5.0, False),
            ("a1", "b2", 1.0, True),
            ("a2", "b2", 2.0, False),
        ]
    )


# --- pooled_auc ---------------------------------------------------------------------------------


def test_one_win_one_tie_and_one_loss_make_1_5_of_3() -> None:
    auc, comparisons = pooled_auc(group_wins(worked_panel(), "score"))
    assert (auc, comparisons) == (0.5, 3.0)


def test_the_value_is_pooled_over_comparisons_not_the_mean_of_per_amine_values() -> (
    None
):
    """b1 alone is 1.5 / 2 = 0.75 and b2 alone 0; their mean is 0.375, the pooled value 0.5."""
    groups = group_wins(worked_panel(), "score")
    per_amine = [pooled_auc([group])[0] for group in groups]
    assert per_amine == [0.75, 0.0]
    assert pooled_auc(groups)[0] != np.mean(per_amine)
    assert pooled_auc(groups)[0] == 0.5


def test_doubling_the_weight_of_the_first_amine_gives_3_of_5() -> None:
    """b1 counts twice: won 2 * 1.5 = 3 of 2 * 2 + 1 = 5 comparisons."""
    groups = group_wins(worked_panel(), "score")
    auc, comparisons = pooled_auc(groups, None, pd.Series({"b1": 2, "b2": 1}))
    assert (auc, comparisons) == (3 / 5, 5.0)


def test_a_comparison_weighs_the_two_acids_and_the_amine_multiplied() -> None:
    """Acid weights a1 2, a2 3, a3 1; amine weights b1 5, b2 1.
    b1: cells 2*3 = 6 (a win) and 2*1 = 2 (a tie): won 5 * (6 + 1) = 35 of 5 * 8 = 40.
    b2: one cell 2*3 = 6, a loss: won 0 of 6. Together 35 of 46."""
    groups = group_wins(worked_panel(), "score")
    auc, comparisons = pooled_auc(
        groups, pd.Series({"a1": 2, "a2": 3, "a3": 1}), pd.Series({"b1": 5, "b2": 1})
    )
    assert comparisons == 46.0
    assert auc == pytest.approx(35 / 46)


def test_an_amine_with_only_positives_or_only_negatives_contributes_nothing() -> None:
    extra = panel_of(
        [
            ("a1", "b3", 9.0, True),
            ("a2", "b3", 8.0, True),
            ("a1", "b4", 0.0, False),
            ("a2", "b4", 1.0, False),
        ]
    )
    groups = group_wins(pd.concat([worked_panel(), extra]), "score")
    assert [group.b_key for group in groups] == ["b1", "b2"]
    assert pooled_auc(groups) == (0.5, 3.0)


def test_no_comparison_at_all_gives_nan_and_zero_comparisons() -> None:
    only_positives = panel_of([("a1", "b1", 1.0, True), ("a2", "b1", 2.0, True)])
    auc, comparisons = pooled_auc(group_wins(only_positives, "score"))
    assert np.isnan(auc) and comparisons == 0.0
    assert np.isnan(pooled_auc([])[0])


def test_a_score_that_depends_only_on_the_amine_gives_exactly_one_half() -> None:
    """Within one amine every score is equal, so every comparison is a tie."""
    rows = [
        (
            a,
            b,
            float(10 * int(b[1])),
            (a, b) in {("a1", "b1"), ("a2", "b1"), ("a1", "b2")},
        )
        for a in ("a1", "a2", "a3")
        for b in ("b1", "b2")
    ]
    auc, comparisons = pooled_auc(group_wins(panel_of(rows), "score"))
    assert auc == 0.5
    assert (
        comparisons == 2.0 + 2.0
    )  # b1: 2 positives x 1 negative; b2: 1 positive x 2 negatives


# --- group_wins ---------------------------------------------------------------------------------


def test_group_wins_refuses_a_repeated_flat_pair() -> None:
    repeated = pd.concat([worked_panel(), worked_panel().iloc[[0]]])
    with pytest.raises(ValueError, match="repeats a flat pair"):
        group_wins(repeated, "score")


def test_group_wins_refuses_a_missing_label() -> None:
    panel = worked_panel().assign(
        label=pd.array([True, False, False, None, False], dtype="boolean")
    )
    with pytest.raises(ValueError, match="missing label"):
        group_wins(panel, "score")


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_group_wins_refuses_a_score_that_is_not_finite(bad: float) -> None:
    panel = worked_panel()
    panel.loc[0, "score"] = bad
    with pytest.raises(ValueError, match="non-finite"):
        group_wins(panel, "score")


# --- pigeonhole_interval ------------------------------------------------------------------------


def perfect_panel() -> pd.DataFrame:
    """4 acids x 3 amines; a1, a2 positive with scores 10, 11 and a3, a4 negative with 0, 1."""
    return panel_of(
        [
            (a, b, float(10 * (a in ("a1", "a2")) + int(a[1])), a in ("a1", "a2"))
            for a in ("a1", "a2", "a3", "a4")
            for b in ("b1", "b2", "b3")
        ]
    )


def test_the_same_seed_gives_the_same_interval() -> None:
    panel = worked_panel()
    groups = group_wins(panel, "score")
    assert pigeonhole_interval(groups, panel, 50, 1) == pigeonhole_interval(
        groups, panel, 50, 1
    )


def test_a_perfect_ranking_has_the_interval_one_to_one() -> None:
    """Every comparison is won, so every resample that has a comparison is 1.0."""
    panel = perfect_panel()
    interval = pigeonhole_interval(group_wins(panel, "score"), panel, 100, 1)
    assert (interval["low"], interval["high"]) == (1.0, 1.0)
    assert 0 < interval["defined_draws"] <= 100


def test_draws_that_leave_no_comparison_are_counted_not_averaged_in() -> None:
    """No amine has both labels: no draw has a comparison, and the interval is NaN."""
    panel = panel_of([("a1", "b1", 1.0, True), ("a2", "b2", 2.0, False)])
    interval = pigeonhole_interval(group_wins(panel, "score"), panel, 20, 1)
    assert interval["defined_draws"] == 0
    assert np.isnan(interval["low"]) and np.isnan(interval["high"])


# --- within_amine -------------------------------------------------------------------------------


def test_at_least_3_each_uses_only_amines_with_three_positives_and_three_negatives() -> (
    None
):
    """b1: six acids, a1..a3 positive above a4..a6 negative: 9 of 9 won. b2: one positive below
    one negative: 0 of 1. All: 9 of 10 over 2 amines; at least 3 each: 1.0 over 1 amine."""
    rows = [(f"a{i}", "b1", float(7 - i), i <= 3) for i in range(1, 7)]
    rows += [("a1", "b2", 1.0, True), ("a2", "b2", 2.0, False)]
    result = within_amine(panel_of(rows), "score", 20, 1)
    assert (result["auc"], result["comparisons"], result["groups"]) == (0.9, 10, 2)
    assert result["at_least_3_each"] == {"auc": 1.0, "groups": 1}
    assert set(result["interval"]) == {"low", "high", "defined_draws"}  # type: ignore[call-overload]


# --- same_stratum -------------------------------------------------------------------------------


def stratum_case() -> tuple[pd.DataFrame, pd.Series]:
    """One amine. Positives a1 (3) and a3 (1), negatives a2 (2) and a4 (0). Strata: a1, a2 in 0;
    a3, a4 in 1. All four comparisons: a1>a2 win, a1>a4 win, a3<a2 loss, a3>a4 win = 3 of 4. The
    two comparisons inside a stratum, (a1, a2) and (a3, a4), are both won."""
    panel = panel_of(
        [
            ("a1", "b1", 3.0, True),
            ("a2", "b1", 2.0, False),
            ("a3", "b1", 1.0, True),
            ("a4", "b1", 0.0, False),
        ]
    )
    return panel, pd.Series({"a1": 0, "a2": 0, "a3": 1, "a4": 1})


def test_the_value_over_all_comparisons_differs_from_the_same_stratum_value() -> None:
    panel, stratum = stratum_case()
    assert pooled_auc(group_wins(panel, "score")) == (0.75, 4.0)
    assert same_stratum(panel, stratum, "score") == (1.0, 2)


def test_an_acid_without_a_stratum_is_refused() -> None:
    panel, stratum = stratum_case()
    with pytest.raises(ValueError, match="no stratum"):
        same_stratum(panel, stratum.drop("a4"), "score")


# --- top_k_hits and random_hits -----------------------------------------------------------------


def test_top_k_hits_counts_the_positives_among_the_k_best_scored() -> None:
    """Scores 9, 8, 7, 6, 5 with labels T, F, T, F, T: the best three hold two positives."""
    panel = panel_of([(f"a{i}", "b1", float(10 - i), i % 2 == 1) for i in range(1, 6)])
    assert top_k_hits(panel, "score", 3) == 2


def test_a_tie_at_the_cut_goes_by_the_flat_keys() -> None:
    """(a1, b1) 9 is in. (a3, b1) and (a2, b2) tie at 5 for the last place; a2 sorts before a3,
    so the negative (a2, b2) is taken and the positive (a3, b1) is not: 1 hit, not 2."""
    panel = panel_of(
        [
            ("a1", "b1", 9.0, True),
            ("a3", "b1", 5.0, True),
            ("a2", "b2", 5.0, False),
            ("a4", "b1", 1.0, False),
        ]
    )
    assert top_k_hits(panel, "score", 2) == 1


def test_top_k_hits_refuses_a_panel_smaller_than_k() -> None:
    with pytest.raises(ValueError, match="fewer than k = 3"):
        top_k_hits(worked_panel().iloc[:2], "score", 3)


def four_pairs_two_hits() -> pd.DataFrame:
    return panel_of(
        [
            ("a1", "b1", 4.0, True),
            ("a2", "b1", 3.0, True),
            ("a3", "b1", 2.0, False),
            ("a4", "b1", 1.0, False),
        ]
    )


def test_two_pairs_drawn_from_four_with_two_hits_find_one_on_average() -> None:
    """Of the 6 ways to draw 2 of 4: both hits 1, one hit 4, none 1. Mean 1.0, P(2 hits) = 1/6."""
    result = random_hits(four_pairs_two_hits(), 2, 2, 20000, 1)
    assert result["mean"] == pytest.approx(1.0, abs=0.02)
    assert result["share_at_least"] == pytest.approx(1 / 6, abs=0.02)
    assert (result["low"], result["high"]) == (0.0, 2.0)


def test_the_same_seed_gives_the_same_random_numbers() -> None:
    first = random_hits(four_pairs_two_hits(), 2, 2, 500, 7)
    assert first == random_hits(four_pairs_two_hits(), 2, 2, 500, 7)


# --- blind_panel and attach_labels --------------------------------------------------------------


def measured_rows() -> pd.DataFrame:
    """Four measured rows: a1 in both stereo forms (R, S) with b1, a2 with b1, and a3 with b1,
    which the model did not rank."""
    return pd.DataFrame(
        {
            "key_a_stereo": ["a1R", "a1S", "a2", "a3"],
            "key_b_stereo": ["b1"] * 4,
            "key_a_flat": ["a1", "a1", "a2", "a3"],
            "key_b_flat": ["b1"] * 4,
        }
    )


def ranked_rows() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "key_a_stereo": ["a1R", "a1S", "a2"],
            "key_b_stereo": ["b1"] * 3,
            "score": [2.0, 4.0, 1.0],
        }
    )


def test_only_measured_pairs_the_model_ranked_are_kept() -> None:
    panel, _ = blind_panel(measured_rows(), ranked_rows())
    assert panel[A].tolist() == ["a1", "a2"]
    assert "a3" not in set(panel[A])


def test_two_stereo_rows_of_one_flat_pair_become_one_row_with_their_mean_score() -> (
    None
):
    panel, _ = blind_panel(measured_rows(), ranked_rows())
    assert panel["score"].tolist() == [3.0, 1.0]  # (2 + 4) / 2 for a1; a2 as it is
    assert list(panel.columns) == [A, B, "score"]


def test_the_funnel_adds_up() -> None:
    _, funnel = blind_panel(measured_rows(), ranked_rows())
    assert funnel == {
        "measured_rows": 4,
        "ranked_rows": 3,
        "not_ranked_rows": 1,
        "flat_pairs": 2,
    }
    assert funnel["ranked_rows"] + funnel["not_ranked_rows"] == funnel["measured_rows"]


def labelled_rows() -> pd.DataFrame:
    """Stereo rows with labels. a1: R true, S false (disagree). a2: true (kept). a3: no label.
    a4: two rows, both true (kept)."""
    return pd.DataFrame(
        {
            STEREO[0]: ["a1R", "a1S", "a2", "a3", "a4R", "a4S"],
            STEREO[1]: ["b1"] * 6,
            A: ["a1", "a1", "a2", "a3", "a4", "a4"],
            B: ["b1"] * 6,
            "label": pd.array([True, False, True, None, True, True], dtype="boolean"),
        }
    )


def test_a_pair_whose_stereo_rows_disagree_or_has_no_label_is_dropped_and_counted() -> (
    None
):
    panel = pd.DataFrame(
        {A: ["a1", "a2", "a3", "a4"], B: ["b1"] * 4, "score": [1.0, 2.0, 3.0, 4.0]}
    )
    kept, usable = attach_labels(panel, labelled_rows())
    assert kept[A].tolist() == ["a2", "a4"]
    assert kept["label"].tolist() == [True, True]
    assert kept["label"].dtype == bool
    assert usable == {"evaluable": 2, "no_usable_label": 2}


# --- load_read_rule -----------------------------------------------------------------------------


def test_the_shipped_chemlex_config_holds_the_read_rule_of_adr_064() -> None:
    rule = load_read_rule(CHEMLEX_YAML)
    assert (rule.condition_family, rule.k, rule.n_draws, rule.seed) == (
        "HATU_DIPEA_DMF",
        96,
        2000,
        20261022,
    )


def write_block(tmp_path: Path, lines: str) -> Path:
    path = tmp_path / "bench.yml"
    path.write_text("read:\n" + lines, encoding="utf-8")
    return path


def test_a_read_block_with_a_missing_key_is_refused(tmp_path: Path) -> None:
    path = write_block(tmp_path, "  condition_family: X\n  k: 96\n  n_draws: 10\n")
    with pytest.raises(ValueError, match="read must hold exactly"):
        load_read_rule(path)


def test_a_read_block_with_an_extra_key_is_refused(tmp_path: Path) -> None:
    lines = "  condition_family: X\n  k: 96\n  n_draws: 10\n  seed: 1\n  top: 5\n"
    with pytest.raises(ValueError, match="read must hold exactly"):
        load_read_rule(write_block(tmp_path, lines))

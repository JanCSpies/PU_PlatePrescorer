"""Tests for platepu.score.spy: the spies, the threshold, the reliable negatives and the report
(docs/design/modeling.md "The model since 2026-12-06", ADR 063).

Written 2026-12-06 before the code. The threshold tests are the old ``spy_threshold`` tests, carried
over because the rule did not change. The planted case is made up: P is one repeated vector, U is
30 rows of another vector plus 5 rows that look like P.

Two tests replace a function of ``platepu.score.spy`` by a recorder (``fit``, ``out_of_fold_scores``);
they assume ``spy.py`` imports those two names, as the design table says it calls them.
"""

import json
from dataclasses import replace
from typing import Any

import numpy as np
import pytest

import platepu.score.spy as spy_module
from platepu.score.config import SpyConfig
from platepu.score.spy import SpyRun, pick_spies, run_spy, spy_report, spy_threshold

CONFIG = SpyConfig(
    p_width="all",
    spy_source="all",
    spy_fraction=0.25,
    spy_recall=0.95,
    n_folds=2,
    learner_params={"max_iter": 20, "early_stopping": False, "min_samples_leaf": 1},
    seed=3,
)
N_P, N_LOOKALIKE, N_ODD = 20, 5, 30
NONE_IN_GRID = np.zeros(N_P, dtype=bool)
IN_GRID_CONFIG = replace(CONFIG, spy_source="in_grid", spy_fraction=0.5)
P_LIKE = [1.0, 1.0, 0.0, 0.0]
ODD = [0.0, 0.0, 1.0, 1.0]


def planted_features() -> np.ndarray:
    """P (20 rows), then U: 5 rows that look like P, then 30 rows that look like nothing in P."""
    return np.array([P_LIKE] * (N_P + N_LOOKALIKE) + [ODD] * N_ODD)


# --- spy_threshold: the tie rule, computable by hand --------------------------------------------


@pytest.mark.parametrize(("n_spies", "expected"), [(20, 2.0), (40, 3.0), (100, 6.0)])
def test_threshold_is_the_kth_largest_spy_score(n_spies: int, expected: float) -> None:
    """Scores 1..n shuffled; recall 0.95 makes k = 19, 38, 95, and 0.95 * n is a whole number in all
    three, so a ceil taken on the raw float product (19.000000000000004 -> 20) fails here."""
    scores = np.random.default_rng(0).permutation(
        np.arange(1, n_spies + 1, dtype=np.float64)
    )
    assert spy_threshold(scores, 0.95) == expected


def test_a_tie_at_the_threshold_recalls_the_whole_tie() -> None:
    """0.1, 0.2, 0.2, 0.9 at recall 0.5: k = 2, threshold 0.2, and both spies at 0.2 count."""
    scores = np.array([0.1, 0.2, 0.2, 0.9])
    assert spy_threshold(scores, 0.5) == 0.2
    assert (scores >= 0.2).sum() == 3


def test_recall_times_n_on_a_whole_number_does_not_round_up() -> None:
    scores = np.arange(1, 101, dtype=np.float64)
    assert (scores >= spy_threshold(scores, 0.95)).mean() == pytest.approx(0.95)


def test_three_spies_at_recall_095_keep_all_three() -> None:
    assert spy_threshold(np.array([0.7, 0.2, 0.5]), 0.95) == 0.2


def test_the_threshold_does_not_reorder_its_input() -> None:
    scores = np.array([0.9, 0.1, 0.5, 0.3])
    spy_threshold(scores, 0.5)
    assert scores.tolist() == [0.9, 0.1, 0.5, 0.3]


@pytest.mark.parametrize("recall", [0.0, 1.0, -0.1, 1.5])
def test_a_recall_outside_zero_one_is_refused(recall: float) -> None:
    with pytest.raises(ValueError, match="spy_recall"):
        spy_threshold(np.array([0.1, 0.2]), recall)


def test_no_spies_is_refused() -> None:
    with pytest.raises(ValueError, match="spies"):
        spy_threshold(np.array([]), 0.95)


# --- pick_spies ---------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("n_positives", "fraction", "n_spies"), [(10, 0.25, 2), (7, 0.5, 3), (20, 0.2, 4)]
)
def test_the_spy_count_rounds_down(
    n_positives: int, fraction: float, n_spies: int
) -> None:
    mask = pick_spies(np.ones(n_positives, dtype=bool), fraction, seed=1)
    assert mask.dtype == bool
    assert mask.shape == (n_positives,)
    assert mask.sum() == n_spies


@pytest.mark.parametrize(
    ("n_positives", "fraction", "n_spies"),
    [(50, 0.58, 29), (100, 0.29, 29), (20, 0.95, 19), (10, 0.299, 2)],
)
def test_a_product_a_float_step_under_a_whole_number_is_read_as_that_number(
    n_positives: int, fraction: float, n_spies: int
) -> None:
    """0.58 * 50 and 0.29 * 100 are 28.999999999999996 in floating point: 29 spies, not 28. A product
    that really is under (0.299 * 10 = 2.99) still rounds down."""
    assert (
        pick_spies(np.ones(n_positives, dtype=bool), fraction, seed=1).sum() == n_spies
    )


def test_the_same_seed_picks_the_same_spies_and_another_seed_others() -> None:
    assert np.array_equal(
        pick_spies(np.ones(50, dtype=bool), 0.5, seed=1),
        pick_spies(np.ones(50, dtype=bool), 0.5, seed=1),
    )
    assert not np.array_equal(
        pick_spies(np.ones(50, dtype=bool), 0.5, seed=1),
        pick_spies(np.ones(50, dtype=bool), 0.5, seed=2),
    )


def test_spies_are_drawn_only_among_the_candidates_and_the_mask_has_their_length() -> (
    None
):
    """Candidates are positions 2, 3, 7, 8, 9 of 12; floor(0.5 x 5) = 2 spies, none elsewhere."""
    candidate = np.zeros(12, dtype=bool)
    candidate[[2, 3, 7, 8, 9]] = True
    mask = pick_spies(candidate, 0.5, seed=4)
    assert mask.shape == (12,)
    assert mask.sum() == 2
    assert not (mask & ~candidate).any()


def test_every_candidate_picks_what_a_draw_over_the_positives_picks() -> None:
    """rng.choice over arange(n) and over n are the same draw: the seed-1 spies of 10 positives."""
    expected = np.zeros(10, dtype=bool)
    expected[np.random.default_rng(1).choice(10, size=2, replace=False)] = True
    assert np.array_equal(pick_spies(np.ones(10, dtype=bool), 0.25, seed=1), expected)


def test_a_fraction_that_rounds_down_to_no_spy_is_refused() -> None:
    with pytest.raises(ValueError, match="spy"):
        pick_spies(np.ones(3, dtype=bool), 0.2, seed=1)


# --- run_spy, on the planted case ---------------------------------------------------------------


def test_the_odd_rows_are_reliable_negatives_and_the_lookalikes_score_above_them() -> (
    None
):
    """Spies score about the share of P-like rows labelled 1 (~0.6); the 30 odd rows score ~0.

    The rows that look like P are not asserted to be outside the reliable negatives: their score and
    a spy's are both noisy fold averages of the same vector, so one may fall just under the
    threshold. What cannot happen is an odd row above the threshold, or a lookalike below an odd row.
    """
    run = run_spy(planted_features(), NONE_IN_GRID, CONFIG)
    odd = slice(N_LOOKALIKE, None)
    lookalike = slice(0, N_LOOKALIKE)
    assert run.reliable_negative[odd].all()
    assert run.spy_score[lookalike].min() > run.spy_score[odd].max()
    assert run.score[lookalike].min() > run.score[odd].max()


def test_a_reliable_negative_is_a_u_row_strictly_below_the_threshold() -> None:
    run = run_spy(planted_features(), NONE_IN_GRID, CONFIG)
    assert np.array_equal(run.reliable_negative, run.spy_score < run.threshold)


def test_the_run_has_one_entry_per_positive_and_per_u_row_in_the_designed_types() -> (
    None
):
    run = run_spy(planted_features(), NONE_IN_GRID, CONFIG)
    assert run.spy.dtype == bool
    assert run.spy.sum() == 5
    assert run.positive_spy_score.dtype == np.float32
    assert run.positive_spy_score.shape == (N_P,)
    n_u = N_LOOKALIKE + N_ODD
    for column in (run.spy_score, run.score):
        assert column.dtype == np.float32
        assert column.shape == (n_u,)
    assert run.reliable_negative.dtype == bool
    assert run.reliable_negative.shape == (n_u,)
    assert run.threshold == spy_threshold(
        run.positive_spy_score[run.spy], CONFIG.spy_recall
    )


def test_the_same_config_gives_the_same_run() -> None:
    first = run_spy(planted_features(), NONE_IN_GRID, CONFIG)
    second = run_spy(planted_features(), NONE_IN_GRID, CONFIG)
    assert np.array_equal(first.score, second.score)
    assert np.array_equal(first.spy, second.spy)


def test_the_final_fit_has_all_of_p_as_positive_and_only_the_reliable_negatives_as_negative(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The spies were hidden among the U rows for the threshold only; the last fit trains on every
    positive, spies included. Recorded from the last call of ``fit``."""
    fits: list[tuple[np.ndarray, np.ndarray]] = []
    real_fit = spy_module.fit

    def recording_fit(features: np.ndarray, target: np.ndarray, *args: Any) -> Any:
        fits.append((features, target))
        return real_fit(features, target, *args)

    monkeypatch.setattr(spy_module, "fit", recording_fit)
    run = run_spy(planted_features(), NONE_IN_GRID, CONFIG)
    _, target = fits[-1]
    assert target.sum() == N_P
    assert len(target) == N_P + run.reliable_negative.sum()


def test_with_all_the_same_seed_gives_the_same_spies_whatever_the_flags_are() -> None:
    odd_flags = np.arange(N_P) % 3 == 0
    plain = run_spy(planted_features(), NONE_IN_GRID, CONFIG)
    flagged = run_spy(planted_features(), odd_flags, CONFIG)
    everywhere = run_spy(planted_features(), np.ones(N_P, dtype=bool), CONFIG)
    assert np.array_equal(plain.spy, flagged.spy)
    assert np.array_equal(plain.spy, everywhere.spy)


def test_with_in_grid_every_spy_is_an_in_grid_positive_and_there_are_a_fraction_of_them() -> (
    None
):
    """8 of the 20 positives are in the grid: floor(0.5 x 8) = 4 spies, all among those 8."""
    in_grid = np.arange(N_P) % 5 < 2
    run = run_spy(planted_features(), in_grid, IN_GRID_CONFIG)
    assert in_grid.sum() == 8
    assert run.spy.sum() == 4
    assert not (run.spy & ~in_grid).any()


def test_with_in_grid_and_no_in_grid_positive_the_run_is_refused() -> None:
    with pytest.raises(ValueError, match="no spy"):
        run_spy(planted_features(), NONE_IN_GRID, IN_GRID_CONFIG)


def test_with_in_grid_and_too_few_in_grid_positives_for_one_spy_the_run_is_refused() -> (
    None
):
    """One in-grid positive at fraction 0.5 is 0.5 of a spy, rounded down to none."""
    one_in_grid = np.arange(N_P) == 6
    with pytest.raises(ValueError, match="no spy"):
        run_spy(planted_features(), one_in_grid, IN_GRID_CONFIG)


def test_a_run_without_u_rows_is_refused() -> None:
    with pytest.raises(ValueError, match="unlabeled|U row"):
        run_spy(planted_features()[:N_P], NONE_IN_GRID, CONFIG)


def test_a_run_with_no_reliable_negative_is_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Every row scores 0.5, so the threshold is 0.5 and nothing is strictly below it; the final
    fit would see one class."""
    monkeypatch.setattr(
        spy_module,
        "out_of_fold_scores",
        lambda features, *args: np.full(len(features), 0.5, dtype=np.float32),
    )
    with pytest.raises(ValueError, match="reliable negative"):
        run_spy(planted_features(), NONE_IN_GRID, CONFIG)


# --- spy_report ---------------------------------------------------------------------------------

REPORT_KEYS = {
    "n_positives", "spy_source", "n_spies", "spy_recall_configured", "spy_recall_realised", "threshold",
    "n_reliable_negatives", "reliable_negative_share", "spy_score_deciles",
    "unlabeled_spy_score_deciles", "n_spies_in_grid", "in_grid_spy_recall", "score_deciles",
    "n_distinct_scores", "largest_tie", "spearman_heavy_atoms",
}  # fmt: skip


def hand_run() -> SpyRun:
    """10 positives, the first 4 spies scoring 0.9, 0.8, 0.7, 0.2; threshold 0.7; 6 U rows."""
    spy_score = np.array([0.1, 0.2, 0.3, 0.8, 0.05, 0.6], dtype=np.float32)
    return SpyRun(
        spy=np.array([True] * 4 + [False] * 6),
        positive_spy_score=np.array([0.9, 0.8, 0.7, 0.2] + [0.1] * 6, dtype=np.float32),
        threshold=float(np.float32(0.7)),
        spy_score=spy_score,
        reliable_negative=spy_score < np.float32(0.7),
        score=np.array([0.1, 0.1, 0.1, 0.5, 0.9, 0.4], dtype=np.float32),
    )


HEAVY = np.array([10, 12, 14, 16, 18, 20])


def report(in_grid: list[bool]) -> dict[str, Any]:
    return spy_report(hand_run(), np.array(in_grid), HEAVY, CONFIG)


def test_the_report_has_the_designed_keys_and_is_json() -> None:
    result = report([False] * 10)
    assert set(result) == REPORT_KEYS
    json.dumps(result)


def test_the_report_counts_spies_recall_and_reliable_negatives() -> None:
    result = report([False] * 10)
    assert (result["n_positives"], result["n_spies"]) == (10, 4)
    assert result["spy_recall_configured"] == CONFIG.spy_recall
    assert result["spy_recall_realised"] == pytest.approx(3 / 4)
    assert result["n_reliable_negatives"] == 5
    assert result["reliable_negative_share"] == pytest.approx(5 / 6)
    assert (
        len(result["spy_score_deciles"])
        == len(result["unlabeled_spy_score_deciles"])
        == 9
    )
    assert len(result["score_deciles"]) == 9


def test_the_report_names_where_the_spies_came_from() -> None:
    assert report([False] * 10)["spy_source"] == "all"
    in_grid_report = spy_report(
        hand_run(), np.array([True] * 4 + [False] * 6), HEAVY, IN_GRID_CONFIG
    )
    assert in_grid_report["spy_source"] == "in_grid"


def test_with_in_grid_every_spy_is_in_grid_so_the_two_spy_counts_agree() -> None:
    """The run's 4 spies are the first 4 positives, and exactly those are flagged in-grid."""
    flags = np.array([True] * 4 + [False] * 6)
    result = spy_report(hand_run(), flags, HEAVY, IN_GRID_CONFIG)
    assert result["n_spies_in_grid"] == result["n_spies"] == 4


def test_the_report_counts_ties_in_the_final_score() -> None:
    """Scores 0.1 x3, 0.5, 0.9, 0.4: four distinct values, the largest tie is three rows."""
    result = report([False] * 10)
    assert (result["n_distinct_scores"], result["largest_tie"]) == (4, 3)


def test_in_grid_spy_recall_counts_only_in_grid_spies() -> None:
    """Positives 0 (spy, 0.9) and 3 (spy, 0.2) are in the grid; position 4 is in the grid but is
    not a spy and must not count. Of the two spies one is at or above 0.7."""
    result = report([True, False, False, True, True] + [False] * 5)
    assert result["n_spies_in_grid"] == 2
    assert result["in_grid_spy_recall"] == pytest.approx(0.5)


def test_in_grid_spy_recall_counts_a_spy_exactly_at_the_threshold() -> None:
    result = report([False, False, True] + [False] * 7)
    assert result["n_spies_in_grid"] == 1
    assert result["in_grid_spy_recall"] == 1.0


def test_in_grid_spy_recall_is_none_without_an_in_grid_spy() -> None:
    result = report([False] * 4 + [True] * 6)
    assert result["n_spies_in_grid"] == 0
    assert result["in_grid_spy_recall"] is None


def jittered_features() -> np.ndarray:
    """The planted rows, the odd U rows given a tiny row-specific offset so that no two of them are
    equal and a fit's input can be matched to the rows it was built from."""
    base = planted_features()
    base[-N_ODD:] += 1e-3 * np.arange(N_ODD)[:, None]
    return base


def test_the_final_fit_is_on_every_p_row_and_exactly_the_reliable_negative_rows(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Which rows, not only how many: the last fit's features are P (in order), then the U rows the
    run flagged as reliable negatives (in order), with target 1 for P and 0 for the rest."""
    fits: list[tuple[np.ndarray, np.ndarray]] = []
    real_fit = spy_module.fit

    def recording_fit(features: np.ndarray, target: np.ndarray, *args: Any) -> Any:
        fits.append((features, target))
        return real_fit(features, target, *args)

    monkeypatch.setattr(spy_module, "fit", recording_fit)
    features = jittered_features()
    run = run_spy(features, NONE_IN_GRID, CONFIG)
    fitted, target = fits[-1]
    expected = np.vstack([features[:N_P], features[N_P:][run.reliable_negative]])
    assert np.array_equal(fitted, expected)
    assert target.tolist() == [1] * N_P + [0] * int(run.reliable_negative.sum())

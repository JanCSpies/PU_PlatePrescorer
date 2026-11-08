"""Tests for the pre-registered primary test of ADR 008 item 6: acids ranked within one amine.

Like ``tests/test_count_pu_aucs.py``, this is an exception to "count scripts carry no tests": the
statistic decides the paper's primary claim, and its two traps are silent. A mean of per-amine AUCs
instead of a pooled one, and a bootstrap that squares an amine's draw count, both give plausible
numbers.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).parents[1] / "scripts" / "counts" / "count_within_amine_aucs.py"


def _module():
    """Import the script by path; it is not on the package path."""
    spec = importlib.util.spec_from_file_location("count_within_amine_aucs", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["count_within_amine_aucs"] = module
    spec.loader.exec_module(module)
    return module


COUNTS = _module()


def _auc(positive, scores, amine_index) -> float:
    comparisons = COUNTS.within_amine_comparisons(
        np.array(positive), np.array(scores, dtype=float), np.array(amine_index)
    )
    return COUNTS.pooled_auc(comparisons.value, np.ones(len(comparisons.value)))


def test_amine_only_score_gives_half() -> None:
    """A score that reads only the amine ties every within-amine pair: exactly 0.5 (B4, B5, B6)."""
    assert _auc([True, False, True, False], [0.9, 0.9, 0.1, 0.1], [0, 0, 1, 1]) == 0.5


def test_within_amine_pools_pairs_not_means() -> None:
    """One amine with 1 right comparison, one with 4 wrong: pooled 1/5, not the mean 0.5."""
    positive = [True, False, True, True, False, False]
    scores = [0.9, 0.1, 0.1, 0.2, 0.8, 0.9]
    assert _auc(positive, scores, [0, 0, 1, 1, 1, 1]) == pytest.approx(0.2)


def test_pairs_of_different_amines_are_never_compared() -> None:
    """A positive outranked by another amine's negative still wins inside its own amine."""
    positive = [True, False, True, False]
    scores = [0.3, 0.2, 0.9, 0.8]
    assert _auc(positive, scores, [0, 0, 1, 1]) == 1.0


def test_a_tied_comparison_counts_half() -> None:
    assert _auc([True, False, False], [0.5, 0.5, 0.1], [0, 0, 0]) == pytest.approx(0.75)


def test_an_amine_with_one_class_adds_no_comparison() -> None:
    comparisons = COUNTS.within_amine_comparisons(
        np.array([True, True, False]), np.array([0.1, 0.2, 0.3]), np.array([0, 0, 1])
    )
    assert len(comparisons.value) == 0


def test_an_amine_drawn_twice_counts_its_comparisons_twice_not_four_times() -> None:
    """Two copies of an amine are two amines; comparisons never cross copies, so weight c_b."""
    comparisons = COUNTS.within_amine_comparisons(
        np.array([True, False]), np.array([0.9, 0.1]), np.array([0, 0])
    )
    weight = COUNTS.comparison_weight(
        comparisons, np.array([0, 1]), np.array([1, 1]), np.array([2])
    )
    assert weight.tolist() == [2.0]


def test_each_acid_draw_multiplies_its_comparisons() -> None:
    comparisons = COUNTS.within_amine_comparisons(
        np.array([True, False]), np.array([0.9, 0.1]), np.array([0, 0])
    )
    weight = COUNTS.comparison_weight(
        comparisons, np.array([0, 1]), np.array([3, 2]), np.array([1])
    )
    assert weight.tolist() == [6.0]


def test_interval_of_an_amine_only_score_is_exactly_half() -> None:
    generator = np.random.default_rng(1)
    amine_index = np.repeat(np.arange(10), 6)
    acid_index = np.tile(np.arange(6), 10)
    positive = generator.random(60) < 0.4
    comparisons = COUNTS.within_amine_comparisons(
        positive, amine_index.astype(float), amine_index
    )
    low, high = COUNTS.pigeonhole_interval(comparisons, acid_index, amine_index)
    assert (low, high) == (0.5, 0.5)


def test_interval_holds_the_point_estimate_of_a_noisy_score() -> None:
    generator = np.random.default_rng(2)
    amine_index = np.repeat(np.arange(20), 8)
    acid_index = np.tile(np.arange(8), 20)
    positive = generator.random(160) < 0.4
    scores = positive + generator.normal(0, 1, 160)
    comparisons = COUNTS.within_amine_comparisons(positive, scores, amine_index)
    point = COUNTS.pooled_auc(comparisons.value, np.ones(len(comparisons.value)))
    low, high = COUNTS.pigeonhole_interval(comparisons, acid_index, amine_index)
    assert low < point < high


def test_dense_amines_need_three_of_each_class() -> None:
    positive = np.array([True] * 3 + [False] * 3 + [True] * 3 + [False] * 2)
    amine_index = np.array([0] * 6 + [1] * 5)
    assert (
        COUNTS.dense_amines(positive, amine_index).tolist() == [True] * 6 + [False] * 5
    )


def test_refuses_any_file_but_validation(tmp_path: Path) -> None:
    with pytest.raises(SystemExit, match="only validation.parquet"):
        COUNTS.main([str(tmp_path), str(tmp_path / "test.parquet")])

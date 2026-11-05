"""Tests for the statistic behind the published validation interval (ADR 031 item 5).

``scripts/counts/*`` carry no tests by convention, because they read a table and print. This one is
the exception on purpose: ``pigeonhole_interval`` is the function a published interval rests on, it
was wrong once -- the 2026-11-02 run discarded the draw multiplicity and so measured a 40 %
subsample instead -- and nothing could have caught it, because the script parsed ``argv`` at import
and could not be imported at all.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import roc_auc_score

SCRIPT = Path(__file__).parents[1] / "scripts" / "counts" / "count_pu_aucs.py"


def _module():
    """Import the script by path; it is not on the package path."""
    spec = importlib.util.spec_from_file_location("count_pu_aucs", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["count_pu_aucs"] = module
    spec.loader.exec_module(module)
    return module


COUNTS = _module()


def test_weighted_auc_with_unit_weights_equals_sklearn() -> None:
    """The weighted form must reduce to the ordinary AUC when every pair counts once."""
    generator = np.random.default_rng(0)
    positive = generator.random(200) < 0.3
    scores = generator.random(200)
    assert COUNTS.weighted_auc(positive, scores, np.ones(200)) == pytest.approx(
        roc_auc_score(positive, scores)
    )


def test_weighted_auc_counts_a_tie_as_half() -> None:
    """One positive and one negative on the same score is exactly 0.5, not 0 or 1."""
    positive = np.array([True, False])
    assert COUNTS.weighted_auc(positive, np.array([0.4, 0.4]), np.ones(2)) == 0.5


def test_weighted_auc_doubling_a_weight_equals_duplicating_the_row() -> None:
    """Weight is multiplicity: a pair weighted two must equal the same pair written twice."""
    positive = np.array([True, False, True])
    scores = np.array([0.9, 0.5, 0.2])
    weighted = COUNTS.weighted_auc(positive, scores, np.array([2.0, 1.0, 1.0]))
    duplicated = COUNTS.weighted_auc(
        np.array([True, True, False, True]),
        np.array([0.9, 0.9, 0.5, 0.2]),
        np.ones(4),
    )
    assert weighted == pytest.approx(duplicated)


def test_pigeonhole_keeps_multiplicity_and_the_subsample_form_does_not() -> None:
    """The defect of 2026-11-02, pinned as a test.

    Eight acids crossed with eight amines, and a partly informative score, so neither interval
    saturates (on a 3x3 grid both run to the full [0, 1] and the two cannot be told apart).

    The pigeonhole bootstrap weights a pair by the product of its substrates' draw counts, so a
    resample can hold a pair twice; the subsample form collapses the draw into a set and can hold
    it only once. Discarding that multiplicity removes the substrate-level amplification the
    statistic exists to capture, so the subsample interval comes out **narrower**. The test pins
    both the difference and its direction, so nobody quietly restores the collapsed form.
    """
    generator = np.random.default_rng(7)
    side = 8
    acid_index = np.repeat(np.arange(side), side)
    amine_index = np.tile(np.arange(side), side)
    positive = generator.random(side * side) < 0.35
    scores = generator.random(side * side) * 0.6 + positive * 0.3

    low, high = COUNTS.pigeonhole_interval(positive, scores, acid_index, amine_index)
    was_low, was_high = COUNTS.subsample_interval(
        positive,
        scores,
        np.array([f"a{i}" for i in acid_index]),
        np.array([f"b{i}" for i in amine_index]),
    )
    for value in (low, high, was_low, was_high):
        assert 0.0 <= value <= 1.0
    assert low < high and was_low < was_high
    assert (low, high) != (was_low, was_high)
    assert (high - low) > (was_high - was_low)


def test_pair_weight_is_the_product_of_both_draw_counts() -> None:
    """Worked by hand: a sum or a one-sided collapse would still widen the interval, so pin this."""
    acid_count = np.array([3, 0])
    amine_count = np.array([2, 1])
    acid_index = np.array([0, 0, 1, 1])
    amine_index = np.array([0, 1, 0, 1])
    weight = COUNTS.pair_weight(acid_count, amine_count, acid_index, amine_index)
    assert weight.tolist() == [6.0, 3.0, 0.0, 0.0]


def _write_validation_and_scores(root: Path) -> Path:
    """Two flat acids (four stereo keys) crossed with two flat amines; the first acid always works.

    Each score table is written in reversed row order, so a resampling index that followed the
    score table instead of the labels would pair an acid with another acid's outcome.
    """
    rows = [
        {
            "key_a_stereo": f"A{flat}-{stereo}",
            "key_a_flat": f"A{flat}",
            "key_b_stereo": f"N{amine}",
            "key_b_flat": f"N{amine}",
            "label": flat == 0,
        }
        for flat in range(2)
        for stereo in range(2)
        for amine in range(2)
    ]
    labels = pd.DataFrame(rows)
    valid = root / "validation.parquet"
    labels.to_parquet(valid)
    scores_dir = root / "derived/private/scores/amide_coupling/HATU_DIPEA_DMF"
    scores_dir.mkdir(parents=True)
    scored = labels[["key_a_stereo", "key_b_stereo"]].iloc[::-1].copy()
    scored["score_set"] = "validation"
    scored["score"] = np.linspace(0.1, 0.9, len(scored))
    for name in sorted(COUNTS.CONFIGURATIONS):
        scored.to_parquet(scores_dir / f"{name}.parquet")
    return valid


def test_main_resamples_flat_keys_aligned_with_the_labels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """ADR 031 item 5 names flat keys, and each index must line up with the outcome it resamples."""
    valid = _write_validation_and_scores(tmp_path)
    seen = []

    def capture(positive, scores, acid_index, amine_index):
        seen.append((positive, acid_index, amine_index))
        return 0.0, 1.0

    monkeypatch.setattr(COUNTS, "pigeonhole_interval", capture)
    monkeypatch.setattr(COUNTS, "RESAMPLES", 5)
    COUNTS.main([str(tmp_path), str(valid)])

    assert len(seen) == len(COUNTS.CONFIGURATIONS)
    for positive, acid_index, amine_index in seen:
        assert acid_index.max() + 1 == 2 and amine_index.max() + 1 == 2
        assert positive.tolist() == (acid_index == 0).tolist()


def test_main_refuses_a_missing_configuration(tmp_path: Path) -> None:
    """ADR 031 item 2 reports all six, so a missing score table must stop the read."""
    valid = _write_validation_and_scores(tmp_path)
    scores_dir = tmp_path / "derived/private/scores/amide_coupling/HATU_DIPEA_DMF"
    (scores_dir / "pu_score_spy_morgan.parquet").unlink()
    with pytest.raises(SystemExit, match="pu_score_spy_morgan"):
        COUNTS.main([str(tmp_path), str(valid)])


def test_main_refuses_an_extra_configuration(tmp_path: Path) -> None:
    """A seventh table would enter the report as if it had been pre-registered."""
    valid = _write_validation_and_scores(tmp_path)
    scores_dir = tmp_path / "derived/private/scores/amide_coupling/HATU_DIPEA_DMF"
    (scores_dir / "pu_score_spy_extra.parquet").write_bytes(b"")
    with pytest.raises(SystemExit, match="pu_score_spy_extra"):
        COUNTS.main([str(tmp_path), str(valid)])


def test_main_refuses_any_file_that_is_not_the_validation_split() -> None:
    """The test side is never opened, and the guard is a name check rather than a substring."""
    with pytest.raises(SystemExit, match="only validation.parquet is ever read"):
        COUNTS.main(["/tmp/root", "/tmp/benchmarks/test.parquet"])


def test_main_refuses_the_wrong_number_of_arguments() -> None:
    with pytest.raises(SystemExit, match="usage:"):
        COUNTS.main(["only-one"])

"""Tests for platepu.score.readout and score.verdict: the pre-registered plate read.

Plates are invented: arms of 2 x 2 or 2 x 3 wells with keys ``a1``, ``n1``; outcomes are made up and
every rate is worked out next to its case.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from platepu.score.plate_stats import difference_interval
from platepu.score.readout import (
    ReadoutConfig,
    arm_rates,
    load_readout_config,
    well_hits,
)
from platepu.score.verdict import arm_estimate, contrast, verdict

SHIPPED = Path(__file__).parents[1] / "configs" / "plate_read.yml"
CONFIG = ReadoutConfig(hit_min_yield_pct=20.0)


def wells_of(arm: str, rows: list[str], columns: list[str]) -> pd.DataFrame:
    """The wells of one arm as the plate step writes them; no known well."""
    return pd.DataFrame(
        [
            {"arm": arm, "key_a_stereo": a, "key_b_stereo": b, "known_reason": None}
            for a in rows
            for b in columns
        ]
    )


def outcome(a: str, b: str, yield_pct: float | None, **extra: object) -> dict:
    row = {
        "key_a_stereo": a,
        "key_b_stereo": b,
        "status": "measured",
        "product_confirmed": True,
        "yield_pct": yield_pct,
    }
    return row | extra


# The random arm of a plate whose model arm a test is about: one well, a miss.
OTHER_WELLS = wells_of("random", ["r1"], ["y1"])
OTHER_OUTCOMES = pd.DataFrame([outcome("r1", "y1", 0.0)])


def hits_of(wells: pd.DataFrame, outcomes: pd.DataFrame) -> pd.DataFrame:
    """``well_hits`` on ``wells`` completed to two arms; the rows of the arms in ``wells``."""
    hits = well_hits(
        pd.concat([wells, OTHER_WELLS], ignore_index=True),
        pd.DataFrame(
            [*outcomes.to_dict("records"), *OTHER_OUTCOMES.to_dict("records")]
        ),
        CONFIG,
    )
    keep = hits["key_a_stereo"].isin(set(wells["key_a_stereo"]))
    return hits[keep & hits["arm"].isin(set(wells["arm"]))].reset_index(drop=True)


# --- load_readout_config -------------------------------------------------------------------------


def test_the_shipped_hit_is_twenty_percent_yield() -> None:
    config = load_readout_config(SHIPPED)
    assert config.hit_min_yield_pct == 20.0


def test_a_readout_config_with_an_extra_key_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "plate_read.yml"
    path.write_text("hit_min_yield_pct: 20\nalpha: 0.05\n")
    with pytest.raises(ValueError, match="exactly the keys"):
        load_readout_config(path)


# --- well_hits ---------------------------------------------------------------------------------


def test_a_hit_needs_a_confirmed_product_at_or_above_the_cut_off() -> None:
    """20 % confirmed is a hit; 19.9 % is not; 80 % with the product not confirmed is not."""
    wells = wells_of("model", ["a1"], ["n1", "n2", "n3"])
    outcomes = pd.DataFrame(
        [
            outcome("a1", "n1", 20.0),
            outcome("a1", "n2", 19.9),
            outcome("a1", "n3", 80.0, product_confirmed=False),
        ]
    )
    assert hits_of(wells, outcomes)["hit"].tolist() == [1.0, 0.0, 0.0]


def test_a_failed_assay_is_missing_not_a_miss() -> None:
    wells = wells_of("model", ["a1"], ["n1"])
    outcomes = pd.DataFrame(
        [outcome("a1", "n1", None, status="failed_assay", product_confirmed=None)]
    )
    assert np.isnan(hits_of(wells, outcomes)["hit"].iloc[0])


def test_a_well_shared_by_two_arms_counts_in_both_with_one_outcome() -> None:
    wells = pd.concat(
        [wells_of("model", ["a1"], ["n1"]), wells_of("random", ["a1"], ["n1"])]
    )
    hits = hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0)]))
    assert hits.groupby("arm")["hit"].sum().to_dict() == {"model": 1.0, "random": 1.0}


def test_a_plate_well_with_no_outcome_is_refused() -> None:
    wells = wells_of("model", ["a1"], ["n1", "n2"])
    with pytest.raises(ValueError, match="no outcome"):
        hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0)]))


def test_an_outcome_for_a_pair_not_on_the_plate_is_refused() -> None:
    wells = wells_of("model", ["a1"], ["n1"])
    outcomes = pd.DataFrame([outcome("a1", "n1", 50.0), outcome("a9", "n9", 50.0)])
    with pytest.raises(ValueError, match="not on the plate"):
        hits_of(wells, outcomes)


def test_an_unknown_status_is_refused() -> None:
    wells = wells_of("model", ["a1"], ["n1"])
    outcomes = pd.DataFrame([outcome("a1", "n1", 50.0, status="maybe")])
    with pytest.raises(ValueError, match="status"):
        hits_of(wells, outcomes)


def test_a_measured_well_without_a_yield_is_refused() -> None:
    wells = wells_of("model", ["a1"], ["n1"])
    with pytest.raises(ValueError, match="measured"):
        hits_of(wells, pd.DataFrame([outcome("a1", "n1", None)]))


@pytest.mark.parametrize(
    ("field", "value"),
    [("product_confirmed", "false"), ("product_confirmed", 1), ("yield_pct", 101.0),
     ("yield_pct", np.inf), ("yield_pct", -1.0), ("yield_pct", "50")],
)  # fmt: skip
def test_a_measured_well_with_a_check_that_is_not_true_or_false_or_a_yield_outside_0_to_100_is_refused(
    field: str, value: object
) -> None:
    """A string "false" is truthy and 101 % is a typing error: either would become a hit."""
    wells = wells_of("model", ["a1"], ["n1"])
    with pytest.raises(ValueError, match="measured well"):
        hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0) | {field: value}]))


def test_a_failed_assay_may_carry_a_null_product_check_of_any_kind() -> None:
    wells = wells_of("model", ["a1"], ["n1", "n2"])
    outcomes = pd.DataFrame(
        [outcome("a1", "n1", 50.0), outcome("a1", "n2", None, status="failed_assay")]
    ).astype({"product_confirmed": "boolean"})
    outcomes.loc[1, "product_confirmed"] = pd.NA
    hits = hits_of(wells, outcomes)
    assert hits["hit"].iloc[0] == 1.0 and np.isnan(hits["hit"].iloc[1])


def test_a_plate_without_both_arms_is_refused() -> None:
    with pytest.raises(ValueError, match="arms"):
        well_hits(wells_of("model", ["a1"], ["n1"]), pd.DataFrame([outcome("a1", "n1", 50.0)]), CONFIG)  # fmt: skip


def test_an_arm_whose_every_well_is_known_is_refused() -> None:
    wells = wells_of("model", ["a1"], ["n1"]).assign(known_reason="pair_in_p")
    with pytest.raises(ValueError, match="no unlabeled well"):
        hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0)]))


@pytest.mark.parametrize(
    "value", [np.int64(50), np.int32(50), np.float32(50.0), np.float64(50.0)]
)
def test_numpy_integer_yield_is_accepted(value: object) -> None:
    """A yield held as a numpy number in an object column is a number, not a typing error."""
    wells = pd.concat(
        [wells_of("model", ["a1"], ["n1"]), OTHER_WELLS], ignore_index=True
    )
    outcomes = pd.DataFrame(
        [outcome("a1", "n1", 0.0), *OTHER_OUTCOMES.to_dict("records")]
    )
    outcomes["yield_pct"] = pd.Series([value, 0.0, 0.0], dtype=object)
    hits = well_hits(wells, outcomes, CONFIG)
    assert hits.loc[hits["arm"] == "model", "hit"].tolist() == [1.0]


# --- wells whose product is over the assay's mass cap are not run ---------------------------------


def with_over_cap(wells: pd.DataFrame, position: int) -> pd.DataFrame:
    """``wells`` with the well at ``position`` known as ``product_over_cap``."""
    wells = wells.copy()
    wells.loc[position, "known_reason"] = "product_over_cap"
    return wells


def test_a_well_over_the_mass_cap_needs_no_outcome_and_is_not_counted() -> None:
    wells = with_over_cap(wells_of("model", ["a1"], ["n1", "n2"]), 1)
    hits = hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0)]))
    by_well = hits.set_index("key_b_stereo")
    assert by_well.loc["n1", "hit"] == 1.0
    assert bool(by_well.loc["n1", "counted"]) is True
    assert np.isnan(by_well.loc["n2", "hit"])
    assert bool(by_well.loc["n2", "counted"]) is False


def test_a_well_over_the_mass_cap_is_a_known_well_not_a_missing_one() -> None:
    """Two wells: one hit, one not run. Rate 1 / 1; nothing is missing, one well is known."""
    wells = with_over_cap(wells_of("model", ["a1"], ["n1", "n2"]), 1)
    rates = arm_rates(hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0)])))[
        "model"
    ]
    assert rates["wells"] == 2
    assert rates["known_wells"] == 1
    assert rates["missing_wells"] == 0
    assert rates["measured_wells"] == 1
    assert rates["hit_rate"] == pytest.approx(1.0)
    assert rates["hit_rate_missing_as_miss"] == pytest.approx(1.0)


def test_an_outcome_for_a_well_over_the_mass_cap_is_refused_with_its_own_message() -> (
    None
):
    wells = with_over_cap(wells_of("model", ["a1"], ["n1", "n2"]), 1)
    outcomes = pd.DataFrame([outcome("a1", "n1", 50.0), outcome("a1", "n2", 50.0)])
    with pytest.raises(ValueError, match="not run"):
        hits_of(wells, outcomes)


def test_an_outcome_for_a_pair_nowhere_on_the_plate_still_says_so() -> None:
    wells = with_over_cap(wells_of("model", ["a1"], ["n1", "n2"]), 1)
    outcomes = pd.DataFrame([outcome("a1", "n1", 50.0), outcome("a9", "n9", 50.0)])
    with pytest.raises(ValueError, match="not on the plate"):
        hits_of(wells, outcomes)


def test_a_known_pair_in_p_is_still_a_run_well_and_needs_its_outcome() -> None:
    """Only ``product_over_cap`` is not run: a known pair shares a stock row and column and is run."""
    wells = wells_of("model", ["a1"], ["n1", "n2"])
    wells.loc[1, "known_reason"] = "pair_in_p"
    with pytest.raises(ValueError, match="no outcome"):
        hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0)]))


def test_a_well_over_the_mass_cap_picked_by_two_arms_needs_no_outcome_in_either() -> (
    None
):
    wells = pd.concat(
        [
            wells_of("model", ["a1"], ["n1", "n2"]),
            wells_of("random", ["a1"], ["n1", "n2"]),
        ],
        ignore_index=True,
    )
    wells.loc[wells["key_b_stereo"] == "n2", "known_reason"] = "product_over_cap"
    hits = hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0)]))
    assert len(hits) == 4
    assert hits["counted"].sum() == 2


def test_an_arm_whose_every_well_is_over_the_mass_cap_is_refused() -> None:
    wells = with_over_cap(wells_of("model", ["a1"], ["n1"]), 0)
    with pytest.raises(ValueError, match="no unlabeled well"):
        hits_of(wells, pd.DataFrame(columns=outcome("a1", "n1", 1.0).keys()))


# --- arm_rates ---------------------------------------------------------------------------------


def test_known_and_missing_wells_leave_the_rate_and_the_bounds_hold_them() -> None:
    """Four wells: one known (out), one failed (missing), two measured (one hit). Rate 1 / 2;
    missing as misses 1 / 3, as hits 2 / 3."""
    wells = wells_of("model", ["a1", "a2"], ["n1", "n2"])
    wells.loc[0, "known_reason"] = "pair_in_p"
    outcomes = pd.DataFrame(
        [
            outcome("a1", "n1", 90.0),
            outcome("a1", "n2", None, status="failed_assay", product_confirmed=None),
            outcome("a2", "n1", 50.0),
            outcome("a2", "n2", 5.0),
        ]
    )
    rates = arm_rates(hits_of(wells, outcomes))["model"]
    assert rates["known_wells"] == 1
    assert rates["missing_wells"] == 1
    assert rates["measured_wells"] == 2
    assert rates["hits"] == 1
    assert rates["hit_rate"] == pytest.approx(0.5)
    assert rates["hit_rate_missing_as_miss"] == pytest.approx(1 / 3)
    assert rates["hit_rate_missing_as_hit"] == pytest.approx(2 / 3)


# --- verdict ------------------------------------------------------------------------------------


def arms_with_rates(model: float, random: float) -> pd.DataFrame:
    """Two 8 x 12 arms whose wells hit in a pattern spread evenly over rows and columns."""
    frames = []
    for arm, rate in (("model", model), ("random", random)):
        wells = wells_of(
            arm, [f"{arm}a{i}" for i in range(8)], [f"{arm}b{j}" for j in range(12)]
        )
        order = (np.arange(96) * 37) % 96  # a fixed scatter of the hits over the matrix
        wells["hit"] = (order < round(rate * 96)).astype(float)
        frames.append(wells.assign(counted=True))
    return pd.concat(frames, ignore_index=True)


def test_model_far_above_random_is_a_success() -> None:
    result = verdict(arms_with_rates(0.9, 0.1))
    assert result["outcome"] == "success"
    assert result["model_minus_random"]["point"] == pytest.approx(0.8, abs=0.01)


def test_model_level_with_random_is_a_failure() -> None:
    result = verdict(arms_with_rates(0.4, 0.4))
    assert result["outcome"] == "failure"
    assert result["model_minus_random"]["passed"] is False


def test_failed_assays_cannot_carry_the_model_past_random() -> None:
    """Model 0.9 on its measured wells, but 30 of its 96 wells failed: as misses it sits near
    random, so step 1 does not pass although the interval over measured wells alone would."""
    hits = arms_with_rates(0.9, 0.3)
    model = hits.index[hits["arm"] == "model"]
    hits.loc[model[:30], "hit"] = np.nan
    result = verdict(hits)
    step = result["model_minus_random"]
    assert step["ci95"][0] > 0
    assert step["ci95_worst_case"][0] < 0
    assert result["outcome"] == "failure"


def test_an_arm_measured_in_one_row_only_leaves_the_read_inconclusive() -> None:
    hits = arms_with_rates(0.9, 0.1)
    model = hits["arm"] == "model"
    hits.loc[model & (hits["key_a_stereo"] != "modela0"), "hit"] = np.nan
    result = verdict(hits)
    assert result["outcome"] == "inconclusive"
    assert result["model_minus_random"]["ci95"] is None


# --- the missing wells are filled four ways (decided 2026-12-09) ----------------------------------
# A 3 x 8 model arm and a 3 x 8 random arm; "." is a missing well (a failed assay). Found by search
# on invented plates under the rules of 2026-12-09 (floored parts, four fills):
#   model     random
#   01100100  0.000000
#   111.1011  00000000
#   11100100  10000000
# Measured wells only: the model beats random, lower bound 0.032. With the model's missing wells as
# misses and random's as hits (the old worst case) the lower bound is 0.061; with the model's as
# hits and random's as misses it is -0.013, and with both as hits -0.039. So the plate passes the
# old check and fails the four-fill one, and the harshest fill is "both hit".
MODEL_ARM = ["01100100", "111.1011", "11100100"]
RANDOM_ARM = ["0.000000", "00000000", "10000000"]


def plate_of(arm: str, picture: list[str]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "arm": arm,
                "key_a_stereo": f"{arm}a{i}",
                "key_b_stereo": f"{arm}b{j}",
                "hit": np.nan if mark == "." else float(mark),
                "counted": True,
            }
            for i, line in enumerate(picture)
            for j, mark in enumerate(line)
        ]
    )


FLIP_HITS = pd.concat(
    [plate_of("model", MODEL_ARM), plate_of("random", RANDOM_ARM)], ignore_index=True
)


def fill_interval(
    hits: pd.DataFrame, model_fill: float, random_fill: float
) -> tuple[float, float]:
    """The deciding interval of model - random with each arm's missing wells set to a value."""
    filled = hits.copy()
    for arm, value in (("model", model_fill), ("random", random_fill)):
        rows = filled["arm"] == arm
        filled.loc[rows, "hit"] = filled.loc[rows, "hit"].fillna(value)
    first, second = (
        arm_estimate(filled[filled["arm"] == a]) for a in ("model", "random")
    )
    assert first is not None and second is not None
    return difference_interval(first, second)


def test_a_plate_that_passes_one_fill_and_fails_another_does_not_pass() -> None:
    measured = contrast(FLIP_HITS, ("model", "random"))
    assert measured["ci95"][0] > 0  # the measured wells pass
    assert fill_interval(FLIP_HITS, 0.0, 1.0)[0] > 0  # the old worst case passes
    assert fill_interval(FLIP_HITS, 1.0, 1.0)[0] < 0  # another fill does not
    assert measured["passed"] is False
    assert measured["ci95_worst_case"][0] == pytest.approx(
        fill_interval(FLIP_HITS, 1.0, 1.0)[0]
    )


def test_worst_fill_is_none_when_no_well_is_missing() -> None:
    hits = arms_with_rates(0.9, 0.1)
    step = contrast(hits, ("model", "random"))
    assert step["worst_fill"] is None


def test_worst_fill_is_reported() -> None:
    step = contrast(FLIP_HITS, ("model", "random"))
    assert step["worst_fill"] == {"model": "hit", "random": "hit"}


def test_with_no_missing_well_the_four_fills_equal_the_measured_interval() -> None:
    hits = arms_with_rates(0.9, 0.1)
    step = contrast(hits, ("model", "random"))
    assert step["ci95_worst_case"] == pytest.approx(step["ci95"])
    assert step["passed"] is True


def test_a_well_listed_twice_in_one_arm_is_refused() -> None:
    wells = pd.concat([wells_of("model", ["a1"], ["n1"])] * 2, ignore_index=True)
    with pytest.raises(ValueError, match="twice in one arm"):
        hits_of(wells, pd.DataFrame([outcome("a1", "n1", 50.0)]))


@pytest.mark.parametrize(
    "text",
    ["hit_min_yield_pct: .nan\n", "hit_min_yield_pct: 0\n", "hit_min_yield_pct: 101\n",
     "hit_min_yield_pct: true\n"],
    ids=["nan cut-off", "zero cut-off", "cut-off above 100", "bool cut-off"],
)  # fmt: skip
def test_a_readout_config_with_a_cut_off_outside_0_to_100_is_refused(
    tmp_path: Path, text: str
) -> None:
    path = tmp_path / "plate_read.yml"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match="plate_read.yml"):
        load_readout_config(path)


def test_an_arm_with_no_measured_well_has_no_rate_and_no_point() -> None:
    hits = arms_with_rates(0.9, 0.1)
    hits.loc[hits["arm"] == "random", "hit"] = np.nan
    assert arm_rates(hits)["random"]["hit_rate"] is None
    result = verdict(hits)
    assert result["model_minus_random"]["point"] is None
    assert result["outcome"] == "inconclusive"


def test_a_status_list_with_a_null_and_an_unknown_word_is_refused_by_name() -> None:
    wells = wells_of("model", ["a1"], ["n1", "n2"])
    outcomes = pd.DataFrame(
        [
            outcome("a1", "n1", 50.0, status=None),
            outcome("a1", "n2", 50.0, status="maybe"),
        ]
    )
    with pytest.raises(ValueError, match="unknown status"):
        hits_of(wells, outcomes)

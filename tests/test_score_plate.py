"""Tests for platepu.score.plate: the model, random and popular plates of one ranked space.

Written 2026-12-06 from the module docstrings (docs/design/modeling.md does not describe the plate
yet). Every table is invented and built here; keys are made-up strings (``a1``, ``b2``), bottles of
role A are rows and bottles of role B are columns. Utilities are small numbers chosen so the best
matrix can be found by eye, and the arithmetic is written next to each case.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from platepu.score.plate import (
    A_STEREO,
    B_STEREO,
    WELL_COLUMNS,
    arm_summary,
    load_plate_config,
    pair_utilities,
    pick_model,
    pick_random,
    plate_wells,
    popularity_scores,
    utility_matrix,
)

SHIPPED = Path(__file__).parents[1] / "configs" / "plate.yml"


def write_yaml(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "plate.yml"
    path.write_text(text, encoding="utf-8")
    return path


def pair_rows(
    pairs: list[tuple[str, str]], scores: list[float] | None = None
) -> pd.DataFrame:
    """The columns of a stage S table (and of its rejected table) the plate step reads."""
    rows = pd.DataFrame(
        {
            A_STEREO: [a for a, _ in pairs],
            B_STEREO: [b for _, b in pairs],
            "key_a_flat": [a.lower() for a, _ in pairs],
            "key_b_flat": [b.lower() for _, b in pairs],
            "substrate_a": "CC(=O)O",
            "substrate_b": "CCN",
            "std_version": "std1",
            "licence": "open",
        }
    )
    return rows if scores is None else rows.assign(score=scores)


def matrix_of(values: list[list[float]]) -> pd.DataFrame:
    """A utility matrix with rows r1.. and columns c1.."""
    return pd.DataFrame(
        values,
        index=[f"r{i + 1}" for i in range(len(values))],
        columns=[f"c{j + 1}" for j in range(len(values[0]))],
    )


def grid_2x3() -> tuple[pd.DataFrame, pd.DataFrame]:
    """A 2 x 3 grid: five ranked pairs (scores 10, 20, 20, 30, 40) and the known (a2, b2)."""
    ranked_pairs = [
        ("a1", "b1"),
        ("a1", "b2"),
        ("a1", "b3"),
        ("a2", "b1"),
        ("a2", "b3"),
    ]
    scores = pair_rows(ranked_pairs, [10.0, 20.0, 20.0, 30.0, 40.0])
    known = pair_rows([("a2", "b2")]).assign(reason="pair_in_p")
    return scores, known


# --- load_plate_config --------------------------------------------------------------------------


def test_the_shipped_plate_is_8_rows_by_12_columns() -> None:
    plate = load_plate_config(SHIPPED)
    assert (plate.n_a, plate.n_b) == (8, 12)


def test_a_plate_config_with_a_missing_key_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="exactly the keys"):
        load_plate_config(write_yaml(tmp_path, "n_a: 8\nn_b: 12\n"))


def test_a_plate_config_with_an_extra_key_is_refused(tmp_path: Path) -> None:
    text = "n_a: 8\nn_b: 12\nseed: 1\nwells: 96\n"
    with pytest.raises(ValueError, match="exactly the keys"):
        load_plate_config(write_yaml(tmp_path, text))


def test_a_plate_config_with_a_float_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="whole number"):
        load_plate_config(write_yaml(tmp_path, "n_a: 8.0\nn_b: 12\nseed: 1\n"))


def test_a_plate_config_with_a_bool_is_refused(tmp_path: Path) -> None:
    """``True`` is an int in Python; as a row count it would be 1 by accident."""
    with pytest.raises(ValueError, match="whole number"):
        load_plate_config(write_yaml(tmp_path, "n_a: true\nn_b: 12\nseed: 1\n"))


def test_a_plate_of_27_rows_is_refused_because_rows_are_lettered(
    tmp_path: Path,
) -> None:
    with pytest.raises(ValueError, match="n_a must be 1 to 26"):
        load_plate_config(write_yaml(tmp_path, "n_a: 27\nn_b: 12\nseed: 1\n"))


# --- pair_utilities ---------------------------------------------------------------------------------


def test_utility_is_the_percentile_rank_and_ties_share_their_mean_rank() -> None:
    """Scores 10, 20, 20, 30, 40 rank 1, 2.5, 2.5, 4, 5 of 5: utility 0.2, 0.5, 0.5, 0.8, 1.0."""
    scores, known = grid_2x3()
    pairs = pair_utilities(scores, known)
    ranked = pairs[pairs["known_reason"].isna()]
    assert ranked["utility"].tolist() == pytest.approx([0.2, 0.5, 0.5, 0.8, 1.0])


def test_a_known_pair_has_utility_zero_and_carries_its_reason() -> None:
    scores, known = grid_2x3()
    pairs = pair_utilities(scores, known)
    known_row = pairs[(pairs[A_STEREO] == "a2") & (pairs[B_STEREO] == "b2")].iloc[0]
    assert known_row["utility"] == 0.0
    assert known_row["known_reason"] == "pair_in_p"
    assert len(pairs) == 6


def test_a_pair_in_the_scores_and_in_the_known_pairs_is_refused() -> None:
    scores, known = grid_2x3()
    twice = pair_rows([("a1", "b1")]).assign(reason="pair_reported")
    with pytest.raises(ValueError, match="twice in one"):
        pair_utilities(scores, pd.concat([known, twice], ignore_index=True))


def test_a_pair_repeated_in_the_scores_is_refused() -> None:
    scores, known = grid_2x3()
    with pytest.raises(ValueError, match="twice in one"):
        pair_utilities(pd.concat([scores, scores.iloc[[0]]], ignore_index=True), known)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_a_score_that_is_not_finite_is_refused(bad: float) -> None:
    scores, known = grid_2x3()
    scores.loc[0, "score"] = bad
    with pytest.raises(ValueError, match="not a finite number"):
        pair_utilities(scores, known)


def test_an_incomplete_grid_is_refused() -> None:
    """Five of the six pairs of a 2 x 3 grid: (a2, b3) is missing."""
    scores, known = grid_2x3()
    with pytest.raises(ValueError, match="not a full grid"):
        pair_utilities(scores.iloc[:4], known)


# --- utility_matrix -----------------------------------------------------------------------------


def test_two_stereoisomers_of_one_flat_key_leave_one_bottle_the_first_in_key_order() -> (
    None
):
    """a1S is listed first in the table, but a1R sorts first: a1R stays and a1S goes."""
    a_keys = ["a1S", "a1R", "a2"]
    rows = pd.DataFrame(
        [(a, b) for a in a_keys for b in ["b1", "b2"]], columns=[A_STEREO, B_STEREO]
    ).assign(
        key_a_flat=lambda t: t[A_STEREO].str[:2],
        key_b_flat=lambda t: t[B_STEREO],
        utility=lambda t: np.arange(len(t), dtype=float),
    )
    matrix = utility_matrix(rows)
    assert list(matrix.index) == ["a1R", "a2"]
    assert list(matrix.columns) == ["b1", "b2"]
    assert matrix.shape == (2, 2)


def test_rows_and_columns_of_the_matrix_are_sorted_by_key() -> None:
    pairs = pd.DataFrame(
        [("a2", "b2", 0.4), ("a2", "b1", 0.3), ("a1", "b2", 0.2), ("a1", "b1", 0.1)],
        columns=[A_STEREO, B_STEREO, "utility"],
    ).assign(key_a_flat=lambda t: t[A_STEREO], key_b_flat=lambda t: t[B_STEREO])
    matrix = utility_matrix(pairs)
    assert list(matrix.index) == ["a1", "a2"]
    assert list(matrix.columns) == ["b1", "b2"]
    assert matrix.to_numpy().tolist() == [[0.1, 0.2], [0.3, 0.4]]


# --- pick_model ---------------------------------------------------------------------------------


def test_the_planted_2_by_3_block_is_the_model_plate() -> None:
    """4 x 5 of 0.1 with 0.9 on rows r2, r4 and columns c2, c3, c5; that block sums to 5.4."""
    matrix = matrix_of([[0.1] * 5 for _ in range(4)])
    for row in ("r2", "r4"):
        for column in ("c2", "c3", "c5"):
            matrix.loc[row, column] = 0.9
    assert pick_model(matrix, 2, 3) == (["r2", "r4"], ["c2", "c3", "c5"])


def test_a_row_that_is_good_on_average_but_bad_on_the_block_is_not_picked() -> None:
    """The matrix, rows r1..r4, columns c1..c5:

        r1: 0    0    0    1.0  1.0     mean 0.40, zero on c1..c3
        r2: 0.6  0.6  0.6  0    0       mean 0.36
        r3: 0.6  0.6  0.6  0    0       mean 0.36
        r4: 0    0    0    0    0

    The two best rows by mean (r1, r2) with the three best columns by mean (c1..c3) give 1.8. The
    plate chosen by the wells together is r2, r3 by c1..c3: 3.6.
    """
    matrix = matrix_of(
        [
            [0.0, 0.0, 0.0, 1.0, 1.0],
            [0.6, 0.6, 0.6, 0.0, 0.0],
            [0.6, 0.6, 0.6, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0],
        ]
    )
    assert pick_model(matrix, 2, 3) == (["r2", "r3"], ["c1", "c2", "c3"])


def block_matrix(known_well: float) -> pd.DataFrame:
    """Two blocks on 4 x 5 over a floor of 0.1.

    Block X is r2, r4 by c2, c3, c5 at 0.9, except the well (r2, c2), whose value is
    ``known_well``. Block Y is r1, r3 by c1, c4, c5 at 0.8 (sum 4.8). X sums 5.4 with
    ``known_well`` 0.9, and 4.5 with 0.
    """
    matrix = matrix_of([[0.1] * 5 for _ in range(4)])
    for row in ("r2", "r4"):
        for column in ("c2", "c3", "c5"):
            matrix.loc[row, column] = 0.9
    for row in ("r1", "r3"):
        for column in ("c1", "c4", "c5"):
            matrix.loc[row, column] = 0.8
    matrix.loc["r2", "c2"] = known_well
    return matrix


def test_a_known_well_inside_the_best_block_lets_a_better_block_win() -> None:
    """Utility 0 for the known well: X is worth 4.5 and Y 4.8, so Y wins."""
    assert pick_model(block_matrix(0.0), 2, 3) == (["r1", "r3"], ["c1", "c4", "c5"])


def test_the_same_block_wins_when_the_well_is_not_known() -> None:
    """Control for the case above: without the known well X is worth 5.4 and beats Y."""
    assert pick_model(block_matrix(0.9), 2, 3) == (["r2", "r4"], ["c2", "c3", "c5"])


def test_ties_are_broken_towards_the_first_keys() -> None:
    matrix = matrix_of([[0.5] * 4 for _ in range(3)])
    assert pick_model(matrix, 2, 2) == (["r1", "r2"], ["c1", "c2"])


def test_a_space_smaller_than_the_plate_is_refused() -> None:
    matrix = matrix_of([[0.5] * 3 for _ in range(2)])
    with pytest.raises(ValueError, match="fewer than the 3 x 2 plate"):
        pick_model(matrix, 3, 2)
    with pytest.raises(ValueError, match="fewer than the 2 x 4 plate"):
        pick_model(matrix, 2, 4)


def test_the_same_matrix_gives_the_same_plate() -> None:
    values = np.random.default_rng(3).random((6, 7)).tolist()
    matrix = matrix_of(values)
    assert pick_model(matrix, 3, 4) == pick_model(matrix.copy(), 3, 4)


def test_the_model_plate_keys_come_back_in_key_order() -> None:
    """The best rows are r4 and r2 (by value), but the plate lists r2 before r4."""
    matrix = matrix_of([[0.1, 0.1], [0.8, 0.8], [0.2, 0.2], [0.9, 0.9]])
    assert pick_model(matrix, 2, 2) == (["r2", "r4"], ["c1", "c2"])


# --- pick_random --------------------------------------------------------------------------------


def big_matrix() -> pd.DataFrame:
    return matrix_of([[0.0] * 12 for _ in range(10)])


def test_the_same_seed_gives_the_same_random_plate() -> None:
    assert pick_random(big_matrix(), 4, 5, 1) == pick_random(big_matrix(), 4, 5, 1)


def test_another_seed_gives_another_random_plate() -> None:
    assert pick_random(big_matrix(), 4, 5, 1) != pick_random(big_matrix(), 4, 5, 2)


def test_the_random_plate_has_the_exact_sizes_no_repeats_and_sorted_positions() -> None:
    matrix = big_matrix()
    a_keys, b_keys = pick_random(matrix, 4, 5, 1)
    assert (len(a_keys), len(b_keys)) == (4, 5)
    assert len(set(a_keys)) == 4 and len(set(b_keys)) == 5
    assert a_keys == sorted(a_keys, key=list(matrix.index).index)
    assert b_keys == sorted(b_keys, key=list(matrix.columns).index)
    assert set(a_keys) <= set(matrix.index) and set(b_keys) <= set(matrix.columns)


# --- popularity_scores --------------------------------------------------------------------------


def positives_of(pairs: list[tuple[str, str]]) -> pd.DataFrame:
    """Positives as stage 7a hands them over: one row per flat pair."""
    return pd.DataFrame(
        {"key_a_flat": [a for a, _ in pairs], "key_b_flat": [b for _, b in pairs]}
    )


def score_of(table: pd.DataFrame, a_key: str, b_key: str) -> float:
    row = table[(table[A_STEREO] == a_key) & (table[B_STEREO] == b_key)]
    return float(row["score"].iloc[0])


def test_the_popularity_score_is_the_product_of_the_two_counts_plus_one() -> None:
    """Positives (a1,b1), (a1,b2), (a2,b1): a1 is used 2x, a2 1x; b1 2x, b2 1x. Factors are
    a1 3, a2 2, b1 3, b2 2, so (a1,b1) 9, (a1,b2) 6, (a2,b1) 6 and (a2,b2) 4."""
    scores = pair_rows(
        [("a1", "b1"), ("a1", "b2"), ("a2", "b1"), ("a2", "b2")], [0.0] * 4
    )
    positives = positives_of([("a1", "b1"), ("a1", "b2"), ("a2", "b1")])
    result = popularity_scores(scores, positives)
    assert result["score"].tolist() == [9.0, 6.0, 6.0, 4.0]


def test_a_bottle_never_in_the_positives_has_factor_one() -> None:
    """a3 and b3 are never used: (a3,b3) is 1 x 1 = 1, and (a3,b1) is 1 x (2 + 1) = 3, not 0."""
    scores = pair_rows([("a3", "b3"), ("a3", "b1")], [0.0, 0.0])
    positives = positives_of([("a1", "b1"), ("a2", "b1")])
    result = popularity_scores(scores, positives)
    assert result["score"].tolist() == [1.0, 3.0]


def test_popularity_is_counted_on_the_flat_key_so_two_stereoisomers_score_alike() -> (
    None
):
    """Acid bottles a1R and a1S are both flat f1 (used 2x: with b1 and with b2); a2 is flat f2,
    never used. Amine b1 is used 1x. Stereo keys never appear in the positives, so a count on them
    would give a1R and a1S factor 1. On the flat key both are 3: (a1R,b1) = (a1S,b1) = 3 x 2 = 6,
    and (a2,b1) = 1 x 2 = 2."""
    scores = pair_rows([("a1R", "b1"), ("a1S", "b1"), ("a2", "b1")], [0.0] * 3).assign(
        key_a_flat=["f1", "f1", "f2"]
    )
    positives = positives_of([("f1", "b1"), ("f1", "b2")])
    result = popularity_scores(scores, positives)
    assert result["score"].tolist() == [6.0, 6.0, 2.0]


def test_the_models_scores_do_not_change_the_popularity_scores() -> None:
    """The 2 x 3 grid ranked by its scores and by the same scores reversed: different rankings,
    the same popularity column."""
    scores, _ = grid_2x3()
    reversed_scores = scores.assign(score=scores["score"].max() - scores["score"])
    positives = positives_of([("a2", "b3"), ("a2", "b2"), ("a1", "b3")])
    first = popularity_scores(scores, positives)
    second = popularity_scores(reversed_scores, positives)
    assert not scores["score"].equals(reversed_scores["score"])
    assert first["score"].tolist() == second["score"].tolist()


def test_every_column_but_the_score_is_untouched_and_the_input_is_not_mutated() -> None:
    scores, _ = grid_2x3()
    before = scores.copy()
    result = popularity_scores(scores, positives_of([("a1", "b1")]))
    pd.testing.assert_frame_equal(scores, before)
    pd.testing.assert_frame_equal(
        result.drop(columns="score"), before.drop(columns="score")
    )
    assert list(result.columns) == list(before.columns)


def popular_space(with_known_ranked: bool) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Acids a1, a2 by amines b1, b2, b3, the pair (a1,b1) known (or, as a control, ranked).

    Positives (a1,b1), (a1,b2), (a2,b1): factors a1 3, a2 2; b1 3, b2 2, b3 1. Popularity scores
    (a1,b1) 9, (a1,b2) 6, (a1,b3) 3, (a2,b1) 6, (a2,b2) 4, (a2,b3) 2.
    """
    every = [(a, b) for a in ("a1", "a2") for b in ("b1", "b2", "b3")]
    known_pair = ("a1", "b1")
    ranked = every if with_known_ranked else [p for p in every if p != known_pair]
    scores = pair_rows(ranked, [0.0] * len(ranked))
    known = pair_rows([] if with_known_ranked else [known_pair]).assign(
        reason="pair_in_p"
    )
    return scores, known


def popular_plate(with_known_ranked: bool) -> tuple[list[str], list[str]]:
    """The one-row, two-column popular plate, picked the way scripts/plate.py picks it."""
    scores, known = popular_space(with_known_ranked)
    positives = positives_of([("a1", "b1"), ("a1", "b2"), ("a2", "b1")])
    ranking = popularity_scores(scores, positives)
    return pick_model(utility_matrix(pair_utilities(ranking, known)), 1, 2)


def test_the_popular_plate_avoids_a_known_pair_on_the_most_used_bottles() -> None:
    """The most used bottles are a1 and b1, b2, but (a1,b1) is known: utility 0. The five other
    scores 6, 3, 6, 4, 2 rank 4.5, 2, 4.5, 3, 1 of 5, so utilities (a1,b2) 0.9, (a1,b3) 0.4,
    (a2,b1) 0.9, (a2,b2) 0.6, (a2,b3) 0.2. Block a1 x b1, b2 sums 0 + 0.9 = 0.9; a1 x b2, b3 sums
    1.3; a2 x b1, b2 sums 0.9 + 0.6 = 1.5, the best. The plate is a2 by b1, b2."""
    assert popular_plate(with_known_ranked=False) == (["a2"], ["b1", "b2"])


def test_the_same_popular_space_without_the_known_pair_picks_the_most_used_bottles() -> (
    None
):
    """Control for the case above: with (a1,b1) ranked (score 9) the six scores 9, 6, 3, 6, 4, 2
    give utilities 1, 0.75, 1/3, 0.75, 0.5, 1/6, and a1 x b1, b2 sums 1.75, more than a2 x b1, b2
    (1.25) or a1 x b2, b3 (1.083): the old rule's plate."""
    assert popular_plate(with_known_ranked=True) == (["a1"], ["b1", "b2"])


# --- plate_wells --------------------------------------------------------------------------------


def space_3x3() -> pd.DataFrame:
    """A 3 x 3 grid of ranked pairs with (a3, b3) known, as ``pair_utilities`` makes it."""
    every = [(a, b) for a in ("a1", "a2", "a3") for b in ("b1", "b2", "b3")]
    ranked = [pair for pair in every if pair != ("a3", "b3")]
    scores = pair_rows(ranked, [float(i) for i in range(len(ranked))])
    known = pair_rows([("a3", "b3")]).assign(reason="pair_reported")
    return pair_utilities(scores, known)


def test_wells_are_lettered_by_role_a_and_numbered_by_role_b() -> None:
    """Plate a1, a3 by b2, b3: row A is a1, row B is a3; column 1 is b2, column 2 is b3."""
    wells = plate_wells(space_3x3(), "model", ["a1", "a3"], ["b2", "b3"])
    assert wells["well"].tolist() == ["A1", "A2", "B1", "B2"]
    assert list(zip(wells[A_STEREO], wells[B_STEREO], strict=True)) == [
        ("a1", "b2"),
        ("a1", "b3"),
        ("a3", "b2"),
        ("a3", "b3"),
    ]
    assert set(wells["arm"]) == {"model"}


def test_wells_have_exactly_the_documented_columns() -> None:
    wells = plate_wells(space_3x3(), "random", ["a1"], ["b1"])
    assert list(wells.columns) == WELL_COLUMNS


def test_a_known_well_has_a_null_score_and_its_reason() -> None:
    wells = plate_wells(space_3x3(), "model", ["a1", "a3"], ["b2", "b3"])
    known = wells[wells["well"] == "B2"].iloc[0]
    assert pd.isna(known["score"])
    assert known["known_reason"] == "pair_reported"
    assert wells["score"].notna().sum() == 3


def test_column_10_comes_after_column_2_not_after_column_1() -> None:
    """Columns sort as numbers: a text sort would put A10 before A2."""
    every = [(a, f"b{j:02d}") for a in ("a1", "a2") for j in range(1, 11)]
    pairs = pair_utilities(
        pair_rows(every, [float(i) for i in range(20)]), pair_rows([])
    )
    b_keys = [f"b{j:02d}" for j in range(1, 11)]
    wells = plate_wells(pairs, "model", ["a1"], b_keys)
    assert wells["well"].tolist() == [f"A{n}" for n in range(1, 11)]


# --- arm_summary --------------------------------------------------------------------------------


def test_the_arm_summary_counts_known_wells_and_ranks_only_the_unlabeled_ones() -> None:
    """Plate a1, a2 by b1, b2 of the 2 x 3 grid. Utilities 0.2 (a1,b1), 0.4 (a1,b2), 0.8 (a2,b1)
    and the known (a2,b2): mean of the three is 1.4 / 3, lowest 0.2; the known 0 is not in them."""
    scores = pair_rows(
        [("a1", "b1"), ("a1", "b2"), ("a1", "b3"), ("a2", "b1"), ("a2", "b3")],
        [10.0, 20.0, 30.0, 40.0, 50.0],
    )
    known = pair_rows([("a2", "b2")]).assign(reason="pair_in_p")
    pairs = pair_utilities(scores, known)
    wells = plate_wells(pairs, "model", ["a1", "a2"], ["b1", "b2"])
    summary = arm_summary(wells, pairs)
    assert summary["wells"] == 4
    assert summary["unlabeled_wells"] == 3
    assert summary["known_wells"] == {"pair_in_p": 1}
    assert summary["mean_rank_of_unlabeled_wells"] == pytest.approx(1.4 / 3)
    assert summary["lowest_rank_of_unlabeled_wells"] == pytest.approx(0.2)

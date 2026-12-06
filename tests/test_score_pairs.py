"""Tests for platepu.score.pairs: split_grid, pair_matrix and one_std_version (docs/design/modeling.md, ADR 063).

Rewritten 2026-12-06 before the code. Keys, SMILES-free substrate rows and counts are made up (open,
hand-written). The old ``block`` argument and its tests are gone: the matrix is always ``morgan_near``.

Keys: ``A1``..``A3`` are acids, ``N1``..``N3`` amines; the flat key is the stereo key in lower case,
so ``A1S`` is a stereoisomer of ``A1`` (same flat key ``a1``) only where a test says so.
"""

import numpy as np
import pandas as pd
import pytest

from platepu.library.pairs import FLAT_KEYS, PAIR_KEYS
from platepu.score.pairs import (
    check_reported,
    one_std_version,
    pair_heavy_atoms,
    pair_matrix,
    positives_in_grid,
    positives_to_fit,
    split_grid,
)

STD = "std1"
ACID_COUNTS = [3, 0, 1, 0]
AMINE_COUNTS = [0, 2, 0, 5]


def pair_table(
    pairs: list[tuple[str, str]], flat: dict[str, str] | None = None
) -> pd.DataFrame:
    """The four pair keys, plus a SMILES column so 'keeps the grid's columns' shows."""
    flat = flat or {}
    return pd.DataFrame(
        {
            "key_a_stereo": [a for a, _ in pairs],
            "key_b_stereo": [b for _, b in pairs],
            "key_a_flat": [flat.get(a, a.lower()) for a, _ in pairs],
            "key_b_flat": [flat.get(b, b.lower()) for _, b in pairs],
            "substrate_a": [f"smiles of {a}" for a, _ in pairs],
        }
    )


def test_pair_keys_are_the_four_columns_and_flat_keys_the_last_two() -> None:
    assert PAIR_KEYS == ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]
    assert FLAT_KEYS == ["key_a_flat", "key_b_flat"]


# --- split_grid ---------------------------------------------------------------------------------

GRID = pair_table([(a, n) for a in ("A1", "A2", "A3") for n in ("N1", "N2")])


def test_a_grid_with_no_known_pair_is_all_unlabeled() -> None:
    unlabeled, known = split_grid(GRID, pair_table([]), pair_table([]))
    assert unlabeled.equals(GRID)
    assert known.empty
    assert "reason" in known.columns


def test_a_pair_in_p_leaves_with_reason_pair_in_p() -> None:
    unlabeled, known = split_grid(GRID, pair_table([("A1", "N1")]), pair_table([]))
    assert known[["key_a_stereo", "key_b_stereo", "reason"]].values.tolist() == [
        ["A1", "N1", "pair_in_p"]
    ]
    assert len(unlabeled) == 5


def test_a_stereoisomer_of_a_p_pair_is_matched_on_the_flat_key() -> None:
    """P holds A1S + N1 (flat a1, n1); the grid pair A1 + N1 is another stereo row of the same pair."""
    positives = pair_table([("A1S", "N1")], {"A1S": "a1"})
    unlabeled, known = split_grid(GRID, positives, pair_table([]))
    assert known["key_a_stereo"].tolist() == ["A1"]
    assert known["reason"].tolist() == ["pair_in_p"]
    assert ("A1", "N1") not in set(
        zip(unlabeled["key_a_stereo"], unlabeled["key_b_stereo"], strict=True)
    )


def test_a_reported_only_pair_leaves_with_reason_pair_reported() -> None:
    _, known = split_grid(GRID, pair_table([]), pair_table([("A2", "N2")]))
    assert known["reason"].tolist() == ["pair_reported"]
    assert known["key_a_stereo"].tolist() == ["A2"]


def test_a_pair_both_in_p_and_reported_leaves_once_as_pair_in_p() -> None:
    pair = pair_table([("A3", "N1")])
    unlabeled, known = split_grid(GRID, pair, pair)
    assert known["reason"].tolist() == ["pair_in_p"]
    assert len(known) == 1
    assert len(unlabeled) == 5


def test_a_pair_sharing_one_substrate_with_p_stays_unlabeled() -> None:
    """P holds A1 + N1 only; A1 + N2 and A2 + N1 each share one substrate with it and stay in U."""
    unlabeled, known = split_grid(GRID, pair_table([("A1", "N1")]), pair_table([]))
    kept = set(zip(unlabeled["key_a_stereo"], unlabeled["key_b_stereo"], strict=True))
    assert {("A1", "N2"), ("A2", "N1")} <= kept
    assert len(known) == 1


def test_both_frames_keep_the_grid_order_and_a_fresh_index() -> None:
    positives = pair_table([("A1", "N2"), ("A3", "N1")])
    unlabeled, known = split_grid(GRID, positives, pair_table([]))
    assert unlabeled.index.tolist() == list(range(4))
    assert known.index.tolist() == [0, 1]
    assert unlabeled["key_a_stereo"].tolist() == ["A1", "A2", "A2", "A3"]
    assert known["key_a_stereo"].tolist() == ["A1", "A3"]
    assert list(unlabeled.columns) == list(GRID.columns)
    assert list(known.columns) == [*GRID.columns, "reason"]


# --- pair_matrix --------------------------------------------------------------------------------


def substrates() -> pd.DataFrame:
    """An acid and an amine with 4-count fingerprints; n_heavy_atoms is 99 so a leak would show."""
    return pd.DataFrame(
        {
            "key_stereo": ["A1", "N1"],
            "morgan_near": [
                np.array(ACID_COUNTS, dtype=np.uint8),
                np.array(AMINE_COUNTS, dtype=np.uint8),
            ],
            "n_heavy_atoms": [99, 99],
            "std_version": [STD, STD],
        }
    )


def pairs_of(acid: str, amine: str) -> pd.DataFrame:
    return pd.DataFrame({"key_a_stereo": [acid], "key_b_stereo": [amine]})


def test_pair_matrix_is_acid_counts_then_amine_counts_in_pair_order() -> None:
    pairs = pd.DataFrame({"key_a_stereo": ["A1", "N1"], "key_b_stereo": ["N1", "A1"]})
    matrix = pair_matrix(pairs, substrates())
    assert matrix.dtype == np.float64
    assert matrix.tolist() == [ACID_COUNTS + AMINE_COUNTS, AMINE_COUNTS + ACID_COUNTS]


def test_a_pair_key_missing_from_the_feature_table_stops() -> None:
    with pytest.raises(ValueError, match="A_MISSING"):
        pair_matrix(pairs_of("A_MISSING", "N1"), substrates())


def test_a_repeated_key_stereo_in_the_feature_table_stops() -> None:
    table = pd.concat([substrates(), substrates().iloc[:1]], ignore_index=True)
    with pytest.raises(ValueError, match="A1"):
        pair_matrix(pairs_of("A1", "N1"), table)


def test_pairs_of_another_std_version_stop() -> None:
    with pytest.raises(ValueError, match="std_version"):
        pair_matrix(pairs_of("A1", "N1").assign(std_version="std2"), substrates())


def test_pairs_of_the_same_std_version_pass() -> None:
    matrix = pair_matrix(pairs_of("A1", "N1").assign(std_version=STD), substrates())
    assert matrix.tolist() == [ACID_COUNTS + AMINE_COUNTS]


# --- one_std_version ----------------------------------------------------------------------------


def test_one_std_version_returns_the_single_value() -> None:
    tables = {
        "positives": pd.DataFrame({"std_version": [STD, STD]}),
        "space": pd.DataFrame({"std_version": [STD]}),
    }
    assert one_std_version(tables) == STD


def test_one_std_version_names_the_tables_when_two_versions_meet() -> None:
    tables = {
        "positives": pd.DataFrame({"std_version": [STD]}),
        "space": pd.DataFrame({"std_version": ["std2"]}),
    }
    with pytest.raises(ValueError, match="positives") as raised:
        one_std_version(tables)
    assert "space" in str(raised.value)


@pytest.mark.parametrize("missing", [None, ""])
def test_one_std_version_refuses_a_row_without_one(missing: str | None) -> None:
    """A null or empty version would otherwise count as a second version, or as none at all."""
    tables = {
        "positives": pd.DataFrame({"std_version": [STD, missing]}),
        "space": pd.DataFrame({"std_version": [STD]}),
    }
    with pytest.raises(ValueError, match="std_version") as raised:
        one_std_version(tables)
    assert "positives" in str(raised.value)


def test_one_std_version_refuses_a_table_whose_only_version_is_null() -> None:
    tables = {"space": pd.DataFrame({"std_version": [None, None]})}
    with pytest.raises(ValueError, match="space"):
        one_std_version(tables)


# --- check_reported -----------------------------------------------------------------------------


def test_a_reported_table_holding_every_positive_pair_passes() -> None:
    positives = pair_table([("A1", "N1"), ("A2", "N2")])
    reported = pair_table([("A1", "N1"), ("A2", "N2"), ("A3", "N1")])
    check_reported(positives, reported)


def test_a_positive_pair_missing_from_the_reported_table_is_refused() -> None:
    positives = pair_table([("A1", "N1"), ("A2", "N2")])
    reported = pair_table([("A1", "N1")])
    with pytest.raises(ValueError, match="1 positive row") as raised:
        check_reported(positives, reported)
    assert "stage 7a" in str(raised.value)


def test_a_stereoisomer_of_a_positive_pair_in_reported_is_the_same_flat_pair() -> None:
    """Matched on the flat key: reported holds A1S, P holds A1, both flat key a1."""
    positives = pair_table([("A1", "N1")])
    reported = pair_table([("A1S", "N1")], flat={"A1S": "a1"})
    check_reported(positives, reported)


def test_an_empty_reported_table_refuses_non_empty_positives() -> None:
    with pytest.raises(ValueError, match="not in the reported table"):
        check_reported(pair_table([("A1", "N1")]), pair_table([]))


@pytest.mark.parametrize("side", ["key_a_flat", "key_b_flat"])
def test_a_null_flat_key_in_the_positives_is_refused(side: str) -> None:
    positives = pair_table([("A1", "N1")]).astype({side: object})
    positives.loc[0, side] = None
    with pytest.raises(
        ValueError, match="positives table has a row without a flat key"
    ):
        check_reported(positives, pair_table([("A1", "N1")]))


@pytest.mark.parametrize("side", ["key_a_flat", "key_b_flat"])
def test_a_null_flat_key_in_the_reported_table_is_refused(side: str) -> None:
    reported = pair_table([("A1", "N1"), ("A2", "N2")]).astype({side: object})
    reported.loc[1, side] = None
    with pytest.raises(ValueError, match="reported table has a row without a flat key"):
        check_reported(pair_table([("A1", "N1")]), reported)


# --- positives_to_fit, positives_in_grid, pair_heavy_atoms: moved out of scripts/score.py -------


def fit_tables(licences: list[str]) -> dict[str, pd.DataFrame]:
    """P: (A1, N1) and its stereoisomer (A1S, N1) of family ``all``, (A2, N2) of ``fam_x``."""
    positives = pair_table(
        [("A1", "N1"), ("A1S", "N1"), ("A2", "N2")], flat={"A1S": "a1"}
    ).assign(family=["all", "all", "fam_x"], std_version=STD, licence=licences)
    space = pd.DataFrame({"std_version": [STD], "licence": ["open"]})
    return {"positives": positives, "space": space}


def test_two_stereoisomers_of_a_positive_pair_are_fitted_as_one_row() -> None:
    positives, _ = positives_to_fit(fit_tables(["open"] * 3), "all")
    assert positives["key_a_stereo"].tolist() == ["A1"]
    assert positives.index.tolist() == [0]


def test_only_the_positives_of_the_width_are_fitted() -> None:
    positives, _ = positives_to_fit(fit_tables(["open"] * 3), "fam_x")
    assert positives["key_a_stereo"].tolist() == ["A2"]


def test_the_stamp_takes_the_licence_of_the_row_the_flat_rule_drops() -> None:
    """(A1S, N1) is dropped as a twin of (A1, N1), but its stricter licence still counts."""
    _, stamp = positives_to_fit(fit_tables(["open", "internal", "open"]), "all")
    assert stamp == {"std_version": STD, "licence": "internal"}


def test_a_positive_is_in_the_grid_when_its_flat_pair_is() -> None:
    """(A1S, N1) is in the grid through its flat key; (A9, N1) shares only the amine."""
    positives = pair_table([("A1S", "N1"), ("A9", "N1")], flat={"A1S": "a1"})
    assert positives_in_grid(positives, GRID).tolist() == [True, False]


def test_pair_heavy_atoms_adds_the_two_substrates_of_each_pair() -> None:
    sizes = pd.DataFrame({"key_stereo": ["A1", "A2", "N1"], "n_heavy_atoms": [4, 9, 3]})
    pairs = pair_table([("A2", "N1"), ("A1", "N1")])
    assert pair_heavy_atoms(pairs, sizes).tolist() == [12.0, 7.0]

"""Tests for platepu.score.pairs: pair_matrix and substrate_index
(docs/design/modeling.md, "Stage S - scores").

Substrate rows and keys are made up (open, hand-written, 2026-10-21; the pair_matrix and
substrate_index cases added 2026-11-02). The pair_features and size_matrix cases went with those
functions on 2026-12-05. No library or Chemlex row.
"""

import re

import numpy as np
import pandas as pd
import pytest

from platepu.score.pairs import pair_matrix, substrate_index

STD = "std1"


# --- pair_matrix and substrate_index ------------------------------------------------------------

ACID_BITS = [1, 1, 0, 0]
AMINE_BITS = [0, 0, 1, 1]


def fingerprint_table() -> pd.DataFrame:
    """One acid and one amine with a 4-bit morgan_near; the size and logp columns are 99 so a leak
    is visible."""
    bits = {"A1": ACID_BITS, "N1": AMINE_BITS}
    return pd.DataFrame(
        {
            "key_stereo": list(bits),
            "morgan_near": [np.array(b, dtype=np.uint8) for b in bits.values()],
            "logp": [99, 99],
            "n_heavy_atoms": [99, 99],
            "std_version": [STD, STD],
        }
    )


def one_pair(acid: str = "A1", amine: str = "N1") -> pd.DataFrame:
    return pd.DataFrame({"key_a_stereo": [acid], "key_b_stereo": [amine]})


def test_pair_matrix_is_acid_bits_then_amine_bits() -> None:
    """The acid's block first, the amine's second; a second pair (N1, A1) swaps the halves."""
    pairs = pd.DataFrame({"key_a_stereo": ["A1", "N1"], "key_b_stereo": ["N1", "A1"]})
    matrix = pair_matrix(pairs, fingerprint_table(), "morgan_near")
    assert matrix.tolist() == [ACID_BITS + AMINE_BITS, AMINE_BITS + ACID_BITS]


def test_pair_matrix_holds_no_descriptor_column() -> None:
    """The table carries logp and n_heavy_atoms (both 99); neither reaches the matrix. ADR 008
    item 1: hand-written chemistry lives in a baseline, never in the model."""
    matrix = pair_matrix(one_pair(), fingerprint_table(), "morgan_near")
    assert matrix.shape == (1, 2 * len(ACID_BITS))
    assert 99 not in matrix


def test_pair_matrix_is_float64_not_float32() -> None:
    """float64 is pinned because float32 looks cheaper and is not: scikit-learn's histogram boosting
    copies a float32 matrix to float64 inside fit, so the peak is the sum of both (measured
    2026-10-30, one fit of 40,000 x 4,096: float32 input 2.81 GB peak, float64 input 2.16 GB).
    Values are unchanged either way, so only the dtype can show it."""
    matrix = pair_matrix(one_pair(), fingerprint_table(), "morgan_near")
    assert matrix.dtype == np.float64


def test_pair_matrix_refuses_a_pair_whose_substrate_is_missing() -> None:
    with pytest.raises(ValueError, match="A_MISSING"):
        pair_matrix(one_pair(acid="A_MISSING"), fingerprint_table(), "morgan_near")


@pytest.mark.parametrize(
    "block", ["morgan", "morgan_centre", "descriptors", "size alone", "morgan_typo"]
)
def test_pair_matrix_refuses_a_non_fingerprint_block_by_name(block: str) -> None:
    with pytest.raises(ValueError, match=re.escape(block)):
        pair_matrix(one_pair(), fingerprint_table(), block)


def test_substrate_index_is_the_row_position_of_each_key() -> None:
    """Rows A2, A1, N1 in that order: positions 0, 1, 2, so the index follows the table's order,
    not the sorted order of the keys."""
    table = pd.DataFrame({"key_stereo": ["A2", "A1", "N1"]})
    assert substrate_index(table) == {"A2": 0, "A1": 1, "N1": 2}


def test_substrate_index_refuses_a_table_without_key_stereo() -> None:
    table = pd.DataFrame({"key_flat": ["a1"]})
    with pytest.raises(ValueError, match=r"lacks column\(s\) \['key_stereo'\]"):
        substrate_index(table)


def test_substrate_index_refuses_a_repeated_key_with_counts() -> None:
    """'dup' twice and 'one' once: 1 duplicated value on 2 rows. A dictionary would keep the last
    row of 'dup' and return a wrong feature row with no error, so this is refused."""
    table = pd.DataFrame({"key_stereo": ["dup", "one", "dup"]})
    with pytest.raises(ValueError, match=r"\(1 on 2 rows\)") as refusal:
        substrate_index(table)
    assert "dup" in str(refusal.value)


def test_substrate_index_counts_two_null_keys_as_one_duplicated_value() -> None:
    """A count by nunique() drops nulls and would say none duplicated; the null must be shown."""
    table = pd.DataFrame({"key_stereo": ["a", np.nan, np.nan]})
    with pytest.raises(ValueError, match=r"\(1 on 2 rows\)") as refusal:
        substrate_index(table)
    assert "nan" in str(refusal.value)


# --- chunked pair_matrix (stage S, piece A1, 2026-12-01) --------------
# ADR 051 item 10: pair_matrix fills one preallocated array in row chunks of ROWS_PER_CHUNK instead
# of np.hstack, which removes the transient copy. Values, dtype and errors must not change.

CHUNK_BITS = {
    "A1": [1, 0, 2, 0],
    "A2": [0, 3, 0, 1],
    "N1": [0, 0, 1, 4],
    "N2": [5, 1, 0, 0],
}
CHUNK_HEAVY = {"A1": 4, "A2": 9, "N1": 7, "N2": 11}


def chunk_substrates() -> pd.DataFrame:
    """Two acids and two amines with distinct counts and distinct heavy-atom numbers."""
    keys = list(CHUNK_BITS)
    return pd.DataFrame(
        {
            "key_stereo": keys,
            "morgan_near": [np.array(CHUNK_BITS[k], dtype=np.uint8) for k in keys],
            "n_heavy_atoms": [CHUNK_HEAVY[k] for k in keys],
            "std_version": [STD] * len(keys),
        }
    )


def seven_pairs() -> pd.DataFrame:
    """Seven rows, so chunks of 2 and 3 end ragged; repeats and a swapped order are on purpose."""
    acids = ["A1", "A2", "A2", "A1", "A1", "A2", "A1"]
    amines = ["N2", "N1", "N2", "N1", "N2", "N2", "N1"]
    return pd.DataFrame({"key_a_stereo": acids, "key_b_stereo": amines})


@pytest.mark.parametrize("rows_per_chunk", [1, 2, 3])
def test_pair_matrix_in_chunks_equals_hstack_of_the_two_sides(
    monkeypatch: pytest.MonkeyPatch, rows_per_chunk: int
) -> None:
    """The old definition: hstack of the block rows of the acids and of the amines."""
    import platepu.score.pairs as pairs_module
    from platepu.features.blocks import block_matrix

    monkeypatch.setattr(pairs_module, "ROWS_PER_CHUNK", rows_per_chunk)
    substrates, pairs = chunk_substrates(), seven_pairs()
    bits = block_matrix(substrates, "morgan_near")
    index = {key: row for row, key in enumerate(substrates["key_stereo"])}
    expected = np.hstack(
        [
            bits[[index[k] for k in pairs["key_a_stereo"]]],
            bits[[index[k] for k in pairs["key_b_stereo"]]],
        ]
    )
    matrix = pair_matrix(pairs, substrates, "morgan_near")
    assert matrix.shape == (7, 8)
    assert np.array_equal(matrix, expected)


def test_pair_matrix_is_one_c_contiguous_float64_array() -> None:
    matrix = pair_matrix(seven_pairs(), chunk_substrates(), "morgan_near")
    assert matrix.dtype == np.float64
    assert matrix.flags["C_CONTIGUOUS"]


def test_pair_matrix_rows_per_chunk_is_a_positive_integer_constant() -> None:
    import platepu.score.pairs as pairs_module

    assert isinstance(pairs_module.ROWS_PER_CHUNK, int)
    assert pairs_module.ROWS_PER_CHUNK > 0


def test_pair_matrix_of_no_pairs_is_zero_rows_and_both_widths() -> None:
    no_pairs = seven_pairs().iloc[:0]
    matrix = pair_matrix(no_pairs, chunk_substrates(), "morgan_near")
    assert matrix.shape == (0, 8)
    assert matrix.dtype == np.float64


@pytest.mark.parametrize("block", ["size", "n_heavy_atoms"])
def test_pair_matrix_still_refuses_size_as_a_block(block: str) -> None:
    """ADR 008 item 1: the fingerprint guard stays; the size columns are not a pair_matrix block."""
    with pytest.raises(ValueError, match=block):
        pair_matrix(seven_pairs(), chunk_substrates(), block)


# --- one standardisation for P, U and the features (CLAUDE.md §6) -------------------------------
# These four cases went out with pair_features on 2026-12-05, although the guard they cover is in
# `_check` and still live; an independent review found the gap the same day. Without them, deleting
# half of `_check` leaves the suite green.


def test_a_feature_table_that_mixes_std_versions_is_refused() -> None:
    """Two standardisations in one table: every fingerprint below means a different molecule set."""
    substrates = fingerprint_table()
    substrates["std_version"] = [STD, "std2"]
    with pytest.raises(ValueError, match="mixes std_version"):
        pair_matrix(one_pair(), substrates, "morgan_near")


def test_pairs_of_another_standardisation_are_refused() -> None:
    """The keys may happen to match and still mean another molecule (ADR 019)."""
    pairs = one_pair().assign(std_version="std2")
    with pytest.raises(ValueError, match="the pairs carry std_version"):
        pair_matrix(pairs, fingerprint_table(), "morgan_near")


def test_pairs_of_the_same_standardisation_pass() -> None:
    pairs = one_pair().assign(std_version=STD)
    matrix = pair_matrix(pairs, fingerprint_table(), "morgan_near")
    assert matrix.tolist() == [ACID_BITS + AMINE_BITS]


def test_pairs_without_a_std_version_column_pass() -> None:
    """The library pairs (``library/pairs.py``) carry no std_version; the table's own is checked."""
    matrix = pair_matrix(one_pair(), fingerprint_table(), "morgan_near")
    assert matrix.tolist() == [ACID_BITS + AMINE_BITS]


def test_a_feature_table_without_a_std_version_column_is_not_checked() -> None:
    """Nothing to compare against; the key check above is then the only guard, as documented."""
    substrates = fingerprint_table().drop(columns=["std_version"])
    pairs = one_pair().assign(std_version="std2")
    matrix = pair_matrix(pairs, substrates, "morgan_near")
    assert matrix.tolist() == [ACID_BITS + AMINE_BITS]

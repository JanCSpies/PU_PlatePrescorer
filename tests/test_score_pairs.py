"""Tests for platepu.score.pairs: pair_features, pair_matrix and substrate_index
(docs/design/modeling.md, "Stage S - scores").

Substrate rows and keys are made up (open, hand-written, 2026-10-21; the pair_matrix and
substrate_index cases added 2026-11-02, the first moved here from test_score_pu.py so that this file
imports nothing from the PU modules). No library or Chemlex row.
"""

import re

import numpy as np
import pandas as pd
import pytest

from platepu.score.pairs import pair_features, pair_matrix, substrate_index

STD = "std1"


def substrate_table() -> pd.DataFrame:
    """Two acids and one amine, as stage F would write them (only a few of its columns)."""
    return pd.DataFrame(
        {
            "key_stereo": ["A1", "A2", "N1"],
            "key_flat": ["a1", "a2", "n1"],
            "n_heavy_atoms": [4, 9, 7],
            "subclass": ["aryl", "alpha_vinyl", "aniline"],
            "std_version": [STD, STD, STD],
        }
    )


def pair_table() -> pd.DataFrame:
    """Three pairs in an order that is neither sorted by acid nor by amine; one extra column."""
    return pd.DataFrame(
        {
            "score_set": ["inventory", "validation", "inventory"],
            "key_b_stereo": ["N1", "N1", "N1"],
            "key_a_stereo": ["A2", "A1", "A1"],
        }
    )


def test_pair_features_prefixes_both_sides() -> None:
    """Pair (A2, N1): acid A2 has 9 heavy atoms and the amine N1 has 7, so a_n_heavy_atoms == 9 and
    b_n_heavy_atoms == 7; every substrate column except key_stereo appears twice, once per side."""
    paired = pair_features(pair_table(), substrate_table())
    first = paired.iloc[0]
    assert (first["a_n_heavy_atoms"], first["b_n_heavy_atoms"]) == (9, 7)
    assert (first["a_subclass"], first["b_subclass"]) == ("alpha_vinyl", "aniline")
    assert (first["a_key_flat"], first["b_key_flat"]) == ("a2", "n1")
    assert "a_key_stereo" not in paired.columns
    assert "key_stereo" not in paired.columns


def test_pair_features_keeps_the_pair_columns_and_order() -> None:
    """Three pairs in, three out, in the same order, with the three own columns untouched."""
    pairs = pair_table()
    paired = pair_features(pairs, substrate_table())
    assert len(paired) == 3
    pd.testing.assert_frame_equal(paired[list(pairs.columns)], pairs)


def test_missing_substrate_key_raises() -> None:
    """A pair whose amine key 'N9' is not in the feature table is input we have not seen: ValueError
    naming the key, never a row of NaN."""
    pairs = pair_table().assign(key_b_stereo=["N1", "N9", "N1"])
    with pytest.raises(ValueError, match="N9"):
        pair_features(pairs, substrate_table())


def test_mixed_std_version_raises() -> None:
    """Acid A1 standardised under std1 and amine N1 under std2: the two sides of one pair are not
    comparable, so ValueError."""
    substrates = substrate_table()
    substrates.loc[substrates["key_stereo"] == "N1", "std_version"] = "std2"
    with pytest.raises(ValueError, match="std_version"):
        pair_features(pair_table(), substrates)


def test_a_table_that_mixes_std_versions_raises() -> None:
    """Every pair is consistent (A1 and N1 both std1) but the table also holds A2 under std2: the
    table mixes versions, which the design also rejects, so ValueError."""
    substrates = substrate_table()
    substrates.loc[substrates["key_stereo"] == "A2", "std_version"] = "std2"
    pairs = pair_table().iloc[[1, 2]]  # A1 with N1 only
    with pytest.raises(ValueError, match="std_version"):
        pair_features(pairs, substrates)


def test_pairs_from_another_standardisation_raise() -> None:
    """Pairs standardised under std0 against features under std1 are not comparable (the run would
    stamp the wrong version on every row): ValueError naming std_version."""
    pairs = pair_table().assign(std_version="std0")
    with pytest.raises(ValueError, match="std_version"):
        pair_features(pairs, substrate_table())


def test_pairs_from_the_same_standardisation_pass() -> None:
    """Pairs carrying std_version std1, equal to the features', are scored and keep their column."""
    paired = pair_features(pair_table().assign(std_version=STD), substrate_table())
    assert len(paired) == 3
    assert set(paired["std_version"]) == {STD}


def test_pairs_without_a_std_version_column_still_work() -> None:
    """Not every caller has a std_version on its pairs (pair_table has none): no error, and the
    substrates' own std_version arrives as a_std_version and b_std_version."""
    paired = pair_features(pair_table(), substrate_table())
    assert "std_version" not in pair_table().columns
    assert set(paired["a_std_version"]) == {STD}


# --- pair_matrix and substrate_index ------------------------------------------------------------

ACID_BITS = [1, 1, 0, 0]
AMINE_BITS = [0, 0, 1, 1]


def fingerprint_table() -> pd.DataFrame:
    """One acid and one amine with 4-bit blocks; descriptors are 99 so a leak is visible.

    ``morgan`` is twice ``morgan_centre``, so the block that was read shows in the values.
    """
    bits = {"A1": ACID_BITS, "N1": AMINE_BITS}
    return pd.DataFrame(
        {
            "key_stereo": list(bits),
            "morgan_centre": [np.array(b, dtype=np.uint8) for b in bits.values()],
            "morgan": [np.array(b, dtype=np.uint8) * 2 for b in bits.values()],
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
    matrix = pair_matrix(pairs, fingerprint_table(), "morgan_centre")
    assert matrix.tolist() == [ACID_BITS + AMINE_BITS, AMINE_BITS + ACID_BITS]


def test_pair_matrix_holds_no_descriptor_column() -> None:
    """The table carries logp and n_heavy_atoms (both 99); neither reaches the matrix. ADR 008
    item 1: hand-written chemistry lives in a baseline, never in the model."""
    matrix = pair_matrix(one_pair(), fingerprint_table(), "morgan_centre")
    assert matrix.shape == (1, 2 * len(ACID_BITS))
    assert 99 not in matrix


def test_pair_matrix_is_float64_not_float32() -> None:
    """float64 is pinned because float32 looks cheaper and is not: scikit-learn's histogram boosting
    copies a float32 matrix to float64 inside fit, so the peak is the sum of both (measured
    2026-10-30, one fit of 40,000 x 4,096: float32 input 2.81 GB peak, float64 input 2.16 GB).
    Values are unchanged either way, so only the dtype can show it."""
    matrix = pair_matrix(one_pair(), fingerprint_table(), "morgan_centre")
    assert matrix.dtype == np.float64


def test_pair_matrix_morgan_block_reads_the_morgan_column() -> None:
    """The fixture's morgan column is twice morgan_centre. Counts pass through unchanged (ADR 018)."""
    centre = pair_matrix(one_pair(), fingerprint_table(), "morgan_centre")
    assert (pair_matrix(one_pair(), fingerprint_table(), "morgan") == 2 * centre).all()


def test_pair_matrix_refuses_a_pair_whose_substrate_is_missing() -> None:
    with pytest.raises(ValueError, match="A_MISSING"):
        pair_matrix(one_pair(acid="A_MISSING"), fingerprint_table(), "morgan_centre")


@pytest.mark.parametrize(
    "block", ["descriptors", "descriptors + size", "size alone", "morgan_typo"]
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


# --- chunked pair_matrix, size_matrix, model_matrix (stage S, piece A1, 2026-12-01) --------------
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
            "morgan_centre": [np.array(CHUNK_BITS[k], dtype=np.uint8) for k in keys],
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
    bits = block_matrix(substrates, "morgan_centre")
    index = {key: row for row, key in enumerate(substrates["key_stereo"])}
    expected = np.hstack(
        [
            bits[[index[k] for k in pairs["key_a_stereo"]]],
            bits[[index[k] for k in pairs["key_b_stereo"]]],
        ]
    )
    matrix = pair_matrix(pairs, substrates, "morgan_centre")
    assert matrix.shape == (7, 8)
    assert np.array_equal(matrix, expected)


def test_pair_matrix_is_one_c_contiguous_float64_array() -> None:
    matrix = pair_matrix(seven_pairs(), chunk_substrates(), "morgan_centre")
    assert matrix.dtype == np.float64
    assert matrix.flags["C_CONTIGUOUS"]


def test_pair_matrix_rows_per_chunk_is_a_positive_integer_constant() -> None:
    import platepu.score.pairs as pairs_module

    assert isinstance(pairs_module.ROWS_PER_CHUNK, int)
    assert pairs_module.ROWS_PER_CHUNK > 0


def test_pair_matrix_of_no_pairs_is_zero_rows_and_both_widths() -> None:
    no_pairs = seven_pairs().iloc[:0]
    matrix = pair_matrix(no_pairs, chunk_substrates(), "morgan_centre")
    assert matrix.shape == (0, 8)
    assert matrix.dtype == np.float64


def test_size_matrix_is_heavy_atoms_of_the_acid_then_of_the_amine() -> None:
    from platepu.score.pairs import size_matrix

    matrix = size_matrix(seven_pairs(), chunk_substrates())
    assert matrix.dtype == np.float64
    assert matrix.shape == (7, 2)
    # (A1,N2) = (4, 11); (A2,N1) = (9, 7); (A2,N2) = (9, 11); the order is the pairs' order.
    assert matrix[:3].tolist() == [[4.0, 11.0], [9.0, 7.0], [9.0, 11.0]]


def test_size_matrix_refuses_a_missing_key() -> None:
    from platepu.score.pairs import size_matrix

    with pytest.raises(ValueError, match="A_MISSING"):
        size_matrix(one_pair(acid="A_MISSING", amine="N1"), chunk_substrates())


def test_size_matrix_refuses_a_table_that_mixes_std_versions() -> None:
    from platepu.score.pairs import size_matrix

    mixed = chunk_substrates().assign(std_version=[STD, STD, STD, "std2"])
    with pytest.raises(ValueError, match="std_version"):
        size_matrix(seven_pairs(), mixed)


@pytest.mark.parametrize("block", ["size", "n_heavy_atoms"])
def test_pair_matrix_still_refuses_size_as_a_block(block: str) -> None:
    """ADR 008 item 1: the fingerprint guard stays; size has its own function."""
    with pytest.raises(ValueError, match=block):
        pair_matrix(seven_pairs(), chunk_substrates(), block)


def test_model_matrix_gives_the_size_columns_for_the_size_block() -> None:
    from platepu.score.pairs import model_matrix, size_matrix

    pairs, substrates = seven_pairs(), chunk_substrates()
    assert np.array_equal(
        model_matrix(pairs, substrates, "size"), size_matrix(pairs, substrates)
    )


def test_model_matrix_gives_the_fingerprints_for_a_fingerprint_block() -> None:
    from platepu.score.pairs import model_matrix

    pairs, substrates = seven_pairs(), chunk_substrates()
    assert np.array_equal(
        model_matrix(pairs, substrates, "morgan_centre"),
        pair_matrix(pairs, substrates, "morgan_centre"),
    )


# --- review follow-ups for size_matrix (stage S, piece A1, 2026-12-01) --------------------------


def test_size_matrix_refuses_a_referenced_substrate_without_a_heavy_atom_count() -> (
    None
):
    from platepu.score.pairs import size_matrix

    missing = chunk_substrates().astype({"n_heavy_atoms": "float64"})
    missing.loc[missing["key_stereo"] == "N2", "n_heavy_atoms"] = np.nan
    with pytest.raises(ValueError, match="N2"):
        size_matrix(seven_pairs(), missing)


def test_size_matrix_ignores_a_null_count_on_an_unreferenced_substrate() -> None:
    from platepu.score.pairs import size_matrix

    extra = pd.DataFrame(
        {
            "key_stereo": ["A9"],
            "morgan_centre": [np.array([0, 0, 0, 0], dtype=np.uint8)],
            "n_heavy_atoms": [np.nan],
            "std_version": [STD],
        }
    )
    substrates = pd.concat([chunk_substrates(), extra], ignore_index=True)
    matrix = size_matrix(seven_pairs(), substrates)
    assert not np.isnan(matrix).any()


def test_size_matrix_refuses_a_repeated_key_like_pair_matrix() -> None:
    from platepu.score.pairs import size_matrix

    doubled = pd.concat(
        [chunk_substrates(), chunk_substrates().iloc[:1]], ignore_index=True
    )
    with pytest.raises(ValueError, match="duplicated key_stereo values"):
        size_matrix(seven_pairs(), doubled)


def test_size_block_is_importable_from_the_features_blocks_module() -> None:
    from platepu.features.blocks import SIZE_BLOCK

    assert SIZE_BLOCK == "size"

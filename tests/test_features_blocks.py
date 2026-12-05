"""Tests for platepu.features.blocks, written before the module on 2026-10-28, cut to one block on
2026-12-05.

The module is the one place where a feature block of the stage F table becomes a dense matrix. It
replaces the copies of the idiom in ``score.similarity.fingerprints``, ``count_bit_frequency`` and
``count_fold_width``. ``scripts/features.py`` ``morgan_summary`` is the one surviving copy: it
summarises a block for the stage F report rather than feeding a model, and its numbers are in a
committed report.

Stage F writes one fingerprint block, ``morgan_near``. The whole-molecule ``morgan``, the
``morgan_centre`` column and the scalar blocks (nine descriptors, with and without size, size alone)
are gone, and their tests with them.

The dtype rule pinned here: **every matrix is float64, with the values unchanged**. Fingerprint
counts (uint8 in the table) are widened, never binarised, never scaled. Callers that want bits write
``(matrix > 0)`` themselves.

Error shapes pinned here (the substrings the tests match):
    unknown name:   ``unknown feature block 'morgan_ecfp'; known blocks: ['morgan_near']``
    missing column: ``the feature table lacks column(s) ['morgan_near'] of block 'morgan_near'``

The fixtures are made up: three substrates with a 6-bit fingerprint, and two with a full-width one.
"""

import numpy as np
import pandas as pd
import pytest

from platepu.features.blocks import FINGERPRINT_BLOCKS, block_matrix

KEYS = ["k_first", "k_second", "k_third"]


def _fingerprint(*counts: int) -> np.ndarray:
    return np.array(counts, dtype=np.uint8)


def _table() -> pd.DataFrame:
    """Three substrates with a 6-bit morgan_near column."""
    return pd.DataFrame(
        {
            "key_stereo": KEYS,
            "morgan_near": [
                _fingerprint(0, 1, 0, 0, 0, 3),
                _fingerprint(1, 0, 0, 0, 0, 0),
                _fingerprint(0, 0, 2, 0, 1, 0),
            ],
        }
    )


def test_block_matrix_of_a_fingerprint_column() -> None:
    matrix = block_matrix(_table(), "morgan_near")
    assert matrix.shape == (3, 6)
    assert matrix.dtype == np.float64
    assert matrix[0].tolist() == [0, 1, 0, 0, 0, 3]  # row order is the frame's
    assert matrix[1].tolist() == [1, 0, 0, 0, 0, 0]
    assert matrix[2].tolist() == [0, 0, 2, 0, 1, 0]


def test_block_matrix_follows_the_frame_row_order_not_the_key() -> None:
    reversed_table = _table().iloc[::-1].reset_index(drop=True)
    matrix = block_matrix(reversed_table, "morgan_near")
    assert matrix[:, 0].tolist() == [0, 1, 0]
    assert matrix[0].tolist() == [0, 0, 2, 0, 1, 0]


def test_block_matrix_refuses_an_unknown_block() -> None:
    with pytest.raises(ValueError, match="unknown feature block 'morgan_ecfp'"):
        block_matrix(_table(), "morgan_ecfp")


@pytest.mark.parametrize("removed", ["morgan", "morgan_centre"])
def test_block_matrix_refuses_the_fingerprints_stage_f_no_longer_writes(
    removed: str,
) -> None:
    """The whole-molecule and the centre-only fingerprints left on 2026-12-05. Even a frame that
    still carries such a column does not get a matrix for it: the name is refused, with the list of
    what is known."""
    table = _table().assign(**{removed: _table()["morgan_near"]})
    with pytest.raises(
        ValueError,
        match=rf"unknown feature block '{removed}'; known blocks: \['morgan_near'\]",
    ):
        block_matrix(table, removed)


def test_block_matrix_refuses_a_block_the_table_lacks() -> None:
    """A known block whose column is gone says so; it is not a misspelling."""
    without = _table().drop(columns=["morgan_near"])
    with pytest.raises(
        ValueError, match=r"lacks column\(s\) \['morgan_near'\] of block 'morgan_near'"
    ):
        block_matrix(without, "morgan_near")


def test_block_matrix_does_not_binarise() -> None:
    matrix = block_matrix(_table(), "morgan_near")
    assert matrix.max() == 3.0
    assert matrix[0, 5] == 3.0
    assert matrix[2, 2] == 2.0


def _near_table() -> pd.DataFrame:
    """Two substrates with a full-width (2,048) morgan_near column, as stage F writes it."""
    first, second = np.zeros(2048, dtype=np.uint8), np.zeros(2048, dtype=np.uint8)
    first[5], first[2047] = 1, 3
    second[0] = 2
    return pd.DataFrame({"key_stereo": ["k1", "k2"], "morgan_near": [first, second]})


def test_block_matrix_of_morgan_near_is_float64_and_full_width() -> None:
    matrix = block_matrix(_near_table(), "morgan_near")
    assert matrix.shape == (2, 2048)
    assert matrix.dtype == np.float64
    assert (matrix[0, 5], matrix[0, 2047], matrix[1, 0]) == (
        1.0,
        3.0,
        2.0,
    )  # counts, not bits


def test_unknown_block_error_lists_morgan_near_among_the_known() -> None:
    with pytest.raises(ValueError, match="known blocks:.*'morgan_near'"):
        block_matrix(_near_table(), "morgan_ecfp")


def test_morgan_near_is_the_one_fingerprint_block_and_its_name_carries_no_distance() -> (
    None
):
    """The distance is chosen per class and lives in configs/features.yml (ADR 030); a column named
    for one value (morgan_d6) would lie for a class that picks another."""
    assert FINGERPRINT_BLOCKS == ("morgan_near",)
    assert not any(any(ch.isdigit() for ch in name) for name in FINGERPRINT_BLOCKS)

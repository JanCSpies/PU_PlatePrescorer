"""Tests for table_digest: did a rebuild reproduce this table, whatever its layout on disk?"""

from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from platepu.io import table_digest

KEY = pa.array(["a", "b", "c"])


def digest_of(column: pa.Array | pa.ChunkedArray) -> str:
    """Digest of a three-row table holding one column beside the key."""
    return table_digest(pa.table({"key": KEY, "value": column}), ["key"])


# --- Same table, different layout: the digest must not move. --------------------------------------


def test_digest_ignores_row_order() -> None:
    table = pa.table({"key": ["a", "b", "c"], "value": [1, 2, 3]})
    shuffled = table.take([2, 0, 1])
    assert table_digest(table, ["key"]) == table_digest(shuffled, ["key"])


def test_digest_ignores_column_order() -> None:
    table = pa.table({"key": ["a", "b"], "x": [1, 2], "y": ["p", "q"]})
    assert table_digest(table, ["key"]) == table_digest(
        table.select(["y", "key", "x"]), ["key"]
    )


def test_digest_ignores_chunking() -> None:
    whole = pa.table({"key": ["a", "b", "c"], "smiles": ["CC", None, "CCO"]})
    chunked = pa.concat_tables([whole.slice(0, 1), whole.slice(1, 2)])
    assert chunked["smiles"].num_chunks == 2
    assert table_digest(whole, ["key"]) == table_digest(chunked, ["key"])


def test_digest_ignores_fixed_versus_variable_list_layout() -> None:
    """The morgan_near case of 2026-11-03: the stored type changed and the counts did not."""
    values = [[1, 2], [3, 4], [5, 6]]
    assert digest_of(pa.array(values, pa.list_(pa.uint8()))) == digest_of(
        pa.array(values, pa.list_(pa.uint8(), 2))
    )


def test_digest_ignores_list_layout_when_a_row_is_null() -> None:
    """A null fixed-size row hides real child slots; a null variable row need not."""
    values = [[1, 2], None, [5, 6]]
    assert digest_of(pa.array(values, pa.list_(pa.uint8()))) == digest_of(
        pa.array(values, pa.list_(pa.uint8(), 2))
    )


def test_digest_ignores_a_slice_offset_in_a_fixed_size_list() -> None:
    longer = pa.array([[9, 9], [1, 2], [3, 4], [5, 6]], pa.list_(pa.uint8(), 2))
    assert digest_of(longer.slice(1, 3)) == digest_of(
        pa.array([[1, 2], [3, 4], [5, 6]], pa.list_(pa.uint8()))
    )


def test_digest_ignores_a_slice_offset_in_a_string_column() -> None:
    longer = pa.array(["zz", "CC", None, "CCO"])
    assert digest_of(longer.slice(1, 3)) == digest_of(pa.array(["CC", None, "CCO"]))


@pytest.mark.parametrize(
    ("first", "second"),
    [
        pytest.param(
            pa.array(["x", None, "y"], pa.string()),
            pa.array(["x", None, "y"], pa.large_string()),
            id="string_and_large_string",
        ),
        pytest.param(
            pa.array(["x", None, "x"]).dictionary_encode(),
            pa.array(["x", None, "x"]),
            id="dictionary_and_plain",
        ),
        pytest.param(
            pa.array([1, None, 3], pa.int32()),
            pa.array([1, None, 3], pa.int64()),
            id="integer_width",
        ),
        pytest.param(
            pa.array([1.5, None, 0.25], pa.float32()),
            pa.array([1.5, None, 0.25], pa.float64()),
            id="float_width_when_exact",
        ),
        pytest.param(
            pa.array([b"ab", None, b"cd"], pa.binary(2)),
            pa.array([b"ab", None, b"cd"], pa.large_binary()),
            id="fixed_and_large_binary",
        ),
        pytest.param(
            pa.array([["x"], [], None], pa.list_(pa.string())),
            pa.array([["x"], [], None], pa.large_list(pa.large_string())),
            id="list_and_large_list",
        ),
    ],
)
def test_digest_ignores_layout_within_one_logical_class(
    first: pa.Array, second: pa.Array
) -> None:
    assert digest_of(first) == digest_of(second)


def test_digest_survives_a_parquet_round_trip(tmp_path: Path) -> None:
    """The real question: a stage writes the file, a later run reads it back. One row per row group
    and dictionary encoding make the table read back chunked and differently laid out."""
    table = pa.table(
        {
            "key": ["b", "a", "c"],
            "morgan_near": pa.array([[1, 2], [3, 4], [5, 6]], pa.list_(pa.uint8(), 2)),
            "smiles": ["CC", "CC", None],
            "score": [0.5, float("nan"), None],
        }
    )
    path = tmp_path / "t.parquet"
    pq.write_table(table, path, row_group_size=1, use_dictionary=True)
    read_back = pq.read_table(path)
    assert table_digest(read_back, ["key"]) == table_digest(table, ["key"])


def test_digest_survives_a_table_built_through_pandas() -> None:
    """Stage tables are built with pandas: schema metadata, numpy arrays, python strings."""
    arrow = pa.table({"key": ["a", "b"], "n": [1, 2], "smiles": ["CC", "CO"]})
    through_pandas = pa.Table.from_pandas(
        pd.DataFrame({"key": ["a", "b"], "n": [1, 2], "smiles": ["CC", "CO"]}),
        preserve_index=False,
    )
    assert through_pandas.schema.metadata
    assert table_digest(arrow, ["key"]) == table_digest(through_pandas, ["key"])


def test_a_column_of_no_chunks_is_an_empty_column() -> None:
    no_chunks = pa.table(
        {
            "key": pa.chunked_array([], type=pa.string()),
            "morgan_near": pa.chunked_array([], type=pa.list_(pa.uint8(), 2)),
        }
    )
    one_empty_chunk = pa.table(
        {
            "key": pa.array([], pa.string()),
            "morgan_near": pa.array([], pa.list_(pa.uint8())),
        }
    )
    assert table_digest(no_chunks, ["key"]) == table_digest(one_empty_chunk, ["key"])


def test_digest_ignores_schema_metadata_and_nullability() -> None:
    """pandas stamps its own metadata; a rebuild through a different path should not move the digest."""
    plain = pa.table({"key": ["a"], "value": [1]})
    decorated = plain.cast(
        pa.schema(
            [
                pa.field("key", pa.string(), nullable=False),
                pa.field("value", pa.int64()),
            ],
            metadata={"pandas": "anything"},
        )
    )
    assert table_digest(plain, ["key"]) == table_digest(decorated, ["key"])


def test_digest_ignores_the_order_the_keys_are_named_in() -> None:
    table = pa.table(
        {"acid": ["a", "a", "b"], "amine": ["y", "x", "x"], "score": [1, 2, 3]}
    )
    assert table_digest(table, ["acid", "amine"]) == table_digest(
        table, ["amine", "acid"]
    )


def test_digest_ignores_bytes_hidden_under_a_null_string() -> None:
    """A null slot may own arbitrary bytes in Arrow. They are not data."""
    hidden = pa.Array.from_buffers(
        pa.string(),
        3,
        [
            pa.py_buffer(bytes([0b101])),
            pa.array([0, 1, 4, 5], pa.int32()).buffers()[1],
            pa.py_buffer(b"xHIDy"),
        ],
    )
    assert hidden.to_pylist() == ["x", None, "y"]
    assert digest_of(hidden) == digest_of(pa.array(["x", None, "y"]))


def test_digest_ignores_values_hidden_under_a_null_number() -> None:
    hidden = pa.Array.from_buffers(
        pa.int64(),
        3,
        [
            pa.py_buffer(bytes([0b101])),
            pa.array([1, 999, 3], pa.int64()).buffers()[1],
        ],
    )
    assert digest_of(hidden) == digest_of(pa.array([1, None, 3], pa.int64()))


def test_digest_ignores_values_hidden_under_a_null_list() -> None:
    hidden = pa.ListArray.from_arrays(
        pa.array([0, 1, 3, 4], pa.int32()),
        pa.array([1, 99, 98, 2], pa.int64()),
        mask=pa.array([False, True, False]),
    )
    assert hidden.to_pylist() == [[1], None, [2]]
    assert digest_of(hidden) == digest_of(pa.array([[1], None, [2]]))


def test_digest_ignores_a_nan_payload() -> None:
    """Two NaNs with different bits are one value to anyone reading the table."""
    other_nan = pa.Array.from_buffers(
        pa.float64(),
        3,
        [
            None,
            pa.py_buffer(b"\x00" * 8 + bytes.fromhex("010000000000f87f") + b"\x00" * 8),
        ],
    )
    assert digest_of(other_nan) == digest_of(pa.array([0.0, float("nan"), 0.0]))


# --- Different table: the digest must move. --------------------------------------------------------


@pytest.mark.parametrize(
    ("first", "second"),
    [
        pytest.param(
            pa.array(["ab", "c", "d"]), pa.array(["a", "bc", "d"]), id="string_boundary"
        ),
        pytest.param(
            pa.array([b"ab", b"c", b"d"]),
            pa.array([b"a", b"bc", b"d"]),
            id="binary_boundary",
        ),
        pytest.param(
            pa.array([["ab", "c"], [], []]),
            pa.array([["a", "bc"], [], []]),
            id="boundary_inside_a_list",
        ),
        pytest.param(
            pa.array([[1, 2], [3], []]), pa.array([[1], [2, 3], []]), id="list_boundary"
        ),
        pytest.param(
            pa.array([[1], [], [2]]), pa.array([[1], [2], []]), id="empty_list_moves"
        ),
        pytest.param(
            pa.array(["x", "", "y"]),
            pa.array(["x", None, "y"]),
            id="empty_string_vs_null",
        ),
        pytest.param(
            pa.array([[], [1], [2]]),
            pa.array([None, [1], [2]]),
            id="empty_list_vs_null",
        ),
        pytest.param(
            pa.array([[None], [1], [2]]),
            pa.array([[], [1], [2]]),
            id="list_of_null_vs_empty",
        ),
        pytest.param(
            pa.array([[None], [1], [2]]),
            pa.array([None, [1], [2]]),
            id="list_of_null_vs_null",
        ),
        pytest.param(
            pa.array([0, 1, 2]), pa.array([None, 1, 2]), id="zero_vs_null_integer"
        ),
        pytest.param(
            pa.array([0.0, 1.0, 2.0]),
            pa.array([None, 1.0, 2.0]),
            id="zero_vs_null_float",
        ),
        pytest.param(
            pa.array([False, True, True]),
            pa.array([None, True, True]),
            id="false_vs_null",
        ),
        pytest.param(pa.array([1, None, 3]), pa.array([None, 1, 3]), id="null_moves"),
        pytest.param(pa.array([1, 2, 3]), pa.array([1, 2, 4]), id="one_integer"),
        pytest.param(
            pa.array([1.0, 2.0, 3.0]),
            pa.array([1.0, 2.0, 3.0000000001]),
            id="one_float",
        ),
        pytest.param(
            pa.array([0.1, 0.2, 0.3], pa.float64()),
            pa.array([0.1, 0.2, 0.3], pa.float32()),
            id="float_width_when_inexact",
        ),
    ],
)
def test_digest_moves_with_any_value_or_null_position(
    first: pa.Array, second: pa.Array
) -> None:
    assert digest_of(first) != digest_of(second)


def test_null_and_nan_do_not_collide() -> None:
    """Null means no value was computed; NaN means one was computed and is undefined."""
    assert digest_of(pa.array([1.0, None, 2.0])) != digest_of(
        pa.array([1.0, float("nan"), 2.0])
    )


def test_negative_zero_and_zero_do_not_collide() -> None:
    """Equal under ==, but a different bit pattern means a different computation path."""
    assert digest_of(pa.array([-0.0, 1.0, 2.0])) != digest_of(pa.array([0.0, 1.0, 2.0]))


def test_null_and_nan_inside_a_list_do_not_collide() -> None:
    assert digest_of(pa.array([[1.0, None], [], []])) != digest_of(
        pa.array([[1.0, float("nan")], [], []])
    )


def test_digest_moves_with_a_column_name() -> None:
    table = pa.table({"key": ["a"], "acid": [1]})
    assert table_digest(table, ["key"]) != table_digest(
        table.rename_columns(["key", "amine"]), ["key"]
    )


def test_swapping_two_columns_moves_the_digest() -> None:
    """Each column's name is bound to its own values, not merely present in the header."""
    first = pa.table({"key": ["a"], "x": [1], "y": [2]})
    second = pa.table({"key": ["a"], "x": [2], "y": [1]})
    assert table_digest(first, ["key"]) != table_digest(second, ["key"])


def test_a_value_cannot_slide_across_a_column_boundary() -> None:
    first = pa.table({"key": ["a"], "x": ["pq"], "y": ["r"]})
    second = pa.table({"key": ["a"], "x": ["p"], "y": ["qr"]})
    assert table_digest(first, ["key"]) != table_digest(second, ["key"])


def test_a_column_name_cannot_slide_into_the_next() -> None:
    first = pa.table({"key": ["a"], "ab": pa.nulls(1), "c": pa.nulls(1)})
    second = pa.table({"key": ["a"], "a": pa.nulls(1), "bc": pa.nulls(1)})
    assert table_digest(first, ["key"]) != table_digest(second, ["key"])


@pytest.mark.parametrize(
    ("first", "second"),
    [
        pytest.param(pa.array([1, 2, 3]), pa.array([1.0, 2.0, 3.0]), id="int_vs_float"),
        pytest.param(
            pa.array(["1", "2", "3"]), pa.array([1, 2, 3]), id="string_vs_int"
        ),
        pytest.param(
            pa.array(["x", "y", "z"]),
            pa.array([b"x", b"y", b"z"]),
            id="string_vs_binary",
        ),
        pytest.param(
            pa.array([True, False, True]), pa.array([1, 0, 1]), id="bool_vs_int"
        ),
        pytest.param(
            pa.array([[1], [2], [3]]), pa.array([1, 2, 3]), id="list_vs_scalar"
        ),
        pytest.param(
            pa.nulls(3, pa.string()),
            pa.nulls(3, pa.int64()),
            id="all_null_string_vs_int",
        ),
        pytest.param(
            pa.nulls(3), pa.nulls(3, pa.string()), id="null_type_vs_all_null_string"
        ),
        pytest.param(
            pa.array([[1], [2], [3]]),
            pa.array([[1.0], [2.0], [3.0]]),
            id="list_child_class",
        ),
    ],
)
def test_digest_moves_with_the_logical_type_class(
    first: pa.Array, second: pa.Array
) -> None:
    assert digest_of(first) != digest_of(second)


def test_empty_tables_differ_by_schema() -> None:
    first = pa.table({"key": pa.array([], pa.string()), "x": pa.array([], pa.int64())})
    second = pa.table(
        {"key": pa.array([], pa.string()), "x": pa.array([], pa.string())}
    )
    assert table_digest(first, ["key"]) != table_digest(second, ["key"])


def test_a_lost_row_moves_the_digest() -> None:
    table = pa.table({"key": ["a", "b"], "x": [None, None]})
    assert table_digest(table, ["key"]) != table_digest(table.slice(0, 1), ["key"])


def test_digest_is_pinned_so_a_format_change_is_seen() -> None:
    """A digest in a frozen manifest is compared later. A change of format, by us or by a pyarrow
    upgrade, must fail here rather than turn every old digest into a false mismatch unnoticed.
    The literal was checked on 2026-11-05 against the same bytes encoded by hand with hashlib and
    struct alone; change it only together with DIGEST_FORMAT in manifest.py."""
    table = pa.table(
        {
            "key": ["b", "a"],
            "count": pa.array([[1, 2], None], pa.list_(pa.uint8(), 2)),
            "score": [float("nan"), -0.0],
            "smiles": ["CCO", None],
            "flag": [True, None],
        }
    )
    assert table_digest(table, ["key"]) == (
        "ae2de6acea369bf6fbaff2f7ac79c50a1ae9fe894dba6a930d89ba4aecaf5c22"
    )


# --- Keys: the digest stands on a row order, so the key must be proved. ---------------------------


def test_duplicate_key_is_refused() -> None:
    table = pa.table({"key": ["a", "a"], "value": [1, 2]})
    with pytest.raises(ValueError, match="not unique"):
        table_digest(table, ["key"])


def test_composite_key_that_is_unique_is_accepted() -> None:
    table = pa.table({"acid": ["a", "a"], "amine": ["x", "y"]})
    assert table_digest(table, ["acid", "amine"])


def test_composite_key_with_a_repeated_pair_is_refused() -> None:
    table = pa.table({"acid": ["a", "a"], "amine": ["x", "x"], "score": [1, 2]})
    with pytest.raises(ValueError, match="not unique"):
        table_digest(table, ["acid", "amine"])


def test_key_repeated_across_chunks_is_refused() -> None:
    table = pa.concat_tables([pa.table({"key": ["a"]}), pa.table({"key": ["a"]})])
    with pytest.raises(ValueError, match="not unique"):
        table_digest(table, ["key"])


def test_key_repeated_across_string_and_dictionary_chunks_is_refused() -> None:
    encoded = pa.table({"key": pa.array(["a", "a"]).dictionary_encode()})
    with pytest.raises(ValueError, match="not unique"):
        table_digest(encoded, ["key"])


@pytest.mark.parametrize("keys", [["key"], ["key", "other"]])
def test_null_in_a_key_is_refused(keys: list[str]) -> None:
    """A null identifies nothing, so one is refused even where it would not repeat."""
    table = pa.table({"key": ["a", None], "other": ["x", "y"]})
    with pytest.raises(ValueError, match="null"):
        table_digest(table, keys)


@pytest.mark.parametrize(
    "column",
    [
        pytest.param(pa.array([0.0, -0.0]), id="zeros_sort_equal_and_group_apart"),
        pytest.param(
            pa.array([float("nan"), float("nan")]), id="nan_is_not_equal_to_itself"
        ),
        pytest.param(pa.array([[1], [2]]), id="a_list_has_no_order"),
        pytest.param(pa.nulls(2), id="a_null_column"),
    ],
)
def test_a_key_type_that_cannot_prove_identity_is_refused(column: pa.Array) -> None:
    with pytest.raises(ValueError, match="key"):
        table_digest(pa.table({"key": column}), ["key"])


def test_missing_key_column_is_refused_and_named() -> None:
    with pytest.raises(ValueError, match="nowhere"):
        table_digest(pa.table({"key": ["a"]}), ["nowhere"])


def test_no_key_at_all_is_refused() -> None:
    with pytest.raises(ValueError, match="key"):
        table_digest(pa.table({"key": ["a"]}), [])


def test_duplicate_column_names_are_refused() -> None:
    table = pa.Table.from_arrays(
        [pa.array(["a"]), pa.array([1]), pa.array([2])], names=["key", "x", "x"]
    )
    with pytest.raises(ValueError, match="x"):
        table_digest(table, ["key"])


# --- Types the data does not hold fail loudly (CLAUDE.md §8). --------------------------------------


@pytest.mark.parametrize(
    "column",
    [
        pytest.param(
            pa.array([[1], [2], [3]], pa.list_view(pa.int32())),
            id="list_view_which_pyarrow_25_casts_wrongly",
        ),
        pytest.param(pa.array([{"x": 1}, {"x": 2}, {"x": 3}]), id="struct"),
        pytest.param(
            pa.array([1, 2, 3], pa.timestamp("s")),
            id="timestamp",
        ),
    ],
)
def test_a_type_outside_the_supported_set_is_refused_and_named(
    column: pa.Array,
) -> None:
    with pytest.raises(ValueError, match="value"):
        digest_of(column)


def test_uint64_beyond_the_signed_range_is_refused_and_named() -> None:
    """The integer class is carried as int64; a value that does not fit must not wrap around."""
    with pytest.raises(ValueError, match="value"):
        digest_of(pa.array([2**63, 1, 2], pa.uint64()))

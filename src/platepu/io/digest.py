"""Did a rebuild reproduce this table? A digest of what it says, whatever its layout (ADR 032).

Bytes cannot answer that, since one table written twice differs on disk by chunking, list layout and
metadata. It reads every row, so it never runs on the Chemlex test side.
"""

import hashlib
from collections.abc import Buffer, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

# Bump when the bytes fed to the hash change, so an old digest cannot pass for a real mismatch.
DIGEST_FORMAT = b"platepu.table_digest.v1"


def table_digest(table: pa.Table, sort_by: Sequence[str]) -> str:
    """A SHA-256 of what a table says, whatever layout it says it in (reasons: ADR 032).

    **Unchanged by** row order, column order, chunking, metadata, nullability and layout within a
    class: fixed or variable lists, string or large_string, dictionary or plain, integer or float
    width. A width is layout because a value that fits both is one value; float32 and float64 0.1
    are different numbers, and they do differ.

    **Changed by** any value, null position, column name or class (bool, integer, float, string,
    binary, null, or a list of these). Null differs from NaN: no value computed, against one computed
    and undefined. -0.0 differs from 0.0: other bits mean another path through the arithmetic, and a
    false alarm can be looked at while a hidden difference cannot. All NaNs count as one, the only
    collision made on purpose: payload bits vary by library and say nothing to a reader.

    Args:
        table: Read one column at a time, without per-row Python objects.
        sort_by: Columns identifying a row; the order they are named in does not matter.

    Raises:
        ValueError: ``sort_by`` is empty, names a missing column, holds a null, has a type without
            exact identity (float, list) or repeats across rows, which would leave the row order and
            so the digest to chance. Also a repeated column name, an unsigned value above the int64
            range, or any other type: timestamp, struct and list view are in no stage table today,
            and pyarrow 25 casts list views to wrong values.
    """
    names = table.column_names
    if len(set(names)) != len(names):
        raise ValueError(f"column names repeat: {sorted(names)}")
    order = _row_order(table, sort_by)
    digest = hashlib.sha256(DIGEST_FORMAT)
    _feed(digest, table.num_rows.to_bytes(8, "little"))
    for name in sorted(names):
        column = _canonical_column(table, name).take(order).combine_chunks()
        _feed(digest, name.encode("utf-8"))
        _feed(digest, _type_tag(column.type).encode("utf-8"))
        _feed_array(digest, column)
    return digest.hexdigest()


def _row_order(table: pa.Table, sort_by: Sequence[str]) -> pa.Array:
    """The row order given by a proved key. Key names are sorted so their order cannot matter."""
    keys = sorted(set(sort_by))
    if not keys:
        raise ValueError("no key columns: a digest needs a row order")
    absent = [name for name in keys if name not in table.column_names]
    if absent:
        raise ValueError(f"key columns not in the table: {absent}")
    columns = [_canonical_column(table, name) for name in keys]
    exact = (pa.int64(), pa.large_string(), pa.large_binary(), pa.bool_())
    for name, column in zip(keys, columns, strict=True):
        # A float cannot be a key: 0.0 and -0.0 sort as equal yet group apart; NaN is not itself.
        if column.type not in exact:
            raise ValueError(f"key column {name} has no exact identity: {column.type}")
        if column.null_count:
            raise ValueError(f"key column {name} holds {column.null_count} null(s)")
    key_table = pa.table(columns, names=keys)
    if key_table.group_by(keys).aggregate([]).num_rows != key_table.num_rows:
        raise ValueError(f"key columns {keys} are not unique across rows")
    return pc.sort_indices(key_table, sort_keys=[(name, "ascending") for name in keys])


def _canonical_column(table: pa.Table, name: str) -> pa.ChunkedArray:
    """One column in the single layout of its class, with offsets wide enough not to overflow."""
    column = table[name]
    try:
        return column.cast(_canonical_type(column.type, name))
    except pa.ArrowInvalid as error:
        raise ValueError(f"column {name} does not fit its class: {error}") from error


def _canonical_type(data_type: pa.DataType, name: str) -> pa.DataType:
    """The type every layout of this class is cast to; anything else is refused by name."""
    if isinstance(data_type, pa.DictionaryType):
        return _canonical_type(data_type.value_type, name)
    if isinstance(data_type, pa.ListType | pa.LargeListType | pa.FixedSizeListType):
        return pa.large_list(_canonical_type(data_type.value_type, name))
    if data_type in (pa.bool_(), pa.null()):
        return data_type
    if pa.types.is_integer(data_type):
        return pa.int64()
    if pa.types.is_floating(data_type):
        return pa.float64()
    if data_type in (pa.string(), pa.large_string()):
        return pa.large_string()
    if data_type in (pa.binary(), pa.large_binary()) or pa.types.is_fixed_size_binary(
        data_type
    ):
        return pa.large_binary()
    raise ValueError(f"column {name} has an unsupported type: {data_type}")


def _type_tag(canonical: pa.DataType) -> str:
    """The class of a canonical type as text, without what the cast already made uniform."""
    if pa.types.is_large_list(canonical):
        return f"list<{_type_tag(canonical.value_type)}>"
    return str(canonical).removeprefix("large_")


def _feed(digest: "hashlib._Hash", piece: Buffer) -> None:
    """Hash one piece after its length, so two different sequences never feed the same bytes.

    This keeps ``["ab", "c"]`` from ``["a", "bc"]`` at every level: values, names, tags and columns.
    """
    view = memoryview(piece)
    digest.update(view.nbytes.to_bytes(8, "little"))
    digest.update(view)


def _feed_array(digest: "hashlib._Hash", array: pa.Array) -> None:
    """Hash validity, then values, of a canonical array.

    Arrow lets the bytes under a null be anything, so every branch fills nulls before it looks.
    """
    _feed(digest, pc.is_valid(array).to_numpy(zero_copy_only=False))
    data_type = array.type
    if data_type == pa.null():
        return
    if pa.types.is_large_list(data_type):
        lengths = pc.fill_null(pc.list_value_length(array), 0)
        _feed(digest, lengths.to_numpy(zero_copy_only=False).astype("<i8"))
        _feed_array(digest, array.flatten())
    elif data_type in (pa.large_string(), pa.large_binary()):
        _feed_text(digest, pc.fill_null(array, pa.scalar(b"", data_type)))
    elif data_type == pa.bool_():
        _feed(digest, pc.fill_null(array, False).to_numpy(zero_copy_only=False))
    elif data_type == pa.float64():
        values = pc.fill_null(array, 0.0).to_numpy(zero_copy_only=False)
        _feed(digest, np.where(np.isnan(values), np.nan, values).astype("<f8"))
    else:
        _feed(
            digest, pc.fill_null(array, 0).to_numpy(zero_copy_only=False).astype("<i8")
        )


def _feed_text(digest: "hashlib._Hash", filled: pa.Array) -> None:
    """Hash the lengths and then the bytes of a null-free large string or binary array."""
    _, offsets_buffer, data_buffer = filled.buffers()
    offsets = np.zeros(1, dtype="<i8")
    if len(filled):
        offsets = np.frombuffer(offsets_buffer, dtype="<i8")
        offsets = offsets[filled.offset : filled.offset + len(filled) + 1]
    _feed(digest, np.diff(offsets))
    data = memoryview(b"" if data_buffer is None else data_buffer)
    _feed(digest, data[int(offsets[0]) : int(offsets[-1])])

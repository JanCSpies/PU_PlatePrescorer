"""map_missing at full scale: streaming reads, one-shot iterators, cached failures (rebuild.md, "Mapping").

Written independently by the codex agent on 2026-11-18; the cases tests/test_map_full_scale.py
already pins were dropped, these three were kept.
"""

import sys
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import map_missing
import mapped
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from platepu.io.paths import source_dir

TAG = "rxnmapper-test"
HASH_COLUMNS = ["rsmi_hash", "rsmi"]
CACHE_COLUMNS = [*HASH_COLUMNS, "mapped_rsmi", "confidence"]
CACHE_SCHEMA = pa.schema(
    [(name, pa.string()) for name in CACHE_COLUMNS[:-1]]
    + [("confidence", pa.float64())]
)


@pytest.fixture
def paths_file(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Point both CLIs at synthetic data and bypass RXNMapper version discovery."""
    for script in (map_missing, mapped):
        monkeypatch.setattr(script, "mapper_tag", lambda python: TAG)
    path = tmp_path / "paths.yml"
    path.write_text(
        f"root: {tmp_path}\nrxnmapper_python: {sys.executable}\nmapper_batch_size: 4\n",
        encoding="utf-8",
    )
    return path


def _rsmi(key: str) -> str:
    """Use distinct synthetic reactions for distinct one-letter test keys."""
    chain = "C" * (ord(key) - ord("a") + 1)
    return f"{chain}>>{chain}O"


def _stage2(root: Path, source: str, keys: str, licence: str = "open") -> Path:
    """Write one synthetic occurrence per key, including fields not needed by map_missing."""
    path = source_dir(root, source) / "2_rsmi.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(
        pa.table(
            {
                "record_id": [f"{source}:{index}" for index in range(len(keys))],
                "licence": [licence] * len(keys),
                "rsmi_hash": list(keys),
                "rsmi": [_rsmi(key) for key in keys],
            }
        ),
        path,
    )
    return path


def _part(folder: Path, number: int, *entries: tuple[str, str | None, float]) -> Path:
    """Write a genuine cache part, with an explicitly nullable mapped reaction column."""
    path = folder / f"part-{number:05d}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = [
        dict(zip(CACHE_COLUMNS, (key, _rsmi(key), result, confidence), strict=True))
        for key, result, confidence in entries
    ]
    pq.write_table(pa.Table.from_pylist(rows, schema=CACHE_SCHEMA), path)
    return path


def test_write_shards_consumes_an_iterator_from_first(tmp_path: Path) -> None:
    """A one-shot input can span several shards without a list or zero-based numbering."""
    cache = tmp_path / "cache" / TAG
    items = ((key, _rsmi(key)) for key in "cab")
    assert map_missing.write_shards(items, cache, 2, root=tmp_path, first=12) == 2
    shards = sorted((cache / "todo").glob("shard-*.parquet"))
    assert [path.name for path in shards] == [
        "shard-00012.parquet",
        "shard-00013.parquet",
    ]
    assert [pq.read_table(path)["rsmi_hash"].to_pylist() for path in shards] == [
        ["c", "a"],
        ["b"],
    ]


def test_missing_projects_parquet_columns_and_streams_source_batches(
    tmp_path: Path, paths_file: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A wide stage-2 file must stream two columns; cached mapping payloads must not be loaded."""
    source = _stage2(tmp_path, "open_source", "zabcd")
    cache = tmp_path / "cache" / TAG
    part = _part(cache, 0, ("z", None, 0.0))
    private_part = _part(tmp_path / "private" / "cache" / TAG, 5, ("a", None, 0.0))
    monkeypatch.setattr(map_missing, "BATCH_ROWS", 2, raising=False)
    batch_lengths: list[int] = []
    read_table = pq.read_table
    parquet_file = pq.ParquetFile

    def checked_read_table(where: Path, *args: Any, **kwargs: Any) -> pa.Table:
        assert Path(where) != source, "stage-2 input must stream, not load a full table"
        assert Path(where) != private_part, "legacy private cache must not be opened"
        table = read_table(where, *args, **kwargs)
        if Path(where) == part:
            assert table.column_names == ["rsmi_hash"], (
                "cache reads must project only the hash"
            )
        return table

    class CheckedParquetFile(parquet_file):
        def __init__(self, file: Path, *args: Any, **kwargs: Any) -> None:
            assert Path(file) != private_part, "legacy private cache must not be opened"
            super().__init__(file, *args, **kwargs)
            self.path = Path(file)

        def read(self, *args: Any, **kwargs: Any) -> pa.Table:
            assert self.path != source, (
                "stage-2 input must stream, not load a full table"
            )
            table = super().read(*args, **kwargs)
            if self.path == part:
                assert table.column_names == ["rsmi_hash"], (
                    "cache reads must project only the hash"
                )
            return table

        def iter_batches(self, *args: Any, **kwargs: Any) -> Iterator[pa.RecordBatch]:
            for batch in super().iter_batches(*args, **kwargs):
                if self.path == source:
                    assert set(batch.schema.names) == set(HASH_COLUMNS)
                    batch_lengths.append(batch.num_rows)
                elif self.path == part:
                    assert batch.schema.names == ["rsmi_hash"]
                yield batch

    monkeypatch.setattr(pq, "read_table", checked_read_table)
    monkeypatch.setattr(pq, "ParquetFile", CheckedParquetFile)
    map_missing.main(["open_source", "--paths", str(paths_file)])
    assert batch_lengths == [2, 2, 1]


def test_fully_cached_sources_create_no_todo(tmp_path: Path, paths_file: Path) -> None:
    """Even a cached null is already attempted, so an all-cached input creates no work."""
    _stage2(tmp_path, "open_source", "aa")
    cache = tmp_path / "cache" / TAG
    _part(cache, 0, ("a", None, 0.0))
    map_missing.main(["open_source", "--paths", str(paths_file)])
    assert not (cache / "todo").exists()

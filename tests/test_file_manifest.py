"""Tests for file_manifest: what lies under a root, by its bytes, without ever opening a table."""

import ast
import hashlib
import os
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import pytest

from platepu.io import manifest
from platepu.io.manifest import FileEntry, file_manifest


def write(path: Path, content: bytes) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    return path


def test_entry_records_relative_path_size_and_hash_of_the_bytes(tmp_path: Path) -> None:
    write(tmp_path / "private" / "x.bin", b"hello")
    assert file_manifest(tmp_path) == [
        FileEntry(
            path="private/x.bin", size=5, sha256=hashlib.sha256(b"hello").hexdigest()
        )
    ]


def test_entries_are_sorted_by_path_at_every_depth(tmp_path: Path) -> None:
    for name in ("b/a", "a/z", "a/b/c", "c", "a.txt"):
        write(tmp_path / name, b"")
    paths = [entry.path for entry in file_manifest(tmp_path)]
    assert paths == sorted(paths)
    assert len(paths) == 5


def test_empty_file_is_recorded(tmp_path: Path) -> None:
    write(tmp_path / "empty", b"")
    assert file_manifest(tmp_path)[0].size == 0


def test_hidden_and_finder_files_are_recorded_not_skipped(tmp_path: Path) -> None:
    """Nothing is excluded: a .DS_Store that moved is a named, harmless line in a comparison, while
    a skip list would be a place where something could hide (ADR 032)."""
    write(tmp_path / ".DS_Store", b"finder")
    write(tmp_path / "sub" / ".hidden", b"x")
    write(tmp_path / "sub" / "partial.parquet.tmp", b"x")
    assert {entry.path for entry in file_manifest(tmp_path)} == {
        ".DS_Store",
        "sub/.hidden",
        "sub/partial.parquet.tmp",
    }


def test_large_file_is_hashed_in_a_stream(tmp_path: Path) -> None:
    content = b"0123456789abcdef" * 1_000_000
    write(tmp_path / "big.bin", content)
    entry = file_manifest(tmp_path)[0]
    assert entry.size == len(content)
    assert entry.sha256 == hashlib.sha256(content).hexdigest()


def test_read_bytes_is_never_called(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Holding a whole corpus file in memory is the thing the stream avoids."""

    def refuse(self: Path) -> bytes:
        raise AssertionError(f"read whole file: {self}")

    monkeypatch.setattr(Path, "read_bytes", refuse)
    write_target = tmp_path / "x"
    write_target.write_text("x", encoding="utf-8")
    assert file_manifest(tmp_path)[0].size == 1


def test_file_named_parquet_is_hashed_and_never_parsed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The tree holds a held-out test split: its bytes may be hashed, its rows never opened.
    The file is not valid Parquet and every reader is booby-trapped."""

    def refuse(*_args: object, **_kwargs: object) -> None:
        raise AssertionError("a parquet reader was called")

    for name in ("read_table", "read_schema", "read_metadata", "ParquetFile"):
        monkeypatch.setattr(pq, name, refuse)
    monkeypatch.setattr(pd, "read_parquet", refuse)
    content = b"not parquet at all"
    write(tmp_path / "test.parquet", content)
    assert file_manifest(tmp_path)[0].sha256 == hashlib.sha256(content).hexdigest()


def test_manifest_module_imports_no_table_reader() -> None:
    """The promise above, checked where a later edit would break it."""
    tree = ast.parse(Path(manifest.__file__).read_text(encoding="utf-8"))
    imported: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module)
        elif isinstance(node, ast.Import):
            imported.update(alias.name for alias in node.names)
    assert not imported & {
        "pyarrow.parquet",
        "pandas",
        "pyarrow.dataset",
        "pyarrow.feather",
    }


def test_symlink_to_a_file_stops_and_is_named(tmp_path: Path) -> None:
    write(tmp_path / "real", b"x")
    (tmp_path / "link").symlink_to(tmp_path / "real")
    with pytest.raises(ValueError, match="symlink.*link"):
        file_manifest(tmp_path)


def test_symlink_to_a_folder_stops_and_is_named(tmp_path: Path) -> None:
    (tmp_path / "root").mkdir()
    (tmp_path / "elsewhere").mkdir()
    (tmp_path / "root" / "shortcut").symlink_to(tmp_path / "elsewhere")
    with pytest.raises(ValueError, match="symlink.*shortcut"):
        file_manifest(tmp_path / "root")


def test_broken_symlink_stops(tmp_path: Path) -> None:
    (tmp_path / "dangling").symlink_to(tmp_path / "nowhere")
    with pytest.raises(ValueError, match="symlink.*dangling"):
        file_manifest(tmp_path)


def test_root_that_is_a_symlink_stops(tmp_path: Path) -> None:
    (tmp_path / "real").mkdir()
    (tmp_path / "root").symlink_to(tmp_path / "real")
    with pytest.raises(ValueError, match="root"):
        file_manifest(tmp_path / "root")


def test_missing_root_stops(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        file_manifest(tmp_path / "nowhere")


def test_root_that_is_a_file_stops(tmp_path: Path) -> None:
    with pytest.raises(NotADirectoryError):
        file_manifest(write(tmp_path / "file", b"x"))


skip_as_root = pytest.mark.skipif(
    os.geteuid() == 0, reason="root reads files whatever their mode"
)


@skip_as_root
def test_unreadable_file_stops(tmp_path: Path) -> None:
    os.close(os.open(tmp_path / "locked", os.O_CREAT | os.O_WRONLY, 0o000))
    with pytest.raises(PermissionError, match="locked"):
        file_manifest(tmp_path)


@skip_as_root
def test_unreadable_folder_stops_rather_than_being_walked_past(tmp_path: Path) -> None:
    """os.walk and Path.rglob both pass over a folder they cannot open, saying nothing."""
    write(tmp_path / "readable", b"x")
    os.mkdir(tmp_path / "locked", 0o000)
    try:
        with pytest.raises(PermissionError, match="locked"):
            file_manifest(tmp_path)
    finally:
        os.rmdir(tmp_path / "locked")


def test_fifo_stops_instead_of_hanging(tmp_path: Path) -> None:
    """Not a symlink, not a file, not a folder. Opening one would wait forever."""
    os.mkfifo(tmp_path / "pipe")
    with pytest.raises(ValueError, match="pipe"):
        file_manifest(tmp_path)


def test_file_written_to_while_it_is_hashed_stops(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A writer still running means the digest describes no file that ever existed."""
    path = write(tmp_path / "growing", b"x")
    real_digest = hashlib.file_digest

    def digest_while_writing(*args: object, **kwargs: object) -> object:
        with path.open("ab") as writer:
            writer.write(b"more")
        return real_digest(*args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(manifest.hashlib, "file_digest", digest_while_writing)
    with pytest.raises(ValueError, match="growing"):
        file_manifest(tmp_path)


def test_file_grown_while_hashed_with_its_time_put_back_stops(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A coarse clock, or a writer that restores the time: the size alone must still catch it."""
    path = write(tmp_path / "growing", b"x")
    moment = path.stat().st_mtime_ns
    real_digest = hashlib.file_digest

    def digest_while_writing(*args: object, **kwargs: object) -> object:
        with path.open("ab") as writer:
            writer.write(b"more")
        os.utime(path, ns=(moment, moment))
        return real_digest(*args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(manifest.hashlib, "file_digest", digest_while_writing)
    with pytest.raises(ValueError, match="growing"):
        file_manifest(tmp_path)


def test_file_name_with_a_newline_and_space_is_recorded_exactly(tmp_path: Path) -> None:
    write(tmp_path / "a b\nc.bin", b"x")
    assert file_manifest(tmp_path)[0].path == "a b\nc.bin"

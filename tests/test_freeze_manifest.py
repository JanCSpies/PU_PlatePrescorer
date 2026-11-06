"""Tests for scripts/counts/freeze_manifest.py: one document, or a refusal and no document.

**The test seam for the dirty-tree refusal is ``monkeypatch`` on ``freeze_manifest.git_commit``.**
These tests run in a working tree that may well be dirty, so they must choose the answer. The script
has no flag that does the same, so a person at a terminal has no way past the refusal.
"""

import ast
import hashlib
import json
import os
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import pytest
from counts import freeze_manifest

import platepu.io.report
from platepu.io import FileEntry

COMMIT = "0123456789abcdef"


@pytest.fixture
def clean_tree(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(freeze_manifest, "git_commit", lambda: COMMIT)


def tree(root: Path, files: dict[str, bytes]) -> Path:
    for name, content in files.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    return root


@pytest.mark.usefixtures("clean_tree")
def test_document_holds_each_root_with_entries_totals_commit_and_time(
    tmp_path: Path,
) -> None:
    raw = tree(tmp_path / "raw", {"a.bin": b"12345", "sub/b.bin": b"123"})
    derived = tree(tmp_path / "derived", {"c.bin": b"1"})
    output = tmp_path / "out" / "freeze.json"
    output.parent.mkdir()
    freeze_manifest.main([str(raw), str(derived), str(output)])
    document = json.loads(output.read_text(encoding="utf-8"))
    assert document["git_commit"] == COMMIT
    assert document["written_at"].endswith("+00:00")
    assert document["n_files"] == 3
    assert document["total_bytes"] == 9
    first, second = document["roots"]
    assert first["root"] == str(raw)
    assert first["n_files"] == 2
    assert first["total_bytes"] == 8
    assert [entry["path"] for entry in first["entries"]] == ["a.bin", "sub/b.bin"]
    assert first["entries"][0]["sha256"] == hashlib.sha256(b"12345").hexdigest()
    assert first["entries"][0]["size"] == 5
    assert second["n_files"] == 1


@pytest.mark.usefixtures("clean_tree")
def test_prints_counts_bytes_and_own_hash_and_nothing_of_the_tree(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    root = tree(tmp_path / "root", {"secret_name.parquet": b"SECRET-CONTENT"})
    output = tmp_path / "freeze.json"
    freeze_manifest.main([str(root), str(output)])
    printed = capsys.readouterr()
    assert hashlib.sha256(output.read_bytes()).hexdigest() in printed.out
    assert "14" in printed.out
    assert "secret_name" not in printed.out + printed.err
    assert "SECRET-CONTENT" not in printed.out + printed.err
    assert hashlib.sha256(b"SECRET-CONTENT").hexdigest() not in printed.out


@pytest.mark.usefixtures("clean_tree")
def test_document_holds_no_file_contents(tmp_path: Path) -> None:
    root = tree(tmp_path / "root", {"a.bin": b"SECRET-CONTENT"})
    output = tmp_path / "freeze.json"
    freeze_manifest.main([str(root), str(output)])
    assert "SECRET-CONTENT" not in output.read_text(encoding="utf-8")


@pytest.mark.usefixtures("clean_tree")
def test_a_held_out_table_is_never_opened(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def refuse(*_args: object, **_kwargs: object) -> None:
        raise AssertionError("a parquet reader was called")

    for name in ("read_table", "read_schema", "read_metadata", "ParquetFile"):
        monkeypatch.setattr(pq, name, refuse)
    monkeypatch.setattr(pd, "read_parquet", refuse)
    root = tree(tmp_path / "root", {"private/test.parquet": b"not parquet"})
    freeze_manifest.main([str(root), str(tmp_path / "freeze.json")])


@pytest.mark.usefixtures("clean_tree")
def test_existing_output_is_refused_and_left_alone(tmp_path: Path) -> None:
    root = tree(tmp_path / "root", {"a": b"x"})
    output = tmp_path / "freeze.json"
    output.write_text("earlier freeze", encoding="utf-8")
    with pytest.raises(SystemExit, match="exists"):
        freeze_manifest.main([str(root), str(output)])
    assert output.read_text(encoding="utf-8") == "earlier freeze"


@pytest.mark.usefixtures("clean_tree")
def test_dangling_symlink_at_the_output_is_refused(tmp_path: Path) -> None:
    root = tree(tmp_path / "root", {"a": b"x"})
    target = tmp_path / "not_yet"
    output = tmp_path / "freeze.json"
    output.symlink_to(target)
    with pytest.raises(SystemExit, match="exists"):
        freeze_manifest.main([str(root), str(output)])
    assert not target.exists()


@pytest.mark.usefixtures("clean_tree")
def test_output_created_while_hashing_is_not_overwritten(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Hashing a corpus takes hours; the first check is long out of date by the time of writing."""
    root = tree(tmp_path / "root", {"a": b"x"})
    output = tmp_path / "freeze.json"
    real_manifest = freeze_manifest.file_manifest

    def manifest_then_race(folder: Path) -> object:
        output.write_text("someone else", encoding="utf-8")
        return real_manifest(folder)

    monkeypatch.setattr(freeze_manifest, "file_manifest", manifest_then_race)
    with pytest.raises(FileExistsError):
        freeze_manifest.main([str(root), str(output)])
    assert output.read_text(encoding="utf-8") == "someone else"


@pytest.mark.parametrize(
    "answer",
    [
        pytest.param(f"{COMMIT}-dirty", id="dirty_tree"),
        pytest.param(None, id="no_git_at_all"),
    ],
)
def test_tree_without_a_clean_commit_is_refused_before_any_hashing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, answer: str | None
) -> None:
    def refuse(_folder: Path) -> None:
        raise AssertionError("hashed before the refusal")

    monkeypatch.setattr(freeze_manifest, "git_commit", lambda: answer)
    monkeypatch.setattr(freeze_manifest, "file_manifest", refuse)
    root = tree(tmp_path / "root", {"a": b"x"})
    output = tmp_path / "freeze.json"
    with pytest.raises(SystemExit, match="commit"):
        freeze_manifest.main([str(root), str(output)])
    assert not output.exists()


def test_script_offers_no_way_past_the_dirty_refusal(
    capsys: pytest.CaptureFixture[str],
) -> None:
    """The seam is for tests. An option would turn the refusal into a suggestion."""
    with pytest.raises(SystemExit):
        freeze_manifest.main(["--help"])
    help_text = capsys.readouterr().out
    assert not {"--allow-dirty", "--force", "--dirty"} & set(help_text.split())


def test_script_imports_no_table_reader() -> None:
    tree = ast.parse(Path(freeze_manifest.__file__).read_text(encoding="utf-8"))
    imported: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module)
        elif isinstance(node, ast.Import):
            imported.update(alias.name for alias in node.names)
    assert not imported & {"pandas", "pyarrow", "pyarrow.parquet"}


def test_it_uses_the_helper_write_report_uses() -> None:
    assert freeze_manifest.git_commit is platepu.io.report.git_commit


@pytest.mark.usefixtures("clean_tree")
@pytest.mark.parametrize(
    "where",
    [
        pytest.param("root/freeze.json", id="directly_inside"),
        pytest.param("root/sub/freeze.json", id="deep_inside"),
        pytest.param("elsewhere/../root/freeze.json", id="dotdot_into_it"),
        pytest.param("into_root/freeze.json", id="through_a_symlink"),
    ],
)
def test_output_inside_a_root_is_refused(tmp_path: Path, where: str) -> None:
    """The manifest would be part of what it describes, and differ by its own hash next time."""
    root = tree(tmp_path / "root", {"a": b"x", "sub/b": b"y"})
    (tmp_path / "elsewhere").mkdir()
    (tmp_path / "into_root").symlink_to(root)
    output = tmp_path / where
    with pytest.raises(SystemExit, match="inside"):
        freeze_manifest.main([str(root), str(output)])
    assert not (root / "freeze.json").exists()


@pytest.mark.usefixtures("clean_tree")
def test_output_inside_the_second_root_is_refused(tmp_path: Path) -> None:
    first = tree(tmp_path / "first", {"a": b"x"})
    second = tree(tmp_path / "second", {"b": b"y"})
    with pytest.raises(SystemExit, match="inside"):
        freeze_manifest.main([str(first), str(second), str(second / "freeze.json")])


@pytest.mark.usefixtures("clean_tree")
def test_output_inside_a_root_spelled_in_another_case_is_refused(
    tmp_path: Path,
) -> None:
    """macOS file systems ignore case, so comparing strings would miss this one."""
    root = tree(tmp_path / "root", {"a": b"x"})
    if not (tmp_path / "ROOT").exists():
        pytest.skip("this file system tells case apart")
    with pytest.raises(SystemExit, match="inside"):
        freeze_manifest.main([str(root), str(tmp_path / "ROOT" / "freeze.json")])


@pytest.mark.usefixtures("clean_tree")
def test_output_beside_a_root_with_the_same_prefix_is_allowed(tmp_path: Path) -> None:
    """``root_2`` starts with the string ``root`` and is not inside it."""
    root = tree(tmp_path / "root", {"a": b"x"})
    (tmp_path / "root_2").mkdir()
    output = tmp_path / "root_2" / "freeze.json"
    freeze_manifest.main([str(root), str(output)])
    assert output.exists()


@pytest.mark.usefixtures("clean_tree")
def test_output_in_a_missing_folder_is_refused_before_hashing(tmp_path: Path) -> None:
    """Better now than after hours of hashing."""
    root = tree(tmp_path / "root", {"a": b"x"})
    with pytest.raises(SystemExit, match="folder"):
        freeze_manifest.main([str(root), str(tmp_path / "nowhere" / "freeze.json")])


@pytest.mark.usefixtures("clean_tree")
@pytest.mark.parametrize(
    "second",
    [
        pytest.param("root", id="same_root_twice"),
        pytest.param("root/sub", id="one_inside_the_other"),
    ],
)
def test_overlapping_roots_are_refused(tmp_path: Path, second: str) -> None:
    """A file counted twice makes the grand total false."""
    root = tree(tmp_path / "root", {"sub/a": b"x"})
    output = tmp_path / "freeze.json"
    with pytest.raises(SystemExit, match="overlap"):
        freeze_manifest.main([str(root), str(tmp_path / second), str(output)])
    assert not output.exists()


@pytest.mark.usefixtures("clean_tree")
def test_missing_root_is_refused(tmp_path: Path) -> None:
    output = tmp_path / "freeze.json"
    with pytest.raises(SystemExit, match="nowhere"):
        freeze_manifest.main([str(tmp_path / "nowhere"), str(output)])
    assert not output.exists()


@pytest.mark.usefixtures("clean_tree")
def test_symlink_in_a_root_leaves_no_document(tmp_path: Path) -> None:
    root = tree(tmp_path / "root", {"a": b"x"})
    (root / "link").symlink_to(root / "a")
    output = tmp_path / "freeze.json"
    with pytest.raises(ValueError, match="link"):
        freeze_manifest.main([str(root), str(output)])
    assert not output.exists()


@pytest.mark.usefixtures("clean_tree")
def test_a_file_name_that_is_not_utf8_is_written_and_reads_back(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Linux allows such a name and APFS refuses it, so the entry is handed in, not made on disk.
    The cluster's tree must not crash the writer after hours of hashing."""
    name = os.fsdecode(b"bad\xff.bin")
    entry = FileEntry(name, 1, "0" * 64)
    monkeypatch.setattr(freeze_manifest, "file_manifest", lambda _root: [entry])
    root = tree(tmp_path / "root", {"a": b"x"})
    output = tmp_path / "freeze.json"
    freeze_manifest.main([str(root), str(output)])
    document = json.loads(output.read_text(encoding="utf-8"))
    assert document["roots"][0]["entries"][0]["path"] == name

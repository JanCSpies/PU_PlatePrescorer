"""Tests for how platepu.io is cut: the public names stay, and it stands below every stage."""

import ast
from pathlib import Path

import pytest

import platepu.io
from platepu.io import report

PACKAGE = Path(platepu.io.__file__).parent


def test_io_package_imports_no_pipeline_stage() -> None:
    """io sits below every stage (CLAUDE.md §5), so inside platepu it may import only itself."""
    imported: set[str] = set()
    for module in PACKAGE.glob("*.py"):
        for node in ast.walk(ast.parse(module.read_text(encoding="utf-8"))):
            if isinstance(node, ast.ImportFrom) and node.module:
                imported.add(node.module)
            elif isinstance(node, ast.Import):
                imported.update(alias.name for alias in node.names)
    ours = {name for name in imported if name.split(".")[0] == "platepu"}
    assert all(name.startswith("platepu.io") for name in ours), sorted(ours)


def test_git_commit_marks_a_dirty_tree(monkeypatch: pytest.MonkeyPatch) -> None:
    """The freeze refuses on this suffix, so the suffix itself is pinned."""
    answers = {"rev-parse": "abc123", "status": " M src/platepu/io/report.py"}
    monkeypatch.setattr(report, "_git", lambda _cwd, *args: answers[args[0]])
    assert report.git_commit() == "abc123-dirty"


def test_git_commit_of_a_clean_tree_is_the_bare_commit(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    answers = {"rev-parse": "abc123", "status": ""}
    monkeypatch.setattr(report, "_git", lambda _cwd, *args: answers[args[0]])
    assert report.git_commit() == "abc123"

"""Tests for scripts/hooks/pre-commit, in a throwaway git repository under tmp_path.

Most tests run the hook directly with this interpreter, as ``git`` would run it from the top of the
repository. One test goes through a real ``git commit``. No test uses ``git config``: settings are
passed with ``-c``, so nothing can reach a real repository.
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).parents[1]
HOOK = REPO / "scripts" / "hooks" / "pre-commit"
LIMIT = 100_000


def clean_environment() -> dict[str, str]:
    """No GIT_DIR or GIT_INDEX_FILE from a surrounding hook may point these tests at the real repo."""
    return {
        name: value for name, value in os.environ.items() if not name.startswith("GIT_")
    }


def git(repo: Path, *args: str) -> None:
    subprocess.run(
        [
            "git",
            "-c",
            "user.name=t",
            "-c",
            "user.email=t@t",
            "-c",
            "commit.gpgsign=false",
            *args,
        ],
        cwd=repo,
        env=clean_environment(),
        check=True,
        capture_output=True,
    )


def run_hook(repo: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(HOOK)],
        cwd=repo,
        env=clean_environment(),
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    git(tmp_path, "init", "--quiet", "--template=")
    return tmp_path


def stage(repo: Path, name: str, content: bytes = b"x") -> None:
    """Stage with -f, as a commit that gets past .gitignore would have to."""
    path = repo / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    git(repo, "add", "-f", "--", name)


BLOCKED = [
    "data.csv",
    "deep/er/data.csv",
    "data.parquet",
    "src/platepu/data.parquet",
    "data.tsv",
    "library.smi",
    "DATA.CSV",
    "data.Parquet",
    "archive.csv.gz",
    "archive.csv.gz.zst",
    "library.smi.zst",
    "workbook.xlsx",
    "plot.png",
    "docs/plot.jpg",
    "photo.jpeg",
    "figure.svg",
    "figure.gif",
    "scan.tif",
    "paper.pdf",
    "run.log",
    "explore.ipynb",
    "model.cbm",
    "model.joblib",
    "model.pt",
    "model.pth",
    "model.pkl",
    "model.ckpt",
    "model.onnx",
    "private/notes.md",
    "a/b/private/notes.md",
    "Private/notes.md",
    "scratch/try.py",
    "a/scratch/try.py",
    ".venv/bin/python",
    "src/__pycache__/x.pyc",
    ".DS_Store",
    # The exception in .gitignore is one level, at the top of the repository, and parquet only.
    "tests/data/sub/fixture.parquet",
    "other/tests/data/fixture.parquet",
    "tests/data/fixture.csv",
    "tests/data/fixture.png",
    "tests/data/fixture.PARQUET",
    "tests/data/fixture.parquet.gz",
    "tests/data/private/fixture.parquet",
    "Tests/data/fixture.parquet",
]


def test_forbidden_paths_are_blocked_and_named(repo: Path) -> None:
    """Together in one repo, since the hook names every offender. Case variants are apart below."""
    names = [name for name in BLOCKED if name == name.lower()]
    for name in names:
        stage(repo, name)
    result = run_hook(repo)
    assert result.returncode != 0
    for name in names:
        assert name in result.stderr


@pytest.mark.parametrize("name", [name for name in BLOCKED if name != name.lower()])
def test_forbidden_path_in_another_case_is_blocked(repo: Path, name: str) -> None:
    """Apart, because these collide with their lower-case spelling on a macOS file system."""
    stage(repo, name)
    result = run_hook(repo)
    assert result.returncode != 0
    assert name in result.stderr


PASSES = [
    "src/platepu/io/manifest.py",
    "README.md",
    "uv.lock",
    "configs/classes/amide_coupling.yml",
    "tests/data/fixture.parquet",
    "docs/private_notes.md",
    "docs/scratchpad.md",
    "docs/parquet.md",
    "scripts/counts/count_csv_rows.py",
    "src/platepu/logging.py",
    "private",
    "catalog.txt",
]


def test_allowed_paths_pass(repo: Path) -> None:
    """Names that merely contain a forbidden word are not forbidden."""
    for name in PASSES:
        stage(repo, name)
    result = run_hook(repo)
    assert result.returncode == 0, result.stderr


def test_every_offender_is_named_not_only_the_first(repo: Path) -> None:
    stage(repo, "one.csv")
    stage(repo, "two.png")
    stage(repo, "fine.py")
    result = run_hook(repo)
    assert "one.csv" in result.stderr
    assert "two.png" in result.stderr
    assert "fine.py" not in result.stderr


def test_nothing_staged_passes(repo: Path) -> None:
    assert run_hook(repo).returncode == 0


def test_odd_file_names_are_still_caught(repo: Path) -> None:
    """Without -z, git quotes these names and the closing quote hides the suffix."""
    names = [
        "two words.csv",
        "two\nlines.csv",
        'quote".csv',
        "podatki_č.csv",
        "tab\there.csv",
    ]
    for name in names:
        stage(repo, name)
    result = run_hook(repo)
    assert result.returncode != 0
    for name in names:
        assert repr(name) in result.stderr or name in result.stderr


def test_odd_but_allowed_file_name_passes(repo: Path) -> None:
    stage(repo, "two words\nand č.md")
    assert run_hook(repo).returncode == 0


def test_file_name_with_a_newline_cannot_forge_a_clean_line(repo: Path) -> None:
    """The name is printed escaped, so it stays one line of the message."""
    stage(repo, "x.csv\nno problem here.csv")
    result = run_hook(repo)
    assert result.returncode != 0
    assert "\nno problem here" not in result.stderr


# --- Size of fixtures. ----------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name",
    ["tests/data/fixture.parquet", "tests/data/notes.txt", "tests/data/sub/notes.txt"],
)
def test_file_over_the_limit_under_tests_data_is_blocked(repo: Path, name: str) -> None:
    stage(repo, name, b"x" * (LIMIT + 1))
    result = run_hook(repo)
    assert result.returncode != 0
    assert name in result.stderr
    assert "100 KB" in result.stderr


def test_file_exactly_at_the_limit_passes(repo: Path) -> None:
    stage(repo, "tests/data/fixture.parquet", b"x" * LIMIT)
    assert run_hook(repo).returncode == 0


def test_large_file_elsewhere_is_not_this_rule(repo: Path) -> None:
    stage(repo, "docs/long.md", b"x" * (LIMIT + 1))
    assert run_hook(repo).returncode == 0


def test_size_is_of_the_staged_bytes_not_the_working_copy(repo: Path) -> None:
    """What is committed is the blob. A file shrunk after `git add` is still too large."""
    stage(repo, "tests/data/fixture.parquet", b"x" * (LIMIT + 1))
    (repo / "tests/data/fixture.parquet").write_bytes(b"x")
    assert run_hook(repo).returncode != 0


def test_small_staged_blob_passes_when_the_working_copy_grew(repo: Path) -> None:
    stage(repo, "tests/data/fixture.parquet", b"x")
    (repo / "tests/data/fixture.parquet").write_bytes(b"x" * (LIMIT + 1))
    assert run_hook(repo).returncode == 0


def test_file_deleted_from_disk_after_staging_is_still_judged(repo: Path) -> None:
    stage(repo, "tests/data/fixture.parquet", b"x" * (LIMIT + 1))
    (repo / "tests/data/fixture.parquet").unlink()
    assert run_hook(repo).returncode != 0


# --- What leaves the repository is not what enters it. --------------------------------------------


def test_removing_a_forbidden_file_is_allowed(repo: Path) -> None:
    """Taking data out must not be blocked by the rule that says it should not be there."""
    stage(repo, "leaked.csv")
    git(repo, "commit", "--quiet", "--no-verify", "-m", "leak")
    git(repo, "rm", "--quiet", "--", "leaked.csv")
    assert run_hook(repo).returncode == 0


def test_rename_onto_a_forbidden_name_is_blocked(repo: Path) -> None:
    stage(repo, "notes.txt", b"same content\n" * 50)
    git(repo, "commit", "--quiet", "--no-verify", "-m", "notes")
    git(repo, "mv", "notes.txt", "notes.csv")
    result = run_hook(repo)
    assert result.returncode != 0
    assert "notes.csv" in result.stderr


def test_rename_away_from_a_forbidden_name_is_allowed(repo: Path) -> None:
    stage(repo, "notes.csv", b"same content\n" * 50)
    git(repo, "commit", "--quiet", "--no-verify", "-m", "leak")
    git(repo, "mv", "notes.csv", "notes.txt")
    assert run_hook(repo).returncode == 0


def test_change_to_a_committed_forbidden_file_is_blocked(repo: Path) -> None:
    stage(repo, "leaked.csv")
    git(repo, "commit", "--quiet", "--no-verify", "-m", "leak")
    stage(repo, "leaked.csv", b"y")
    assert run_hook(repo).returncode != 0


def test_real_git_commit_is_stopped_by_the_hook(
    repo: Path, tmp_path_factory: pytest.TempPathFactory
) -> None:
    """The whole path, with the index file git really hands a hook. The file in scripts/hooks/ is
    not touched: a wrapper in tmp_path, created executable, calls it. ``-c core.hooksPath`` is one
    command's setting and writes nothing to any config."""
    hooks = tmp_path_factory.mktemp("hooks")
    descriptor = os.open(hooks / "pre-commit", os.O_CREAT | os.O_WRONLY, 0o755)
    with os.fdopen(descriptor, "w") as wrapper:
        wrapper.write(f'#!/bin/sh\nexec "{sys.executable}" "{HOOK}"\n')
    with_hook = ("-c", f"core.hooksPath={hooks}")

    stage(repo, "fine.py")
    git(repo, *with_hook, "commit", "--quiet", "-m", "allowed")

    stage(repo, "data.csv")
    with pytest.raises(subprocess.CalledProcessError) as error:
        git(repo, *with_hook, "commit", "--quiet", "-m", "blocked")
    assert b"data.csv" in error.value.stderr

    # `commit -a` hands the hook a temporary index, which only the environment points at.
    git(repo, "rm", "--quiet", "--cached", "--", "data.csv")
    (repo / "data.csv").unlink()
    stage(repo, "tracked.txt")
    git(repo, *with_hook, "commit", "--quiet", "-m", "tracked")
    (repo / "tracked.txt").write_bytes(b"changed")
    stage(repo, "late.csv")
    with pytest.raises(subprocess.CalledProcessError) as error:
        git(repo, *with_hook, "commit", "-a", "--quiet", "-m", "all")
    assert b"late.csv" in error.value.stderr


def test_hook_needs_nothing_outside_the_standard_library() -> None:
    """It runs under whatever python3 the machine has, before any environment exists."""
    source = HOOK.read_text(encoding="utf-8")
    assert source.startswith("#!/usr/bin/env python3\n")
    assert "platepu" not in source
    result = subprocess.run(
        [
            sys.executable,
            "-I",
            "-S",
            "-c",
            f"import runpy; runpy.run_path({str(HOOK)!r}, run_name='check')",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr


def test_every_file_this_repository_tracks_passes(tmp_path: Path) -> None:
    """The hook must not stop an ordinary edit to something already here, such as a fixture."""
    listed = subprocess.run(
        ["git", "ls-files", "-z"],
        cwd=REPO,
        env=clean_environment(),
        capture_output=True,
        check=True,
    ).stdout
    names = [
        name for name in listed.decode("utf-8", "surrogateescape").split("\0") if name
    ]
    assert names
    git(tmp_path, "init", "--quiet", "--template=")
    for name in names:
        source = REPO / name
        if source.is_file() and not source.is_symlink():
            target = tmp_path / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(source.read_bytes())
    git(tmp_path, "add", "-f", ".")
    result = run_hook(tmp_path)
    assert result.returncode == 0, result.stderr


def test_hook_file_is_executable() -> None:
    """Git silently skips a hook without the execute bit, which would look like a passing check."""
    assert HOOK.stat().st_mode & 0o111

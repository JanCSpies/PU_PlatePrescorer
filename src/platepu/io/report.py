"""The stage report: the counts a stage gives, plus the provenance that makes them checkable."""

import hashlib
import json
import subprocess
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

PACKAGES = ("platepu", "rdkit", "reaction-utils", "pandas", "pyarrow")


def write_report(
    path: Path, report: Mapping[str, object], configs: Sequence[Path] = ()
) -> None:
    """Write the stage report: the given counts plus git commit, versions, time and config hashes."""
    full = {
        **report,
        "configs": {str(config): sha256(config) for config in configs},
        "git_commit": git_commit(),
        "versions": {name: _version(name) for name in PACKAGES},
        "written_at": datetime.now(UTC).isoformat(timespec="seconds"),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    # Written under another name and renamed: a run killed mid-write never leaves a truncated
    # report, which stages that use a report as "finished" (stage 4 parts) would misread.
    partial = path.with_name(path.name + ".partial")
    partial.write_text(
        json.dumps(full, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    partial.replace(path)


def sha256(path: Path) -> str:
    """Hash of a file's bytes, so a report says exactly which config produced it.

    Public because a stage that stamps the hash on its own rows needs the same function the report
    uses: the stage S2 scripts write it into a ``config_sha256`` column, and the deleted
    ``scripts/score_baselines.py`` had its own copy of this line until 2026-10-22.
    """
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git_commit() -> str | None:
    """The current commit, with ``-dirty`` when the working tree has changes; None outside git."""
    here = Path(__file__).parent
    try:
        commit = _git(here, "rev-parse", "HEAD")
        dirty = _git(here, "status", "--porcelain")
    except (OSError, subprocess.CalledProcessError):
        return None
    return f"{commit}-dirty" if dirty else commit


def _git(cwd: Path, *args: str) -> str:
    """Run one git command and return its stripped output."""
    result = subprocess.run(
        ["git", *args], cwd=cwd, capture_output=True, text=True, check=True
    )
    return result.stdout.strip()


def _version(package: str) -> str | None:
    """Installed version of a package, or None when it is not installed."""
    try:
        return version(package)
    except PackageNotFoundError:
        return None

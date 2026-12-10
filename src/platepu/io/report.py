"""The stage report: the counts a stage gives, plus the provenance that makes them checkable."""

import hashlib
import json
import subprocess
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

import yaml

PACKAGES = (
    "platepu",
    "rdkit",
    "reaction-utils",
    "pandas",
    "pyarrow",
    "numpy",
    "scikit-learn",
    "scipy",
)


def write_report(
    path: Path, report: Mapping[str, object], configs: Sequence[Path] = ()
) -> None:
    """Write the stage report: the given counts plus git commit, code hash, versions, time and
    config hashes."""
    full = {
        **report,
        "configs": {str(config): sha256(config) for config in configs},
        "git_commit": git_commit(),
        "code_sha256": code_sha256(),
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
    """Hash of a file's bytes, so a report says exactly which config and which inputs produced it."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def config_digest(path: Path) -> str:
    """Hash of a YAML config's parsed content: a comment or a reflow does not change it.

    Used where a stage checks that an earlier one ran under the same chemistry (stage F's class
    rule): the bytes would also change with a comment and force a rebuild for nothing.
    """
    content = yaml.safe_load(path.read_text(encoding="utf-8"))
    canonical = json.dumps(
        content, sort_keys=True, separators=(",", ":"), ensure_ascii=False
    )
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def code_sha256() -> str:
    """One hash over every ``.py`` file of ``src/platepu`` and ``scripts``, path and bytes.

    The commit says which code ran only where the run is a git checkout; the copy on the cluster
    is not one. This hash is the same for the same code anywhere, so a report written there can be
    matched to a commit afterwards.
    """
    root = Path(__file__).parents[3]
    files = [
        path
        for folder in (root / "src" / "platepu", root / "scripts")
        for path in sorted(folder.rglob("*.py"))
        if not path.name.startswith(".")  # macOS ``._`` copies are not code
    ]
    if not files:
        raise ValueError(f"no code under {root}: the code hash would describe nothing")
    digest = hashlib.sha256()
    for path in files:
        digest.update(path.relative_to(root).as_posix().encode("utf-8") + b"\0")
        digest.update(path.read_bytes() + b"\0")
    return digest.hexdigest()


def vouched_report(path: Path, stage: str) -> dict[str, Any]:
    """The report beside a table, once it vouches for the table's bytes.

    Every stage after the features hands its table to the next one, and the report is what says
    which run wrote it. A table replaced, or a run that died between table and report, leaves the
    two disagreeing; reading on would mix two runs without a word.

    Args:
        path: The table.
        stage: The stage that writes it, for the message: what to re-run.

    Raises:
        ValueError: the table or its report is missing or unreadable, or the report's
            ``table_sha256`` is not the hash of the table.
    """
    report_file = path.with_suffix(".report.json")
    try:
        report: dict[str, Any] = json.loads(report_file.read_text(encoding="utf-8"))
        recorded, actual = report["table_sha256"], sha256(path)
    except (OSError, json.JSONDecodeError, TypeError, KeyError) as error:
        raise ValueError(
            f"{path} has no report that vouches for it ({error!r}); re-run {stage}"
        ) from error
    if recorded != actual:
        raise ValueError(
            f"{path} is not the table its report describes; re-run {stage}"
        )
    return report


def check_same_inputs(
    report: Mapping[str, Any], inputs: Mapping[str, Path], stage: str
) -> None:
    """Refuse files that are not the ones an earlier stage recorded in ``inputs_sha256``.

    Raises:
        ValueError: a file's hash is missing from the report or differs from it.
    """
    recorded = report.get("inputs_sha256", {})
    differing = sorted(
        name for name, path in inputs.items() if recorded.get(name) != sha256(path)
    )
    if differing:
        raise ValueError(
            f"{differing} changed since {stage} ran, or {stage} never recorded them: "
            f"{ {name: str(inputs[name]) for name in differing} }; re-run {stage}"
        )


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

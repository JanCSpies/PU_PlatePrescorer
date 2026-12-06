"""Safeguards of a stage that runs as one SLURM task per part (stages 4 to 6, ADR 043)."""

import contextlib
import fcntl
import json
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from platepu.io.report import sha256

PART_GLOB = "part-[0-9][0-9][0-9][0-9][0-9].parquet"


def rejected_path(part: Path) -> Path:
    """The rejected-rows file of a part."""
    return part.with_suffix(".rejected.parquet")


def report_path(part: Path) -> Path:
    """The report of a part; it is written last and marks a finished task."""
    return part.with_suffix(".report.json")


@contextlib.contextmanager
def one_writer(folder: Path, task: int) -> Iterator[None]:
    """Hold ``part-IIIII.lock`` for the task's run, so two copies never write one part.

    Seen 2026-11-19: ``srun`` without ``-n 1`` started the same task twice. ``flock`` is released
    when the process ends, so a killed task never blocks its retry; the file itself may stay.

    Raises:
        RuntimeError: if another process holds the lock.
    """
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / f"part-{task:05d}.lock").open("w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError(f"task {task} is already running elsewhere") from error
        yield


def discard_unfinished(part: Path) -> None:
    """Stop if the task finished before; drop what a task killed after the rename left behind.

    The part is renamed into place before its rejects and report are written, so a part without
    a report comes from a task SLURM killed in between; it is discarded and the task runs again.

    Raises:
        FileExistsError: if the part and its report both exist.
    """
    if not part.exists():  # an orphan report must not mark the next attempt as finished
        report_path(part).unlink(missing_ok=True)
        rejected_path(part).unlink(missing_ok=True)
        return
    if report_path(part).exists():
        raise FileExistsError(
            f"{part} is finished; delete it and its report to run it again"
        )
    part.unlink()
    rejected_path(part).unlink(missing_ok=True)


def file_identity(path: Path) -> dict[str, int]:
    """Rows, bytes and modification time of a parquet file: a rerun changes them."""
    stat = path.stat()
    rows = pq.ParquetFile(path).metadata.num_rows
    return {"rows": rows, "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def input_state(
    source: Path, config_paths: Sequence[Path]
) -> tuple[dict[str, int], dict[str, str]]:
    """Identity of a task's input part and the content hash of its configs.

    A task takes this before it reads and again before it writes: if the two differ, the input or
    a config changed while the task ran, and its report would name inputs the results did not
    come from.
    """
    return file_identity(source), {str(path): sha256(path) for path in config_paths}


def checked_parts(folder: Path, check_command: str) -> list[Path]:
    """The parts of an earlier stage, after comparing them with the report its ``--check`` wrote.

    A stage that reads parts has no other way to know they are all there: a part that is missing,
    or was written again after the check, would otherwise only show as fewer rows.

    Args:
        folder: The earlier stage's part folder, e.g. ``<root>/reactions/4_clean``; its check
            report is ``4_clean.report.json`` beside the folder.
        check_command: What to run when the report is missing, e.g. ``"clean.py --check"``.

    Raises:
        ValueError: if that report is missing or its part or row count differs from the folder.
    """
    report = folder.with_name(f"{folder.name}.report.json")
    if not report.exists():
        raise ValueError(f"{report.name} is missing; run {check_command} first")
    counts = json.loads(report.read_text(encoding="utf-8"))
    parts = sorted(folder.glob(PART_GLOB))
    rows = sum(file_identity(part)["rows"] for part in parts)
    if (len(parts), rows) != (counts["n_parts"], counts["rows_out"]):
        raise ValueError(
            f"{folder.name} holds {len(parts)} parts and {rows:,} rows; its report says "
            f"{counts['n_parts']} and {counts['rows_out']:,}"
        )
    return parts


def sum_counts(counts: Iterable[Mapping[str, int]]) -> dict[str, int]:
    """Add up the ``{name: count}`` dictionaries of the part reports, names sorted."""
    total: Counter[str] = Counter()
    for one in counts:
        total.update(one)
    return dict(sorted(total.items()))


def common_configs(
    parts: Sequence[Path],
    identity_key: str,
    input_name: str,
    expected_identity: Callable[[Path], dict[str, int]],
) -> dict[str, str]:
    """The one config set every finished part names, after checking each part's input.

    Args:
        parts: The finished parts.
        identity_key: Report key holding the identity of the part's input.
        input_name: The input's name in error messages, e.g. ``"3_mapped"``.
        expected_identity: The current identity of a part's input.

    Raises:
        ValueError: if a part has no report, names no config, names another config than the
            others, or was made from another input.
    """
    distinct = set()
    configs: dict[str, str] = {}
    for part in parts:
        if not report_path(part).exists():
            raise ValueError(f"{part.name} has no report; its task did not finish")
        report = json.loads(report_path(part).read_text(encoding="utf-8"))
        configs = report["configs"]
        if not configs:
            raise ValueError(f"{part.name}'s report names no config")
        if report.get(identity_key) != expected_identity(part):
            raise ValueError(f"{part.name} was made from another {input_name}")
        distinct.add(json.dumps(configs, sort_keys=True))
    if len(distinct) > 1:
        raise ValueError(f"the parts were made with {len(distinct)} different configs")
    return configs


def same_hashes(
    found: pa.ChunkedArray, expected: pa.ChunkedArray, n_parts: int, input_name: str
) -> None:
    """Both hold the same hashes, each once.

    Raises:
        ValueError: if the input repeats a hash, a hash is found twice, or one is missing.
    """
    if pc.count_distinct(expected).as_py() != len(expected):
        raise ValueError(f"{input_name} holds a hash twice; its hashes must be unique")
    if pc.count_distinct(found).as_py() != len(found):
        raise ValueError("a hash is in more than one part or table (twice)")
    covered = pc.all(pc.is_in(expected, value_set=pc.unique(found))).as_py()
    if len(found) != len(expected) or not covered:
        raise ValueError(
            f"the {n_parts} parts hold {len(found):,} of {len(expected):,} reactions; "
            "a task is missing or incomplete"
        )

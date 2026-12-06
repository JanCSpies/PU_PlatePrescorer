"""Stage 4, clean: rxnutils actions (configs/clean.yml) on mapped reactions.

One SLURM array task cleans rows ``[I*rows, (I+1)*rows)`` of ``reactions/3_mapped.parquet`` into
``reactions/4_clean/part-IIIII.*`` (ADR 043); ``--check`` then confirms the parts cover every
reaction once and sums them into ``reactions/4_clean.report.json``.

Usage:
    uv run python scripts/clean.py --reactions ROOT --task I [--rows 100000]
    uv run python scripts/clean.py --reactions ROOT --check
"""

import argparse
import time
from collections import Counter
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq
from rxnutils.pipeline.base import global_apply

from platepu.io import (
    PART_GLOB,
    REJECTED_SCHEMA,
    common_configs,
    discard_unfinished,
    file_identity,
    one_writer,
    rejected_path,
    same_hashes,
    write_parts,
    write_report,
)
from platepu.reactions.clean import CLEAN_SCHEMA, clean_table, load_pipeline

# Rows cleaned at a time: about 0.5 GB and 5-6 minutes on one core (measured 2026-11-19).
BATCH_ROWS = 20_000


def main(argv: Sequence[str] | None = None) -> None:
    """Run one array task, or the check that follows all of them."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reactions", type=Path, required=True, help="output root")
    parser.add_argument("--task", type=int, help="array task: which row range to clean")
    parser.add_argument("--rows", type=int, default=100_000, help="rows per task")
    parser.add_argument("--check", action="store_true", help="sum the parts")
    parser.add_argument("--pipeline", type=Path, default=Path("configs/clean.yml"))
    args = parser.parse_args(argv)

    if args.check:
        _check(args.reactions)
    elif args.task is None:
        parser.error("--reactions needs --task I or --check")
    elif args.task < 0 or args.rows < 1:
        parser.error("--task must be >= 0 and --rows >= 1")
    else:
        with one_writer(args.reactions / "reactions" / "4_clean", args.task):
            _task(args.reactions, args.task, args.rows, args.pipeline)


def _task(root: Path, task: int, rows: int, pipeline_path: Path) -> None:
    """Clean one row range of ``reactions/3_mapped`` into ``reactions/4_clean/part-IIIII``."""
    start = time.perf_counter()
    folder = root / "reactions" / "4_clean"
    part = folder / f"part-{task:05d}.parquet"
    discard_unfinished(part)
    # rxnutils' default (swifter) spreads one apply over every core of the node; a task has one.
    global_apply.max_workers = 1
    pipeline = load_pipeline(pipeline_path)
    stage3_path = root / "reactions" / "3_mapped.parquet"
    stage3 = pq.ParquetFile(stage3_path)
    tables = _row_range(stage3, task * rows, (task + 1) * rows)
    rejected: list[pa.Table] = []
    rows_in = 0

    def kept_tables() -> Iterator[pa.Table]:
        nonlocal rows_in
        for table in tables:
            kept, batch_rejected = clean_table(table, pipeline)
            rejected.append(batch_rejected)
            rows_in += table.num_rows
            seconds = round(time.perf_counter() - start)
            print(f"task {task}: {rows_in:,} rows cleaned, {seconds} s", flush=True)
            yield kept

    rows_out = write_parts(kept_tables(), part, CLEAN_SCHEMA)
    rejected_table = pa.concat_tables([REJECTED_SCHEMA.empty_table(), *rejected])
    write_parts([rejected_table], rejected_path(part), REJECTED_SCHEMA)
    # Written last: the report is the mark of a finished task (see discard_unfinished).
    _report(
        folder / f"part-{task:05d}.report.json",
        {
            "task": task,
            "rows_in": rows_in,
            "rows_out": rows_out,
            "stage3": file_identity(stage3_path),
        },
        rejected_table,
        pipeline_path,
        start,
    )
    print(f"{part.name}: {rows_out:,} clean, {rejected_table.num_rows:,} rejected")


def _row_range(source: pq.ParquetFile, first: int, stop: int) -> Iterator[pa.Table]:
    """Rows ``[first, stop)`` of ``rsmi_hash, mapped_rsmi``, in tables of at most ``BATCH_ROWS``.

    Row groups wholly before the range are skipped from the footer's row counts, so a late task
    does not read the 10 M rows before its own from the shared disk.
    """
    group_end = 0
    for group in range(source.num_row_groups):
        offset = group_end
        group_end += source.metadata.row_group(group).num_rows
        if group_end <= first:
            continue
        if offset >= stop:
            return
        for batch in source.iter_batches(
            batch_size=BATCH_ROWS,
            row_groups=[group],
            columns=["rsmi_hash", "mapped_rsmi"],
        ):
            low, high = max(first - offset, 0), min(stop - offset, batch.num_rows)
            offset += batch.num_rows
            if low < high:
                yield pa.Table.from_batches([batch.slice(low, high - low)])


def _check(root: Path) -> None:
    """Every hash of ``3_mapped`` is in exactly one finished part of this ``3_mapped``, one config.

    A failed check removes an earlier success report, so none survives for changed parts.
    """
    folder = root / "reactions" / "4_clean"
    report_path = root / "reactions" / "4_clean.report.json"
    report_path.unlink(missing_ok=True)
    stage3_path = root / "reactions" / "3_mapped.parquet"
    parts = sorted(folder.glob(PART_GLOB))
    stage3 = file_identity(stage3_path)
    configs = common_configs(parts, "stage3", "3_mapped", lambda _: stage3)
    kept = [pq.read_table(p, columns=["rsmi_hash"])["rsmi_hash"] for p in parts]
    rejected = pa.concat_tables(
        [REJECTED_SCHEMA.empty_table()]
        + [pq.read_table(rejected_path(p)) for p in parts]
    )
    found = pa.chunked_array([*kept, rejected["record_id"]], type=pa.string())
    expected = pq.read_table(stage3_path, columns=["rsmi_hash"])["rsmi_hash"]
    same_hashes(found, expected, len(parts), "3_mapped")
    rows_out = sum(len(column) for column in kept)
    report = {
        "stage": "clean",
        "rows_in": len(expected),
        "rows_out": rows_out,
        "n_parts": len(parts),
        "rejected": dict(Counter(rejected["reason"].to_pylist())),
        "part_configs": configs,
    }
    write_report(report_path, report)
    print(
        f"4_clean: {rows_out:,} clean, {rejected.num_rows:,} rejected in {len(parts)} parts"
    )


def _report(
    path: Path,
    counts: dict[str, Any],
    rejected: pa.Table,
    pipeline_path: Path,
    start: float,
) -> None:
    """One task's report: the counts, the rejects by reason, and how long the task took."""
    report = {"stage": "clean", **counts}
    report["rejected"] = dict(Counter(rejected["reason"].to_pylist()))
    report["seconds"] = round(time.perf_counter() - start, 1)
    write_report(path, report, configs=[pipeline_path])


if __name__ == "__main__":
    main()

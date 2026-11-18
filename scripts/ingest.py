"""Stage 1, ingest: read one source file into the common record table (docs/design/rebuild.md).

Writes ``1_records.parquet``, ``1_records.rejected.parquet`` and ``1_records.report.json`` to
``<root>/<source>/`` (Pistachio and Chemlex: ``<root>/private/<source>/``, a layout kept by ADR 040).
An adapter yields its records in parts (Pistachio: one per tar member, because 22 M records do not
fit in memory); a whole-file adapter is the one-part case. Parts are appended to one table.

Usage:
    uv run python scripts/ingest.py SOURCE INPUT ROOT
    uv run python scripts/ingest.py orderly .../orderly_condition_train.parquet .../Datasets/derived
"""

import argparse
import functools
import time
from collections import Counter
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path

import pyarrow.parquet as pq

from platepu.ingest.chemlex import read_chemlex
from platepu.ingest.choriso import read_choriso
from platepu.ingest.journals import iter_journals
from platepu.ingest.orderly import read_orderly
from platepu.ingest.pistachio import iter_pistachio
from platepu.ingest.record import (
    RECORD_SCHEMA,
    Part,
    RejectedRow,
    records_to_table,
    rejected_to_table,
)
from platepu.ingest.uspto import read_uspto
from platepu.io import source_dir, write_report, write_table

Adapter = Callable[[Path], Iterable[Part]]


def _one_part(read: Callable[[Path], Part]) -> Adapter:
    """Wrap a whole-file adapter so it yields its result as one part."""

    def adapter(path: Path) -> Iterable[Part]:
        return [read(path)]

    return adapter


# The only source-specific part of the pipeline (ADR 002): one reader per source.
ADAPTERS: dict[str, Adapter] = {
    "orderly": _one_part(read_orderly),
    "chemlex": _one_part(read_chemlex),
    "uspto_grants": _one_part(functools.partial(read_uspto, source="uspto_grants")),
    "uspto_applications": _one_part(
        functools.partial(read_uspto, source="uspto_applications")
    ),
    "choriso": _one_part(read_choriso),
    "pistachio": iter_pistachio,
    "journals": iter_journals,
}


def main(argv: Sequence[str] | None = None) -> None:
    """Read the source, then write the record table, the rejected rows and the report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", choices=sorted(ADAPTERS))
    parser.add_argument("input", type=Path, help="the source file, read in place")
    parser.add_argument("root", type=Path, help="output root, e.g. Datasets/derived")
    args = parser.parse_args(argv)

    start = time.perf_counter()
    out = source_dir(args.root, args.source)
    n_records, rejected = write_records(
        ADAPTERS[args.source](args.input), out / "1_records.parquet"
    )
    write_table(
        rejected_to_table(rejected), out / "1_records.rejected.parquet", root=args.root
    )
    stat = args.input.stat()
    write_report(
        out / "1_records.report.json",
        {
            "stage": "ingest",
            "source": args.source,
            "input": str(args.input),
            "input_bytes": stat.st_size,
            "input_modified": stat.st_mtime,
            "rows_out": n_records,
            "rejected": dict(Counter(row.reason for row in rejected)),
            "seconds": round(time.perf_counter() - start, 1),
        },
    )
    print(f"{args.source}: {n_records:,} records, {len(rejected):,} rejected -> {out}")


def write_records(parts: Iterable[Part], path: Path) -> tuple[int, list[RejectedRow]]:
    """Append each part's records to one parquet file; return the record count and all rejects.

    The table is written to ``<name>.partial`` and renamed only when every part is read, so a
    run that stops halfway leaves no table that looks complete. Rejected rows are few (none in
    the full corpora so far), so they are kept in memory.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    n_records = 0
    rejected: list[RejectedRow] = []
    with pq.ParquetWriter(partial, RECORD_SCHEMA) as writer:
        for part_records, part_rejected in parts:
            writer.write_table(records_to_table(part_records))
            n_records += len(part_records)
            rejected.extend(part_rejected)
    partial.replace(path)
    return n_records, rejected


if __name__ == "__main__":
    main()

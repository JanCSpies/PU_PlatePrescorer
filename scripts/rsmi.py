"""Stage 2, rsmi: one canonical unmapped reaction SMILES and hash per record (docs/design/rebuild.md).

Reads ``1_records.parquet`` and writes ``2_rsmi.parquet``, ``2_rsmi.rejected.parquet`` and
``2_rsmi.report.json`` in the source's folder. The records are read in batches of ``BATCH_ROWS``
(a whole Pistachio table would need about 150 GB), each batch with a fresh molecule cache; with
``--workers N`` the batches run in N processes, and the output keeps the input order.

Usage:
    uv run python scripts/rsmi.py SOURCE ROOT [--workers N]
"""

import argparse
import multiprocessing
import time
from collections import Counter
from collections.abc import Iterator, Sequence
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from platepu.io import (
    REJECTED_SCHEMA,
    source_dir,
    write_parts,
    write_report,
    write_table,
)
from platepu.reactions.smiles import RSMI_SCHEMA, rsmi_table

# Rows per batch: about 2 GB per process, measured on Pistachio on 2026-11-18.
BATCH_ROWS = 200_000


def main(argv: Sequence[str] | None = None) -> None:
    """Read the source's records in batches, build the reaction strings and write the stage files."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", help="source name, e.g. orderly")
    parser.add_argument("root", type=Path, help="output root, e.g. Datasets/derived")
    parser.add_argument("--workers", type=int, default=1, help="processes (default 1)")
    args = parser.parse_args(argv)

    start = time.perf_counter()
    folder = source_dir(args.root, args.source)
    records = pq.ParquetFile(folder / "1_records.parquet")
    rejected: list[pa.Table] = []
    with multiprocessing.Pool(args.workers) as pool:
        results = pool.imap(_rsmi_batch, records.iter_batches(batch_size=BATCH_ROWS))
        rows_out = write_parts(
            _keep_rejected(results, rejected), folder / "2_rsmi.parquet", RSMI_SCHEMA
        )
    rejected_table = pa.concat_tables(rejected or [REJECTED_SCHEMA.empty_table()])
    write_table(rejected_table, folder / "2_rsmi.rejected.parquet", root=args.root)
    hashes = pq.read_table(folder / "2_rsmi.parquet", columns=["rsmi_hash"])[
        "rsmi_hash"
    ]
    write_report(
        folder / "2_rsmi.report.json",
        {
            "stage": "rsmi",
            "source": args.source,
            "rows_in": records.metadata.num_rows,
            "rows_out": rows_out,
            "unique_reactions": pc.count_distinct(hashes).as_py(),
            "rejected": dict(Counter(rejected_table["reason"].to_pylist())),
            "workers": args.workers,
            "seconds": round(time.perf_counter() - start, 1),
        },
    )
    print(
        f"{args.source}: {rows_out:,} reactions, {rejected_table.num_rows:,} rejected"
    )


def _rsmi_batch(batch: pa.RecordBatch) -> tuple[pa.Table, pa.Table]:
    """Stage 2 for one batch of records; a module-level function so worker processes can run it."""
    return rsmi_table(pa.Table.from_batches([batch]))


def _keep_rejected(
    results: Iterator[tuple[pa.Table, pa.Table]], rejected: list[pa.Table]
) -> Iterator[pa.Table]:
    """Pass each batch's reaction table on to the writer and collect its rejected rows.

    Prints one line per batch, so a stalled run (for example a worker killed for memory, which
    makes ``Pool.imap`` wait forever) shows in the log as a line that stops coming.
    """
    start = time.perf_counter()
    for index, (table, batch_rejected) in enumerate(results):
        rejected.append(batch_rejected)
        seconds = round(time.perf_counter() - start)
        print(
            f"batch {index}: {table.num_rows:,} reactions, "
            f"{batch_rejected.num_rows:,} rejected, {seconds} s",
            flush=True,
        )
        yield table


if __name__ == "__main__":
    main()

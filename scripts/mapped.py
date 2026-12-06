"""Stage 3, mapped: attach the cached RXNMapper mapping to the reactions of all sources.

One row per distinct ``rsmi_hash`` of the sources (ADR 043), written to
``<root>/reactions/3_mapped.parquet`` with ``3_mapped.rejected.parquet`` (``record_id`` is the hash)
and ``3_mapped.report.json``. It stops if a reaction was never mapped (run map_missing.py and
map_shard.py first).

``--reactions`` is required and changes nothing: it is kept so the commands in the journal and on
the cluster still run. Until 2026-12-06 leaving it out selected a second, per-source layout.

Usage:
    uv run python scripts/mapped.py --reactions SOURCE [SOURCE ...] --paths configs/paths/cluster.yml
"""

import argparse
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from platepu.io import load_paths, source_dir, write_report, write_table
from platepu.reactions.mapping import (
    cache_dir,
    cache_parts,
    mapped_reactions,
    mapper_tag,
)


def main(argv: Sequence[str] | None = None) -> None:
    """Join the sources' reactions with the mapping cache and write the stage files."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("sources", nargs="+")
    parser.add_argument("--paths", type=Path, required=True)
    parser.add_argument("--reactions", action="store_true", required=True)
    args = parser.parse_args(argv)

    paths = load_paths(args.paths)
    tag = mapper_tag(paths.rxnmapper_python)
    # ``records_in`` counts the sources' records, ``rows_in`` the distinct reactions among them.
    hashes = pa.chunked_array(
        pq.read_table(
            source_dir(paths.root, source) / "2_rsmi.parquet", columns=["rsmi_hash"]
        )["rsmi_hash"]
        for source in args.sources
    )
    table, rejected = mapped_reactions(hashes, cache_parts(cache_dir(paths.root, tag)))

    folder = paths.root / "reactions"
    write_table(table, folder / "3_mapped.parquet", root=paths.root)
    write_table(rejected, folder / "3_mapped.rejected.parquet", root=paths.root)
    write_report(
        folder / "3_mapped.report.json",
        {
            "stage": "mapped",
            "sources": args.sources,
            "mapper": tag,
            "records_in": len(hashes),
            "rows_in": table.num_rows + rejected.num_rows,
            "rows_out": table.num_rows,
            "rejected": dict(Counter(rejected["reason"].to_pylist())),
        },
        configs=[args.paths],
    )
    print(f"reactions: {table.num_rows:,} mapped, {rejected.num_rows:,} failed")


if __name__ == "__main__":
    main()

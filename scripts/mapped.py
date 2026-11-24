"""Stage 3, mapped: attach the cached RXNMapper mapping to reactions.

Two layouts (ADR 043):
- ``--reactions SOURCE...`` (literature): one row per distinct ``rsmi_hash`` of the sources, written
  to ``<root>/reactions/3_mapped.parquet`` with ``3_mapped.rejected.parquet`` (``record_id`` is the
  hash) and ``3_mapped.report.json``.
- ``SOURCE`` (benchmarks): one row per record, written to the source's folder.

Both stop if a reaction was never mapped (run map_missing.py and map_shard.py first).

Usage:
    uv run python scripts/mapped.py --reactions SOURCE [SOURCE ...] --paths configs/paths/cluster.yml
    uv run python scripts/mapped.py SOURCE --paths configs/paths/local.yml
"""

import argparse
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from platepu.io import Paths, load_paths, source_dir, write_report, write_table
from platepu.reactions.mapping import (
    cache_dir,
    cache_parts,
    cached_rows,
    join_mapped,
    mapped_reactions,
    mapper_tag,
)


def main(argv: Sequence[str] | None = None) -> None:
    """Join the reactions with the cache and write the stage files."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("sources", nargs="+")
    parser.add_argument("--paths", type=Path, required=True)
    parser.add_argument(
        "--reactions",
        action="store_true",
        help="literature layout: one row per distinct reaction of all the sources (ADR 043)",
    )
    args = parser.parse_args(argv)
    if not args.reactions and len(args.sources) != 1:
        parser.error(
            "the per-source layout takes one source; use --reactions for several"
        )

    paths = load_paths(args.paths)
    tag = mapper_tag(paths.rxnmapper_python)
    if args.reactions:
        _reactions(args.sources, paths, tag, args.paths)
    else:
        _one_source(args.sources[0], paths, tag, args.paths)


def _reactions(sources: list[str], paths: Paths, tag: str, config: Path) -> None:
    """The literature layout: distinct hashes of all sources, under ``<root>/reactions/``.

    ``records_in`` counts the sources' records, ``rows_in`` the distinct reactions among them.
    """
    hashes = pa.chunked_array(
        pq.read_table(
            source_dir(paths.root, source) / "2_rsmi.parquet", columns=["rsmi_hash"]
        )["rsmi_hash"]
        for source in sources
    )
    table, rejected = mapped_reactions(hashes, cache_parts(cache_dir(paths.root, tag)))
    folder = paths.root / "reactions"
    write_table(table, folder / "3_mapped.parquet", root=paths.root)
    write_table(rejected, folder / "3_mapped.rejected.parquet", root=paths.root)
    write_report(
        folder / "3_mapped.report.json",
        {
            "stage": "mapped",
            "sources": sources,
            "mapper": tag,
            "records_in": len(hashes),
            "rows_in": table.num_rows + rejected.num_rows,
            "rows_out": table.num_rows,
            "rejected": dict(Counter(rejected["reason"].to_pylist())),
        },
        configs=[config],
    )
    print(f"reactions: {table.num_rows:,} mapped, {rejected.num_rows:,} failed")


def _one_source(source: str, paths: Paths, tag: str, config: Path) -> None:
    """The benchmark layout: one row per record, in the source's folder."""
    folder = source_dir(paths.root, source)
    stage2 = pq.read_table(folder / "2_rsmi.parquet")
    cache = cached_rows(stage2["rsmi_hash"], cache_parts(cache_dir(paths.root, tag)))
    table, rejected = join_mapped(stage2, cache)
    write_table(table, folder / "3_mapped.parquet", root=paths.root)
    write_table(rejected, folder / "3_mapped.rejected.parquet", root=paths.root)
    write_report(
        folder / "3_mapped.report.json",
        {
            "stage": "mapped",
            "source": source,
            "mapper": tag,
            "rows_in": stage2.num_rows,
            "rows_out": table.num_rows,
            "rejected": dict(Counter(rejected["reason"].to_pylist())),
        },
        configs=[config],
    )
    print(f"{source}: {table.num_rows:,} mapped, {rejected.num_rows:,} failed")


if __name__ == "__main__":
    main()

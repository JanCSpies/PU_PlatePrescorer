"""Mapping, step 1: write every reaction not yet in the mapping cache as shards to map.

Reads ``rsmi_hash, rsmi`` of each given source's ``2_rsmi.parquet`` in batches, skips hashes already
cached, and writes each missing reaction once to ``<cache>/todo/shard-NNNNN.parquet``, numbered after
the highest existing part (docs/design/rebuild.md, "Mapping", "At full scale"). Map each shard with
map_shard.py (on the cluster: scripts/map_shard.slurm, one array task per shard).

Usage:
    uv run python scripts/map_missing.py SOURCE [SOURCE ...] --paths configs/paths/local.yml
"""

import argparse
import itertools
import shlex
from collections.abc import Iterable, Iterator, Sequence
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from platepu.io import load_paths, source_dir, write_table
from platepu.reactions.mapping import (
    cache_dir,
    cache_parts,
    mapper_tag,
    next_part_number,
    to_map,
)

# Stage-2 rows read at a time; two string columns of a million rows are a few hundred MB.
BATCH_ROWS = 1_000_000


def write_shards(
    items: Iterable[tuple[str, str]], folder: Path, size: int, *, root: Path, first: int
) -> int:
    """Write ``(rsmi_hash, rsmi)`` pairs as shards of at most ``size`` rows, numbered from ``first``.

    Returns:
        The number of shards written.
    """
    n_shards = 0
    for shard in itertools.batched(items, size):
        table = pa.table(
            {
                "rsmi_hash": [rsmi_hash for rsmi_hash, _ in shard],
                "rsmi": [rsmi for _, rsmi in shard],
            }
        )
        name = f"shard-{first + n_shards:05d}.parquet"
        write_table(table, folder / "todo" / name, root=root)
        n_shards += 1
    return n_shards


def main(argv: Sequence[str] | None = None) -> None:
    """Collect the missing reactions of the given sources and write them as shards."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("sources", nargs="+")
    parser.add_argument("--paths", type=Path, required=True)
    parser.add_argument("--shard-size", type=int, default=100_000)
    args = parser.parse_args(argv)

    paths = load_paths(args.paths)
    folder = cache_dir(paths.root, mapper_tag(paths.rxnmapper_python))
    queued = sorted((folder / "todo").glob("shard-*.parquet"))
    if queued:
        raise FileExistsError(
            f"{len(queued)} shards are already queued in {folder / 'todo'}; "
            "map them first, or their reactions would be queued twice"
        )
    parts = cache_parts(folder)
    cached = pa.concat_tables(
        [pa.table({"rsmi_hash": pa.array([], pa.string())})]
        + [pq.read_table(part, columns=["rsmi_hash"]) for part in parts]
    )
    first = next_part_number(parts)
    batches = _stage2_batches([source_dir(paths.root, s) for s in args.sources])
    n_shards = write_shards(
        to_map(batches, cached), folder, args.shard_size, root=paths.root, first=first
    )
    if not n_shards:
        print("nothing to map: every reaction is cached")
        return
    print(
        f"{n_shards} shards to map -> {folder / 'todo'}; on Reaction, from the repository:"
    )
    print(
        f"mkdir -p scratch/map_logs && FIRST={first} CACHE={shlex.quote(str(folder))} "
        f"sbatch --array=0-{n_shards - 1}%6 --export=ALL scripts/map_shard.slurm"
    )


def _stage2_batches(folders: Iterable[Path]) -> Iterator[pa.RecordBatch]:
    """``rsmi_hash, rsmi`` of each folder's ``2_rsmi.parquet``, in folder order and file order."""
    for folder in folders:
        stage2 = pq.ParquetFile(folder / "2_rsmi.parquet")
        yield from stage2.iter_batches(
            batch_size=BATCH_ROWS, columns=["rsmi_hash", "rsmi"]
        )


if __name__ == "__main__":
    main()

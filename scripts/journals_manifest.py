"""Write the journals manifest: one row per SI-gma ``resolved.json`` file.

The manifest is the input of ``scripts/ingest.py journals``; it pins each file by sha256, so a file
that changes after the manifest is refused when it is read.

Usage:
    uv run python scripts/journals_manifest.py OUT FOLDER [FOLDER ...]
    uv run python scripts/journals_manifest.py .../derived/journals/manifest.parquet \
        /mnt/datasets/SI-gma/acs /mnt/datasets/SI-gma/springer
"""

import argparse
from collections.abc import Sequence
from pathlib import Path

import pyarrow as pa

from platepu.ingest.journals import manifest_rows
from platepu.io import write_table


def main(argv: Sequence[str] | None = None) -> None:
    """List every ``*.resolved.json`` under the folders, in sorted order, and write the manifest."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", type=Path, help="manifest parquet to write")
    parser.add_argument("folders", type=Path, nargs="+", help="SI-gma folders")
    args = parser.parse_args(argv)

    for folder in args.folders:
        if not folder.is_dir():
            # rglob on a missing folder finds nothing, and a manifest would silently lack it.
            raise ValueError(f"{folder} is missing or not a folder")
    paths = sorted(
        {
            path.resolve()
            for folder in args.folders
            for path in folder.rglob("*.resolved.json")
        }
    )
    if not paths:
        raise ValueError(f"no *.resolved.json file under {args.folders}")
    rows = manifest_rows(paths)
    write_table(pa.Table.from_pylist(rows), args.out, root=args.out.parent)
    n_without = sum(1 for row in rows if not row["has_reactions"])
    print(f"{len(rows):,} files ({n_without:,} without reactions) -> {args.out}")


if __name__ == "__main__":
    main()

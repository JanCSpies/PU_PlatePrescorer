r"""Record every stage table under a root by content, so a pure code move can be proved to change nothing.

A rebuild is then compared with this document: path relative to the root, row count and ``table_digest``.
Keys are explicit in ``KEYS``; a table with no known or no usable key stops the run with its path named,
and so does a root with no table. The document names its commit, ``-dirty`` included: a baseline comes from
a clean tree, while a check of a move may run before the move is committed.

It refuses, without opening a table: anything under a ``benchmarks`` folder, anything with Chemlex in its
path (a Chemlex stage table holds test-side rows), ``test.parquet``, and anything HiTEA. A mapping cache part is recorded
by its bytes and never opened: the open cache holds Chemlex mappings, an accepted exception (ADR 009),
and a digest never runs on the test side (ADR 032).

The baseline, stages 1 to 7 on the open sample, from the repository root. No Chemlex input, so no
benchmark stage; no inventory, so no library. ``positives.py`` finds the amide class's test benchmark
by name and refuses a missing or empty key table, so one made-up row is put where it looks and removed
again before the digest, which refuses a root with a benchmark folder: the overlap counts mean nothing
here and reach no table. The digest covers stages 1 to 7a only. A cache
miss stops ``mapped.py`` ("not mapped yet"), and nothing here starts a mapper; ``rxnmapper_python`` is
asked for its version only, which names the cache folder:

    D=~/University/Phd/Dataset/Datasets; G=$D/dev/golden_baseline; R=$G/root
    mkdir -p "$D/dev" && mkdir "$G" && mkdir -p "$R/cache/rxnmapper-0.4.3"
    cp -c "$D"/derived_samples/cache/rxnmapper-0.4.3/part-*.parquet "$R/cache/rxnmapper-0.4.3/"
    printf 'root: %s\nrxnmapper_python: ~/University/Phd/envs/rxnmapper/bin/python\nmapper_batch_size: 16\n' "$R" > "$G/paths.yml"
    uv run python scripts/ingest.py orderly "$D/samples_2k/orderly_condition.parquet" "$R"
    uv run python scripts/rsmi.py orderly "$R"
    uv run python scripts/mapped.py --reactions orderly --paths "$G/paths.yml"
    uv run python scripts/clean.py --reactions "$R" --task 0 && uv run python scripts/clean.py --reactions "$R" --check
    uv run python scripts/classify.py --reactions "$R" --task 0 && uv run python scripts/classify.py --reactions "$R" --check
    uv run python scripts/standardise.py --reactions "$R" --task 0 && uv run python scripts/standardise.py --reactions "$R" --check
    B="$R/private/benchmarks/chemlex"; mkdir -p "$B"
    uv run python -c "import sys, pyarrow as pa, pyarrow.parquet as pq; pq.write_table(pa.table({'key_a_flat': ['NONE'], 'key_b_flat': ['NONE'], 'std_version': ['2']}), sys.argv[1])" "$B/labels.parquet"
    uv run python scripts/positives.py amide_coupling "$R" --sources orderly
    rm "$B/labels.parquet" && rmdir "$B" "$R/private/benchmarks" "$R/private"
    uv run python scripts/counts/golden_digest.py "$R" "$G/golden.json"

Usage:
    uv run python scripts/counts/golden_digest.py ROOT OUTPUT.json
"""

import argparse
import json
from collections.abc import Sequence
from fnmatch import fnmatch
from pathlib import Path, PurePosixPath
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from platepu.io import FileEntry, file_manifest, git_commit, table_digest

RECORD = ["record_id"]
PAIR = ["key_a_stereo", "key_b_stereo"]
KEYS = {
    "1_records.parquet": RECORD,
    "2_rsmi.parquet": RECORD,
    "positives.parquet": ["class", "family", *PAIR],
    "reported.parquet": PAIR,
    # One row per distinct record, reaction and reason (rebuild.md, Stage 7a): a record can fail on
    # two reactions, so record_id alone repeats.
    "positives.rejected.parquet": ["record_id", "rsmi_hash", "reason"],
}
# The literature layout (ADR 043): one row per reaction, keyed by its hash; stages 4 to 6 in parts.
# Matched on the path below the root, because every part has the same file name.
HASH = ["rsmi_hash"]
LITERATURE_KEYS = {
    # Stages 3 to 5 write the hash into the rejected table's record_id; stage 6 names it.
    "reactions/6_standardised/part-*.rejected.parquet": [*HASH, "class", "reason"],
    "reactions/*.rejected.parquet": RECORD,
    "reactions/*/part-*.rejected.parquet": RECORD,
    "reactions/3_mapped.parquet": HASH,
    "reactions/4_clean/part-*.parquet": HASH,
    # One reaction can match a class through several role pairs (classify/engine.py).
    "reactions/5_classified/part-*.parquet": [
        *HASH,
        "class",
        "substrate_a",
        "substrate_b",
    ],
    "reactions/6_standardised/part-*.parquet": [
        *HASH,
        "class",
        "substrate_a",
        "substrate_b",
    ],
}
REJECTED_SUFFIX = ".rejected.parquet"
CACHE_PART = "cache/*/part-*.parquet"


def _is_forbidden(path: PurePosixPath) -> bool:
    """A benchmark or Chemlex folder, a test split, or HiTEA, in any case and at any depth."""
    folders = {folder.casefold() for folder in path.parent.parts}
    text = path.as_posix().casefold()
    return (
        "benchmarks" in folders
        or path.name.casefold() == "test.parquet"
        or "chemlex" in text
        or "hitea" in text
    )


def _key_of(path: str) -> list[str]:
    """The explicit key of a stage table; a table nobody named stops the run."""
    name = PurePosixPath(path).name
    for pattern, key in LITERATURE_KEYS.items():
        if fnmatch(path, pattern):
            return key
    if name in KEYS:
        return KEYS[name]
    if name.endswith(REJECTED_SUFFIX):
        return RECORD
    if name not in KEYS:
        raise SystemExit(f"no known key for this table: {path}")
    return KEYS[name]


def _refuse_output_inside(root: Path, output: Path) -> None:
    """By file identity, which sees through a symlink, ``..`` and a case-insensitive file system."""
    folder = output.parent.resolve()
    if any(ancestor.samefile(root) for ancestor in (folder, *folder.parents)):
        raise SystemExit(f"the output is inside the root it describes: {output}")


def _digest_of(path: str, table: pa.Table) -> str | None:
    """The digest, or None for an empty rejected table: nothing in it, and pandas types its key null."""
    if path.endswith(REJECTED_SUFFIX) and table.num_rows == 0:
        return None
    try:
        return table_digest(table, _key_of(path))
    except ValueError as error:
        raise SystemExit(f"{path}: {error}") from error


def _describe(root: Path, entries: list[FileEntry]) -> dict[str, list[dict[str, Any]]]:
    """Digest each table; a table without a usable key stops the run."""
    document: dict[str, list[dict[str, Any]]] = {"tables": [], "cache_by_bytes": []}
    for entry in entries:
        if fnmatch(entry.path, CACHE_PART):
            document["cache_by_bytes"].append(
                {"path": entry.path, "sha256": entry.sha256}
            )
        elif entry.path.endswith(".parquet"):
            table = pq.read_table(root / entry.path)
            digest = _digest_of(entry.path, table)
            document["tables"].append({"path": entry.path, "rows": table.num_rows, "digest": digest})  # fmt: skip
    return document


def main(argv: Sequence[str] | None = None) -> None:
    """Refuse before opening any table, then write the document once and print its counts."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args(argv)
    _refuse_output_inside(args.root, args.output)
    # By bytes, and it stops on a symlink or an unreadable folder, which rglob would pass over.
    entries = file_manifest(args.root)
    for entry in entries:
        if _is_forbidden(PurePosixPath(args.root.resolve().as_posix()) / entry.path):
            raise SystemExit(f"refused, this table may not be read: {entry.path}")
    for entry in entries:
        if entry.path.endswith(".parquet") and not fnmatch(entry.path, CACHE_PART):
            _key_of(entry.path)
    document = _describe(args.root, entries)
    if not document["tables"]:
        raise SystemExit(f"no stage table under this root: {args.root}")
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump({"git_commit": git_commit(), **document}, stream, indent=2)
    print(f"{len(document['tables'])} tables, {len(document['cache_by_bytes'])} cache parts by bytes -> {args.output}")  # fmt: skip


if __name__ == "__main__":
    main()

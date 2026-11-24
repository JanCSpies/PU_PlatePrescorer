"""Atom mapping with RXNMapper, the mapping cache, and stage 3 (docs/design/rebuild.md, "Mapping").

RXNMapper runs in its own environment (torch, transformers); ``rxnmapper()`` calls rxnutils' mapping
script there and returns a plain function, so everything else is tested with a fake mapper. The cache
is append-only parquet part files keyed by ``rsmi_hash``; a failed mapping is cached too (as None), so
it is not retried on every run. One cache serves every source (ADR 040).
"""

import subprocess
import tempfile
from collections.abc import Callable, Iterable, Iterator, Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from platepu.io import REJECTED_SCHEMA

# rsmis -> one (mapped reaction SMILES, confidence) per rsmi, in the same order
Mapper = Callable[[Sequence[str]], list[tuple[str, float]]]

# Wall-clock limit for one RXNMapper call, which maps a whole shard. Without it a hung mapper holds a
# cluster array job open for its whole allocation. A 100,000-reaction shard takes about 370 s at the
# 271 reactions/s measured on an A40; the pilot shard decides whether 30 minutes stays.
TIMEOUT = 1800
CACHE_SCHEMA = pa.schema(
    [
        ("rsmi_hash", pa.string()),
        ("rsmi", pa.string()),
        ("mapped_rsmi", pa.string()),
        ("confidence", pa.float64()),
    ]
)
MAPPED_SCHEMA = pa.schema(
    [
        ("record_id", pa.string()),
        ("licence", pa.string()),
        ("rsmi_hash", pa.string()),
        ("mapped_rsmi", pa.string()),
        ("confidence", pa.float64()),
    ]
)


def map_reactions(items: Sequence[tuple[str, str]], mapper: Mapper) -> pa.Table:
    """Map ``(rsmi_hash, rsmi)`` pairs into cache rows.

    A mapping counts as failed when the confidence is 0 or the output has no atom map (rxnutils
    then returns the input unchanged); failed rows get ``mapped_rsmi = None`` and confidence 0.
    """
    results = mapper([rsmi for _, rsmi in items]) if items else []
    if len(results) != len(items):
        raise ValueError(
            f"mapper returned {len(results)} results for {len(items)} reactions"
        )
    rows = []
    for (rsmi_hash, rsmi), (mapped, confidence) in zip(items, results, strict=True):
        ok = confidence > 0 and ":" in mapped
        rows.append(
            {
                "rsmi_hash": rsmi_hash,
                "rsmi": rsmi,
                "mapped_rsmi": mapped if ok else None,
                "confidence": confidence if ok else 0.0,
            }
        )
    return pa.Table.from_pylist(rows, schema=CACHE_SCHEMA)


def read_cache(folders: Iterable[Path]) -> pa.Table:
    """All cached mappings from the ``part-*.parquet`` files in the given folders."""
    parts = [part for folder in folders for part in cache_parts(folder)]
    if not parts:
        return CACHE_SCHEMA.empty_table()
    return pa.concat_tables(pq.read_table(part, schema=CACHE_SCHEMA) for part in parts)


def to_map(
    stage2_batches: Iterable[pa.Table | pa.RecordBatch], cache: pa.Table
) -> Iterator[tuple[str, str]]:
    """The ``(rsmi_hash, rsmi)`` pairs not yet in the cache, each once, in first-seen order.

    A generator over batches, so the 29 M literature records never sit in memory at once: only the
    set of hashes already seen does (about 1 GB for 10.7 M).
    """
    seen = set(cache["rsmi_hash"].to_pylist())
    for batch in stage2_batches:
        hashes = batch.column("rsmi_hash").to_pylist()
        rsmis = batch.column("rsmi").to_pylist()
        for rsmi_hash, rsmi in zip(hashes, rsmis, strict=True):
            if rsmi_hash not in seen:
                seen.add(rsmi_hash)
                yield rsmi_hash, rsmi


def join_mapped(stage2: pa.Table, cache: pa.Table) -> tuple[pa.Table, pa.Table]:
    """Stage 3: attach each record's mapping; failed mappings become rejects (``mapping_failed``).

    Raises:
        ValueError: if a reaction is missing from the cache, i.e. the mapping step has not run.
    """
    lookup = {
        row["rsmi_hash"]: (row["mapped_rsmi"], row["confidence"])
        for row in cache.to_pylist()
    }
    unmapped = [h for h in stage2["rsmi_hash"].to_pylist() if h not in lookup]
    if unmapped:
        raise ValueError(
            f"{len(unmapped)} reactions not mapped yet; run the mapping step first"
        )
    rows, rejected = [], []
    for row in stage2.to_pylist():
        mapped, confidence = lookup[row["rsmi_hash"]]
        if mapped is None:
            rejected.append({"record_id": row["record_id"], "reason": "mapping_failed"})
            continue
        rows.append({**row, "mapped_rsmi": mapped, "confidence": confidence})
    return (
        pa.Table.from_pylist(rows, schema=MAPPED_SCHEMA),
        pa.Table.from_pylist(rejected, schema=REJECTED_SCHEMA),
    )


def cached_rows(hashes: pa.ChunkedArray | pa.Array, parts: Sequence[Path]) -> pa.Table:
    """The cache rows of the given hashes, one per distinct hash.

    Each cache part is read and filtered on its own with Arrow, so only the rows kept are held:
    the cache grows to 10.7 M rows, and a Python lookup of all of it would need 10-15 GB.

    Raises:
        ValueError: if a part does not have the cache schema, or a hash is not in the cache (the
            mapping step has not finished), or is in it twice (two rows for one reaction).
    """
    wanted = pc.unique(hashes)
    kept = []
    for part in parts:
        # Reading with schema= would fill a missing column with nulls, and every row of a broken
        # part would pass as an honest mapping failure.
        if not pq.read_schema(part).equals(CACHE_SCHEMA):
            raise ValueError(f"{part} does not have the cache schema {CACHE_SCHEMA}")
        table = pq.read_table(part)
        kept.append(table.filter(pc.is_in(table["rsmi_hash"], value_set=wanted)))
    found = pa.concat_tables([CACHE_SCHEMA.empty_table(), *kept])
    n_distinct = pc.count_distinct(found["rsmi_hash"]).as_py()
    if n_distinct != found.num_rows:
        raise ValueError(
            f"{found.num_rows - n_distinct:,} reactions are cached twice; "
            "two parts hold the same hash"
        )
    if found.num_rows != len(wanted):
        raise ValueError(
            f"{len(wanted) - found.num_rows:,} reactions not mapped yet; "
            "run the mapping step first"
        )
    return found


def mapped_reactions(
    hashes: pa.ChunkedArray, parts: Sequence[Path]
) -> tuple[pa.Table, pa.Table]:
    """Stage 3 for the literature (ADR 043): one cache row per distinct hash, failures rejected.

    Returns:
        The mapped rows (``CACHE_SCHEMA``) and the rejects, ``record_id`` = ``rsmi_hash``,
        reason ``mapping_failed``.

    Raises:
        ValueError: as ``cached_rows``.
    """
    found = cached_rows(hashes, parts)
    is_failed = pc.is_null(found["mapped_rsmi"])
    failed_hashes = found.filter(is_failed)["rsmi_hash"]
    rejected = pa.table(
        {
            "record_id": failed_hashes,
            "reason": pa.array(["mapping_failed"] * len(failed_hashes), pa.string()),
        },
        schema=REJECTED_SCHEMA,
    )
    return found.filter(pc.invert(is_failed)), rejected


def rxnmapper(python: Path, batch_size: int) -> Mapper:
    """A mapper that runs rxnutils' RXNMapper script with the interpreter of the RXNMapper env."""

    def run(rsmis: Sequence[str]) -> list[tuple[str, float]]:
        with tempfile.TemporaryDirectory() as tmp:
            source, target = Path(tmp) / "in.tsv", Path(tmp) / "out.tsv"
            pd.DataFrame({"rsmi": list(rsmis)}).to_csv(source, sep="\t", index=False)
            command = [str(python), "-W", "ignore", "-m", "rxnutils.data.mapping"]
            options = [
                "--input",
                str(source),
                "--output",
                str(target),
                "--column",
                "rsmi",
            ]
            batch = ["--mapper_batch_size", str(batch_size)]
            try:
                subprocess.run(
                    [*command, *options, *batch],
                    check=True,
                    capture_output=True,
                    timeout=TIMEOUT,
                )
            except subprocess.CalledProcessError as error:
                # CalledProcessError does not print stderr, so the real cause -- usually
                # "you need an environment where rxnmapper is installed" -- was being thrown away
                # and the operator saw only "returned non-zero exit status 1".
                raise RuntimeError(
                    f"the RXNMapper interpreter {python} failed: "
                    f"{error.stderr.decode(errors='replace').strip()}"
                ) from error
            out = pd.read_csv(target, sep="\t", keep_default_na=False)
        # Results are matched to inputs by position, so a reordered, deduplicated or padded output
        # would attach one reaction's mapping to another's hash -- permanently, because the cache
        # keys on the hash, and invisibly, because every count still adds up.
        if out["rsmi"].tolist() != list(rsmis):
            raise ValueError(
                f"the mapper returned {len(out)} reactions in a different order than it was given; "
                "its output cannot be matched to the input by position"
            )
        return list(
            zip(out["mapped_rxn"], out["confidence"].astype(float), strict=True)
        )

    return run


def mapper_tag(python: Path) -> str:
    """``rxnmapper-<version>`` of the RXNMapper environment; names its cache folder."""
    code = "import importlib.metadata as m; print(m.version('rxnmapper'))"
    result = subprocess.run(
        [str(python), "-c", code], check=True, capture_output=True, text=True
    )
    return f"rxnmapper-{result.stdout.strip()}"


def cache_dir(root: Path, tag: str) -> Path:
    """The one mapping cache folder for every source (ADR 040)."""
    return root / "cache" / tag


def cache_parts(folder: Path) -> list[Path]:
    """The cache's ``part-*.parquet`` files, in name order."""
    return sorted(folder.glob("part-*.parquet"))


def next_part_number(parts: Iterable[Path]) -> int:
    """One above the highest part number, so new shards never reuse a part's name."""
    numbers = [int(part.stem.removeprefix("part-")) for part in parts]
    return max(numbers, default=-1) + 1

"""Reading and writing stage tables.

Every stage writes ``X.parquet`` and ``X.report.json``, and ``X.rejected.parquet`` where it rejects
rows (docs/design/rebuild.md, "Principles"). Since ADR 040 (2026-11-17) there is no private tier:
every source is free to use, so writing refuses nothing. Rows keep their ``licence`` label for
provenance, and merged rows take the strictest one (``strictest_licence``).
"""

import io
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

# Sources whose stage tables live under <root>/private/. Since ADR 040 this is folder layout only,
# kept because frozen outputs (ADR 032) and the publication counts (ADR 011) read those paths.
PRIVATE_SOURCES = frozenset({"pistachio", "chemlex"})
# Licence values, strictest first. Merged rows take the strictest of their inputs.
LICENCE_PRECEDENCE = ("internal", "licensed", "noncommercial", "open")
# The licence value of sources that came with an open licence; a provenance label only (ADR 040).
OPEN_LICENCE = "open"
# Rejected rows of stages 2-5: the record and why it left the stage.
REJECTED_SCHEMA = pa.schema([("record_id", pa.string()), ("reason", pa.string())])


def strictest_licence(values: Iterable[object]) -> str:
    """The strictest licence among ``values``, ordered by ``LICENCE_PRECEDENCE``.

    When rows merge, the result takes the strictest licence of its inputs: one inventory row makes a
    substrate ``internal`` (ADR 004) and one Chemlex row makes it ``noncommercial`` (ADR 009). This
    is the only place that rule lives; ``features`` and ``positives`` both call it, having each had
    their own copy until 2026-10-22, one of which knew nothing of ``internal``.

    Raises:
        ValueError: a value outside the precedence, including a null, or no values at all. An empty
            group means a table that has lost its licence column, and answering ``open`` for it
            would record a provenance nobody checked.
    """
    seen = set(values)
    if not seen:
        raise ValueError("no licence values to take the strictest of")
    unknown = seen - set(LICENCE_PRECEDENCE)
    if unknown:
        raise ValueError(
            f"unknown licence values {sorted(str(value) for value in unknown)}"
        )
    return next(licence for licence in LICENCE_PRECEDENCE if licence in seen)


def write_table(table: pa.Table, path: Path, root: Path) -> None:
    """Write a parquet table, creating its folder.

    Args:
        table: The table to write.
        path: Where to write it.
        root: The output root. Kept so callers do not change; since ADR 040 (2026-11-17) nothing
            depends on where ``path`` lies, because no licence is refused anywhere.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(table, path)


def write_parts(tables: Iterable[pa.Table], path: Path, schema: pa.Schema) -> int:
    """Write tables one after another into one parquet file; return the number of rows.

    Large stages (Pistachio, 22 M records) cannot hold their table in memory, so they write it in
    parts. The parts go to ``<name>.partial``, renamed to ``path`` only after the last one, so a
    run that stops halfway leaves no table that looks complete, and an older ``path`` stays as it
    was until then.

    Args:
        tables: The parts, in order; each has ``schema``.
        path: Where the finished table goes; its folder is created.
        schema: The schema of the table, also written when there is no part.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    n_rows = 0
    try:
        with pq.ParquetWriter(partial, schema) as writer:
            for table in tables:
                writer.write_table(table)
                n_rows += table.num_rows
    except Exception:
        # A part that failed is not kept half-written; the error itself goes on unchanged.
        partial.unlink(missing_ok=True)
        raise
    partial.replace(path)
    return n_rows


def read_table(path: Path, columns: list[str], what: str) -> pd.DataFrame:
    """One input table, with an explicit column list, or a ValueError naming which input it was.

    The column list is as much the point as the reading: a stage that names its columns cannot be
    handed one it never asked for, which is how stage S keeps a benchmark label out of the process.

    pandas names the missing path on its own, which is the less useful half. Several of the paths a
    stage builds come from **config keys** -- a stage U stem, an S2a stem, a feature block -- so a
    reader needs to know which key sent it to a file that is not there. This lived in
    ``scripts/score_pu.py`` until 2026-11-02, when stage S2b needed the same thing and a second copy
    would have been the duplication §5 forbids.

    Raises:
        ValueError: no file at ``path``, naming ``what`` and the path.
    """
    if not path.exists():
        raise ValueError(f"{what} is missing: no file at {path}")
    # The columns are checked against the schema rather than left to the reader, because pyarrow's
    # own refusal is `No match for FieldRef.Name(morgan_near) in key_stereo: string\nmorgan: ...`,
    # an internal schema dump that names neither the input nor the config key that asked for the
    # column, and gives no hint that the stage which writes it must be re-run.
    absent = [name for name in columns if name not in set(pq.read_schema(path).names)]
    if absent:
        raise ValueError(f"{what} lacks column(s) {absent}: {path}")
    return pd.read_parquet(path, columns=columns)


def read_validation(
    path: Path, columns: list[str], what: str, snapshot: bytes | None = None
) -> pd.DataFrame:
    """A validation label table read with ``columns`` plus ``scored``, whose ``scored`` is bool.

    One function because stage F and stage S2b read the same table (ADR 050 item 2, ADR 051): the
    ``scored`` column is decided once, by ``scripts/benchmark.py``, and every reader keeps the rows
    where it is true. All rows are returned, so a reader can count what it left out.

    ``snapshot``, when given, is the file's bytes read once by the caller: the table is parsed from
    them instead of from the path, so two reads of one run see one generation by construction.

    Raises:
        ValueError: from ``read_table``; or ``scored`` is not bool. A nullable or numeric mask would
            drop an unknown row as if it were unscored.
    """
    if "scored" in columns:
        raise ValueError(
            "read_validation adds `scored` itself; leave it out of `columns`"
        )
    if snapshot is None:
        labels = read_table(path, [*columns, "scored"], what)
    else:
        labels = pq.read_table(
            io.BytesIO(snapshot), columns=[*columns, "scored"]
        ).to_pandas()
    if labels["scored"].dtype != bool:
        raise ValueError(f"{path}: scored is {labels['scored'].dtype}, not bool")
    return labels

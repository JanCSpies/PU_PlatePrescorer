"""USPTO adapter: read a Lowe USPTO CSV (grants or applications) into ``ReactionRecord``s.

The adapter only reads and reshapes; it does no chemistry. The two files are disjoint (grants
1976-2016, applications 2001-2016, counted 2026-11-18), so both are read, as two sources with
this one function. The reasons are in docs/design/rebuild.md, "uspto".
"""

import csv
import logging
from collections.abc import Mapping
from pathlib import Path
from typing import Literal

from platepu.ingest.record import (
    ReactionRecord,
    RejectedRow,
    split_reaction_smiles,
    yield_from_text,
)

logger = logging.getLogger(__name__)

SOURCES = frozenset({"uspto_grants", "uspto_applications"})


def read_uspto(
    path: Path, source: str
) -> tuple[list[ReactionRecord], list[RejectedRow]]:
    """Read a USPTO CSV with the columns ``ReactionSmiles``, ``PatentNumber``, ``Year``, ...

    Args:
        path: ``uspto_76_16.csv`` (grants) or ``uspto_01_16.csv`` (applications). The
            0-based data-row index is used as ``source_id``.
        source: ``"uspto_grants"`` or ``"uspto_applications"``; it keeps record IDs of the
            two files apart.

    Returns:
        The records, in file order, and the rows that could not be read, with a reason.

    Raises:
        ValueError: If ``source`` is not one of the two USPTO source keys.
    """
    if source not in SOURCES:
        raise ValueError(
            f"unknown USPTO source {source!r}; expected one of {sorted(SOURCES)}"
        )
    records: list[ReactionRecord] = []
    rejected: list[RejectedRow] = []
    n_rows = n_yield_unparsed = 0
    with path.open(newline="", encoding="utf-8") as handle:
        for n_rows, row in enumerate(csv.DictReader(handle), start=1):
            result = record_from_row(row, source, str(n_rows - 1))
            if isinstance(result, RejectedRow):
                rejected.append(result)
                continue
            records.append(result)
            n_yield_unparsed += _n_unparsed_yields(row)
    logger.info(
        "%s: %d rows in, %d records out, %d rejected, %d yield_unparsed",
        path.name,
        n_rows,
        len(records),
        len(rejected),
        n_yield_unparsed,
    )
    return records, rejected


def record_from_row(
    row: Mapping[str, str], source: str, source_id: str
) -> ReactionRecord | RejectedRow:
    """Reshape one USPTO row into a record, or reject it with a reason.

    The reaction comes from ``ReactionSmiles``, after its `` |...|`` extension is cut; the
    ``reactants`` column is not read, because it pools reactants and agents.
    """
    fields = split_reaction_smiles(row["ReactionSmiles"])
    if isinstance(fields, str):
        return RejectedRow(source, source_id, fields)
    reactants, agents, products = fields
    yield_pct, yield_kind = _yield(row)
    return ReactionRecord(
        source=source,
        source_id=source_id,
        licence="open",
        reactants=reactants,
        agents=agents,
        solvents=(),
        products=products,
        source_rxn=row["ReactionSmiles"],
        temperature_c=None,
        reaction_time_h=None,
        yield_pct=yield_pct,
        yield_kind=yield_kind,
        year=int(row["Year"]),
        source_document=row["PatentNumber"],
    )


def _yield(
    row: Mapping[str, str],
) -> tuple[float | None, Literal["isolated", "isolated_calculated"] | None]:
    """The author's text-mined yield if it reads as a number, else the calculated one."""
    text_mined = yield_from_text(row["TextMinedYield"] or None)
    if text_mined is not None:
        return text_mined, "isolated"
    calculated = yield_from_text(row["CalculatedYield"] or None)
    if calculated is not None:
        return calculated, "isolated_calculated"
    return None, None


def _n_unparsed_yields(row: Mapping[str, str]) -> int:
    """How many of the two yield cells hold text that ``yield_from_text`` cannot read."""
    cells = (row["TextMinedYield"], row["CalculatedYield"])
    return sum(1 for cell in cells if cell.strip() and yield_from_text(cell) is None)

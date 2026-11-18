"""CHORISO adapter: read ``choriso_extracted.csv`` into ``ReactionRecord``s.

The adapter only reads and reshapes; it does no chemistry. The reagent, solvent and catalyst
columns hold names, not SMILES, so they are not read. A yield of 0.0 (44 % of rows) is kept as
given but means "not reported". The reasons are in docs/design/rebuild.md, "choriso".
"""

import csv
import logging
from collections.abc import Mapping
from pathlib import Path

from platepu.ingest.record import (
    ReactionRecord,
    RejectedRow,
    split_reaction_smiles,
    yield_from_text,
)

logger = logging.getLogger(__name__)

SOURCE = "choriso"


def read_choriso(path: Path) -> tuple[list[ReactionRecord], list[RejectedRow]]:
    """Read the CHORISO CSV with the columns ``canonic_rxn`` and ``yield``.

    Args:
        path: ``choriso_extracted.csv``. The 0-based data-row index is used as ``source_id``.

    Returns:
        The records, in file order, and the rows that could not be read, with a reason.
    """
    records: list[ReactionRecord] = []
    rejected: list[RejectedRow] = []
    n_rows = 0
    with path.open(newline="", encoding="utf-8") as handle:
        for n_rows, row in enumerate(csv.DictReader(handle), start=1):
            result = record_from_row(row, str(n_rows - 1))
            if isinstance(result, RejectedRow):
                rejected.append(result)
            else:
                records.append(result)
    logger.info(
        "%s: %d rows in, %d records out, %d rejected",
        path.name,
        n_rows,
        len(records),
        len(rejected),
    )
    return records, rejected


def record_from_row(
    row: Mapping[str, str], source_id: str
) -> ReactionRecord | RejectedRow:
    """Reshape one CHORISO row into a record, or reject it with a reason."""
    fields = split_reaction_smiles(row["canonic_rxn"])
    if isinstance(fields, str):
        return RejectedRow(SOURCE, source_id, fields)
    reactants, agents, products = fields
    yield_pct = yield_from_text(row["yield"])
    return ReactionRecord(
        source=SOURCE,
        source_id=source_id,
        licence="open",
        reactants=reactants,
        agents=agents,
        solvents=(),
        products=products,
        source_rxn=row["canonic_rxn"],
        temperature_c=None,
        reaction_time_h=None,
        yield_pct=yield_pct,
        yield_kind="isolated" if yield_pct is not None else None,
        year=None,
        source_document=None,
    )

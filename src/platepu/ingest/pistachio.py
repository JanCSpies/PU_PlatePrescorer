"""Pistachio adapter: stream the raw JSON-lines tar into ``ReactionRecord``s, one part per member.

The adapter only reads and reshapes; it does no chemistry. Its 22 M records do not fit in memory
at once, so it yields one ``(records, rejected)`` part per tar member and ``scripts/ingest.py``
appends the parts to one table. Catalyst components join the agents, because Pd is missing from
``data.smiles`` in 38 % of Pd-catalysed records.
"""

import json
import logging
import tarfile
from collections.abc import Iterable, Iterator, Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

from platepu.ingest.record import (
    Part,
    ReactionRecord,
    RejectedRow,
    split_reaction_smiles,
)

logger = logging.getLogger(__name__)

SOURCE = "pistachio"


def iter_pistachio(path: Path) -> Iterator[Part]:
    """Yield the records and rejected rows of each non-empty tar member, in tar order.

    Args:
        path: ``pistachio.tar``; every member is a JSON-lines file, one reaction per line.
            ``source_id`` is ``<member name>:<0-based line>``.

    Yields:
        One ``(records, rejected)`` part per non-empty member.
    """
    with tarfile.open(path) as archive:
        for member in archive:
            handle = archive.extractfile(member) if member.size else None
            if handle is not None:
                yield _member_part(handle, member.name)


def _member_part(lines: Iterable[bytes], member_name: str) -> Part:
    """The records and rejected rows of one tar member, line by line."""
    records: list[ReactionRecord] = []
    rejected: list[RejectedRow] = []
    for line_number, line in enumerate(lines):
        result = record_from_line(line, f"{member_name}:{line_number}")
        if isinstance(result, RejectedRow):
            rejected.append(result)
        else:
            records.append(result)
    logger.debug(
        "%s: %d records, %d rejected", member_name, len(records), len(rejected)
    )
    return records, rejected


def record_from_line(line: bytes, source_id: str) -> ReactionRecord | RejectedRow:
    """Reshape one JSON line into a record, or reject it with a reason.

    ``title`` is required (present in every record counted on 2026-11-18): a line without it
    stops the run instead of becoming a record with no document.
    """
    try:
        reaction = json.loads(line)
    except json.JSONDecodeError:
        return RejectedRow(SOURCE, source_id, "malformed json")
    data = reaction.get("data") or {}
    reaction_smiles = data.get("smiles") or ""
    fields = split_reaction_smiles(reaction_smiles)
    if isinstance(fields, str):
        return RejectedRow(SOURCE, source_id, fields)
    reactants, agents, products = fields
    components = reaction.get("components") or []
    yield_pct, yield_kind = _product_yield(components)
    date = data.get("date") or ""
    return ReactionRecord(
        source=SOURCE,
        source_id=source_id,
        licence="licensed",
        reactants=reactants,
        agents=agents + _missing_catalysts(components, agents),
        solvents=(),
        products=products,
        source_rxn=reaction_smiles,
        temperature_c=None,
        reaction_time_h=None,
        yield_pct=yield_pct,
        yield_kind=yield_kind,
        year=int(date[:4]) if date else None,
        source_document=reaction["title"].split("_")[0],
    )


def _missing_catalysts(
    components: Sequence[Mapping[str, Any]], agents: tuple[str, ...]
) -> tuple[str, ...]:
    """Catalyst fragments not already among the agents, once each, in component order.

    A catalyst component may hold several molecules (``"Cl[Pd]Cl.PPh3"``), so it is split
    on ``.`` like the agents field, and a repeated catalyst is added once.
    """
    fragments = [
        smiles
        for component in components
        if component.get("role") == "Catalyst" and component.get("smiles")
        for smiles in component["smiles"].split(".")
        if smiles
    ]
    return tuple(smiles for smiles in dict.fromkeys(fragments) if smiles not in agents)


def _product_yield(
    components: Sequence[Mapping[str, Any]],
) -> tuple[float | None, Literal["isolated", "isolated_calculated"] | None]:
    """The first non-derived product yield, else the first derived one, else none."""
    reported: float | None = None
    derived: float | None = None
    for component in components:
        if component.get("role") != "Product":
            continue
        for quantity in component.get("quantities") or []:
            if quantity.get("type") != "Yield" or quantity.get("value") is None:
                continue
            if quantity.get("derived") and derived is None:
                derived = float(quantity["value"])
            elif not quantity.get("derived") and reported is None:
                reported = float(quantity["value"])
    if reported is not None:
        return reported, "isolated"
    if derived is not None:
        return derived, "isolated_calculated"
    return None, None

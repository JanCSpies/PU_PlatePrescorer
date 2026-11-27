"""The common record every source adapter produces (see docs/design/rebuild.md, Stage 1)."""

import re
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from typing import Literal

import pyarrow as pa

_SMILES = pa.list_(pa.string())
_SMILES_FIELDS = ("reactants", "agents", "solvents", "products")

# A plain decimal: digits with at most one decimal point; no sign, range, "~" or ">".
_PLAIN_DECIMAL = re.compile(r"\d+(\.\d+)?")
_REACTION_DELIMITER = re.compile(r"(?<!-)>")

RECORD_SCHEMA = pa.schema(
    [
        ("record_id", pa.string()),
        ("source", pa.string()),
        ("source_id", pa.string()),
        ("licence", pa.string()),
        ("reactants", _SMILES),
        ("agents", _SMILES),
        ("solvents", _SMILES),
        ("products", _SMILES),
        ("source_rxn", pa.string()),
        ("temperature_c", pa.float64()),
        ("reaction_time_h", pa.float64()),
        ("yield_pct", pa.float64()),
        ("yield_kind", pa.string()),
        ("year", pa.int64()),
        ("source_document", pa.string()),
    ]
)

REJECTED_SCHEMA = pa.schema(
    [
        ("record_id", pa.string()),
        ("source", pa.string()),
        ("source_id", pa.string()),
        ("reason", pa.string()),
    ]
)


@dataclass(frozen=True)
class ReactionRecord:
    """One literature reaction, reshaped from its source but chemically untouched.

    Adapters only read and reshape: every SMILES is kept exactly as the source gives it,
    so any later result can be traced back to the original row. Missing values are
    ``None``, never ``""``, ``"empty"`` or ``"nan"``.

    Attributes:
        source: Short key of the source file, e.g. ``"orderly"``.
        source_id: ID of the row in that source (for ORDerly: the row ``index``).
        licence: ``"open"``, ``"licensed"`` (Pistachio) or ``"noncommercial"`` (Chemlex,
            CC BY-NC-ND, ADR 009). A provenance label only: since ADR 040 it restricts
            nothing. Not ``"internal"``: the group inventory is not a reaction.
        reactants: Reactant SMILES as given by the source.
        agents: Catalyst and reagent SMILES as given; empty if the source pools them
            with the reactants.
        solvents: Solvent SMILES as given; empty if the source does not separate them.
        products: Product SMILES as given.
        source_rxn: The source's own (often atom-mapped) reaction string, if it has one. Kept
            for checks only: every reaction is mapped again with RXNMapper (ADR 002).
        temperature_c: Reaction temperature in °C.
        reaction_time_h: Reaction time in hours.
        yield_pct: Yield in percent as given; may be above 100 (filtered later, with a
            reason, not here).
        yield_kind: What ``yield_pct`` measures: ``"isolated"`` (literature; assumed, as
            patents sometimes report HPLC or crude yields), ``"isolated_calculated"`` (a
            literature yield the source computed from masses; same scale as ``"isolated"``,
            kept apart so its share stays visible), ``"lcms_uv_ratio"`` (HTE
            conversion from LC-MS UV peak areas), ``"hte_yield"`` (an HTE yield as the authors
            report it, AIChemEco; how it was measured is not yet checked in the paper), or ``None``
            when there is no number. A label only: different kinds are never put on one scale.
        year: Year of the record's date; for patents this is the grant year, not the
            year of the experiment.
        source_document: The source's own grouping of records (ORDerly: the ORD dataset file,
            a time block of the patent corpus, not a patent); None if the source has none.
            Kept so splits can follow time or document (ADR 006).
    """

    source: str
    source_id: str
    licence: Literal["open", "licensed", "noncommercial"]
    reactants: tuple[str, ...]
    agents: tuple[str, ...]
    solvents: tuple[str, ...]
    products: tuple[str, ...]
    source_rxn: str | None
    temperature_c: float | None
    reaction_time_h: float | None
    yield_pct: float | None
    yield_kind: (
        Literal["isolated", "isolated_calculated", "lcms_uv_ratio", "hte_yield"] | None
    )
    year: int | None
    source_document: str | None

    @property
    def record_id(self) -> str:
        """``source:source_id``, the key of this reaction in every later stage table."""
        return f"{self.source}:{self.source_id}"


@dataclass(frozen=True)
class RejectedRow:
    """A source row an adapter could not turn into a ``ReactionRecord``.

    Rejected rows are saved and counted in the stage report, never dropped silently.

    Attributes:
        source: Short key of the source file, e.g. ``"orderly"``.
        source_id: ID of the row in that source.
        reason: Short, fixed reason such as ``"no reactants"``, so rows can be counted
            by reason.
    """

    source: str
    source_id: str
    reason: str


# What an adapter yields: the records and rejected rows of one part of a source
# (the whole file, or one Pistachio tar member).
Part = tuple[list[ReactionRecord], list[RejectedRow]]


def records_to_table(records: Sequence[ReactionRecord]) -> pa.Table:
    """Turn records into the stage-1 table: ``record_id`` first, SMILES tuples as string lists."""
    rows = [{"record_id": record.record_id, **asdict(record)} for record in records]
    return pa.Table.from_pylist(rows, schema=RECORD_SCHEMA)


def table_to_records(table: pa.Table) -> list[ReactionRecord]:
    """Read a stage-1 table back into records, the exact inverse of ``records_to_table``."""
    records = []
    for row in table.to_pylist():
        del row["record_id"]
        for name in _SMILES_FIELDS:
            row[name] = tuple(row[name])
        records.append(ReactionRecord(**row))
    return records


def rejected_to_table(rejected: Sequence[RejectedRow]) -> pa.Table:
    """Turn rejected rows into a table with the same ``record_id`` key as the records."""
    rows = [
        {"record_id": f"{row.source}:{row.source_id}", **asdict(row)}
        for row in rejected
    ]
    return pa.Table.from_pylist(rows, schema=REJECTED_SCHEMA)


def yield_from_text(text: str | None) -> float | None:
    """Read a yield written as text, such as ``"85%"``; anything but a plain number gives None.

    Whitespace and one trailing ``%`` are stripped. Approximate, ranged or signed yields
    (``"~85%"``, ``"80 to 90%"``, ``"-12%"``) and ``"Infinity%"`` are not guessed, so they
    give None. Values above 100 are returned as given; a later stage filters them.

    Args:
        text: The source's yield cell, or None when it is empty.

    Returns:
        The yield in percent, or None.
    """
    if text is None:
        return None
    number = text.strip().removesuffix("%")
    if _PLAIN_DECIMAL.fullmatch(number) is None:
        return None
    return float(number)


def reaction_fields(rsmi: str) -> tuple[str, str, str]:
    """``reactants, agents, products`` of a reaction SMILES.

    The delimiter is a ``>`` not preceded by ``-``: a dative bond (``->``, common in metal
    complexes) contains the same character. The one place a reaction string is split.

    Raises:
        ValueError: unless there are exactly three fields.
    """
    fields = _REACTION_DELIMITER.split(rsmi)
    if len(fields) != 3:
        raise ValueError(f"not a three-field reaction SMILES: {rsmi}")
    return fields[0], fields[1], fields[2]


def split_reaction_smiles(
    reaction_smiles: str,
) -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]] | str:
    """Split ``reactants>agents>products`` into three tuples of SMILES, as given.

    Everything from the first space on is cut first: a SMILES never contains a space, and
    USPTO and Pistachio append a CXSMILES extension (``" |f:1.2|"``) there. Each field is
    split on ``.``; empty parts are dropped.

    Args:
        reaction_smiles: The source's reaction string.

    Returns:
        ``(reactants, agents, products)``, or the reason the string is rejected:
        ``"malformed reaction smiles"`` (not three fields), ``"no reactants"`` or
        ``"no products"``.
    """
    try:
        fields = reaction_fields(reaction_smiles.split(" ")[0])
    except ValueError:
        return "malformed reaction smiles"
    reactants, agents, products = (
        tuple(smiles for smiles in field.split(".") if smiles) for field in fields
    )
    if not reactants:
        return "no reactants"
    if not products:
        return "no products"
    return reactants, agents, products

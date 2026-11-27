"""bh-hte-ood adapter: the rows of one named source of the curated CSV, structure only (ADR 041).

JnJ25 (Neves et al., Nat. Comput. Sci. 2026; ``bh_hte``, ``Source == "JNJ HTE 2024"``) is the
held-out BH TEST set; JACS.25 (``jacs25``, ``Source == "Merck 2025"``) is the BH validation set
(ADR 046, ADR 049). Only the structure columns of the named source's rows are ever read here; the
other sources and the outcome columns stay unread (``usecols``). Every column is read as text and
the source filter runs before any value is interpreted, so a row of another source can never change
how a row of the named set reads. The authors' binary label is read separately, by the benchmark
stage alone, through ``authors_labels``. The reasons are in docs/design/rebuild.md, "JnJ25 of
bh-hte-ood" and "JACS.25 of bh-hte-ood".
"""

import io
from pathlib import Path
from typing import IO

import numpy as np
import pandas as pd

from platepu.ingest.record import ReactionRecord, RejectedRow

SOURCE = "bh_hte"
JNJ_SOURCE = "JNJ HTE 2024"
# Our name of a set -> its ``Source`` value in the CSV. Each name has its own records and labels.
SOURCES = {SOURCE: JNJ_SOURCE, "jacs25": "Merck 2025"}
# How messages name each set, as the papers and ADRs do.
TITLES = {SOURCE: "JnJ25", "jacs25": "JACS.25"}
INDEX = "Unnamed: 0"
STRUCTURE_COLUMNS = [
    INDEX, "Source", "Aryl SMILES", "Amine SMILES", "Catalyst SMILES", "Base SMILES",
    "Solvent SMILES", "Product SMILES",
]  # fmt: skip
LABEL_COLUMN = "labels"
# The texts a binary label may be written as; anything else stops the stage instead of being guessed.
LABEL_TEXT = {
    "0": False,
    "1": True,
    "0.0": False,
    "1.0": True,
    "False": False,
    "True": True,
}

Raw = Path | IO[bytes]


def read_bh_hte(
    raw: Raw, name: str = SOURCE
) -> tuple[list[ReactionRecord], list[RejectedRow]]:
    """Read the rows of set ``name`` into records, with the same signature as every other adapter.

    Raises:
        ValueError: An unknown ``name``; a row misses a structure value or has no integer index;
            or the file has no row of that source. The pinned file has none of these (counted
            2026-11-18 and 2026-11-27), so each means the input is not the file this was built for.
    """
    table = _source_rows(raw, STRUCTURE_COLUMNS, name)
    missing = int(table.isna().sum().sum())
    if missing:
        raise ValueError(f"{name} rows have {missing} missing structure values")
    records = [
        ReactionRecord(
            source=name,
            source_id=row[INDEX],
            licence="open",  # CC BY 4.0 (Zenodo); code Apache-2.0
            reactants=(row["Aryl SMILES"], row["Amine SMILES"]),
            agents=(*row["Catalyst SMILES"].split("."), *row["Base SMILES"].split(".")),
            solvents=tuple(row["Solvent SMILES"].split(".")),
            products=(row["Product SMILES"],),
            source_rxn=None,
            temperature_c=None,
            reaction_time_h=None,
            yield_pct=None,
            yield_kind=None,
            year=None,
            source_document=None,
        )
        for row in table.to_dict(orient="records")
    ]
    return records, []


def authors_labels(raw: Raw, name: str = SOURCE) -> pd.DataFrame:
    """The authors' binary label of every row of set ``name``, by ``record_id`` (ADR 041 point 1).

    Raises:
        ValueError: A label is not one of ``LABEL_TEXT``; nothing here may guess another value.
    """
    table = _source_rows(raw, [INDEX, "Source", LABEL_COLUMN], name)
    values = table[LABEL_COLUMN]
    if not values.isin(list(LABEL_TEXT)).all():
        raise ValueError(f"{name} labels must be 0 or 1")
    return pd.DataFrame(
        {
            "record_id": name + ":" + table[INDEX],
            "label": values.map(LABEL_TEXT).astype("boolean"),
        }
    )


def _source_rows(raw: Raw, columns: list[str], name: str) -> pd.DataFrame:
    """The given columns of the rows of set ``name``, as text; no other row is parsed.

    Two passes: the ``Source`` column alone says which lines belong to the set, and only those
    lines are then parsed for ``columns``. A label or structure value of another source is never
    read, not even into memory (found by the Codex review, 2026-11-27).

    Raises:
        ValueError: An unknown ``name``, no row of its source, an index that is not a
            non-negative integer, or a second pass that does not return exactly the set's rows.
    """
    if name not in SOURCES:
        raise ValueError(
            f"unknown bh-hte-ood set {name!r}; expected one of {sorted(SOURCES)}"
        )
    data = raw.read_bytes() if isinstance(raw, Path) else raw.read()
    sources = pd.read_csv(io.BytesIO(data), usecols=["Source"], dtype=str)["Source"]
    keep = {position + 1 for position in np.flatnonzero(sources == SOURCES[name])}
    if not keep:
        raise ValueError(f"no {TITLES[name]} rows ({SOURCES[name]!r}) in the file")
    rows = pd.read_csv(
        io.BytesIO(data),
        usecols=columns,
        dtype=str,
        keep_default_na=False,
        na_values=[""],
        skiprows=lambda line: line != 0 and line not in keep,
    )
    # A quoted line break would shift the line numbers; then the rows read are not the set's.
    if len(rows) != len(keep) or (rows["Source"] != SOURCES[name]).any():
        raise ValueError(f"the {name} rows could not be read line by line")
    if not rows[INDEX].fillna("").str.fullmatch(r"\d+").all():
        raise ValueError(f"a {name} row has no integer index in 'Unnamed: 0'")
    return rows

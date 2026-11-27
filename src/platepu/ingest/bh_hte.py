"""bh-hte-ood adapter: the JnJ25 rows of the curated CSV, structure only (ADR 041).

JnJ25 (Neves et al., Nat. Comput. Sci. 2026) is the held-out BH TEST set. Only the structure columns
of the rows with ``Source == "JNJ HTE 2024"`` are ever read here; the other seven sources and the
outcome columns stay unread (``usecols``). Every column is read as text and the source filter runs
before any value is interpreted, so a row of another source can never change how a JnJ25 row reads.
The authors' binary label is read separately, by the benchmark stage alone, through
``authors_labels``. The reasons are in docs/design/rebuild.md, "JnJ25 of bh-hte-ood".
"""

from pathlib import Path
from typing import IO

import pandas as pd

from platepu.ingest.record import ReactionRecord, RejectedRow

SOURCE = "bh_hte"
JNJ_SOURCE = "JNJ HTE 2024"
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


def read_bh_hte(raw: Raw) -> tuple[list[ReactionRecord], list[RejectedRow]]:
    """Read the JnJ25 rows into records, with the same signature as every other adapter.

    Raises:
        ValueError: A JnJ25 row misses a structure value or has no integer index, or the file
            has no JnJ25 row. The pinned file has neither (counted 2026-11-18), so either means
            the input is not the file this was built for.
    """
    table = _jnj_rows(raw, STRUCTURE_COLUMNS)
    missing = int(table.isna().sum().sum())
    if missing:
        raise ValueError(f"JnJ25 rows have {missing} missing structure values")
    records = [
        ReactionRecord(
            source=SOURCE,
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


def authors_labels(raw: Raw) -> pd.DataFrame:
    """The authors' binary label of every JnJ25 row, by ``record_id`` (ADR 041 point 1).

    Raises:
        ValueError: A label is not one of ``LABEL_TEXT``; nothing here may guess another value.
    """
    table = _jnj_rows(raw, [INDEX, "Source", LABEL_COLUMN])
    values = table[LABEL_COLUMN]
    if not values.isin(list(LABEL_TEXT)).all():
        raise ValueError("JnJ25 labels must be 0 or 1")
    return pd.DataFrame(
        {
            "record_id": SOURCE + ":" + table[INDEX],
            "label": values.map(LABEL_TEXT).astype("boolean"),
        }
    )


def _jnj_rows(raw: Raw, columns: list[str]) -> pd.DataFrame:
    """The given columns of the JnJ25 rows, as text; no other row's value is interpreted.

    Raises:
        ValueError: No JnJ25 row, or a JnJ25 index that is not a non-negative integer.
    """
    table = pd.read_csv(
        raw, usecols=columns, dtype=str, keep_default_na=False, na_values=[""]
    )
    jnj = table[table["Source"] == JNJ_SOURCE].reset_index(drop=True)
    if jnj.empty:
        raise ValueError("no JnJ25 rows in the file")
    if not jnj[INDEX].fillna("").str.fullmatch(r"\d+").all():
        raise ValueError("a JnJ25 row has no integer index in 'Unnamed: 0'")
    return jnj

"""AIChemEco adapter: the amide validation set of ADR 046, one record per well.

AIChemEco (Zhang et al., Chem. Sci. 2025, doi:10.1039/d5sc03364k) is read from the pinned
``all_HTE_with_condition.csv``. Only the structure columns, the condition IDs and ``yield`` are read
(``usecols``); the authors' class label, their model's prediction, their split and the free text
never are. The reasons are in docs/design/rebuild.md, "AIChemEco, the amide validation set".
"""

from pathlib import Path
from typing import IO

import pandas as pd

from platepu.ingest.record import ReactionRecord, RejectedRow

SOURCE = "aichemeco"
INDEX = "idx"
CONDITION_IDS = ["Activation_ID", "Additive_ID", "Base_ID", "solvent_id"]
COLUMNS = [
    INDEX, "sub_1_smiles", "sub_2_smiles", "product_smiles", *CONDITION_IDS,
    "condition_SMILES", "yield",
]  # fmt: skip

Raw = Path | IO[bytes]


def read_aichemeco(raw: Raw) -> tuple[list[ReactionRecord], list[RejectedRow]]:
    """Read every well into a record, with the same signature as every other adapter.

    The acid (``sub_2_smiles``) comes first so it plays the class's first role; the agents are the
    condition SMILES as written, for provenance only (the condition used is ``condition_ids``).

    Raises:
        ValueError: see ``_wells``.
    """
    wells = _wells(raw)
    records = [
        ReactionRecord(
            source=SOURCE,
            source_id=row[INDEX],
            licence="open",  # data licence unstated; TACIT lists MIT (rebuild.md, AIChemEco)
            reactants=(row["sub_2_smiles"], row["sub_1_smiles"]),
            agents=tuple(row["condition_SMILES"].split(".")),
            solvents=(),
            products=(row["product_smiles"],),
            source_rxn=None,
            temperature_c=None,
            reaction_time_h=None,
            yield_pct=100 * float(row["yield"]),
            yield_kind="hte_yield",
            year=None,
            source_document=None,
        )
        for row in wells.to_dict(orient="records")
    ]
    return records, []


def condition_ids(raw: Raw) -> pd.DataFrame:
    """``record_id`` and the condition of every well, ``"Activation/Additive/Base/solvent"``.

    The ID combination, not ``condition_id``: IDs 9 and 75 hold the same reagents, so they are one
    condition here (counted 2026-11-27).
    """
    wells = _wells(raw)
    return pd.DataFrame(
        {
            "record_id": SOURCE + ":" + wells[INDEX],
            "condition": wells[CONDITION_IDS].agg("/".join, axis=1),
        }
    )


def _wells(raw: Raw) -> pd.DataFrame:
    """The read columns as text.

    Raises:
        ValueError: a missing value, an ``idx`` that is not a unique non-negative integer, or a
            yield outside 0 to 1. The pinned file has none of these (counted 2026-11-27), so each
            means the input is not the file this was built for.
    """
    wells = pd.read_csv(
        raw, usecols=COLUMNS, dtype=str, keep_default_na=False, na_values=[""]
    )
    missing = int(wells.isna().sum().sum())
    if missing:
        raise ValueError(f"AIChemEco wells have {missing} missing values")
    if not wells[INDEX].str.fullmatch(r"\d+").all() or wells[INDEX].duplicated().any():
        raise ValueError("AIChemEco idx must be unique non-negative integers")
    if not pd.to_numeric(wells["yield"]).between(0, 1).all():
        raise ValueError("AIChemEco yield must be a fraction from 0 to 1")
    return wells

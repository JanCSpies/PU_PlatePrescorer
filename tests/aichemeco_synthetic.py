"""Made-up wells in the AIChemEco CSV layout, written to tmp_path by the tests (ADR 046).

No row of the real file is used or needed: the real CSV is never opened by a test. SMILES are
textbook molecules, the yields are invented fractions 0 to 1. Written 2026-11-27 before the code.

What the eight wells hold:
  idx 0, 1  benzoic acid + benzylamine, condition 1, yields 0.50 and 0.05: replicate wells
  idx 2     the same pair, condition 2, yield 0.10
  idx 3, 4  acetic acid + aniline, condition_id 9 and 75 with the same ID quadruple: one condition
  idx 5     benzoic acid + morpholine, condition 1, yield 0.0
  idx 6     benzoic acid + N,O-dimethylhydroxylamine (no amine of the class), yield 0.90
  idx 7     acetic acid + methanesulfonamide (no amine of the class), malformed condition_SMILES
"""

import hashlib
from pathlib import Path

import pandas as pd

from platepu.ingest.record import ReactionRecord

BENZOIC_ACID = "O=C(O)c1ccccc1"
ACETIC_ACID = "CC(=O)O"
BENZYLAMINE = "NCc1ccccc1"
ANILINE = "Nc1ccccc1"
MORPHOLINE = "C1COCCN1"
DIMETHYLHYDROXYLAMINE = "CNOC"
METHANESULFONAMIDE = "CS(N)(=O)=O"
MALFORMED = "CCN(CC)CC.C1CC("
CARBODIIMIDE_BASE = "CC(C)N=C=NC(C)C.CCN(CC)CC.ClCCl"
HATU_BASE = "CCN(C(C)C)C(C)C.CN(C)C=O"

COLUMNS = [
    "", "idx", "condition_id", "sub_1_smiles", "sub_2_smiles", "product_smiles",
    "Activation_ID", "Additive_ID", "Base_ID", "solvent_id", "yield", "yield_clf",
    "name0", "archive", "train_or_test", "y_pred", "condition_SMILES", "text",
]  # fmt: skip

# (idx, condition_id, amine, acid, product, activation, additive, base, solvent, yield, condition_SMILES)
WELLS = [
    (0, 1, BENZYLAMINE, BENZOIC_ACID, "O=C(NCc1ccccc1)c1ccccc1", "R2", "A5", "B1", "S1", 0.50, CARBODIIMIDE_BASE),
    (1, 1, BENZYLAMINE, BENZOIC_ACID, "O=C(NCc1ccccc1)c1ccccc1", "R2", "A5", "B1", "S1", 0.05, CARBODIIMIDE_BASE),
    (2, 2, BENZYLAMINE, BENZOIC_ACID, "O=C(NCc1ccccc1)c1ccccc1", "R2", "A5", "B1", "S2", 0.10, HATU_BASE),
    (3, 9, ANILINE, ACETIC_ACID, "CC(=O)Nc1ccccc1", "R1", "A1", "B2", "S3", 0.15, HATU_BASE),
    (4, 75, ANILINE, ACETIC_ACID, "CC(=O)Nc1ccccc1", "R1", "A1", "B2", "S3", 0.25, CARBODIIMIDE_BASE),
    (5, 1, MORPHOLINE, BENZOIC_ACID, "O=C(c1ccccc1)N1CCOCC1", "R2", "A5", "B1", "S1", 0.0, CARBODIIMIDE_BASE),
    (6, 1, DIMETHYLHYDROXYLAMINE, BENZOIC_ACID, "CON(C)C(=O)c1ccccc1", "R2", "A5", "B1", "S1", 0.90, CARBODIIMIDE_BASE),
    (7, 2, METHANESULFONAMIDE, ACETIC_ACID, "CC(=O)NS(C)(=O)=O", "R2", "A5", "B1", "S2", 0.30, MALFORMED),
]  # fmt: skip

CONDITIONS = {1: "R2/A5/B1/S1", 2: "R2/A5/B1/S2", 9: "R1/A1/B2/S3", 75: "R1/A1/B2/S3"}


def write_csv(path: Path, wells: list[tuple] = WELLS, **override: object) -> Path:
    """Write the wells in the real layout (unnamed pandas index first); ``override`` replaces a whole column."""
    rows = [
        (i, *well[:10], 1, "n", "a", "train", 0.5, well[10], "t")
        for i, well in enumerate(wells)
    ]
    table = pd.DataFrame(rows, columns=COLUMNS)
    for column, values in override.items():
        table[column] = values
    table.to_csv(path, index=False)
    return path


def sha256(path: Path) -> str:
    """Hex sha256 of a file, as the benchmark YAML pins it."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def expected_records() -> list[ReactionRecord]:
    """The records the adapter must give for WELLS, written out by hand (acid first)."""
    return [
        ReactionRecord(
            source="aichemeco", source_id=str(idx), licence="open",
            reactants=(acid, amine), agents=tuple(base.split(".")), solvents=(),
            products=(product,), source_rxn=None, temperature_c=None,
            reaction_time_h=None, yield_pct=100 * fraction, yield_kind="hte_yield",
            year=None, source_document=None,
        )
        for idx, _, amine, acid, product, _, _, _, _, fraction, base in WELLS
    ]  # fmt: skip


def expected_conditions() -> pd.DataFrame:
    """record_id and condition ('R2/A5/B1/S1') of every well, as ``condition_ids`` must give them."""
    return pd.DataFrame(
        {
            "record_id": [f"aichemeco:{well[0]}" for well in WELLS],
            "condition": [CONDITIONS[well[1]] for well in WELLS],
        }
    )

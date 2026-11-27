"""Made-up rows in the bh-hte-ood CSV layout, written to tmp_path by the tests (ADR 041).

No row of the real file is used or needed: the real CSV is never opened by a test. SMILES are
textbook molecules, and the labels are invented. Written 2026-11-27 before the code.
"""

import hashlib
from pathlib import Path

import pandas as pd

JNJ = "JNJ HTE 2024"
PD_CATALYST = "CC(=O)O[Pd]OC(C)=O"
NAOTBU = "[Na+].CC(C)(C)[O-]"
K2CO3 = "O=C([O-])[O-].[K+].[K+]"
THF_TOLUENE = "C1CCOC1.Cc1ccccc1"
BROMOBENZENE = "Brc1ccccc1"
MORPHOLINE = "C1COCCN1"
BROMOCHLOROBENZENE = "Clc1ccc(Br)cc1"
METHYLAMINE_HCL = "CN.Cl"

# (Unnamed: 0, Source, aryl, amine, catalyst, base, solvent, product, Yield, labels)
ROWS = [
    (
        10,
        JNJ,
        BROMOBENZENE,
        MORPHOLINE,
        PD_CATALYST,
        NAOTBU,
        THF_TOLUENE,
        "c1ccc(cc1)N1CCOCC1",
        "x",
        1,
    ),
    (
        11,
        JNJ,
        BROMOBENZENE,
        MORPHOLINE,
        PD_CATALYST,
        K2CO3,
        THF_TOLUENE,
        "c1ccc(cc1)N1CCOCC1",
        "x",
        0,
    ),
    (
        12,
        JNJ,
        BROMOCHLOROBENZENE,
        MORPHOLINE,
        PD_CATALYST,
        NAOTBU,
        "C1CCOC1",
        "Clc1ccc(cc1)N1CCOCC1",
        "x",
        1,
    ),
    (
        13,
        JNJ,
        BROMOBENZENE,
        METHYLAMINE_HCL,
        PD_CATALYST,
        NAOTBU,
        "C1CCOC1",
        "CNc1ccccc1",
        "x",
        0,
    ),
    (14, "Merck 2025", "this is not smiles", "nor this", "", "", "", "", "x", 1),
]
COLUMNS = [
    "Unnamed: 0", "Source", "Aryl SMILES", "Amine SMILES", "Catalyst SMILES",
    "Base SMILES", "Solvent SMILES", "Product SMILES", "Yield", "labels",
]  # fmt: skip


def write_csv(path: Path, rows: list[tuple] = ROWS, **override: object) -> Path:
    """Write the rows as a CSV; ``override`` replaces a whole column, e.g. ``labels=[...]`` or ``**{"Unnamed: 0": [...]}``."""
    table = pd.DataFrame(rows, columns=COLUMNS)
    for column, values in override.items():
        table[column] = values
    table.to_csv(path, index=False)
    return path


def sha256(path: Path) -> str:
    """Hex sha256 of a file, as the benchmark YAML pins it."""
    return hashlib.sha256(path.read_bytes()).hexdigest()

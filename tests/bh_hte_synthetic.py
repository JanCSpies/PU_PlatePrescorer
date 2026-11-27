"""Made-up rows in the bh-hte-ood CSV layout, written to tmp_path by the tests (ADR 041).

No row of the real file is used or needed: the real CSV is never opened by a test. SMILES are
textbook molecules, and the labels are invented. Written 2026-11-27 before the code.
"""

import hashlib
from pathlib import Path

import pandas as pd

JNJ = "JNJ HTE 2024"
MERCK = "Merck 2025"
OTHER_SOURCE = "Some Other 2023"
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


# Made-up `Merck 2025` rows (JACS.25, the validation set; ADR 046, ADR 049), one condition set each.
# Ids 20 to 24. Written 2026-11-27. With JnJ rows 10 to 13 of ROWS they give, per row:
#   20  bromobenzene (JnJ25 aryl halide, other spelling) + piperidine      shares a test substrate
#   21  4-bromotoluene + morpholine (JnJ25 amine, other spelling)          shares a test substrate
#   22  4-bromoanisole + piperidine                                        scored, label 1
#   23  4-bromoaniline (free NH2, second amine site) + piperidine          outside single-site
#   24  4-bromobenzonitrile + piperidine                                   scored, label 0
PIPERIDINE = "C1CCNCC1"
MERCK_ROWS = [
    (20, MERCK, "c1ccc(Br)cc1", PIPERIDINE, PD_CATALYST, NAOTBU, "C1CCOC1", "c1ccc(cc1)N1CCCCC1", "x", 1),
    (21, MERCK, "Cc1ccc(Br)cc1", "O1CCNCC1", PD_CATALYST, NAOTBU, "C1CCOC1", "Cc1ccc(cc1)N1CCOCC1", "x", 0),
    (22, MERCK, "COc1ccc(Br)cc1", PIPERIDINE, PD_CATALYST, NAOTBU, "C1CCOC1", "COc1ccc(cc1)N1CCCCC1", "x", 1),
    (23, MERCK, "Nc1ccc(Br)cc1", PIPERIDINE, PD_CATALYST, NAOTBU, "C1CCOC1", "Nc1ccc(cc1)N1CCCCC1", "x", 1),
    (24, MERCK, "N#Cc1ccc(Br)cc1", PIPERIDINE, PD_CATALYST, NAOTBU, "C1CCOC1", "N#Cc1ccc(cc1)N1CCCCC1", "x", 0),
]  # fmt: skip
# A row of another source: broken on purpose, so reading it by mistake fails or shows.
OTHER_ROW = (30, OTHER_SOURCE, "not smiles", "nor this", "", "", "", "", "x", 1)
# The file of the validation tests: four JnJ rows, five valid Merck rows and a row to be never read.
# The labels of every row that is not Merck are garbage: only Merck labels may be read for JACS.25.
BOTH_ROWS = [
    *(row[:-1] + ("do-not-read",) for row in ROWS[:4]),
    *MERCK_ROWS,
    OTHER_ROW[:-1] + ("do-not-read",),
]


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

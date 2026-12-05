"""What re-folding a Morgan fingerprint to fewer bits leaves.

Descriptive only: no label, neither axis. RDKit folds an environment into ``hash % fpSize``, so when
``n`` divides the source width the bucket at width ``n`` is the sum of the source buckets at
**stride n** -- bucket j collects j, j + n, j + 2n and so on. Re-folding is therefore exact and needs
no stage F rebuild. This chooses the candidate grid.

Corrected 2026-12-05. The reshape summed **adjacent** blocks instead
(``reshape(rows, width, -1).sum(axis=2)``), which is the transpose of the fold RDKit performs: with
source counts 3 at bucket 1 and 2 at bucket 5, folding 8 bits to 4 gave 3 at bucket 0 and 2 at bucket
2 where it must give 5 at bucket 1. Every row this script printed below the source width -- bits
used, mean set bits per molecule, distinct fingerprints, share unique -- was therefore wrong, and so
is any number taken from it (ADR 018's candidate grid). The 2,048-wide row was right: there the
reshape is the identity. The numbers must be re-measured before they are cited again.

Usage:
    uv run python scripts/counts/count_fold_width.py ~/University/Phd/Dataset/Datasets
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from platepu.features.blocks import block_matrix

if len(sys.argv) != 2:
    raise SystemExit("usage: scripts/counts/count_fold_width.py <Datasets root>")
ROOT = Path(sys.argv[1]).expanduser() / "derived"
rows = pd.read_parquet(
    f"{ROOT}/private/features/amide_coupling/substrates.parquet",
    columns=["key_stereo", "morgan_near"],
)
print(f"substrates: {len(rows):,}")

BLOCK = "morgan_near"
counts = block_matrix(rows, BLOCK).astype(np.int32)
print(f"\n=== {BLOCK}")
print(
    f"  {'width':>6} {'bits used':>10} {'mean set/mol':>13} {'distinct fps':>13} {'share unique':>13}"
)
SOURCE_WIDTH = counts.shape[1]
for width in (2048, 1024, 512, 256, 128, 64, 32, 16, 8, 4):
    if SOURCE_WIDTH % width:
        # Folding is only the sum over a stride when the target divides the source; anything else
        # would need a modulo per bucket, and no grid this project measures asks for it.
        raise ValueError(
            f"width {width} does not divide the source width {SOURCE_WIDTH}"
        )
    folded = counts.reshape(len(counts), -1, width).sum(axis=1)
    present = folded > 0
    distinct = len({row.tobytes() for row in present})
    print(
        f"  {width:>6} {int((present.any(0)).sum()):>10} {present.sum(1).mean():>13.1f} "
        f"{distinct:>13,} {distinct / len(counts):>12.1%}"
    )

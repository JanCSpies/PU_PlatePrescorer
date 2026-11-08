"""Pooled within-amine ROC-AUC on the Chemlex validation pairs: the primary test of ADR 008 item 6.

**The question.** Fix an amine. Can a scorer tell its good acid partners from its bad ones? B4, B5
and B6 read only amine columns, so inside one amine every acid gets the same score and their answer
is **exactly 0.5 by construction**. The opponent is a constant, which is why this is the strongest
test the data allow.

**The statistic is pooled, not averaged.** Mann-Whitney over every (positive acid, negative acid)
pair that shares an amine (the flat key), one comparison each, ties counting one half. The median
usable amine has one positive, so a per-amine AUC takes three values and a mean of them is noise.

**The interval is Owen's pigeonhole bootstrap on flat keys**, 2,000 resamples, seed 20261102, as
ADR 031 item 5 fixed for the validation read. A resample draws acids and amines with replacement.
A comparison of acids i and j under amine b weighs ``count(i) * count(j) * count(b)``: two copies
of an amine are two amines, and comparisons never cross copies, so the amine count enters once.

Printed beside it, as ADR 008 item 6 asks: how many amines carried the comparisons, and the same
statistic on the amines with at least three positives and three negatives. The run stops if B4, B5
or B6 is not exactly 0.5, because then the grouping is wrong and no other number can be trusted.

The test side is never opened; the validation file is checked by exact name.

Usage:
    uv run python scripts/counts/count_within_amine_aucs.py ~/University/Phd/Dataset/Datasets \\
        ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet
"""

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

# Fixed before any within-amine number was seen, equal to the validation read (ADR 031 item 5).
RESAMPLES = 2000
SEED = 20261102
DENSE = 3  # positives and negatives an amine needs for the robustness check (ADR 008 item 6)

PAIR = ["key_a_stereo", "key_b_stereo"]
LABEL_COLUMNS = [*PAIR, "key_a_flat", "key_b_flat", "label"]
AMINE_ONLY = ("B4", "B5", "B6")
CONFIGURATIONS = sorted(
    f"pu_score_{arm}_{block}"
    for arm in ("naive", "spy")
    for block in ("morgan", "morgan_centre", "morgan_near")
)


@dataclass(frozen=True)
class Comparisons:
    """Every within-amine (positive, negative) pair: its two rows, its amine, its value."""

    positive_row: np.ndarray
    negative_row: np.ndarray
    amine: np.ndarray
    value: np.ndarray


def within_amine_comparisons(
    positive: np.ndarray, scores: np.ndarray, amine_index: np.ndarray
) -> Comparisons:
    """Pair each positive with each negative of the same amine; 1 if ranked right, 0.5 if tied."""
    rows = pd.DataFrame({"amine": amine_index, "row": np.arange(len(positive))})
    pairs = rows[positive].merge(rows[~positive], on="amine", suffixes=("_p", "_n"))
    positive_row = pairs["row_p"].to_numpy()
    negative_row = pairs["row_n"].to_numpy()
    above = scores[positive_row] > scores[negative_row]
    tied = scores[positive_row] == scores[negative_row]
    return Comparisons(
        positive_row, negative_row, pairs["amine"].to_numpy(), above + 0.5 * tied
    )


def pooled_auc(value: np.ndarray, weight: np.ndarray) -> float:
    """The weighted share of comparisons won."""
    return float((value * weight).sum() / weight.sum())


def comparison_weight(
    comparisons: Comparisons,
    acid_index: np.ndarray,
    acid_count: np.ndarray,
    amine_count: np.ndarray,
) -> np.ndarray:
    """A comparison's weight in one resample: both acids' draw counts times its amine's, once."""
    acid_p = acid_count[acid_index[comparisons.positive_row]]
    acid_n = acid_count[acid_index[comparisons.negative_row]]
    return (acid_p * acid_n * amine_count[comparisons.amine]).astype(float)


def pigeonhole_interval(
    comparisons: Comparisons, acid_index: np.ndarray, amine_index: np.ndarray
) -> tuple[float, float]:
    """The 95 % interval over acid and amine resamples; a resample with no comparison is skipped."""
    generator = np.random.default_rng(SEED)
    n_acids, n_amines = int(acid_index.max()) + 1, int(amine_index.max()) + 1
    values, skipped = [], 0
    for _ in range(RESAMPLES):
        acid_count = np.bincount(
            generator.integers(0, n_acids, n_acids), minlength=n_acids
        )
        amine_count = np.bincount(
            generator.integers(0, n_amines, n_amines), minlength=n_amines
        )
        weight = comparison_weight(comparisons, acid_index, acid_count, amine_count)
        if not weight.any():
            skipped += 1
            continue
        values.append(pooled_auc(comparisons.value, weight))
    if skipped:
        print(
            f"    ({skipped} of {RESAMPLES} resamples held no comparison and were skipped)"
        )
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def dense_amines(positive: np.ndarray, amine_index: np.ndarray) -> np.ndarray:
    """Rows whose amine has at least ``DENSE`` positives and ``DENSE`` negatives."""
    n_positive = np.bincount(amine_index, weights=positive)
    n_negative = np.bincount(amine_index, weights=~positive)
    dense = (n_positive >= DENSE) & (n_negative >= DENSE)
    return dense[amine_index]


def _scorers(scores_dir: Path) -> dict[str, pd.DataFrame]:
    """Every validation score column: the six PU tables and each baseline, by name."""
    columns = ["score_set", *PAIR, "score"]
    found = sorted(path.stem for path in scores_dir.glob("pu_score_*.parquet"))
    if found != CONFIGURATIONS:
        raise SystemExit(f"expected the six tables of ADR 031, found {found}")
    scorers = {
        stem: pd.read_parquet(scores_dir / f"{stem}.parquet", columns=columns)
        for stem in CONFIGURATIONS
    }
    baselines = pd.read_parquet(
        scores_dir / "baselines.parquet",
        columns=[*columns, "model", "feature_block", "p_width"],
    )
    for (model, block, width), rows in baselines.groupby(
        ["model", "feature_block", "p_width"], dropna=False
    ):
        name = "_".join(str(part) for part in (model, block, width) if pd.notna(part))
        scorers[name] = rows[columns]
    return {
        name: rows[rows["score_set"] == "validation"] for name, rows in scorers.items()
    }


def _keep(comparisons: Comparisons, keep: np.ndarray) -> Comparisons:
    """The comparisons where ``keep`` is true."""
    return Comparisons(
        comparisons.positive_row[keep],
        comparisons.negative_row[keep],
        comparisons.amine[keep],
        comparisons.value[keep],
    )


def _row(labels: pd.DataFrame, scored: pd.DataFrame, name: str) -> float:
    """Print one scorer's line; return its point estimate for the amine-only check."""
    merged = labels.merge(scored, on=PAIR, validate="one_to_one")
    if len(merged) != len(labels):
        raise SystemExit(
            f"{name}: {len(merged)} of {len(labels)} validation pairs matched"
        )
    positive = merged["label"].to_numpy(dtype=bool)
    acid_index = merged["acid_index"].to_numpy()
    amine_index = merged["amine_index"].to_numpy()
    every = within_amine_comparisons(
        positive, merged["score"].to_numpy(dtype=float), amine_index
    )
    dense = _keep(every, dense_amines(positive, amine_index)[every.positive_row])
    point, low, high = _estimate(every, acid_index, amine_index)
    dense_point, dense_low, dense_high = _estimate(dense, acid_index, amine_index)
    print(
        f"{name:32s} {point:7.4f} [{low:.4f}, {high:.4f}]   "
        f"{dense_point:7.4f} [{dense_low:.4f}, {dense_high:.4f}]"
    )
    return point


def _estimate(
    comparisons: Comparisons, acid_index: np.ndarray, amine_index: np.ndarray
) -> tuple[float, float, float]:
    """Point estimate and 95 % pigeonhole interval."""
    point = pooled_auc(comparisons.value, np.ones(len(comparisons.value)))
    return (point, *pigeonhole_interval(comparisons, acid_index, amine_index))


def main(argv: list[str] | None = None) -> None:
    """Refuse any file but validation, then print every scorer and check the amine-only three."""
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        raise SystemExit(
            "usage: count_within_amine_aucs.py <Datasets root> <validation parquet>"
        )
    root, valid = Path(argv[0]).expanduser(), Path(argv[1]).expanduser()
    if valid.name != "validation.parquet":
        raise SystemExit(f"refusing {valid.name}: only validation.parquet is ever read")
    scorers = _scorers(root / "derived/private/scores/amide_coupling/HATU_DIPEA_DMF")

    labels = pd.read_parquet(valid, columns=LABEL_COLUMNS)
    labels["acid_index"] = np.unique(labels["key_a_flat"], return_inverse=True)[1]
    labels["amine_index"] = np.unique(labels["key_b_flat"], return_inverse=True)[1]
    print(
        f"validation pairs {len(labels):,}; {labels['acid_index'].max() + 1} acid and "
        f"{labels['amine_index'].max() + 1} amine flat keys; {RESAMPLES:,} resamples, seed {SEED}"
    )
    print(
        f"\n{'scorer':32s} {'all amines, 95 % pigeonhole':>30s}   {'dense amines':>24s}"
    )
    points = {name: _row(labels, scored, name) for name, scored in scorers.items()}
    positive = labels["label"].to_numpy(dtype=bool)
    amine_index = labels["amine_index"].to_numpy()
    every = within_amine_comparisons(positive, np.zeros(len(labels)), amine_index)
    dense = dense_amines(positive, amine_index)
    n_dense = len(np.unique(amine_index[dense]))
    print(
        f"\ncarried by {len(np.unique(every.amine))} amines and {len(every.value):,} "
        f"comparisons; dense: {n_dense} amines with >= {DENSE} of each class, "
        f"{int(dense[every.positive_row].sum()):,} comparisons"
    )
    wrong = {name: points[name] for name in AMINE_ONLY if points[name] != 0.5}
    if wrong:
        raise SystemExit(f"amine-only baselines must give exactly 0.5: {wrong}")
    print("B4, B5, B6 give exactly 0.5, as they must")


if __name__ == "__main__":
    main()

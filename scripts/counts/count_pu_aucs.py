"""Validation ROC-AUC of every stage S2b configuration, with a substrate bootstrap (ADR 031).

The one read of the Chemlex **validation** labels for the PU models. Six configurations, three
feature blocks times two arms, against the baselines already read by
``scripts/counts/count_baseline_aucs.py``. The test side is never opened and the file name is
checked in ``main``.

**Why ROC-AUC and no tie-breaking.** It is the Mann-Whitney statistic: a tied pair contributes
exactly one half, so a heavily tied score column gives a correct figure whatever order the rows sit
in. That is not a detail here -- the ``morgan_centre`` configurations give 478 and 595 distinct
scores for 2,615 pairs. No enrichment at k is printed, because that one **does** depend on how a
tied group is ordered and an arbitrary order would be an uncontrolled parameter (ADR 031 item 4).

**Why the bootstrap resamples substrates and not pairs.** Validation pairs share acids and amines,
so their outcomes are correlated; resampling pairs would treat them as independent and give an
interval that is too narrow. Owen's pigeonhole bootstrap resamples the acids and the amines and
weights every pair by how many times each of its two substrates was drawn.

**Two intervals are printed, and the reason is a defect in the first one.** The run of 2026-11-02
used ``subsample_interval`` below, which collapses each draw with ``set(...)``: a substrate drawn
three times then counts once, so each resample keeps roughly 40 % of the pairs exactly once. That
is a subsample distribution, not the pigeonhole bootstrap ADR 031 item 5 named, its coverage is
unknown, and it is not comparable with the intervals ADR 008 and ADR 018 quote.
``pigeonhole_interval`` is the statistic that was pre-registered: it keeps the multiplicity as a
weight and resamples the **flat** keys, because our fingerprints are chirality-blind and two
stereoisomers are one molecule to every model here. Both are printed so the correction is visible
rather than silent; the point estimates were never affected.

Usage:
    uv run python scripts/counts/count_pu_aucs.py ~/University/Phd/Dataset/Datasets \\
        ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

# Fixed before the run, so neither is chosen once the numbers are visible (ADR 031 item 5).
RESAMPLES = 2000
SEED = 20261102

COLUMNS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat", "label"]

# The six tables ADR 031 item 2 reports, all of them and only them.
CONFIGURATIONS = frozenset(
    f"pu_score_{arm}_{block}"
    for arm in ("naive", "spy")
    for block in ("morgan", "morgan_centre", "morgan_near")
)


def weighted_auc(positive: np.ndarray, scores: np.ndarray, weight: np.ndarray) -> float:
    """ROC-AUC with a weight per pair; tied scores count half, as Mann-Whitney does.

    The same computation as ``scripts/counts/count_b2_vs_b3.py:weighted_auc``. Two copies is
    where §5 leaves it; if a third caller appears, this belongs in ``src/platepu/score/``.
    """
    _, group = np.unique(scores, return_inverse=True)
    negative_weight = np.bincount(
        group, weights=weight * ~positive, minlength=group.max() + 1
    )
    below = np.cumsum(negative_weight) - negative_weight
    positive_weight = weight * positive
    wins = positive_weight * (below[group] + 0.5 * negative_weight[group])
    return float(wins.sum() / (positive_weight.sum() * (weight * ~positive).sum()))


def pair_weight(
    acid_count: np.ndarray,
    amine_count: np.ndarray,
    acid_index: np.ndarray,
    amine_index: np.ndarray,
) -> np.ndarray:
    """A pair's weight in one resample: the product of its two substrates' draw counts."""
    return (acid_count[acid_index] * amine_count[amine_index]).astype(float)


def pigeonhole_interval(
    positive: np.ndarray,
    scores: np.ndarray,
    acid_index: np.ndarray,
    amine_index: np.ndarray,
) -> tuple[float, float]:
    """The 95 % interval ADR 031 item 5 pre-registered: Owen's pigeonhole bootstrap.

    A resample draws the acids and the amines independently with replacement and gives every pair
    the **product** of its two substrates' draw counts as its weight. A substrate drawn three times
    therefore carries its pairs three times, which is what resampling that substrate means; a
    substrate drawn none drops its pairs. A resample holding only one class carries no AUC and is
    skipped, with the count printed, because dropping them silently would narrow the interval.
    """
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
        weight = pair_weight(acid_count, amine_count, acid_index, amine_index)
        if not (weight * positive).any() or not (weight * ~positive).any():
            skipped += 1
            continue
        values.append(weighted_auc(positive, scores, weight))
    if skipped:
        print(
            f"    ({skipped} of {RESAMPLES} resamples held one class and were skipped)"
        )
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def subsample_interval(
    positive: np.ndarray, scores: np.ndarray, acids: np.ndarray, amines: np.ndarray
) -> tuple[float, float]:
    """The interval the 2026-11-02 run actually printed. **Kept only to show the correction.**

    It collapses each draw into a ``set``, so multiplicity is discarded and every kept pair counts
    once. Each resample therefore holds about 40 % of the pairs -- (1 - 1/e)^2 for the two sides --
    and the quantiles are those of a 40 % subsample, not of the pigeonhole bootstrap. Do not quote
    this interval; it is here so the journal's numbers can be reproduced alongside the right ones.
    """
    generator = np.random.default_rng(SEED)
    unique_acids, unique_amines = np.unique(acids), np.unique(amines)
    values = []
    for _ in range(RESAMPLES):
        kept_a = set(generator.choice(unique_acids, len(unique_acids), replace=True))
        kept_b = set(generator.choice(unique_amines, len(unique_amines), replace=True))
        keep = np.array(
            [a in kept_a and b in kept_b for a, b in zip(acids, amines, strict=True)]
        )
        if keep.sum() < 2 or len(np.unique(positive[keep])) < 2:
            continue
        values.append(roc_auc_score(positive[keep], scores[keep]))
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def main(argv: list[str] | None = None) -> None:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        raise SystemExit(
            "usage: scripts/counts/count_pu_aucs.py <Datasets root> <validation parquet>"
        )
    root, valid = Path(argv[0]).expanduser(), Path(argv[1]).expanduser()
    # A file-name check and not a substring test on the path: the test side is never read, and
    # `assert` would vanish under `python -O`.
    if valid.name != "validation.parquet":
        raise SystemExit(f"refusing {valid.name}: only validation.parquet is ever read")
    scores_dir = root / "derived/private/scores/amide_coupling/HATU_DIPEA_DMF"

    found = {path.stem for path in scores_dir.glob("pu_score_*.parquet")}
    if found != CONFIGURATIONS:
        raise SystemExit(
            f"ADR 031 reports exactly six tables; missing "
            f"{sorted(CONFIGURATIONS - found)}, unexpected {sorted(found - CONFIGURATIONS)}"
        )

    labels = pd.read_parquet(valid, columns=COLUMNS)
    print(
        f"validation pairs {len(labels):,}, positives {int(labels['label'].sum()):,} "
        f"({100 * labels['label'].mean():.1f} %); {RESAMPLES:,} substrate resamples, seed {SEED}"
    )
    _, acid_index = np.unique(labels["key_a_flat"], return_inverse=True)
    _, amine_index = np.unique(labels["key_b_flat"], return_inverse=True)
    print(
        f"resampled units: {acid_index.max() + 1} acid and {amine_index.max() + 1} amine "
        f"flat keys (ADR 031 item 5)"
    )
    print(
        f"\n{'configuration':30s} {'distinct':>9s} {'AUC':>7s} "
        f"{'95 % pigeonhole':>20s} {'(the 2026-11-02 subsample)':>28s}"
    )
    for path in sorted(scores_dir.glob("pu_score_*.parquet")):
        scored = pd.read_parquet(
            path, columns=["score_set", "key_a_stereo", "key_b_stereo", "score"]
        )
        scored = scored[scored["score_set"] == "validation"]
        merged = labels.merge(
            scored, on=["key_a_stereo", "key_b_stereo"], validate="one_to_one"
        )
        if len(merged) != len(labels):
            raise SystemExit(
                f"{path.stem}: {len(merged)} of {len(labels)} validation pairs matched"
            )
        positive = merged["label"].to_numpy(dtype=bool)
        value = merged["score"].to_numpy()
        auc = roc_auc_score(positive, value)
        low, high = pigeonhole_interval(positive, value, acid_index, amine_index)
        was_low, was_high = subsample_interval(
            positive,
            value,
            merged["key_a_stereo"].to_numpy(),
            merged["key_b_stereo"].to_numpy(),
        )
        print(
            f"{path.stem:30s} {merged['score'].nunique():9,d} {auc:7.4f} "
            f"  [{low:.4f}, {high:.4f}]      [{was_low:.4f}, {was_high:.4f}]"
        )
    # The bars, from the journal's post-rebuild table of 2026-10-29 and reproducible with
    # `scripts/counts/count_baseline_aucs.py`. B8 is 0.7221 at the class width; the 0.7115 that
    # older records carry is ADR 015's pre-cut-off measurement and is superseded, not unsourced.
    print(
        "\nalready read, for comparison (scripts/counts/count_baseline_aucs.py, 2026-10-29): "
        "B6 0.8221, B4 0.7426, B8 0.7221 (class width), B2 0.632 (class width), B7 0.5982"
    )


if __name__ == "__main__":
    main()

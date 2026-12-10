"""Size weights: the positives weighted to the pair-size distribution of U.

Literature pairs are larger than shelf pairs (median 33 against 21 to 22 heavy atoms, counted
2026-12-07). A positive in a size bin that U fills more than P gets a weight above 1, one in a
bin P over-fills a weight below 1; a U pair weighs 1. Size is never a feature:
it only weighs the positives.
"""

import numpy as np

# The bins start as the deciles of U's pair sizes, then merge until each holds enough positives.
SIZE_QUANTILES = 10


def size_bin_edges(
    unlabeled_size: np.ndarray, positive_size: np.ndarray, min_positives: int
) -> np.ndarray:
    """Inner bin edges: U's deciles, merged left to right until every bin holds ``min_positives``
    positives and at least one U pair.

    A bin ``i`` holds the sizes ``edges[i - 1] <= size < edges[i]``. A bin that is short of
    positives or holds no U pair is merged with its right neighbour (the last bin with its left
    one). Without the U check, a first decile equal to U's smallest size would leave the bin below
    it with positives and no U pair, and give those positives a weight of 0.

    Raises:
        ValueError: there are fewer positives than ``min_positives``: no bin can be filled.
    """
    if len(positive_size) < min_positives:
        raise ValueError(
            f"{len(positive_size)} positive(s), fewer than size_bin_min_positives "
            f"{min_positives}: no size bin can be filled"
        )
    cuts = np.arange(1, SIZE_QUANTILES) / SIZE_QUANTILES
    edges = list(np.unique(np.quantile(unlabeled_size, cuts)))
    while edges:
        n_bins = len(edges) + 1
        positives = np.bincount(
            np.searchsorted(edges, positive_size, side="right"), minlength=n_bins
        )
        unlabeled = np.bincount(
            np.searchsorted(edges, unlabeled_size, side="right"), minlength=n_bins
        )
        short = np.flatnonzero((positives < min_positives) | (unlabeled == 0))
        if not short.size:
            break
        edges.pop(min(int(short[0]), len(edges) - 1))
    return np.asarray(edges, dtype=float)


def size_weights(
    pair_size: np.ndarray, target: np.ndarray, min_positives: int
) -> np.ndarray:
    """One weight per row: (share of U in its size bin) / (share of P in it) for a positive, 1 for U.

    The weights of the positives average exactly 1, so P keeps its total weight against U and only
    its size distribution changes.

    Args:
        pair_size: Summed heavy atoms of each pair.
        target: 1 for a positive, 0 for an unlabeled pair.
        min_positives: The fewest positives one size bin may hold.

    Raises:
        ValueError: a size is missing, or there is no unlabeled pair, or too few positives.
    """
    if np.isnan(pair_size).any():
        raise ValueError("a pair has no size: its weight cannot be placed in a bin")
    positive = target == 1
    if positive.all():
        raise ValueError(
            "no unlabeled pair: there is no size distribution to weight to"
        )
    edges = size_bin_edges(pair_size[~positive], pair_size[positive], min_positives)
    bins = np.searchsorted(edges, pair_size, side="right")
    n_bins = len(edges) + 1
    share_u = np.bincount(bins[~positive], minlength=n_bins) / (~positive).sum()
    share_p = np.bincount(bins[positive], minlength=n_bins) / positive.sum()
    weight = np.ones(len(target), dtype=np.float64)
    weight[positive] = (share_u / share_p)[bins[positive]]
    return weight


def effective_size(weight: np.ndarray) -> float:
    """(sum of weights)^2 / sum of squared weights: how many equal-weight rows they are worth."""
    return float(weight.sum() ** 2 / (weight**2).sum())

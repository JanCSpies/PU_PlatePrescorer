"""The one place a feature block becomes a matrix (ADR 018).

A "block" is what the model is allowed to see. Until 2026-12-05 there were six: three fingerprints
(``morgan``, ``morgan_centre``, ``morgan_near``) and three assembled from scalar columns (the nine
hand-written descriptors, with and without size, and size alone). They existed to be compared
against each other by the baselines and the size control, and that comparison is over: every
shipped config fits ``morgan_near`` (ADR 030, ADR 050), so one fingerprint is left and the scalar
blocks went with the baselines.

This module converts and nothing else. It does **not** binarise: a caller that wants bits writes
``matrix > 0`` itself, so the one place that decides what a count of 3 means is the caller that
cares.
"""

import numpy as np
import pandas as pd

# Columns holding one fixed-size count vector per substrate (stage F writes uint8, 2,048 wide).
# `morgan_near` is rooted on every atom within the configured distance of the reacting atom;
# the distance is per reaction class (ADR 030), which is why the name carries no number.
FINGERPRINT_BLOCKS = ("morgan_near",)


def block_matrix(substrates: pd.DataFrame, block: str) -> np.ndarray:
    """``block`` as a dense float64 matrix, one row per substrate in ``substrates``' own order.

    Args:
        substrates: Any frame carrying the block's column; the stage F table, or a subset of it.
        block: A fingerprint column (``FINGERPRINT_BLOCKS``).

    Returns:
        ``(len(substrates), width)`` of float64, values unchanged -- counts stay counts.

    Raises:
        ValueError: ``block`` is not a block this project defines, or it is one whose column this
            frame does not carry. The two are different mistakes -- a misspelt name against a table
            built without that column -- so they raise different messages.
    """
    if block in FINGERPRINT_BLOCKS:
        _require(substrates, (block,), block)
        return np.stack(
            [np.asarray(fingerprint) for fingerprint in substrates[block]]
        ).astype(np.float64)
    raise ValueError(
        f"unknown feature block {block!r}; known blocks: {sorted(FINGERPRINT_BLOCKS)}"
    )


def _require(substrates: pd.DataFrame, columns: tuple[str, ...], block: str) -> None:
    """Refuse a known block whose columns this frame lacks, naming every one of them."""
    missing = [name for name in columns if name not in substrates.columns]
    if missing:
        raise ValueError(
            f"the feature table lacks column(s) {missing} of block {block!r}"
        )

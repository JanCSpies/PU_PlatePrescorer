"""The statistics of the one benchmark read (ADR 059, ADR 064): scores and labels in, numbers out.

Two questions are asked of a ranking of measured pairs.

1. **Can it rank acids within one amine?** Every (positive, negative) pair of measured pairs that
   share a role-B substrate is one comparison; the statistic is the share of comparisons the
   ranking gets right, a tie counting half, pooled over all role-B substrates (never a mean of
   per-substrate values). A scorer that reads only the role-B side scores 0.5 by construction.
2. **Does picking by score find more hits than picking at random?** The hit rate of the ``k``
   best-scored pairs against the hit rate of ``k`` pairs drawn at random from the same panel.

The uncertainty of the first is Owen's pigeonhole bootstrap: role-A keys and role-B keys are
resampled independently, and a pair is weighted by the product of its two multiplicities. Nothing
here opens a file; the script that calls it is the one place that reads an outcome.
"""

from dataclasses import dataclass, fields
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

A, B = "key_a_flat", "key_b_flat"


@dataclass(frozen=True)
class ReadRule:
    """What the one read computes, fixed in ``configs/benchmarks/<name>.yml`` before it happens.

    Attributes:
        condition_family: The condition family of the class whose measured rows are read.
        k: How many pairs a selection holds: one plate.
        n_draws: Bootstrap draws, and random selections of ``k``.
        seed: For the bootstrap, the random selections and the shuffled reference.
    """

    condition_family: str
    k: int
    n_draws: int
    seed: int


def load_read_rule(path: Path) -> ReadRule:
    """Read the ``read`` block of a benchmark YAML; it must hold exactly the ``ReadRule`` keys."""
    block = yaml.safe_load(path.read_text(encoding="utf-8")).get("read")
    wanted = {field.name for field in fields(ReadRule)}
    if not isinstance(block, dict) or set(block) != wanted:
        raise ValueError(f"{path}: read must hold exactly the keys {sorted(wanted)}")
    numbers = [block[key] for key in ("k", "n_draws", "seed")]
    if any(isinstance(value, bool) or not isinstance(value, int) for value in numbers):
        raise ValueError(
            f"{path}: read.k, read.n_draws and read.seed must be whole numbers"
        )
    return ReadRule(
        str(block["condition_family"]), block["k"], block["n_draws"], block["seed"]
    )


@dataclass(frozen=True)
class GroupWins:
    """The comparisons of one role-B substrate.

    Attributes:
        b_key: The role-B substrate the pairs share.
        positive_a: The role-A keys of its positive pairs.
        negative_a: The role-A keys of its negative pairs.
        wins: One row per positive, one column per negative: 1 where the positive scores higher,
            0.5 on a tie, 0 where it scores lower.
    """

    b_key: str
    positive_a: np.ndarray
    negative_a: np.ndarray
    wins: np.ndarray


def group_wins(panel: pd.DataFrame, score: str) -> list[GroupWins]:
    """The comparisons of every role-B substrate that has a positive and a negative pair.

    Args:
        panel: One row per flat pair, with ``key_a_flat``, ``key_b_flat``, a boolean ``label`` and
            the score column.
        score: The column to rank by; higher means more likely positive.

    Raises:
        ValueError: a flat pair is repeated, a label is missing or a score is not finite.
    """
    if panel.duplicated([A, B]).any():
        raise ValueError("the panel repeats a flat pair; one row per pair")
    if panel["label"].isna().any() or not np.isfinite(panel[score]).all():
        raise ValueError(f"the panel has a missing label or a non-finite {score}")
    groups = []
    for b_key, rows in panel.groupby(B, sort=True):
        is_positive = rows["label"].to_numpy(dtype=bool)
        if is_positive.all() or not is_positive.any():
            continue
        values = rows[score].to_numpy(dtype=float)
        gap = values[is_positive][:, None] - values[~is_positive][None, :]
        keys = rows[A].to_numpy()
        groups.append(
            GroupWins(
                str(b_key),
                keys[is_positive],
                keys[~is_positive],
                (gap > 0) + 0.5 * (gap == 0),
            )
        )
    return groups


def pooled_auc(
    groups: list[GroupWins],
    a_weight: pd.Series | None = None,
    b_weight: pd.Series | None = None,
) -> tuple[float, float]:
    """``(auc, comparisons)``: the weighted share of comparisons won, and their weighted number.

    A comparison weighs the product of the multiplicities of its two role-A substrates and of its
    role-B substrate; without weights every comparison weighs one. ``auc`` is NaN when there is no
    comparison.
    """
    won = total = 0.0
    for group in groups:
        positive = 1.0 if a_weight is None else a_weight[group.positive_a].to_numpy()
        negative = 1.0 if a_weight is None else a_weight[group.negative_a].to_numpy()
        scale = 1.0 if b_weight is None else float(b_weight[group.b_key])
        cell = np.ones_like(group.wins) * np.reshape(positive, (-1, 1)) * negative
        won += scale * float((group.wins * cell).sum())
        total += scale * float(cell.sum())
    return (won / total if total else float("nan")), total


def pigeonhole_interval(
    groups: list[GroupWins], panel: pd.DataFrame, n_draws: int, seed: int
) -> dict[str, float | int]:
    """The 2.5th and 97.5th percentile of ``pooled_auc`` over pigeonhole bootstrap draws.

    Each draw resamples the panel's role-A keys and its role-B keys with replacement, each as often
    as there are distinct keys. A draw that leaves no comparison is counted and left out.
    """
    a_keys, b_keys = np.sort(panel[A].unique()), np.sort(panel[B].unique())
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n_draws):
        a_weight = pd.Series(
            rng.multinomial(len(a_keys), [1 / len(a_keys)] * len(a_keys)), a_keys
        )
        b_weight = pd.Series(
            rng.multinomial(len(b_keys), [1 / len(b_keys)] * len(b_keys)), b_keys
        )
        value = pooled_auc(groups, a_weight, b_weight)[0]
        if not np.isnan(value):
            draws.append(value)
    if not draws:
        return {"low": float("nan"), "high": float("nan"), "defined_draws": 0}
    low, high = np.quantile(draws, [0.025, 0.975])
    return {"low": float(low), "high": float(high), "defined_draws": len(draws)}


def within_amine(
    panel: pd.DataFrame, score: str, n_draws: int, seed: int
) -> dict[str, object]:
    """The first question for one score column: the pooled value, what carried it, its interval.

    ``at_least_3_each`` is the same value over the role-B substrates with at least three positive
    and three negative pairs (ADR 008 item 6), where one lucky comparison cannot carry the result.
    """
    groups = group_wins(panel, score)
    auc, comparisons = pooled_auc(groups)
    solid = [g for g in groups if min(len(g.positive_a), len(g.negative_a)) >= 3]
    return {
        "auc": auc,
        "comparisons": int(comparisons),
        "groups": len(groups),
        "interval": pigeonhole_interval(groups, panel, n_draws, seed),
        "at_least_3_each": {"auc": pooled_auc(solid)[0], "groups": len(solid)},
    }


def same_stratum(
    panel: pd.DataFrame, stratum: pd.Series, score: str
) -> tuple[float, int]:
    """``(auc, comparisons)`` over the comparisons whose two role-A substrates share a stratum.

    With the heavy-atom decile as the stratum this asks whether the ranking still orders acids of
    the same size, which a ranking by size alone cannot do.

    Raises:
        ValueError: a role-A substrate of the panel has no stratum.
    """
    labels = panel[A].map(stratum)
    if labels.isna().any():
        raise ValueError("a role-A substrate of the panel has no stratum")
    groups = [
        group
        for _, rows in panel.groupby(labels.to_numpy(), sort=True)
        for group in group_wins(rows, score)
    ]
    auc, comparisons = pooled_auc(groups)
    return auc, int(comparisons)


def top_k_hits(panel: pd.DataFrame, score: str, k: int) -> int:
    """The positives among the ``k`` best-scored pairs; ties at the cut go by the flat keys.

    Raises:
        ValueError: the panel has fewer than ``k`` pairs.
    """
    if len(panel) < k:
        raise ValueError(f"the panel has {len(panel)} pairs, fewer than k = {k}")
    picked = panel.sort_values([score, A, B], ascending=[False, True, True]).head(k)
    return int(picked["label"].sum())


def random_hits(
    panel: pd.DataFrame, k: int, hits: int, n_draws: int, seed: int
) -> dict[str, float]:
    """What ``k`` pairs drawn at random from the panel find, and how often that reaches ``hits``.

    Returns:
        ``mean``, and ``low`` and ``high`` (the central 95 % of the draws), in hits; and
        ``share_at_least``, the share of draws with at least ``hits`` positives.
    """
    labels = panel["label"].to_numpy(dtype=bool)
    rng = np.random.default_rng(seed)
    found = np.array(
        [
            labels[rng.choice(len(labels), size=k, replace=False)].sum()
            for _ in range(n_draws)
        ]
    )
    low, high = np.quantile(found, [0.025, 0.975])
    return {
        "mean": float(found.mean()),
        "low": float(low),
        "high": float(high),
        "share_at_least": float((found >= hits).mean()),
    }


STEREO = ["key_a_stereo", "key_b_stereo"]


def blind_panel(
    measured: pd.DataFrame, scores: pd.DataFrame
) -> tuple[pd.DataFrame, dict[str, int]]:
    """The measured pairs the model ranked, one row per flat pair, built before any label is read.

    Args:
        measured: The benchmark's rows of the one condition family, keys only.
        scores: The stage S table of the benchmark's space (keys and ``score``).

    Returns:
        The panel (``key_a_flat``, ``key_b_flat``, ``score``: the mean over the pair's stereo rows)
        and the funnel: measured rows, rows the model ranked, rows it did not (a known pair, or a
        substrate outside the space), flat pairs.
    """
    ranked = measured.merge(scores[[*STEREO, "score"]], on=STEREO, how="inner")
    panel = ranked.groupby([A, B], sort=True)["score"].mean().reset_index()
    funnel = {
        "measured_rows": len(measured),
        "ranked_rows": len(ranked),
        "not_ranked_rows": len(measured) - len(ranked),
        "flat_pairs": len(panel),
    }
    return panel, funnel


def attach_labels(
    panel: pd.DataFrame, labelled: pd.DataFrame
) -> tuple[pd.DataFrame, dict[str, int]]:
    """The panel with one label per flat pair, and how many pairs have none.

    A flat pair keeps a label only when every measured stereo row of it has one and they agree.

    Args:
        panel: The blind panel.
        labelled: The same measured rows with their nullable boolean ``label``.
    """
    per_pair = labelled.groupby([A, B])["label"].agg(
        unlabelled=lambda values: values.isna().any(), kinds="nunique", label="first"
    )
    usable = per_pair[~per_pair["unlabelled"] & (per_pair["kinds"] == 1)]
    out = panel.merge(usable[["label"]].reset_index(), on=[A, B], how="inner")
    out["label"] = out["label"].astype(bool)
    return out, {"evaluable": len(out), "no_usable_label": len(panel) - len(out)}

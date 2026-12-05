"""Stage U: draw the literature-built unlabeled space (docs/design/modeling.md).

Reads the class's positives and its reported pairs; writes ``config.draws`` independent draws to
``<root>/unlabeled/<class>/<stem>/draw-<i>.parquet`` and one ``<stem>.report.json``
(docs/design/modeling.md, "Stage U at full scale"). Sizes come from P's own SMILES, not from the
stage F table. The tables are **outside** ``private/``: every substrate comes from the open
positives, so the whole training side of the model is publishable and only the scoring side is
internal.

Usage:
    uv run python scripts/unlabeled_literature.py amide_coupling ROOT --config configs/models/u.yml
"""

import argparse
import time
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd
import pyarrow as pa

from platepu.classify.engine import load_class
from platepu.io import write_report, write_table
from platepu.positives.unlabeled import SIDES, substrate_sizes, unlabeled_pairs
from platepu.positives.unlabeled_config import UnlabeledConfig, load_unlabeled_config
from platepu.positives.width import at_width, check_p_width, declared_families

SIDE_KEYS = tuple(key for _, key, _ in SIDES)
Draw = tuple[pd.DataFrame, pd.DataFrame, dict[str, object]]


class DrawInputs(NamedTuple):
    """What every draw reads: P, every reported pair, and P's substrate sizes."""

    positives: pd.DataFrame
    reported: pd.DataFrame
    sizes: pd.DataFrame


def rank_auc(score: np.ndarray, positive: np.ndarray) -> float:
    """ROC-AUC of a one-dimensional score, ties sharing their average rank.

    Ranked directly and not fitted. On a single monotone feature with these class sizes a
    classifier has nothing to learn and reports its own noise: on the first real draw it returned
    0.377 where the rank-AUC is 0.5036 (ADR 017).
    """
    ranks = pd.Series(score).rank().to_numpy()
    n_positive = int(positive.sum())
    return float(
        (ranks[positive].sum() - n_positive * (n_positive + 1) / 2)
        / (n_positive * (len(score) - n_positive))
    )


def null_total_variation(shares: np.ndarray, size: int, draws: int, seed: int) -> float:
    """The total variation a **perfect** sampler would still show, at the 99th percentile.

    Drawing ``size`` items from ``shares`` leaves a distance from ``shares`` by sampling noise
    alone, and that floor grows as P shrinks: the real 28,158-pair draw sits near 0.05 while a
    correct 40-pair one reads about 0.105. Gating on an absolute number would therefore false-alarm
    on a small class and go slack on a big one, so the gate is a multiple of this.
    """
    generator = np.random.default_rng(seed)
    counts = generator.multinomial(size, shares, size=draws)
    distances = np.abs(counts / size - shares).sum(axis=1) / 2
    return float(np.percentile(distances, 99))


def marginals(
    positives: pd.DataFrame, unlabeled: pd.DataFrame, key: str, config: UnlabeledConfig
) -> dict[str, float]:
    """How closely one role's U frequencies follow its P frequencies, and the rank-AUC of that side.

    These two numbers are the stage's **gate** (ADR 017). ``check_gate`` raises past the tolerances
    in the config rather than reporting them and carrying on; the joint probes are diagnostics and live in
    ``scripts/counts/count_u_probes.py``, which keeps a model out of the pipeline stage.
    """
    in_p = positives[key].value_counts()
    in_u = unlabeled.groupby(key)["n_draws"].sum()
    share_p = in_p / in_p.sum()
    share_u = in_u.reindex(share_p.index).fillna(0) / in_u.sum()
    deviation = (share_u - share_p).abs()
    # Only the one key column is repeated by its draws, not the whole frame (1.2 M rows in amide).
    drawn = pd.Series(np.repeat(unlabeled[key].to_numpy(), unlabeled["n_draws"]))
    score = np.r_[
        positives[key].map(in_p).to_numpy(float), drawn.map(in_p).to_numpy(float)
    ]
    is_positive = np.r_[
        np.ones(len(positives), dtype=bool), np.zeros(len(drawn), dtype=bool)
    ]
    floor = null_total_variation(
        share_p.to_numpy(), int(in_u.sum()), config.gate_null_draws, config.seed
    )
    return {
        "rank_auc": round(rank_auc(score, is_positive), 4),
        "total_variation": round(float(deviation.sum() / 2), 5),
        "null_total_variation": round(floor, 5),
        "total_variation_allowed": round(floor * config.gate_marginal_tv_multiple, 5),
        "rank_auc_tolerance": config.gate_rank_auc_tolerance,
        "largest_deviation": round(float(deviation.max()), 5),
        "substrates_absent_from_u": float(
            (in_u.reindex(share_p.index).fillna(0) == 0).sum()
        ),
    }


def size_diagnostics(
    width: pd.DataFrame, unlabeled: pd.DataFrame, sizes: pd.Series, roles: Sequence[str]
) -> dict[str, object]:
    """Per role the total variation of U's heavy-atom distribution from P's, and the size
    correlation of the two sides in P and in U. Reported, never gated (ADR 047 item 8, design
    item 4): what is left after subtracting known pairs cannot be removed without putting known
    reactions back into U."""
    weight = unlabeled["n_draws"].to_numpy(float)
    p_sides = [width[key].map(sizes).to_numpy(float) for key in SIDE_KEYS]
    u_sides = [unlabeled[key].map(sizes).to_numpy(float) for key in SIDE_KEYS]
    variation = {}
    for role, p_size, u_size in zip(roles, p_sides, u_sides, strict=True):
        share_p = pd.Series(p_size).value_counts(normalize=True)
        share_u = pd.Series(weight).groupby(u_size).sum() / weight.sum()
        gap = share_p.sub(share_u, fill_value=0).abs().sum() / 2
        variation[role] = round(float(gap), 5)
    return {
        "total_variation": variation,
        "pearson_p": _weighted_pearson(*p_sides, np.ones(len(width))),
        "pearson_u": _weighted_pearson(*u_sides, weight),
    }


def _weighted_pearson(x: np.ndarray, y: np.ndarray, weight: np.ndarray) -> float | None:
    """Pearson of ``x`` and ``y`` with each row counted ``weight`` times; None when a side has a
    single size, where the correlation is undefined and NaN would not be valid JSON."""
    if len(x) < 2:
        return None
    covariance = np.cov(x, y, aweights=weight)
    spread = covariance[0, 0] * covariance[1, 1]
    if not np.isfinite(spread) or spread <= 0:
        return None
    return round(float(covariance[0, 1] / np.sqrt(spread)), 5)


def check_gate(
    gate: dict[str, dict[str, float]], config: UnlabeledConfig, i: int
) -> None:
    """Raise past the gate of ADR 017. A U whose marginals do not match P's reopens the shortcut
    the sampler exists to close, and it would be invisible in every table downstream."""
    for role, measured in gate.items():
        drift = abs(measured["rank_auc"] - 0.5)
        if drift > config.gate_rank_auc_tolerance:
            raise ValueError(
                f"draw {i}: {role} popularity rank-AUC {measured['rank_auc']} is {drift:.4f} "
                f"from 0.5, past the configured {config.gate_rank_auc_tolerance}; "
                "nothing was written"
            )
        if measured["total_variation"] > measured["total_variation_allowed"]:
            raise ValueError(
                f"draw {i}: {role} marginal total variation {measured['total_variation']} is "
                f"past {measured['total_variation_allowed']}, which is "
                f"{config.gate_marginal_tv_multiple} times the simulated null "
                f"{measured['null_total_variation']}; nothing was written"
            )


def one_draw(
    inputs: DrawInputs, config: UnlabeledConfig, roles: Sequence[str], i: int
) -> Draw:
    """Draw ``i`` (seed ``config.seed + i``), gated, with its report section.

    Raises:
        ValueError: every draw was rejected as reported (an empty U would pass the gate on NaN),
            or the gate refuses the draw.
    """
    positives, reported, sizes = inputs
    settings = replace(config, seed=config.seed + i)
    unlabeled, rejected = unlabeled_pairs(positives, reported, sizes, settings)
    if unlabeled.empty:
        raise ValueError(
            f"draw {i}: all {len(rejected)} draws were reported pairs, U is empty; "
            "nothing was written"
        )
    width = at_width(positives, config.p_width)
    gate = {
        role: marginals(width, unlabeled, key, settings)
        for role, key in zip(roles, SIDE_KEYS, strict=True)
    }
    check_gate(gate, settings, i)
    section: dict[str, object] = {
        "seed": settings.seed,
        "requested": config.k * len(width),
        "out": int(unlabeled["n_draws"].sum()),
        "rejected": {"pair_reported_flat": len(rejected)},
        "pairs_out": len(unlabeled),
        "gate": gate,
        "size": size_diagnostics(
            width, unlabeled, sizes.set_index("key_stereo")["n_heavy_atoms"], roles
        ),
    }
    return unlabeled, rejected, section


def p_summary(width: pd.DataFrame) -> dict[str, int]:
    """The P side; the single-partner share is what this stage exists to neutralise."""
    summary = {"pairs": len(width)}
    for side, key in zip("ab", SIDE_KEYS, strict=True):
        counts = width[key].value_counts()
        summary[f"substrates_{side}"] = len(counts)
        summary[f"single_partner_{side}"] = int((counts == 1).sum())
    return summary


def refuse_existing(out: Path, stem: str) -> None:
    """Stop before drawing when this stem already has output, of either layout.

    Nothing is overwritten. A legacy ``<stem>.parquet`` left beside the new draws would be read by
    a later stage as if it were this run (docs/design/modeling.md, "Stage U at full scale", item
    3), and a rerun over a populated folder could leave draws of two runs under one report.
    """
    existing = [
        path
        for path in (
            out / f"{stem}.parquet",
            out / f"{stem}.report.json",
            out / stem,
            out / f"{stem}.incomplete",
        )
        if path.exists()
    ]
    if existing:
        raise ValueError(
            f"stage U output already exists: {[str(path) for path in existing]}; "
            "move it aside first, nothing was written"
        )


def write_draws(
    out: Path,
    config_path: Path,
    root: Path,
    draws: list[Draw],
    report: dict[str, object],
) -> None:
    """Every draw's table and rejects, then the one report; called only once all are gated.

    The draws go to ``<stem>.incomplete/`` and are renamed to ``<stem>/`` only when all are
    written, and the report comes last, so an interrupted run never looks complete.
    """
    stem = config_path.stem
    staging = out / f"{stem}.incomplete"
    for i, (unlabeled, rejected, _) in enumerate(draws):
        for table, name in ((unlabeled, f"draw-{i}"), (rejected, f"draw-{i}.rejected")):
            write_table(
                pa.Table.from_pandas(table, preserve_index=False),
                staging / f"{name}.parquet",
                root=root,
            )
    staging.rename(out / stem)
    write_report(out / f"{stem}.report.json", report, configs=[config_path])


def main(argv: Sequence[str] | None = None) -> None:
    """Draw U ``config.draws`` times for one class; write nothing unless every draw passes."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="class name, e.g. amide_coupling")
    parser.add_argument("root", type=Path)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args(argv)

    start = time.perf_counter()
    config = load_unlabeled_config(args.config)
    check_p_width(
        config.p_width, declared_families(Path(f"configs/classes/{args.name}.yml"))
    )
    out = args.root / "unlabeled" / args.name
    refuse_existing(out, args.config.stem)
    rule = load_class(Path("configs/classes") / f"{args.name}.yml")
    roles = (rule.role_a, rule.role_b)
    folder = args.root / "positives" / args.name
    positives = pd.read_parquet(folder / "positives.parquet")
    # Every reported pair, not only P: since the yield cut-off most reported pairs are not
    # positives, and drawing one of them as unlabeled would seed U with known reactions.
    reported = pd.read_parquet(folder / "reported.parquet")
    width = at_width(positives, config.p_width)
    inputs = DrawInputs(positives, reported, substrate_sizes(width))
    draws = [one_draw(inputs, config, roles, i) for i in range(config.draws)]

    report: dict[str, object] = {
        "stage": "unlabeled_literature",
        "class": args.name,
        "roles": list(roles),
        "k": config.k,
        "positives": p_summary(width),
        "draws": [section for _, _, section in draws],
        "seconds": round(time.perf_counter() - start, 1),
    }
    write_draws(out, args.config, args.root, draws, report)
    pairs = sum(len(unlabeled) for unlabeled, _, _ in draws)
    print(
        f"{args.name} {args.config.stem}: {config.draws} draws, {pairs:,} pairs in all"
    )


if __name__ == "__main__":
    main()

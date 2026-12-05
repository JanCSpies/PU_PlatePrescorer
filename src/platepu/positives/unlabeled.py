"""Stage U: the literature-built unlabeled space (docs/design/modeling.md, ADR 013 and ADR 015).

U is drawn from the substrates of the literature positives, never from the inventory (ADR 008
item 4). The class-wide cross-product is 114,956,737 pairs against 28,158 positives, so U is
sampled, and how it is sampled is the whole design: two shortcuts had to be closed, and both were
measured first.

**Popularity.** 67.4 % of acids and 67.3 % of amines appear in exactly one reported pair. Drawn
uniformly, a substrate reported 321 times sits in U about as often as one reported once, so a
classifier separates P from U by how often a molecule gets reported rather than by whether the pair
fits. Drawing replacements in proportion to P frequency removes it: a probe seeing one side's
frequency scores 0.497.

**The pair structure.** The literature is disassortative in size, ``corr(size_a, size_b) = -0.388``
on ORDerly alone (-0.137 amide and -0.041 BH on all six sources, 2026-11-27), because a complex fragment is coupled to a simple building block. Replacing both sides **from the
marginals** destroys that and lets two numbers -- the heavy-atom counts -- separate P from U at
0.640, above B2 and B7. So the default replaces one side at a time, from the same heavy-atom bin.

Neither makes U bias-free and nothing can: a U matching P's joint structure in every respect would
*be* P. These are the shortcuts that could be named and measured; the residual is reported as a
diagnostic and never gated on (ADR 017).

**One rule.** ``size_stratified_one_side`` keeps one side of the template as an **anchor** and
replaces the other within its heavy-atom bin. A second rule, ``size_stratified_both_sides``,
replaced both sides, each from the decile of the side it replaces, and existed only for the anchor
ablation of ADR 017 -- the question of whether a model trained against the anchored U learns
chemistry or publishing habit. It was never a candidate for production and nothing downstream ever
read its output; it was removed on 2026-12-05 with the model comparisons, and ``match`` is kept as a
stamped value so a report still says which rule drew its U. The definition stays in git history, and
the ablation can be run again from it when the question is asked for the paper.
"""

import numpy as np
import pandas as pd

from platepu.io import strictest_licence
from platepu.positives.unlabeled_config import UnlabeledConfig
from platepu.positives.width import at_width
from platepu.standardise.molecule import heavy_atom_count

# The one sampling rule stage U implements. A config naming anything else is refused, so a reader
# learns the option from the error rather than from the source.
ONE_SIDE = "size_stratified_one_side"
SUBTRACT_ON = "key_flat"
# The pair columns U carries, in output order.
SIDES = (("a", "key_a_stereo", "key_a_flat"), ("b", "key_b_stereo", "key_b_flat"))
# ``n_draws`` is int16: popular x popular pairs are drawn repeatedly, and a silent wrap would be
# invisible.
MAX_DRAWS = int(np.iinfo(np.int16).max)


def substrate_sizes(positives: pd.DataFrame) -> pd.DataFrame:
    """``key_stereo`` and ``n_heavy_atoms`` of every substrate of ``positives``, both sides.

    Stage U reads sizes from P itself, not from the stage F table, which also holds library and
    validation rows the stage must not read (docs/design/modeling.md, "Stage U at full scale").
    A key written with two SMILES (tautomers merged by the InChIKey) is one row when both give the
    same count.

    Raises:
        ValueError: a SMILES does not parse, or one key has two different heavy-atom counts.
    """
    sides = [
        positives[[key, f"substrate_{side}"]].set_axis(["key_stereo", "smiles"], axis=1)
        for side, key, _ in SIDES
    ]
    written = pd.concat(sides).drop_duplicates()
    sizes = written.assign(
        n_heavy_atoms=[heavy_atom_count(smiles) for smiles in written["smiles"]]
    )[["key_stereo", "n_heavy_atoms"]].drop_duplicates()
    repeated = sizes["key_stereo"][sizes["key_stereo"].duplicated()]
    if not repeated.empty:
        raise ValueError(
            f"substrate keys with two heavy-atom counts: {sorted(set(repeated))[:5]}"
        )
    return sizes.reset_index(drop=True)


def unlabeled_pairs(
    positives: pd.DataFrame,
    reported: pd.DataFrame,
    substrates: pd.DataFrame,
    config: UnlabeledConfig,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """``(unlabeled, rejected)`` drawn from ``positives`` under ``config``.

    Args:
        positives: The positives table; only rows of ``config.p_width`` are used. The draw pools
            and their frequency weights come from here and nowhere else, because U's marginals are
            matched to P's and a substrate outside P would break the match the gate protects.
        reported: Every pair the class reported, whatever its yield (``build_reported``). All of it
            is subtracted, not only the part that became P: since the yield cut-off, 15,641 pairs
            of this class are reported with no usable yield and 1,121 are known to fail, and a
            reported reaction drawn as unlabeled is the contamination this subtraction exists to
            prevent.
        substrates: ``key_stereo`` and ``n_heavy_atoms`` of every P substrate
            (``substrate_sizes``). Extra rows never reach U, because the draw pools are built from
            the positives' own substrates.
        config: The sampling rule.

    Returns:
        The unlabeled pairs, one row per distinct pair with ``n_draws`` as its weight, and one
        rejected row per rejected draw.

    Raises:
        ValueError: the positives mix ``std_version``; ``config.match`` or
            ``config.subtract_p_on`` is not implemented; a positive's substrate is missing from
            ``substrates``; ``reported`` does not contain every positive; or a role's sizes cannot
            be binned.
    """
    if config.match != ONE_SIDE:
        raise ValueError(
            f"match {config.match!r} is not implemented; expected {ONE_SIDE!r}"
        )
    if config.subtract_p_on != SUBTRACT_ON:
        raise ValueError(
            f"subtract_p_on {config.subtract_p_on!r} is not implemented; "
            f"expected {SUBTRACT_ON!r}"
        )
    kept = at_width(positives, config.p_width)
    versions = sorted(set(kept["std_version"]))
    if len(versions) > 1:
        raise ValueError(f"the positives mix std_version values {versions}")

    # A reported table that has lost positives would subtract less than it should, and the draw
    # would look healthy while seeding U with known reactions. Caught here, not downstream.
    stereo_pairs = set(zip(kept["key_a_stereo"], kept["key_b_stereo"], strict=True))
    absent = stereo_pairs - set(
        zip(reported["key_a_stereo"], reported["key_b_stereo"], strict=True)
    )
    if absent:
        raise ValueError(
            f"the reported table is missing {len(absent)} of the "
            f"{len(stereo_pairs)} positive pairs"
        )

    size = substrates.set_index("key_stereo")["n_heavy_atoms"]
    pools = {side: _pools(kept[key], size, config.size_bins) for side, key, _ in SIDES}
    known = set(zip(reported["key_a_flat"], reported["key_b_flat"], strict=True))
    flat = {
        side: dict(zip(kept[key], kept[flat_key], strict=True))
        for side, key, flat_key in SIDES
    }
    smiles = {
        side: dict(zip(kept[key], kept[f"substrate_{side}"], strict=True))
        for side, key, _ in SIDES
    }

    drawn, rejects = _draw_pairs(kept, pools, flat, known, config)
    return (
        _table(drawn, flat, smiles, kept),
        _rejected(rejects, flat),
    )


def _draw_pairs(
    kept: pd.DataFrame,
    pools: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]],
    flat: dict[str, dict[str, str]],
    known: set[tuple[str, str]],
    config: UnlabeledConfig,
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """``config.k`` draws against every positive pair, split into kept and already reported.

    One pass, so the generator is consumed in one order and the seed reproduces the run exactly.
    """
    generator = np.random.default_rng(config.seed)
    drawn: list[tuple[str, str]] = []
    rejects: list[tuple[str, str]] = []
    acids = kept["key_a_stereo"].to_numpy()
    amines = kept["key_b_stereo"].to_numpy()
    for row in range(len(kept)):
        for draw in range(config.k):
            pair = _counter_pair(acids[row], amines[row], pools, draw, generator)
            target = (
                rejects if (flat["a"][pair[0]], flat["b"][pair[1]]) in known else drawn
            )
            target.append(pair)
    return drawn, rejects


def _counter_pair(
    acid: str,
    amine: str,
    pools: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]],
    draw: int,
    generator: np.random.Generator,
) -> tuple[str, str]:
    """The pair drawn against one template pair on draw number ``draw``.

    Half the draws perturb the amine and half the acid, so each anchor keeps its own frequency
    exactly and the other side is replaced within its size bin.
    """
    if draw % 2 == 0:
        return (acid, _draw(pools["b"], amine, generator))
    return (_draw(pools["a"], acid, generator), amine)


def _pools(
    keys: pd.Series, size: pd.Series, bins: int
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """For each substrate, the pool it may be replaced from and that pool's P-frequency weights.

    The bins are quantiles of ``n_heavy_atoms`` over the **distinct** substrates of this role that
    appear in P, so a replacement is always a molecule of comparable size. Weights are P counts, so
    the role's marginal distribution is preserved by the draw.
    """
    counts = keys.value_counts()
    missing = sorted(set(counts.index) - set(size.index))
    if missing:
        raise ValueError(
            f"positives substrate missing from the size table: {missing[:5]}"
        )
    heavy = size.reindex(counts.index)
    labels = pd.qcut(heavy, bins, labels=False, duplicates="drop")
    # A label is NaN when every substrate of this role shares one heavy-atom count, so all the
    # quantile edges collapse, or when one of them carries no count at all -- which the `missing`
    # check above does not see, because the substrate is in the table and only its size is absent.
    # Either way the replacement pool is undefined; without this the draw died on `KeyError: nan`.
    if labels.isna().any():
        raise ValueError(
            f"the size distribution of {keys.name} could not be binned into {bins} quantiles: "
            f"{int(labels.isna().sum())} of {len(labels)} substrates fall in no bin, either "
            "because the role has a single heavy-atom count or because n_heavy_atoms is missing"
        )
    pools = {}
    for label in pd.unique(labels):
        members = counts.index[labels == label].to_numpy()
        weights = counts.reindex(members).to_numpy(dtype=float)
        pools[label] = (members, weights / weights.sum())
    return {key: pools[label] for key, label in zip(counts.index, labels, strict=True)}


def _draw(
    pools: dict[str, tuple[np.ndarray, np.ndarray]],
    key: str,
    generator: np.random.Generator,
) -> str:
    """One replacement for ``key``, from its own size bin, weighted by P frequency."""
    members, weights = pools[key]
    return str(generator.choice(members, p=weights))


def _table(
    drawn: list[tuple[str, str]],
    flat: dict[str, dict[str, str]],
    smiles: dict[str, dict[str, str]],
    kept: pd.DataFrame,
) -> pd.DataFrame:
    """The unlabeled table: one row per distinct pair, with its draws as the weight.

    Repeats are **not** dropped but counted. At k = 10 they are 19 % of draws on ORDerly alone and
    4.8 % (amide) and 7.2 % (BH) on all six sources (2026-11-27), and repeats concentrate on popular substrates, so deduplicating them would pull exactly those below
    their P frequency and reopen the shortcut this stage exists to close (ADR 015 item 2).
    """
    pairs = pd.DataFrame(drawn, columns=["key_a_stereo", "key_b_stereo"])
    rows = (
        pairs.groupby(["key_a_stereo", "key_b_stereo"], sort=True)
        .size()
        .reset_index(name="n_draws")
    )
    # The cast below is to int16. Without this the count would wrap and the heaviest pair -- always
    # a popular one -- would come out small or negative, which is the kind of error that reads as a
    # chemistry result. ``rows`` is empty when every draw was rejected, which is a legitimate case.
    if not rows.empty:
        heaviest = rows.loc[rows["n_draws"].idxmax()]
        if heaviest["n_draws"] > MAX_DRAWS:
            raise ValueError(
                f"pair ({heaviest['key_a_stereo']}, {heaviest['key_b_stereo']}) was drawn "
                f"{heaviest['n_draws']} times, past the {MAX_DRAWS} an int16 holds"
            )
    return rows.assign(
        key_a_flat=rows["key_a_stereo"].map(flat["a"]),
        key_b_flat=rows["key_b_stereo"].map(flat["b"]),
        substrate_a=rows["key_a_stereo"].map(smiles["a"]),
        substrate_b=rows["key_b_stereo"].map(smiles["b"]),
        n_draws=rows["n_draws"].astype("int16"),
        licence=strictest_licence(kept["licence"]),
        std_version=kept["std_version"].iloc[0],
    )[
        [
            "key_a_stereo",
            "key_b_stereo",
            "key_a_flat",
            "key_b_flat",
            "substrate_a",
            "substrate_b",
            "n_draws",
            "licence",
            "std_version",
        ]
    ]


def _rejected(
    rejects: list[tuple[str, str]], flat: dict[str, dict[str, str]]
) -> pd.DataFrame:
    """One row per rejected draw, so the report's counts add up on draws and not on pairs."""
    pairs = pd.DataFrame(rejects, columns=["key_a_stereo", "key_b_stereo"])
    return pairs.assign(
        key_a_flat=pairs["key_a_stereo"].map(flat["a"]),
        key_b_flat=pairs["key_b_stereo"].map(flat["b"]),
        reason="pair_reported_flat",
    )

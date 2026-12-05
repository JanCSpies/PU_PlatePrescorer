"""Stage S2b, the final fit (docs/design/modeling.md "S2b"; ADR 028, ADR 029).

S2a cut the reliable negatives and audited them. This fits the final model **once** and scores the
pairs the plate is picked from: P against the rows of the S2a table flagged ``reliable_negative``,
each carrying the draw weight it was given there (ADR 029). That is the spy arm of ADR 014 item 1.

**One arm only since 2026-12-05.** The naive arm (ADR 016 item 2) and the size control G (ADR 051
item 3) were removed with the model comparisons, so ``config.negatives`` is required and no longer
selects anything. What they measured stays in the journal: on the first real run the reliable
negatives came out larger than U (33.78 heavy atoms against 32.36) and thinner (36 % of their
substrates appear in exactly one pair, against 0 % anywhere in U), while the grid the plate is
picked from averages 23.73.

**No label and no metric.** Nothing here reads a benchmark label and nothing computes a ROC-AUC.
Stage E, which did the validation read and every stratum, comparison and interval, was removed on
2026-12-05 with the model comparisons; the one-time test of ADR 008 item 6 gets its own step when it
is authorised. Reading and writing files is the script's job, so both functions below take values
and return values.
"""

from typing import Any

import numpy as np
import pandas as pd

from platepu.features.substrate import SIZE
from platepu.io import strictest_licence
from platepu.score.pairs import pair_matrix
from platepu.score.pu_audit import score_deciles
from platepu.score.pu_config import PuConfig, PuScoreConfig, config_sha256, draw_config
from platepu.score.pu_fit import Learner, fit_learner, positive_probability

PAIR_KEYS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]
STEREO_KEYS = ("key_a_stereo", "key_b_stereo")
FLAT_KEYS = ("key_a_flat", "key_b_flat")
# The keys an S2a run fixed that an S2b run must not contradict. The spy settings are deliberately
# not among them: they live in the S2a record and are traceable through its hash (ADR 028 item 3).
SHARED_KEYS = ("feature_block", "p_width", "unlabeled", "learner", "learner_params")


def check_negatives_pointer(
    config: PuScoreConfig, spy_config: PuConfig, negatives: pd.DataFrame
) -> None:
    """Refuse a spy arm whose negatives were cut under a different configuration.

    The pointer is checked and not trusted (ADR 028 item 3). The reliable negatives depend on every
    key of ``SHARED_KEYS`` -- the feature block, the positives' width, the U draw and the learner --
    so a table cut under one of them and fitted under another would be a model trained on a
    selection made for a different model, and nothing in the output would say so.

    Raises:
        ValueError: one of ``SHARED_KEYS`` disagrees between the two records, naming the key; or the
            table's ``config_sha256`` is not the one distinct value the S2a record hashes to -- which
            also catches a table holding two configurations' rows.
    """
    for key in SHARED_KEYS:
        mine, theirs = getattr(config, key), getattr(spy_config, key)
        if mine != theirs:
            raise ValueError(
                f"{key} disagrees with the S2a config {config.negatives!r}: this run has {mine!r}, "
                f"the negatives were cut under {theirs!r}"
            )
    expected = config_sha256(spy_config)
    found = sorted(set(negatives["config_sha256"]))
    if found != [expected]:
        raise ValueError(
            f"the negatives table's config_sha256 is {found} where the S2a config "
            f"{config.negatives!r} hashes to {expected}; it was cut under another configuration"
        )


def training_rows(positives: pd.DataFrame, negatives: pd.DataFrame) -> pd.DataFrame:
    """The rows the final model is fitted on: ``PAIR_KEYS``, ``target`` and ``weight``.

    **The selection lives here and not in the caller.** The whole S2a table arrives and this
    function keeps the rows flagged ``reliable_negative``, reading their weights from the ``weight``
    column that table carries (ADR 029). A caller that filtered first could filter differently, and
    nothing would catch it (§5).

    A positive weighs 1.0, which is what makes the weighted P-to-negative ratio read as the project
    quotes it (ADR 024, ADR 026).

    Raises:
        ValueError: a pair is in both classes, naming it. The real data cannot produce one -- stage U
            subtracts every reported pair on flat keys, and ``reliable_negative`` is never true on a
            spy -- so this is a broken input and not a case to resolve.
    """
    chosen = negatives[negatives["reliable_negative"].to_numpy()]
    values = chosen["weight"].to_numpy(dtype=np.float64)
    if not (np.isfinite(values) & (values > 0)).all():
        raise ValueError(
            "a negative's weight is not a finite number above 0; a zero weight would count the "
            "row as a negative while removing it from the fit"
        )
    train = pd.concat(
        [
            positives[PAIR_KEYS].assign(target=1, weight=1.0),
            chosen[PAIR_KEYS].assign(target=0, weight=values),
        ],
        ignore_index=True,
    )
    _refuse_both_classes(train)
    return train


def pair_scores(
    train: pd.DataFrame,
    scored: dict[str, pd.DataFrame],
    substrates: pd.DataFrame,
    config: PuScoreConfig,
    *,
    draw: int = 0,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """``(scores, report)``: one float32 array per scored set, from **one** fit.

    The learner is fitted once, then each scored set is predicted on its own, however many sets
    are passed. The library pairs that *are* in the training rows are counted in the report and
    kept rather than dropped, because dropping them would filter a scoring set (ADR 028 item 7).
    """
    if not scored:
        raise ValueError(
            "no scored set: a fit that scores nothing is not a stage S2b run"
        )
    empty = [name for name, pairs in scored.items() if pairs.empty]
    if empty:
        raise ValueError(f"scored set(s) {empty} have no rows; refused before the fit")
    _refuse_no_positive(train)
    model = fit_learner(
        pair_matrix(train, substrates, config.feature_block),
        train["target"].to_numpy(),
        train["weight"].to_numpy(),
        Learner(params=config.learner_params, seed=draw_config(config, draw).seed),
    )
    # Each set is built and predicted on its own, so no second matrix is ever stacked onto the
    # library one (that cost a second copy of 8.45 GB for amide; modeling.md, item 10).
    scores = {
        name: positive_probability(
            model, pair_matrix(pairs, substrates, config.feature_block)
        )
        for name, pairs in scored.items()
    }
    return scores, _report(train, scored, scores, substrates)


def _refuse_no_positive(train: pd.DataFrame) -> None:
    """Stop on a training frame with no positive, which the learner would not complain about.

    ``HistGradientBoostingClassifier`` fitted on target 0 alone does not fail: it returns
    ``predict_proba`` [1, 2e-15] for every row, so an empty P (a mistyped ``p_width``, or a
    condition family that matched nothing) would write a constant score table carrying a valid hash
    and an ordinary report. Checked before the fit, like the pair that is in both classes.
    """
    n_positive = int((train["target"] == 1).sum())
    if n_positive == 0:
        raise ValueError(
            f"the training frame holds no positive, only {len(train)} row(s) of target 0; a fit on "
            f"one class returns a constant score, not an error. Check the run's p_width against "
            f"the positives table's families and the class YAML's condition_families"
        )


def _refuse_both_classes(train: pd.DataFrame) -> None:
    """Stop on a pair that is both a positive and a negative, which no weighting could resolve."""
    pairs = list(zip(train["key_a_stereo"], train["key_b_stereo"], strict=True))
    target = train["target"].to_numpy()
    positive = {pair for pair, is_p in zip(pairs, target, strict=True) if is_p == 1}
    both = sorted(
        {
            pair
            for pair, is_p in zip(pairs, target, strict=True)
            if is_p == 0 and pair in positive
        }
    )
    if both:
        raise ValueError(
            f"{len(both)} pair(s) are in both classes, e.g. {both[:5]}; a positive cannot also be "
            f"a negative, so one of the two inputs is wrong"
        )


def _report(
    train: pd.DataFrame,
    scored: dict[str, pd.DataFrame],
    scores: dict[str, np.ndarray],
    substrates: pd.DataFrame,
) -> dict[str, Any]:
    """Sizes, the ratio both ways, and the label-free diagnostics of each scored set."""
    negative = (train["target"] == 0).to_numpy()
    weight = train["weight"].to_numpy()
    return {
        "n_positives": int((~negative).sum()),
        "n_negatives": int(negative.sum()),
        # Negatives per positive, the direction ADR 024 and ADR 026 quote as "1:9.7", so the report
        # and the records read the same way round.
        "negatives_per_positive_rows": float(negative.sum() / (~negative).sum()),
        "negatives_per_positive_weight": float(
            weight[negative].sum() / weight[~negative].sum()
        ),
        "negative_weight_sum": float(weight[negative].sum()),
        "scored": {
            name: _set_report(pairs, scores[name], train, substrates)
            for name, pairs in scored.items()
        },
    }


def _set_report(
    pairs: pd.DataFrame,
    values: np.ndarray,
    train: pd.DataFrame,
    substrates: pd.DataFrame,
) -> dict[str, Any]:
    """One scored set's diagnostics, none of which touches a label.

    ``score_deciles`` is stage S2a's own function, so the word means one thing in both reports. The
    tie structure is here because the plate takes the top 96 and a reader must know whether that was
    chemistry or a tie. The Spearman correlation against pair size is the size check the stage S
    design demands beside every model, and the two overlap counts say how much of the scored set the
    fit had already seen (ADR 028 item 7).
    """
    sizes = substrates.set_index("key_stereo")[SIZE]
    heavy = pairs["key_a_stereo"].map(sizes).to_numpy(dtype=np.float64) + pairs[
        "key_b_stereo"
    ].map(sizes).to_numpy(dtype=np.float64)
    counts = pd.Series(values).value_counts()
    return {
        "score_deciles": score_deciles(values),
        "n_distinct_scores": len(counts),
        "largest_tie": int(counts.iloc[0]),
        "spearman_heavy_atoms": float(
            pd.Series(values).corr(pd.Series(heavy), method="spearman")
        ),
        "n_in_training_stereo": _in_training(pairs, train, STEREO_KEYS),
        "n_in_training_flat": _in_training(pairs, train, FLAT_KEYS),
    }


def _in_training(
    pairs: pd.DataFrame, train: pd.DataFrame, keys: tuple[str, str]
) -> int:
    """How many scored pairs the fit already saw, on one key type.

    Both counts are reported because they answer different questions: stereo says the identical pair
    was in training, flat says a stereoisomer of it was, and the fingerprints are chirality-blind,
    so to the model the flat match is the one that matters.
    """
    known = {tuple(row) for row in train[list(keys)].to_numpy()}
    return int(sum(tuple(row) in known for row in pairs[list(keys)].to_numpy()))


def one_std_version(tables: dict[str, pd.DataFrame]) -> str:
    """The single standardisation every input agrees on, or a ValueError naming the disagreement.

    Checked here and not in the library: ``training_rows`` keeps only the keys, the target and the
    weight, so ``pair_matrix`` never sees a ``std_version`` to compare. A key written under one
    standardisation can be absent from, or mean something else in, a table built under another
    (CLAUDE.md §6).
    """
    found = {name: sorted(set(table["std_version"])) for name, table in tables.items()}
    versions = {version for values in found.values() for version in values}
    if len(versions) != 1:
        raise ValueError(f"the inputs disagree on std_version: {found}")
    return versions.pop()


def scored_licences(
    scored: dict[str, pd.DataFrame],
    positives: pd.DataFrame,
    negatives: pd.DataFrame,
) -> dict[str, str]:
    """One licence per scored set, widened by every table the fit read.

    Per set and not one for the whole table: every score comes from a model fitted on all of P and
    all of the negative class, so a scored row's licence must be widened by every table the fit
    read. One value for the whole table was wrong while a second set was scored beside the library,
    because it promoted that set's rows to the inventory's ``internal``; the shape is kept so that a
    second scored set cannot quietly inherit the wrong licence.

    **Known gap, recorded rather than closed** (``docs/design/modeling.md``, S2b "Licence"): the
    feature table's own licences are not in this merge. It is incomplete rather than wrong today,
    because the fit sees only fingerprint counts of molecules that are in an open corpus, and the
    ``internal`` and ``noncommercial`` stamps on those feature rows record co-occurrence with the
    lab inventory, which never reaches the fit. It becomes wrong the day a substrate whose structure
    comes only from a private source enters P or U.
    """
    trained_on = [*positives["licence"], *negatives["licence"]]
    return {
        name: strictest_licence([*pairs["licence"], *trained_on])
        for name, pairs in scored.items()
    }

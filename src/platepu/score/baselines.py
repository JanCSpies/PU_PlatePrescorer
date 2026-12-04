"""The baselines B0 to B8 of stage S1 (docs/design/modeling.md; ADR 006 item 5, ADR 007 item 5).

Every function takes the output of ``pair_features`` and returns one float per row, in row order.
None of them fits a parameter: B2, B3 and B8 only look up the positives. Higher is always better,
and a score is comparable only inside one scored set, so the caller scores one set at a time.

B8 is B2 read from the centred fingerprint, so both come out of ``nearest_pair_scores`` with the
block as an argument. The two bars that survive a change of reaction class are these, because B4 to
B6 are hand-written amide chemistry (ADR 014 item 2).
"""

import hashlib
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from platepu.score.similarity import fingerprints, side_similarity

# Scored pairs per block of the B2 reduction. Read at call time so a test can shrink it; the answer
# does not depend on it. The cost is set by the number of positive *pairs*, which at the class width
# is 28,158 (over 11,543 distinct acids and 9,959 amines, counted 2026-10-22). With the columns
# selected first, one block holds three float32 arrays of CHUNK x 28,158, so 256 rows cost about
# 86 MB against the 1.7 GB that 5,000 would, and nothing larger is built on the way.
CHUNK = 256
# The two fingerprint blocks stage F writes. ``morgan_centre`` is rooted at the reacting atom and is
# not a subset of ``morgan`` (configs/features.yml).
MORGAN = "morgan"
MORGAN_CENTRE = "morgan_centre"


# The baselines a full-scale S1 run may list (ADR 051; modeling.md "Stage S at full scale", item 7),
# and the three that read the amine subclass. B3 and B8 stay implemented for the October numbers but
# are not run: B3 did not differ from B2, and B8 isolated fitting on a block the model left.
RUNNABLE = ("B0", "B1", "B2", "B4", "B5", "B6", "B7")
SUBCLASS_MODELS = ("B4", "B5", "B6")
NOT_RUN = ("B3", "B8")
CONFIG_KEYS = {
    "model",
    "seed",
    "models",
    "p_width",
    "unlabeled",
    "adversarial",
    "amine_subclass_scores",
}


@dataclass(frozen=True)
class AdversarialSettings:
    """The adversarial AUC S1 reports beside the baselines (ADR 008 item 7.1; ADR 018 item 2)."""

    block: str
    seed: int
    repeats: int
    resamples: int


@dataclass(frozen=True)
class BaselinesConfig:
    """What one class's S1 run reads from ``configs/models/baselines_<class>.yml``.

    Attributes:
        seed: The stream B0 draws from, stamped on every score row.
        models: The baselines run, in this order.
        adversarial: The block and settings of the literature-vs-library adversarial AUC.
        p_width: The ``family`` of the positives every baseline reads, and the width stamped on
            B2's rows. It must equal the model's own ``p_width`` (ADR 053 item 4): at a condition
            width the opponent reading the whole class would see seven times the model's evidence,
            which is unfair to the model and leaves a loss impossible to attribute.
        unlabeled: The stage U stem whose draws the report counts the scored pairs against; how
            many draws it has is that stage U config's ``draws``, read where it is used.
        amine_subclass_scores: One value per amine subclass for B4 to B6, ``other`` named
            explicitly; ``None`` when no subclass baseline is listed (BH has no subclasses).
    """

    seed: int
    models: tuple[str, ...]
    p_width: str
    unlabeled: str
    adversarial: AdversarialSettings
    amine_subclass_scores: Mapping[str, float] | None


def load_baselines_config(path: Path) -> BaselinesConfig:
    """Read one class's S1 YAML into a record; every refusal is a ValueError naming the file."""
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    try:
        unknown = sorted(set(config) - CONFIG_KEYS)
        if unknown:
            raise ValueError(f"unknown key(s) {unknown}")
        if config["model"] != "baselines":
            raise ValueError(f"model must be 'baselines', not {config['model']!r}")
        models = tuple(str(model) for model in config["models"])
        _check_models(models, "amine_subclass_scores" in config)
        scores = config.get("amine_subclass_scores")
        if "amine_subclass_scores" in config and not scores:
            raise ValueError(
                "amine_subclass_scores is empty; B4 to B6 need one score per subclass"
            )
        return BaselinesConfig(
            seed=_whole(config, "seed"),
            models=models,
            p_width=str(config["p_width"]),
            unlabeled=str(config["unlabeled"]),
            adversarial=_adversarial(config["adversarial"]),
            amine_subclass_scores=None
            if scores is None
            else {str(name): float(value) for name, value in scores.items()},
        )
    except (AttributeError, KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{path} is not a stage S1 config: {error}") from error


def _adversarial(settings: object) -> AdversarialSettings:
    """The ``adversarial`` mapping as a record; a missing or wrongly typed setting is refused."""
    if not isinstance(settings, dict):
        raise TypeError(f"adversarial must be a mapping, not {settings!r}")
    unknown = sorted(set(settings) - {"block", "seed", "repeats", "resamples"})
    if unknown:
        raise ValueError(f"adversarial has unknown key(s) {unknown}")
    return AdversarialSettings(
        block=str(settings["block"]),
        seed=_whole(settings, "seed"),
        repeats=_above_zero(settings, "repeats"),
        resamples=_above_zero(settings, "resamples"),
    )


def _whole(config: dict[str, object], key: str) -> int:
    """``config[key]`` as an int, coerced as ``load_feature_config`` does, or a message naming it."""
    try:
        return int(str(config[key]))
    except ValueError as error:
        raise ValueError(
            f"{key} must be a whole number, not {config[key]!r}"
        ) from error


def _above_zero(config: dict[str, object], key: str) -> int:
    """``config[key]`` as a whole number above zero, or a message naming it.

    Named apart from the helper of the same purpose in ``positives.unlabeled``, which refuses
    anything that is not a real ``int``; this one goes through ``_whole``, which coerces as
    ``load_feature_config`` does. The two loaders chose different policies on purpose, so they
    stay two functions.

    ``repeats: 0`` would skip the loop that computes every AUC and hand the bootstrap an empty list
    of repeats; ``resamples: 0`` would reach ``np.percentile`` on an empty list, which raises
    ``IndexError: index -1 is out of bounds`` rather than saying what is wrong. Neither is a run
    anyone meant to ask for.
    """
    value = _whole(config, key)
    if value < 1:
        raise ValueError(f"{key} must be at least 1, not {value}")
    return value


def _check_models(models: tuple[str, ...], has_scores: bool) -> None:
    """The listed baselines must be runnable, once each, and the subclass scores used if given."""
    if not models:
        raise ValueError("models lists no baseline")
    repeated = sorted({model for model in models if models.count(model) > 1})
    if repeated:
        raise ValueError(f"models lists {repeated} more than once")
    stopped = [model for model in models if model in NOT_RUN]
    if stopped:
        raise ValueError(f"{stopped} are not run at full scale (ADR 051)")
    outside = [model for model in models if model not in RUNNABLE]
    if outside:
        raise ValueError(f"{outside} are not baselines; use {list(RUNNABLE)}")
    subclass = [model for model in models if model in SUBCLASS_MODELS]
    if subclass and not has_scores:
        raise ValueError(f"{subclass} need amine_subclass_scores")
    if has_scores and not subclass:
        raise ValueError("amine_subclass_scores is given but no B4, B5 or B6 reads it")


def random_scores(paired: pd.DataFrame, seed: int, score_set: str) -> np.ndarray:
    """B0: uniform noise, the floor every other score is read against.

    The draw is made on the pairs sorted by their two keys and handed back in the caller's row
    order, so a pair's score does not depend on where its row sits. The stream is seeded from
    ``seed`` and ``score_set`` together: one stream over both sets would shift the validation
    scores whenever the inventory changed size.
    """
    order = np.lexsort(
        (paired["key_b_stereo"].to_numpy(), paired["key_a_stereo"].to_numpy())
    )
    generator = np.random.default_rng([seed, _entropy(score_set)])
    scores = np.empty(len(paired), dtype=np.float64)
    scores[order] = generator.random(len(paired))
    return scores


def popularity_scores(paired: pd.DataFrame, positives: pd.DataFrame) -> np.ndarray:
    """B1: how often each substrate is reported in the class, ``log1p(n_acid) + log1p(n_amine)``.

    Counts are stereo-agnostic (``key_flat``) and come from the positives of the run's ``p_width``,
    so B1 sees exactly the evidence the model sees (ADR 053 item 4). Popularity is a property of the
    substrate rather than of one condition family, which argues for the class width; fairness to the
    model decides it, because an opponent reading seven times the evidence makes a loss impossible
    to attribute. A substrate in no positive contributes ``log1p(0) = 0``; on our validation set
    that is most of them.
    """
    total = np.zeros(len(paired), dtype=np.float64)
    for side, key in (("a", "key_a_flat"), ("b", "key_b_flat")):
        reports = positives.groupby(key)["n_reports"].sum()
        total += np.log1p(
            paired[f"{side}_key_flat"].map(reports).fillna(0).to_numpy(float)
        )
    return total


def nearest_pair_scores(
    paired: pd.DataFrame,
    positives: pd.DataFrame,
    substrates: pd.DataFrame,
    block: str,
) -> np.ndarray:
    """B2 on ``block = "morgan"``, B8 on ``block = "morgan_centre"``: how close the pair is to the
    nearest reported pair.

    Tanimoto on the binarised counts, per side; the similarity of a scored pair to a positive pair
    is the **minimum** of the two sides, and the score is the maximum over the positives. The
    minimum, not the mean: a pair that shares its acid with a reported pair but carries an unrelated
    amine is not an analogue of it.

    B8 is this baseline rooted at the reacting atom, so it is this function with another argument
    and not a second copy: one definition, one similarity, and the two differ only in what the
    fingerprint looked at (ADR 013 item 5, ADR 014 item 2).

    Raises:
        ValueError: ``positives`` is empty (see ``_require_positives``), or ``block`` is not a
            column of ``substrates``.
    """
    _require_positives(positives, "B2")
    index, bits = fingerprints(substrates, block)
    rows, by_positive = {}, {}
    for side, key in (("a", "key_a_stereo"), ("b", "key_b_stereo")):
        similarity, scored, positive = side_similarity(
            paired[key], positives[key], index, bits
        )
        # Columns first, rows second. Selecting the positive columns on the distinct-substrate
        # matrix costs one small array per side (529 x 28,158 float32 at the class width, 60 MB);
        # doing it the other way round, as this did until 2026-10-22, built a CHUNK x 11,543
        # intermediate per block on the way, which is what made the peak 4.3 GB instead of 0.2.
        by_positive[side] = similarity[:, positives[key].map(positive).to_numpy()]
        rows[side] = paired[key].map(scored).to_numpy()
    scores = np.empty(len(paired), dtype=np.float64)
    for start in range(0, len(paired), CHUNK):
        # Named for the rows it slices, not "block": that word now means the feature block.
        chunk = slice(start, start + CHUNK)
        acid = by_positive["a"][rows["a"][chunk]]
        amine = by_positive["b"][rows["b"][chunk]]
        scores[chunk] = np.minimum(acid, amine).max(axis=1)
    return scores


def additive_scores(
    paired: pd.DataFrame, positives: pd.DataFrame, substrates: pd.DataFrame
) -> np.ndarray:
    """B3: the two substrates judged on their own, acid score + amine score.

    Per side, the Tanimoto to the single most similar positive substrate of that role. It reads the
    substrates of the positives and never their pairing, so it is the control for the question B2
    asks: does the pair matter, or are the two substrates on their own enough?

    Raises:
        ValueError: ``positives`` is empty (see ``_require_positives``).
    """
    _require_positives(positives, "B3")
    # B3 exists on the plain block only; there is no centred variant of it to choose between.
    index, bits = fingerprints(substrates, MORGAN)
    total = np.zeros(len(paired), dtype=np.float64)
    for key in ("key_a_stereo", "key_b_stereo"):
        similarity, scored, _ = side_similarity(
            paired[key], positives[key], index, bits
        )
        total += similarity.max(axis=1)[paired[key].map(scored).to_numpy()]
    return total


def subclass_scores(
    paired: pd.DataFrame, side: str, scores: Mapping[str, float]
) -> np.ndarray:
    """B4: the chemist's rule, one value per subclass of ``side`` (``"a"`` or ``"b"``).

    Raises:
        ValueError: a subclass the config does not list. Every subclass, ``other`` included, is
            named in the YAML, so a new class cannot slip in with a silent default.
    """
    values = paired[f"{side}_subclass"]
    unknown = sorted(set(values) - set(scores))
    if unknown:
        raise ValueError(f"subclasses missing from the model config: {unknown}")
    return values.map(scores).to_numpy(dtype=np.float64)


def rank_sum(*parts: np.ndarray) -> np.ndarray:
    """B5 and B6: the sum of the average ranks of each part.

    Ranks, so that a part's scale never reaches the result; average ranks, so that tied values share
    a place instead of being separated by the order they happen to sit in.
    """
    total = np.zeros(len(parts[0]), dtype=np.float64)
    for part in parts:
        total += pd.Series(part).rank().to_numpy(dtype=np.float64)
    return total


def size_scores(paired: pd.DataFrame) -> np.ndarray:
    """B7: minus the heavy atoms of the pair, so a smaller pair scores higher.

    A control, not a chemistry baseline. Its sign is the prior that a less hindered pair reacts
    faster. Validation pairs average 38.7 heavy atoms against 23.7 for inventory pairs, so this says
    how far that one difference alone carries a score.
    """
    heavy = paired["a_n_heavy_atoms"].to_numpy(float) + paired[
        "b_n_heavy_atoms"
    ].to_numpy(float)
    return -heavy


def _require_positives(positives: pd.DataFrame, model: str) -> None:
    """Stop before B2 or B3 reads an empty positive table.

    Without it both raise the same bare ``ValueError: zero-size array to reduction operation
    maximum`` from inside numpy, which names neither the baseline nor the cause. An empty table
    means the condition family or the class carries no positive pair at all, which is a question
    about the input and never a score of zero.
    """
    if positives.empty:
        raise ValueError(
            f"{model} has no positives to compare with: the table is empty"
        )


def _entropy(text: str) -> int:
    """A stable 64-bit seed from a string; ``hash()`` changes between runs."""
    return int.from_bytes(hashlib.blake2b(text.encode(), digest_size=8).digest(), "big")

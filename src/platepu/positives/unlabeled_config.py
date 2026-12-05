"""The choices stage U reads from its YAML (docs/design/modeling.md, ADR 013, ADR 015, ADR 017).

Split out of ``positives/unlabeled.py`` on 2026-12-05, which was 393 lines against the 300 of
CLAUDE.md §5. The sampler and the settings it reads are two concerns, and ``score/pu_config.py``
already sits beside ``score/pu.py`` for the same reason: a reader who wants to know what a run can be
told to do reads this file, and one who wants to know how U is drawn reads the other.
"""

from dataclasses import dataclass
from pathlib import Path

import yaml

from platepu.io import check_known_keys
from platepu.positives.width import p_width_from_config


@dataclass(frozen=True)
class UnlabeledConfig:
    """The choices stage U reads from ``configs/models/<stem>.yml``.

    Attributes:
        k: Counter-pairs drawn per positive pair. It *is* the P:U ratio, because the marginals are
            matched; there is no second knob.
        seed: The first draw's stream; draw ``i`` uses ``seed + i``, stamped on the report so a
            run is reproducible from it.
        draws: Independent draws of U (ADR 047 item 3: eight, ranked by mean rank downstream).
        size_bins: Quantile bins of ``n_heavy_atoms``, cut over the distinct P substrates of each
            role. A replacement comes from the bin of the substrate it replaces.
        p_width: The ``family`` of the positives to read; ``"all"`` is the class width (ADR 008
            item 8).
        subtract_p_on: ``"key_flat"``. The fingerprints are chirality-blind and isotope-blind, so
            two stereo variants are one input to the model and a drawn pair that is a positive
            under another drawing is a positive. Any other value raises: subtracting on stereo
            keys is not implemented, and a config that asked for it used to run and subtract on
            flat keys anyway.
        match: The sampling rule; it must be ``size_stratified_one_side``, the one rule implemented.
            Anything else raises rather than falling back. It is read from the config and stamped on
            the report so the table says which rule drew it.
        gate_rank_auc_tolerance: How far the rank-AUC of one side's raw P frequency may sit from
            0.5 before the run is refused.
        gate_marginal_tv_multiple: How many times the simulated null a role's P-to-U total
            variation may reach. The null is the distance a **perfect** sampler shows from sampling
            noise alone, so the gate scales with the data instead of with one dataset; an absolute
            threshold reads 0.053 on this P and 0.105 on a 40-pair fixture drawn correctly.
        gate_null_draws: Multinomials used to estimate that null; its 99th percentile is the floor.
            Both are the gate of ADR 017, and the stage raises past them: a check that reports and
            continues is not a check.
    """

    k: int
    seed: int
    draws: int
    size_bins: int
    p_width: str
    subtract_p_on: str
    match: str
    gate_rank_auc_tolerance: float
    gate_marginal_tv_multiple: float
    gate_null_draws: int


def load_unlabeled_config(path: Path) -> UnlabeledConfig:
    """Read a stage U YAML; a missing or wrongly typed key raises ValueError naming the file."""
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    check_known_keys(path, config, "unlabeled")
    try:
        return UnlabeledConfig(
            k=int(config["k"]),
            seed=int(config["seed"]),
            draws=_at_least_one(config, "draws"),
            size_bins=int(config["size_bins"]),
            p_width=p_width_from_config(config),
            subtract_p_on=str(config["subtract_p_on"]),
            match=str(config["match"]),
            gate_rank_auc_tolerance=_positive(config, "gate_rank_auc_tolerance"),
            gate_marginal_tv_multiple=_positive(config, "gate_marginal_tv_multiple"),
            gate_null_draws=int(config["gate_null_draws"]),
        )
    except (AttributeError, KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{path} is not a stage U config: {error}") from error


def _at_least_one(config: dict[str, object], key: str) -> int:
    """A count from the config that must be 1 or more; zero draws would write an empty stage."""
    value = config[key]
    # A YAML 7.9 or true would otherwise become 7 or 1 draws without a word.
    if not isinstance(value, int) or isinstance(value, bool):
        raise TypeError(f"{key} must be an integer, not {value!r}")
    if value < 1:
        raise ValueError(f"{key} must be at least 1, not {value}")
    return value


def _positive(config: dict[str, object], key: str) -> float:
    """A gate tolerance from the config; zero or negative would reject every run with a confusing
    error, so it is refused where it is read rather than where it bites."""
    value = float(config[key])  # type: ignore[arg-type]
    if value <= 0:
        raise ValueError(f"{key} must be positive, not {value}")
    return value

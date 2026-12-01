"""``configs/evaluate.yml``: which models stage E compares and how (ADR 051 items 4 and 5)."""

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import yaml

MEASURES = ("within_condition", "pooled")
KEYS = {"primary", "control", "reported", "resamples", "seed", "measure"}
# Optional: the class whose results are also reported per stratum, and the F column naming it.
OPTIONAL = {"strata"}


@dataclass(frozen=True)
class EvaluateConfig:
    """The model that must beat the control, the ones reported beside it, and the bootstrap."""

    primary: str
    control: str
    reported: tuple[str, ...]
    resamples: int
    seed: int
    measure: Mapping[str, str]
    strata: Mapping[str, str]


def load_evaluate_config(path: Path) -> EvaluateConfig:
    """Read the stage E YAML; an unknown, missing or malformed key is a ValueError naming the file."""
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    try:
        unknown = sorted(set(config) - KEYS - OPTIONAL)
        missing = sorted(KEYS - set(config))
        if unknown or missing:
            raise ValueError(f"unknown key(s) {unknown}, missing key(s) {missing}")
        measure = {str(name): str(kind) for name, kind in config["measure"].items()}
        wrong = {name: kind for name, kind in measure.items() if kind not in MEASURES}
        if wrong:
            raise ValueError(f"measure must be one of {list(MEASURES)}: {wrong}")
        resamples, seed = _whole(config, "resamples"), _whole(config, "seed")
        if resamples < 1:
            raise ValueError(f"resamples must be at least 1, not {resamples}")
        return EvaluateConfig(
            primary=str(config["primary"]),
            control=str(config["control"]),
            reported=tuple(str(stem) for stem in config["reported"]),
            resamples=resamples,
            seed=seed,
            measure=measure,
            strata=_strata(config.get("strata", {})),
        )
    except (AttributeError, KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{path} is not a stage E config: {error}") from error


def _whole(config: dict[str, object], key: str) -> int:
    """``config[key]`` as a whole number; a float, string or bool is refused, naming the key."""
    value = config[key]
    if isinstance(value, bool) or not isinstance(value, int):
        # A TypeError, re-wrapped as a ValueError naming the file by the loader.
        raise TypeError(f"{key} must be a whole number, not {value!r}")
    return value


def _strata(strata: object) -> dict[str, str]:
    """``strata`` as class name to F column; anything but a mapping is refused."""
    if not isinstance(strata, dict):
        raise TypeError(f"strata must map a class to an F column, not {strata!r}")
    return {str(name): str(column) for name, column in strata.items()}

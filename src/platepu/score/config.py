"""The stage S config: seven choices, read from ``configs/models/<stem>.yml`` (modeling.md, "The config")."""

from collections.abc import Mapping
from dataclasses import dataclass, fields
from pathlib import Path
from typing import Any

import yaml

from platepu.positives.width import p_width_from_config

SPY_SOURCES = ("all", "in_grid")


@dataclass(frozen=True)
class SpyConfig:
    """What one stage S run is free to choose.

    Attributes:
        p_width: The family of positives to train on; ``all`` is the whole class.
        spy_source: Which positives a spy may be drawn from: ``all`` of P, or only those whose
            pair lies ``in_grid``, the pairs made of the space's own substrates (ADR 063).
        spy_fraction: Share of those positives hidden in U as spies.
        spy_recall: Share of the spies the threshold keeps at or above it.
        n_folds: Folds of the out-of-fold scoring.
        learner_params: Arguments of ``HistGradientBoostingClassifier``. ``max_iter`` and
            ``early_stopping: false`` are required: left alone, scikit-learn turns early stopping
            on above 10,000 rows and splits off a validation set with a seed nobody set.
        seed: One seed for the spies, the folds and the learner.
    """

    p_width: str
    spy_source: str
    spy_fraction: float
    spy_recall: float
    n_folds: int
    learner_params: Mapping[str, Any]
    seed: int

    def __post_init__(self) -> None:
        """Refuse a config that cannot mean what it says, where it is built."""
        if self.spy_source not in SPY_SOURCES:
            raise ValueError(
                f"spy_source must be one of {SPY_SOURCES}, not {self.spy_source!r}"
            )
        for name in ("spy_fraction", "spy_recall"):
            value = getattr(self, name)
            if not 0.0 < value < 1.0:
                raise ValueError(
                    f"{name} must lie strictly between 0 and 1, not {value}"
                )
        if self.n_folds < 2:
            raise ValueError(f"n_folds must be at least 2, not {self.n_folds}")
        if self.learner_params.get("max_iter") is None:
            raise ValueError("learner_params must fix max_iter")
        if self.learner_params.get("early_stopping") is not False:
            raise ValueError("learner_params must write early_stopping out as false")


def load_spy_config(path: Path) -> SpyConfig:
    """Read a stage S YAML.

    Raises:
        ValueError: a key is missing, unknown or wrongly typed, or a value is out of range; the
            message names the file. An unknown key is refused rather than ignored, so a key left
            behind after the code stopped reading it cannot look configured (ADR 060).
    """
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    try:
        wanted = {field.name for field in fields(SpyConfig)}
        if set(raw) != wanted:
            raise ValueError(
                f"missing key(s) {sorted(wanted - set(raw))}, unknown key(s) {sorted(set(raw) - wanted)}"
            )
        return SpyConfig(
            p_width=p_width_from_config(raw),
            spy_source=_typed(raw, "spy_source", (str,)),
            spy_fraction=float(_typed(raw, "spy_fraction", (int, float))),
            spy_recall=float(_typed(raw, "spy_recall", (int, float))),
            n_folds=_typed(raw, "n_folds", (int,)),
            learner_params=dict(_typed(raw, "learner_params", (dict,))),
            seed=_typed(raw, "seed", (int,)),
        )
    except (TypeError, ValueError) as error:
        raise ValueError(f"{path} is not a stage S config: {error}") from error


def _typed(raw: Mapping[str, object], key: str, kinds: tuple[type, ...]) -> Any:
    """``raw[key]`` if it is one of ``kinds``. A bool is never a number: ``seed: true`` is not 1."""
    value = raw[key]
    if isinstance(value, bool) or not isinstance(value, kinds):
        names = " or ".join(kind.__name__ for kind in kinds)
        raise TypeError(f"{key} must be {names}, not {value!r}")
    return value

"""The stage S config: five choices, read from ``configs/models/<stem>.yml``."""

from collections.abc import Mapping
from dataclasses import dataclass, fields
from pathlib import Path
from typing import Any

import yaml

from platepu.io import check_exact_keys
from platepu.positives.width import p_width_from_config


@dataclass(frozen=True)
class ScoreConfig:
    """What one stage S run is free to choose.

    Attributes:
        p_width: The family of positives to train on; ``all`` is the whole class.
        size_bin_min_positives: The fewest positives a pair-size bin may hold when the positives
            are weighted to the size distribution of U.
        n_folds: Folds of the out-of-fold scoring.
        learner_params: Arguments of ``HistGradientBoostingClassifier``. ``max_iter`` and
            ``early_stopping: false`` are required: left alone, scikit-learn turns early stopping
            on above 10,000 rows and holds out a tenth of the rows as a validation set, so not
            every P and U row would be fitted.
            ``class_weight`` is refused: it would multiply the size weights and change the balance
            of P against U that the weights are built to keep.
        seed: One seed for the folds and the learner.
    """

    p_width: str
    size_bin_min_positives: int
    n_folds: int
    learner_params: Mapping[str, Any]
    seed: int

    def __post_init__(self) -> None:
        """Refuse a config that cannot mean what it says, where it is built."""
        if self.size_bin_min_positives < 1:
            raise ValueError(
                f"size_bin_min_positives must be at least 1, not {self.size_bin_min_positives}"
            )
        if self.n_folds < 2:
            raise ValueError(f"n_folds must be at least 2, not {self.n_folds}")
        if self.learner_params.get("max_iter") is None:
            raise ValueError("learner_params must fix max_iter")
        if self.learner_params.get("early_stopping") is not False:
            raise ValueError("learner_params must write early_stopping out as false")
        if "class_weight" in self.learner_params:
            raise ValueError(
                "learner_params must not set class_weight: it would rescale the size weights"
            )


def load_score_config(path: Path) -> ScoreConfig:
    """Read a stage S YAML.

    Raises:
        ValueError: a key is missing, unknown or wrongly typed, or a value is out of range; the
            message names the file. Refusing unknown keys catches typos and obsolete settings
            before a run can silently ignore them.
    """
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    check_exact_keys(path, raw, {field.name for field in fields(ScoreConfig)})
    try:
        return ScoreConfig(
            p_width=p_width_from_config(raw),
            size_bin_min_positives=_typed(raw, "size_bin_min_positives", (int,)),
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

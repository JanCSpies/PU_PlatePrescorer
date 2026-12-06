"""The settings of the one benchmark read (ADR 059, ADR 064), from ``configs/benchmarks/<name>.yml``.

They are written down before the read happens, so nothing about it can be chosen after the
outcomes were seen. This module loads them; the statistics they steer are in ``statistic.py``.
"""

from dataclasses import dataclass, fields
from pathlib import Path

import yaml


@dataclass(frozen=True)
class ReadRule:
    """What the one read computes, fixed in ``configs/benchmarks/<name>.yml`` before it happens.

    Attributes:
        configs: The stems of the model configs that are read; any other is refused.
        condition_family: The condition family of the class whose measured rows are read.
        k: How many pairs a selection holds: one plate.
        n_draws: Bootstrap draws, and random selections of ``k``.
        seed: For the bootstrap, the random selections and the shuffled reference.
    """

    configs: tuple[str, ...]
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
    stems = block["configs"]
    if not isinstance(stems, list) or not all(isinstance(s, str) for s in stems):
        raise ValueError(f"{path}: read.configs must be a list of model config names")
    return ReadRule(
        tuple(stems),
        str(block["condition_family"]),
        block["k"],
        block["n_draws"],
        block["seed"],
    )

"""Positives settings of one class, read from its YAML (docs/design/rebuild.md, Stage 7a)."""

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import yaml

from platepu.standardise.molecule import StdConfig, standardize


@dataclass(frozen=True)
class PositivesConfig:
    """Positives settings of one class.

    Attributes:
        families: Family name → standardised reagents a condition key must all contain.
        min_yield_pct: Yield cut-off, or None for no cut-off (reactions without a yield are kept).
        single_reactive_group: Apply the single-reactive-group filter to both substrates.
        required_elements: Elements the raw reagent side must contain (ADR 037: sources rarely type
            Pd as catalyst, so its presence is the evidence).
        excluded_elements: Elements the raw reagent side must not contain (ADR 037: Cu, Ni).
        excluded_dois: Lower-case DOIs whose records never enter training (ADR 041 point 5).
    """

    families: Mapping[str, frozenset[str]]
    min_yield_pct: float | None
    single_reactive_group: bool
    required_elements: frozenset[str] = frozenset()
    excluded_elements: frozenset[str] = frozenset()
    excluded_dois: frozenset[str] = frozenset()


def load_positives_config(class_path: Path, std: StdConfig) -> PositivesConfig:
    """Read ``condition_families`` and ``positives`` from a class YAML; family SMILES are standardised."""
    config = yaml.safe_load(class_path.read_text(encoding="utf-8"))
    families = {
        name: frozenset(_agent(smiles, std) for smiles in members)
        for name, members in config["condition_families"].items()
    }
    settings = config["positives"]
    minimum = settings["min_yield_pct"]
    return PositivesConfig(
        families=families,
        min_yield_pct=float(minimum) if minimum is not None else None,
        single_reactive_group=bool(settings["single_reactive_group"]),
        required_elements=frozenset(settings.get("required_elements", [])),
        excluded_elements=frozenset(settings.get("excluded_elements", [])),
        excluded_dois=frozenset(
            doi.lower() for doi in settings.get("excluded_dois", [])
        ),
    )


def _agent(smiles: str, std: StdConfig) -> str:
    """Standardised agent SMILES of a family member; a typo stops loading."""
    result = standardize(smiles, "agent", std).smiles
    if result is None:
        raise ValueError(f"unparsable SMILES in condition_families: {smiles}")
    return result

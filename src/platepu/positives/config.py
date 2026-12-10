"""Positives settings of one class, read from its YAML."""

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import yaml

from platepu.io import check_known_keys
from platepu.positives.width import CLASS_WIDTH
from platepu.standardise.molecule import StdConfig, standardize


@dataclass(frozen=True)
class PositivesConfig:
    """Positives settings of one class.

    Attributes:
        families: Family name → its recipes: each the standardised reagents a condition key must
            all contain; a key matching any one recipe is in the family.
        min_yield_pct: Yield cut-off, or None for no cut-off (reactions without a yield are kept).
        single_reactive_group: Apply the single-reactive-group filter to both substrates.
        required_elements: Elements the raw reagent side must contain. Sources rarely identify
            Pd as a catalyst, so the rule checks for its presence anywhere on that side.
        excluded_elements: Elements disallowed on the raw reagent side, such as Cu and Ni.
    """

    families: Mapping[str, tuple[frozenset[str], ...]]
    min_yield_pct: float | None
    single_reactive_group: bool
    required_elements: frozenset[str] = frozenset()
    excluded_elements: frozenset[str] = frozenset()


def load_positives_config(class_path: Path, std: StdConfig) -> PositivesConfig:
    """Read ``condition_families`` and ``positives`` from a class YAML; family SMILES are standardised."""
    config = yaml.safe_load(class_path.read_text(encoding="utf-8"))
    declared = config["condition_families"]
    _check_family_names(declared)
    families = {
        name: tuple(
            frozenset(_agent(smiles, std) for smiles in recipe)
            for recipe in _recipes(name, members)
        )
        for name, members in declared.items()
    }
    settings = config["positives"]
    check_known_keys(class_path, settings, "class.positives", "positives")
    minimum = settings["min_yield_pct"]
    return PositivesConfig(
        families=families,
        min_yield_pct=float(minimum) if minimum is not None else None,
        single_reactive_group=bool(settings["single_reactive_group"]),
        required_elements=frozenset(settings.get("required_elements", [])),
        excluded_elements=frozenset(settings.get("excluded_elements", [])),
    )


def _check_family_names(declared: Mapping[str, object]) -> None:
    """Refuse the two family declarations that would silently widen the positives.

    A family written with no members matches every reaction of the class, because ``in_family``
    asks ``frozenset() <= key`` and the empty set is a subset of everything; it would look like a
    second copy of the class width. A family named ``all`` collides with the class width stage 7a
    always writes, so every class row would appear twice.

    Raises:
        ValueError: naming the offending family.
    """
    for name, members in declared.items():
        if not members:
            raise ValueError(
                f"condition family {name!r} declares no members, so it would hold every reaction "
                f"of the class; list its reagents or remove it"
            )
        if name == CLASS_WIDTH:
            raise ValueError(
                f"condition family {name!r} is the name stage 7a writes for the class width, so "
                f"its rows would be counted twice; rename it"
            )


def _recipes(name: str, members: object) -> list[list[str]]:
    """A family's recipes: a list of SMILES is one recipe, a list of SMILES lists is several.

    Several recipes are the same reagents drawn in different ways. A mix of the two forms,
    or an empty recipe, is refused: an empty recipe would hold every reaction of the class.

    Raises:
        ValueError: naming the family; also for a bare string, whose characters would otherwise
            be read as one-atom reagents (``CC`` as two methanes).
    """
    members = members if isinstance(members, list) else [None]
    if all(isinstance(member, str) for member in members):
        return [[str(member) for member in members]]
    recipes = [member for member in members if isinstance(member, list) and member]
    if len(recipes) == len(members) and all(
        isinstance(smiles, str) for recipe in recipes for smiles in recipe
    ):
        return [[str(smiles) for smiles in recipe] for recipe in recipes]
    raise ValueError(
        f"condition family {name!r} must be a list of SMILES or a list of non-empty SMILES "
        f"lists (one per drawing of the recipe)"
    )


def _agent(smiles: str, std: StdConfig) -> str:
    """Standardised agent SMILES of a family member; a typo stops loading."""
    result = standardize(smiles, "agent", std).smiles
    if result is None:
        raise ValueError(f"unparsable SMILES in condition_families: {smiles}")
    return result

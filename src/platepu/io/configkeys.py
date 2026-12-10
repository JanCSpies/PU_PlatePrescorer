"""Every key the code reads from a YAML config, so an unread key stops the run.

``yaml.safe_load`` returns a plain dict and every loader picks the keys it wants out of it, so a key
nobody reads is silently ignored: a misspelt key beside the right one, or a block no code reads,
looks configured while the run succeeds without it and its report looks right.

One table of names, checked by the loader that owns the file or the block. The sets are deliberately
written out rather than derived from the dataclasses: several are read by more than one loader, the
block names of ``configs/clean.yml`` are defined by rxnutils. Maintain these sets by hand
so loader changes require an explicit config decision.

Several config kinds are deliberately absent, because listing a key set beside a loader that already
derives one would be a second copy that can drift:

- ``configs/clean.yml`` takes its pipeline action names from rxnutils;
- ``configs/paths/*.yml`` is already strict -- ``load_paths`` raises ``TypeError`` on an unknown key;
- the stage S config is already strict -- ``score/config.py`` compares it against the fields of
  ``ScoreConfig`` (``size_bin_min_positive: 100`` beside the correct key would otherwise be dropped);
- ``learner_params`` is an open passthrough on purpose -- every argument goes to the learner and into
  the config hash -- so an unknown key there is refused by scikit-learn rather than ignored.
"""

from pathlib import Path
from typing import Any

KNOWN_KEYS: dict[str, frozenset[str]] = {
    # configs/classes/<class>.yml, read by classify (roles, bonds), positives (the positives block
    # and the families) and standardise (std_version, counter_ions).
    "class": frozenset(
        {
            "name",
            "roles",
            "formed_bond",
            "allowed_dynamic_bonds",
            "formed_bond_smarts",
            "exact_product_check",
            "std_version",
            "counter_ions",
            "condition_families",
            "positives",
        }
    ),
    # One role block of a class YAML.
    "class.role": frozenset({"smarts", "leaving_atom"}),
    "class.positives": frozenset(
        {
            "min_yield_pct",
            "single_reactive_group",
            "required_elements",
            "excluded_elements",
        }
    ),
    # configs/standardise.yml
    "standardise": frozenset(
        {"std_version", "synonyms", "counter_ions", "droppable_elements"}
    ),
    # configs/features.yml
    "features": frozenset({"morgan_near"}),
    "features.morgan_near": frozenset({"radius", "n_bits", "distance"}),
    # configs/campaigns/<stem>.yml, read by select and stage S (library.select.load_campaign).
    "campaign": frozenset(
        {
            "class",
            "space",
            "excluded_elements",
            "excluded_compounds",
            "max_product_mass",
            "retained_acid_groups",
        }
    ),
    "campaign.excluded_compound": frozenset({"key_flat", "reason"}),
}


def check_known_keys(path: Path, config: Any, kind: str, where: str = "") -> None:
    """Stop unless every key of ``config`` is one this code reads.

    Args:
        path: The config file, named in the message because the caller sees only a path.
        config: The mapping just loaded, or one block of it.
        kind: A key of ``KNOWN_KEYS``.
        where: The block inside the file, for the message (``roles.amine``); empty for the top level.

    Raises:
        ValueError: ``config`` is not a mapping, or it holds a key nobody reads. The message names
            the file, the unknown keys and what is read, so the fix is visible from the message.
        KeyError: ``kind`` is not in ``KNOWN_KEYS``, which is a programming error here.
    """
    known = KNOWN_KEYS[kind]
    place = f"{path}:{where}" if where else str(path)
    if not hasattr(config, "keys"):
        # A fault of the file, so a ValueError like every other fault a loader reports, not a
        # TypeError: `morgan_near:` left blank, or written as a list, arrives here as None or list.
        raise ValueError(
            f"{place} is not a block of settings but {type(config).__name__}"
        )
    unknown = sorted(set(map(str, config.keys())) - known)
    if unknown:
        raise ValueError(
            f"{place} holds the key(s) {unknown}, which no code reads; the keys read here are "
            f"{sorted(known)}. A key that no code reads looks configured "
            "and does nothing"
        )


def check_exact_keys(
    path: Path, config: Any, wanted: set[str], where: str = ""
) -> None:
    """Stop unless ``config`` is a mapping with exactly the keys ``wanted``: none missing, none unread.

    The one check behind every loader whose settings are one dataclass.

    Raises:
        ValueError: ``config`` is not a mapping, or a key is missing or unknown; the message names
            the file, the block and both sets.
    """
    place = f"{path}:{where}" if where else str(path)
    found = set(config) if isinstance(config, dict) else set()
    if not isinstance(config, dict) or found != wanted:
        raise ValueError(
            f"{place} must hold exactly the keys {sorted(wanted)}; missing "
            f"{sorted(wanted - found)}, unknown {sorted(found - wanted, key=str)}"
        )

"""Every key the code reads from a YAML config, so an unread key stops the run (ADR 060).

``yaml.safe_load`` returns a plain dict and every loader picks the keys it wants out of it, so a key
nobody reads is silently ignored. Three ways that bites, all of them recorded in ADR 054's third
stale-input hole: a restored ``excluded_dois`` in a class YAML would look like the DOI filter is
back while nothing filters; an old ``subclasses`` block under a role would look like the taxonomy is
back while no code reads it; a feature section removed from the code (``morgan``, ``morgan_centre``)
would look configured while stage F writes one block. In each case a run succeeds and its report
looks right.

One table of names, checked by the loader that owns the file or the block. The sets are deliberately
written out rather than derived from the dataclasses: several are read by more than one loader, the
block names of ``configs/clean.yml`` are rxnutils actions that this project does not define, and a
key removed from the code has to be removed here by hand, which is the point.

Several config kinds are deliberately absent, because listing a key set beside a loader that already
derives one would be a second copy that can drift (CLAUDE.md §5):

- ``configs/clean.yml`` is a rxnutils pipeline whose action names are rxnutils', not ours;
- ``configs/paths/*.yml`` is already strict -- ``load_paths`` raises ``TypeError`` on an unknown key;
- the two stage S2 configs are already strict -- ``score/pu_config.py`` compares them against
  ``PuConfig.__dataclass_fields__`` and ``PuScoreConfig.__dataclass_fields__``, and its own docstring
  says why (``spy_recal: 0.90`` beside a correct ``spy_recall``);
- ``label_rule`` is already strict -- ``benchmarks/labels.py`` passes it as ``LabelRule(**block)``;
- ``learner_params`` is an open passthrough on purpose -- every argument goes to the learner and into
  the config hash -- so an unknown key there is refused by scikit-learn rather than ignored.

Those five entries were in the table until an independent review on 2026-12-05 pointed out that
three of them had no call site at all.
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
    # One role block of a class YAML. `subclasses` lived here until 2026-12-05 (ADR 054 item 3).
    "class.role": frozenset({"smarts"}),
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
    # configs/features.yml. `morgan`, `morgan_centre` and `electron_withdrawing` were top-level
    # blocks here until 2026-12-05.
    "features": frozenset({"morgan_near"}),
    "features.morgan_near": frozenset({"radius", "n_bits", "distance"}),
    # configs/models/unlabeled_*.yml, stage U
    "unlabeled": frozenset(
        {
            "k",
            "seed",
            "draws",
            "size_bins",
            "p_width",
            "subtract_p_on",
            "match",
            "gate_rank_auc_tolerance",
            "gate_marginal_tv_multiple",
            "gate_null_draws",
        }
    ),
    # configs/benchmarks/<name>.yml
    "benchmark": frozenset(
        {
            "name",
            "licence",
            "class",
            "roles",
            "label_source",
            "split",
            "label_rule",
            "reaction_splits",
        }
    ),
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
            the file, the unknown keys and what is read, because the usual cause is a key that was
            removed from the code and left in the file.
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
            f"{sorted(known)}. A key left behind after it was removed from the code looks "
            "configured and does nothing"
        )

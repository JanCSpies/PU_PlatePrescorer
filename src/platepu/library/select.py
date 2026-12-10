"""A laboratory's limits on its own space (docs/design/methods.md).

The literature says which reactions work; a campaign file (``configs/campaigns/<stem>.yml``) says
which of the laboratory's pairs it can run and measure: no compound holding an element the assay
cannot take, no compound the campaign leaves out, no pair whose product is heavier than the assay
reads. These limits narrow the space (U) only. Literature P is never cut by them: the positives of
a class are built once and serve every laboratory and assay, while stage S fits them against each
campaign's own space.

A pair's product is built and weighed (``library/product.py``) and its ``MolWt`` is
compared with the cap.
"""

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from rdkit import Chem

from platepu.classify.engine import ClassRule
from platepu.classify.groups import reacting_group
from platepu.io import check_known_keys
from platepu.library.product import product_masses, substrate_part


@dataclass(frozen=True)
class Campaign:
    """One campaign's limits, read from ``configs/campaigns/<stem>.yml``.

    Attributes:
        class_name: The reaction class the campaign runs.
        space: The space it narrows (the inventory's, e.g. ``library``).
        excluded_elements: Element symbols no substrate may hold (the GC's PolyArc: ``S``).
        excluded_compounds: ``(key_flat, reason)`` of each compound left out by choice.
        max_product_mass: The heaviest product the assay reads, in g/mol; a pair at the cap is kept.
        acid_groups: SMARTS of the acid groups the assay cannot take in a product (a GC column does
            not elute a free COOH, SO3H or P(=O)OH without derivatisation); a compound whose
            product keeps one is left out (``retained_acid``).
    """

    class_name: str
    space: str
    excluded_elements: tuple[str, ...]
    excluded_compounds: tuple[tuple[str, str], ...]
    max_product_mass: float
    acid_groups: tuple[str, ...]


def load_campaign(path: Path) -> Campaign:
    """Read a campaign file; anything the code would not act on stops the load."""
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    check_known_keys(path, config, "campaign")
    for key in ("class", "space", "max_product_mass", "retained_acid_groups"):
        if key not in config:
            raise ValueError(f"{path}: no {key}")
    listed = config.get("excluded_elements") or []
    # A list, so a bare string "CS" is refused instead of read as C and S.
    if not isinstance(listed, list) or not all(map(_is_element, listed)):
        raise ValueError(f"{path}: excluded_elements must be a list of element symbols")
    elements = tuple(listed)
    compounds = []
    for entry in config.get("excluded_compounds") or ():
        check_known_keys(
            path, entry, "campaign.excluded_compound", "excluded_compounds"
        )
        key, reason = entry.get("key_flat"), entry.get("reason")
        if not (isinstance(key, str) and key and isinstance(reason, str) and reason):
            raise ValueError(
                f"{path}: an excluded compound needs a key_flat and a reason"
            )
        compounds.append((key, reason))
    if len({key for key, _ in compounds}) != len(compounds):
        raise ValueError(f"{path}: a compound is excluded twice")
    cap = config["max_product_mass"]
    if (
        isinstance(cap, bool)
        or not isinstance(cap, int | float)
        or not math.isfinite(cap)
        or cap <= 0
    ):
        raise ValueError(f"{path}: max_product_mass must be a positive finite number")
    groups = config["retained_acid_groups"]
    if not isinstance(groups, list) or not all(
        isinstance(g, str) and g and Chem.MolFromSmarts(g) is not None for g in groups
    ):
        raise ValueError(f"{path}: retained_acid_groups must be a list of valid SMARTS")
    return Campaign(
        str(config["class"]),
        str(config["space"]),
        elements,
        tuple(compounds),
        float(cap),
        tuple(groups),
    )


def select_space(
    space: pd.DataFrame, campaign: Campaign, rule: ClassRule
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """``(kept, rejected)``: the space without the compounds the campaign cannot use.

    Reasons, first that applies: ``excluded_element:<symbol>`` (in the substrate or in any of its
    containers' own SMILES, so a mesylate or sulfate salt counts), the excluded compound's reason,
    ``retained_acid`` for a compound whose product would keep an acid group (``retained_acid``),
    ``charged_product`` for a compound that brings a net charge into the product (a zwitterion's
    cation stays when its carboxylate couples; a salt does not elute from a GC column), then
    ``no_partner_under_cap`` for a compound none of whose pairs is under the mass cap: it could
    only fill wells that are not run, and the random plate would draw it. Rejected rows carry
    ``reason``.

    Raises:
        ValueError: the space has no ``source_smiles`` (only an inventory space has containers).
    """
    if "source_smiles" not in space.columns:
        raise ValueError(
            "the space has no source_smiles column: a campaign narrows an inventory space"
        )
    excluded = dict(campaign.excluded_compounds)
    reasons = [
        _element_reason([smiles, *sources], campaign.excluded_elements)
        or excluded.get(key)
        or (
            "retained_acid"
            if retained_acid(smiles, role, rule, campaign.acid_groups)
            else None
        )
        or ("charged_product" if _charged(smiles, role, rule) else None)
        for smiles, sources, key, role in zip(
            space["smiles"],
            space["source_smiles"],
            space["key_flat"],
            space["role"],
            strict=True,
        )
    ]
    out = np.array([reason is not None for reason in reasons], dtype=bool)
    rejected = space[out].assign(reason=[r for r in reasons if r is not None])
    kept = space[~out].reset_index(drop=True)
    lonely = _without_partner(kept, rule, campaign.max_product_mass)
    rejected = pd.concat(
        [rejected, kept[lonely].assign(reason="no_partner_under_cap")],
        ignore_index=True,
    )
    return kept[~lonely].reset_index(drop=True), rejected


# The known reason of a pair whose product the assay cannot measure; such a well is not run.
OVER_CAP = "product_over_cap"


def over_cap(
    grid: pd.DataFrame, space: pd.DataFrame, rule: ClassRule, cap: float
) -> np.ndarray:
    """One flag per grid pair: its product is heavier than ``cap``.

    Args:
        grid: Pairs with ``key_a_stereo`` and ``key_b_stereo``.
        space: The space the grid was built from (``role``, ``key_stereo``, ``smiles``).
        rule: The class, for the parts each role loses.
        cap: The heaviest product kept.
    """
    smiles = {
        (role, key): text
        for role, key, text in zip(
            space["role"], space["key_stereo"], space["smiles"], strict=True
        )
    }
    pairs = zip(
        grid["key_a_stereo"].map(lambda key: smiles[(rule.role_a, key)]),
        grid["key_b_stereo"].map(lambda key: smiles[(rule.role_b, key)]),
        strict=True,
    )
    return product_masses(pairs, rule) > cap


def retained_acid(
    smiles: str, role: str, rule: ClassRule, groups: tuple[str, ...]
) -> bool:
    """The product still carries one of ``groups`` (SMARTS); the reacting group does not count."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparsable SMILES: {smiles}")
    group, _ = reacting_group(mol, role, rule)
    return any(
        not set(match) <= group
        for smarts in groups
        for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))
    )


def _charged(smiles: str, role: str, rule: ClassRule) -> bool:
    """What the compound brings into the product carries a net formal charge (a nitro group: 0)."""
    part, _ = substrate_part(smiles, role, rule)
    return sum(atom.GetFormalCharge() for atom in part.GetAtoms()) != 0


def _without_partner(space: pd.DataFrame, rule: ClassRule, cap: float) -> np.ndarray:
    """One flag per compound: every product it makes with a compound of the other role is over the cap."""
    is_a = (space["role"] == rule.role_a).to_numpy()
    acids, partners = space["smiles"][is_a].tolist(), space["smiles"][~is_a].tolist()
    masses = product_masses([(a, b) for a in acids for b in partners], rule).reshape(
        len(acids), len(partners)
    )
    under = masses <= cap
    flags = np.empty(len(space), dtype=bool)
    flags[is_a] = ~under.any(axis=1)
    flags[~is_a] = ~under.any(axis=0)
    return flags


def _element_reason(smiles: list[str], elements: tuple[str, ...]) -> str | None:
    """``excluded_element:<symbol>`` for the first listed element any SMILES holds, else None.

    Container SMILES are read without sanitising: the element is what matters, and a counter-ion
    drawn oddly must not hide it.
    """
    present = set()
    for text in smiles:
        mol = Chem.MolFromSmiles(text, sanitize=False)
        if mol is None:
            raise ValueError(f"unparsable SMILES: {text}")
        present |= {atom.GetSymbol() for atom in mol.GetAtoms()}
    found = [symbol for symbol in elements if symbol in present]
    return f"excluded_element:{found[0]}" if found else None


def _is_element(symbol: object) -> bool:
    """Whether ``symbol`` is an element symbol RDKit knows (it raises on an unknown one)."""
    if not isinstance(symbol, str):
        return False
    try:
        return Chem.GetPeriodicTable().GetAtomicNumber(symbol) > 0
    except RuntimeError:
        return False

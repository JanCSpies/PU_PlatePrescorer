"""Reaction-class rules and the match of one mapped reaction.

A class (``configs/classes/<name>.yml``) names two roles, each a SMARTS with the reacting atom
marked ``:1``, and the bond formed between them. In a mapped reaction, a *formed bond* is a product
bond between atoms that came from two different reactant molecules. The class matches when one atom
of a formed bond is role A's reacting atom and the other is role B's. Nothing here knows about acids
or amines; the YAML does.
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml
from rdkit import Chem, rdBase

from platepu.ingest.record import reaction_fields
from platepu.io import check_known_keys
from platepu.reactions.smiles import strip_atom_maps

# (reactant index, atom map number, reactant index, atom map number) of one formed bond
FormedBond = tuple[int, int, int, int]
# (class name, substrate A, substrate B), substrates as unmapped SMILES
Match = tuple[str, str, str]


@dataclass(frozen=True)
class ClassRule:
    """One reaction class from its YAML file.

    Attributes:
        name: Class name, e.g. ``"amide_coupling"``.
        role_a: Name of the first role in ``formed_bond`` (e.g. ``"acid"``).
        role_b: Name of the second role (e.g. ``"amine"``).
        pattern_a: SMARTS of role A; ``reacting_a`` is the index of its ``:1`` atom.
        pattern_b: SMARTS of role B; ``reacting_b`` is the index of its ``:1`` atom.
        allowed_dynamic_bonds: CGR dynamic-bond counts a positive may have.
        exact_product_check: Whether stage 5 records the exact-product graph check.
        formed_bond_smarts: A pattern the product must show at the formed bond, with role A's atom
            marked ``:1`` and role B's ``:2`` (amide: ``[#6][#6X3:1](=O)[#7:2]``); None for none.
        std_version: Which substrate policy stage 6 uses for this class; empty means the default
            policy of ``configs/standardise.yml``.
        counter_ions: SMILES ``bh-mol-v2`` may strip from a substrate. Empty for other policies.
        leaving_a: Index of the atom of ``pattern_a`` that leaves with its hydrogens when the bond
            forms, or None when one hydrogen of the reacting atom leaves. Used to build the product.
        leaving_b: The same for ``pattern_b``.
    """

    name: str
    role_a: str
    role_b: str
    pattern_a: Chem.Mol
    pattern_b: Chem.Mol
    reacting_a: int
    reacting_b: int
    allowed_dynamic_bonds: tuple[int, ...]
    exact_product_check: bool = False
    formed_bond_smarts: Chem.Mol | None = None
    std_version: str = ""
    counter_ions: tuple[str, ...] = ()
    leaving_a: int | None = None
    leaving_b: int | None = None


def load_class(path: Path) -> ClassRule:
    """Read a class YAML; a SMARTS that does not parse or has no ``:1`` atom raises ValueError.

    A class names at most one product check: ``exact_product_check`` and ``formed_bond_smarts``
    together would leave ``graph_status`` meaning two things, so the load stops.
    """
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    check_known_keys(path, config, "class")
    for role, block in config["roles"].items():
        check_known_keys(path, block, "class.role", f"roles.{role}")
    if config.get("exact_product_check") and "formed_bond_smarts" in config:
        raise ValueError(f"{path}: both exact_product_check and formed_bond_smarts")
    role_a, role_b = config["formed_bond"]
    pattern_a = parse_smarts(config["roles"][role_a]["smarts"])
    pattern_b = parse_smarts(config["roles"][role_b]["smarts"])
    reacting_a, reacting_b = _reacting_index(pattern_a), _reacting_index(pattern_b)
    return ClassRule(
        name=config["name"],
        role_a=role_a,
        role_b=role_b,
        pattern_a=pattern_a,
        pattern_b=pattern_b,
        reacting_a=reacting_a,
        reacting_b=reacting_b,
        allowed_dynamic_bonds=tuple(config["allowed_dynamic_bonds"]),
        exact_product_check=config.get("exact_product_check", False),
        formed_bond_smarts=_formed_bond_pattern(config),
        std_version=str(config.get("std_version", "")),
        counter_ions=tuple(config.get("counter_ions", ())),
        leaving_a=_leaving_atom(path, config["roles"][role_a], pattern_a, reacting_a),
        leaving_b=_leaving_atom(path, config["roles"][role_b], pattern_b, reacting_b),
    )


def _leaving_atom(
    path: Path, block: Mapping[str, Any], pattern: Chem.Mol, reacting: int
) -> int | None:
    """A role's ``leaving_atom``: an atom index of its SMARTS, or None for ``H``.

    Required, so a new class states what it loses instead of inheriting a guess. An index must name
    an atom of the pattern other than the reacting one.
    """
    if "leaving_atom" not in block:
        raise ValueError(f"{path}: a role has no leaving_atom")
    value = block["leaving_atom"]
    if value == "H":
        return None
    if (
        not isinstance(value, int)
        or isinstance(value, bool)
        or not 0 <= value < pattern.GetNumAtoms()
        or value == reacting
    ):
        raise ValueError(
            f"{path}: leaving_atom must be H or the index of a non-reacting atom of the role's "
            f"SMARTS, not {value!r}"
        )
    # The bond that breaks is a single bond to the reacting atom: the acid's C-OH, the aryl C-X.
    # A carbonyl O (double bond) or a remote atom would give a wrong product mass.
    bond = pattern.GetBondBetweenAtoms(value, reacting)
    if bond is None or bond.GetBondType() != Chem.BondType.SINGLE:
        raise ValueError(
            f"{path}: leaving_atom {value} is not single-bonded to the reacting atom"
        )
    return value


def _formed_bond_pattern(config: Mapping[str, Any]) -> Chem.Mol | None:
    """The parsed ``formed_bond_smarts``, or None when the class has no such key.

    Fails closed: an explicit ``null`` would switch the check off without saying so, and a pattern
    must mark exactly the atoms ``:1`` and ``:2``, bonded to each other.
    """
    if "formed_bond_smarts" not in config:
        return None
    smarts = config["formed_bond_smarts"]
    if smarts is None:
        raise ValueError(
            "formed_bond_smarts is null; remove the key to switch the check off"
        )
    pattern = parse_smarts(smarts)
    marks = sorted(
        atom.GetAtomMapNum() for atom in pattern.GetAtoms() if atom.GetAtomMapNum()
    )
    if marks != [1, 2]:
        raise ValueError(f"formed_bond_smarts must mark exactly :1 and :2: {smarts}")
    if (
        pattern.GetBondBetweenAtoms(marked_atom(pattern, 1), marked_atom(pattern, 2))
        is None
    ):
        raise ValueError(f"formed_bond_smarts atoms :1 and :2 are not bonded: {smarts}")
    return pattern


def marked_atom(pattern: Chem.Mol, number: int) -> int:
    """Index of the one atom marked ``:number`` in a SMARTS; ValueError if not exactly one."""
    marked = [
        atom.GetIdx() for atom in pattern.GetAtoms() if atom.GetAtomMapNum() == number
    ]
    if len(marked) != 1:
        raise ValueError(f"a SMARTS needs exactly one atom marked :{number}")
    return marked[0]


def match_reaction(rsmi: str, rules: Sequence[ClassRule]) -> list[Match]:
    """All ``(class, substrate_a, substrate_b)`` matches of one mapped reaction, substrates unmapped."""
    return classify_reaction(rsmi, rules)[1]


def parse_smarts(smarts: str) -> Chem.Mol:
    """Parse a SMARTS from a config file, stopping on a typo instead of matching nothing.

    The one place a config SMARTS is read, for role and product patterns alike.
    """
    pattern = Chem.MolFromSmarts(smarts)
    if pattern is None:
        raise ValueError(f"unparsable SMARTS: {smarts}")
    return pattern


def _reacting_index(pattern: Chem.Mol) -> int:
    """Index of the atom marked ``:1`` in a role SMARTS."""
    return marked_atom(pattern, 1)


def classify_reaction(rsmi: str, rules: Sequence[ClassRule]) -> tuple[str, list[Match]]:
    """The matches of one mapped reaction and "", or no matches and the reason why.

    The reaction is parsed once; stage 5 rejects most reactions, so a second parse to find the
    reason would double its run time.
    """
    parsed = parse_reaction(rsmi)
    if parsed is None:
        return "unparsable", []
    reactants, product = parsed
    formed = formed_bonds(reactants, product)
    if not formed:
        return "no_formed_bond", []
    matches = [
        (rule.name, _unmapped(reactants[index_a]), _unmapped(reactants[index_b]))
        for rule in rules
        for index_a, index_b in _role_pairs(reactants, formed, rule)
    ]
    return ("" if matches else "no_class"), matches


def parse_reaction(rsmi: str) -> tuple[list[Chem.Mol], Chem.Mol] | None:
    """Reactant molecules and the product side of ``reactants>reagents>products``; None if RDKit
    cannot read one of them."""
    left, _, right = reaction_fields(rsmi)
    with (
        rdBase.BlockLogs()
    ):  # unreadable reactions are counted as rejects, not logged per row
        reactants = [Chem.MolFromSmiles(smiles) for smiles in left.split(".")]
        product = Chem.MolFromSmiles(right)
    if product is None or any(mol is None for mol in reactants):
        return None
    return reactants, product


def formed_bonds(reactants: Sequence[Chem.Mol], product: Chem.Mol) -> list[FormedBond]:
    """Product bonds between atoms that came from two different reactant molecules."""
    owner = {
        atom.GetAtomMapNum(): index
        for index, mol in enumerate(reactants)
        for atom in mol.GetAtoms()
        if atom.GetAtomMapNum()
    }
    formed = []
    for bond in product.GetBonds():
        begin_map = bond.GetBeginAtom().GetAtomMapNum()
        end_map = bond.GetEndAtom().GetAtomMapNum()
        if (
            begin_map in owner
            and end_map in owner
            and owner[begin_map] != owner[end_map]
        ):
            formed.append((owner[begin_map], begin_map, owner[end_map], end_map))
    return formed


def _role_pairs(
    reactants: Sequence[Chem.Mol], formed: Sequence[FormedBond], rule: ClassRule
) -> set[tuple[int, int]]:
    """``(index of role A molecule, index of role B molecule)`` for every formed bond the rule fits."""
    return {
        (index_a, index_b)
        for index_a, _, index_b, _ in role_bonds(reactants, formed, rule)
    }


def role_bonds(
    reactants: Sequence[Chem.Mol], formed: Sequence[FormedBond], rule: ClassRule
) -> list[FormedBond]:
    """The formed bonds the rule fits, each oriented as (role A index, map, role B index, map).

    Each formed bond is tried both ways round, since the mapping does not say which end is role A.
    """
    fitting = []
    for index_1, map_1, index_2, map_2 in formed:
        for index_a, map_a, index_b, map_b in (
            (index_1, map_1, index_2, map_2),
            (index_2, map_2, index_1, map_1),
        ):
            fits_a = map_a in reacting_maps(
                reactants[index_a], rule.pattern_a, rule.reacting_a
            )
            if fits_a and map_b in reacting_maps(
                reactants[index_b], rule.pattern_b, rule.reacting_b
            ):
                fitting.append((index_a, map_a, index_b, map_b))
    return fitting


def reacting_maps(mol: Chem.Mol, pattern: Chem.Mol, index: int) -> set[int]:
    """Atom-map numbers of the atoms in ``mol`` that can be the pattern's reacting atom."""
    return {
        mol.GetAtomWithIdx(match[index]).GetAtomMapNum()
        for match in mol.GetSubstructMatches(pattern)
    }


def _unmapped(mol: Chem.Mol) -> str:
    """Canonical SMILES of a molecule without its atom-map numbers.

    The molecule belongs to the caller's reaction, so it is copied before the maps are stripped.
    """
    copy = Chem.Mol(mol)
    strip_atom_maps(copy)
    return str(Chem.MolToSmiles(copy))

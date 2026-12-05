"""A class's reactive groups on one molecule: how many and where.

Positives and the lab library ask how many groups of each role a substrate carries; stage F asks
where the reacting atom is. This module is the one place that answers them. It also named a
substrate's hand-written subclass until 2026-12-05, when the subclasses left the project with the
baselines that were the only thing reading them (ADR 008 item 1).
"""

from rdkit import Chem

from platepu.classify.engine import ClassRule


def group_counts(smiles: str, rule: ClassRule) -> tuple[int, int]:
    """(groups of role A, groups of role B) in one molecule.

    A group is a distinct atom that can be the role's reacting atom, so a diacid has two acid groups.

    Raises:
        ValueError: if ``smiles`` cannot be read (standardised substrates always can).
    """
    mol = _mol(smiles)
    return (
        _reacting_atoms(mol, rule.pattern_a, rule.reacting_a),
        _reacting_atoms(mol, rule.pattern_b, rule.reacting_b),
    )


def single_site_role(smiles: str, rule: ClassRule) -> str | None:
    """The role a molecule can play with one reactive site, or None (ADR 047 item 4).

    Exactly one group of the role and none of the other: ``rule.role_a`` for (1, 0),
    ``rule.role_b`` for (0, 1). The one place the rule lives; positives, benchmarks and the
    library all ask it.
    """
    return role_of_counts(group_counts(smiles, rule), rule)


def role_of_counts(counts: tuple[int, int], rule: ClassRule) -> str | None:
    """``single_site_role`` for group counts already taken, so a caller counts once."""
    if counts == (1, 0):
        return rule.role_a
    if counts == (0, 1):
        return rule.role_b
    return None


def reacting_group(
    mol: Chem.Mol, role: str, rule: ClassRule
) -> tuple[frozenset[int], int]:
    """The atoms of the role's group and its reacting atom R, for a molecule with exactly one group.

    The group is every atom of every match at R (for the acid: C, =O and OH).

    Raises:
        ValueError: the role is not in the class, or the molecule has zero or several groups.
    """
    pattern, reacting = _role(role, rule)
    matches = mol.GetSubstructMatches(pattern)
    centres = {match[reacting] for match in matches}
    if len(centres) != 1:
        raise ValueError(
            f"{Chem.MolToSmiles(mol)}: {len(centres)} {role} groups, expected exactly one"
        )
    return frozenset(atom for match in matches for atom in match), centres.pop()


def _role(role: str, rule: ClassRule) -> tuple[Chem.Mol, int]:
    """(pattern, index of its ``:1`` atom) of one role; a typo stops the run."""
    if role == rule.role_a:
        return rule.pattern_a, rule.reacting_a
    if role == rule.role_b:
        return rule.pattern_b, rule.reacting_b
    raise ValueError(f"class {rule.name} has no role {role!r}")


def _mol(smiles: str) -> Chem.Mol:
    """The molecule of a standardised SMILES; unreadable input stops the run."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparsable SMILES: {smiles}")
    return mol


def _reacting_atoms(mol: Chem.Mol, pattern: Chem.Mol, reacting: int) -> int:
    """Number of distinct atoms in ``mol`` that can be the pattern's reacting atom."""
    return len({match[reacting] for match in mol.GetSubstructMatches(pattern)})

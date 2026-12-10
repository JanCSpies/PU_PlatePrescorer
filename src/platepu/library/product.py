"""The product of a pair, built from its two substrates and weighed.

Each substrate loses the part that leaves when the bond forms (``ClassRule.leaving_a`` and
``leaving_b``; one hydrogen of the reacting atom when it is None), and the two reacting atoms bond
with a single bond. The product is what a chemist would draw, so the campaign's mass cap is read on
it, not on a sum of shares.
"""

from collections.abc import Iterable

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors

from platepu.classify.engine import ClassRule
from platepu.classify.groups import reacting_group


def product_mol(smiles_a: str, smiles_b: str, rule: ClassRule) -> Chem.Mol:
    """The product a pair makes: each partner loses its leaving part, the reacting atoms bond.

    Raises:
        ValueError: a SMILES does not parse, a partner has not exactly one group of its role, or
            the product cannot be sanitised.
    """
    return Chem.RemoveHs(
        _joined(
            substrate_part(smiles_a, rule.role_a, rule),
            substrate_part(smiles_b, rule.role_b, rule),
        )
    )


def product_masses(pairs: Iterable[tuple[str, str]], rule: ClassRule) -> np.ndarray:
    """``MolWt`` of each pair's built product, in g/mol; each substrate is prepared once.

    Rounded to 1e-6 g/mol, so a cap written as a product's weight is not crossed by the last bits
    of a floating-point sum.
    """
    parts: dict[tuple[str, str], tuple[Chem.Mol, int]] = {}

    def part(smiles: str, role: str) -> tuple[Chem.Mol, int]:
        if (role, smiles) not in parts:
            parts[(role, smiles)] = substrate_part(smiles, role, rule)
        return parts[(role, smiles)]

    weight = Descriptors.MolWt  # type: ignore[attr-defined]  # set at import, so untyped
    masses = [
        weight(_joined(part(a, rule.role_a), part(b, rule.role_b))) for a, b in pairs
    ]
    return np.round(np.array(masses, dtype=float), 6)


def substrate_part(smiles: str, role: str, rule: ClassRule) -> tuple[Chem.Mol, int]:
    """The substrate with every hydrogen explicit and its leaving part removed, and its reacting atom.

    The leaving atom leaves with the hydrogens it carries (an O-D acid loses the D too); when the
    role has none, one hydrogen of the reacting atom leaves, an ordinary one before a deuterium.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparsable SMILES: {smiles}")
    _, centre = reacting_group(mol, role, rule)
    leaving = _leaving_atom(mol, centre, role, rule)
    editable = Chem.RWMol(Chem.AddHs(mol))
    if leaving is None:
        hydrogens = sorted(
            (n.GetIsotope(), n.GetIdx())
            for n in editable.GetAtomWithIdx(centre).GetNeighbors()
            if n.GetAtomicNum() == 1
        )
        if not hydrogens:
            raise ValueError(f"{smiles}: the reacting atom has no hydrogen to lose")
        gone = [hydrogens[0][1]]
    else:
        atom = editable.GetAtomWithIdx(leaving)
        gone = [leaving] + [
            n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 1
        ]
    for index in sorted(gone, reverse=True):
        editable.RemoveAtom(index)
    return editable.GetMol(), centre - sum(index < centre for index in gone)


def _leaving_atom(mol: Chem.Mol, centre: int, role: str, rule: ClassRule) -> int | None:
    """The index of the role's leaving atom at ``centre``, or None when one hydrogen leaves."""
    pattern, reacting, leaving = (
        (rule.pattern_a, rule.reacting_a, rule.leaving_a)
        if role == rule.role_a
        else (rule.pattern_b, rule.reacting_b, rule.leaving_b)
    )
    if leaving is None:
        return None
    atoms = {
        m[leaving] for m in mol.GetSubstructMatches(pattern) if m[reacting] == centre
    }
    if len(atoms) != 1:
        raise ValueError(
            f"{Chem.MolToSmiles(mol)}: the leaving atom of {role} is not one atom"
        )
    return atoms.pop()


def _joined(part_a: tuple[Chem.Mol, int], part_b: tuple[Chem.Mol, int]) -> Chem.Mol:
    """The two prepared substrates as one product, bonded at their reacting atoms."""
    (mol_a, at_a), (mol_b, at_b) = part_a, part_b
    product = Chem.RWMol(Chem.CombineMols(mol_a, mol_b))
    product.AddBond(at_a, mol_a.GetNumAtoms() + at_b, Chem.BondType.SINGLE)
    try:
        Chem.SanitizeMol(product)
    except (ValueError, RuntimeError) as error:
        raise ValueError(
            f"the product of {Chem.MolToSmiles(mol_a)} and {Chem.MolToSmiles(mol_b)} "
            f"cannot be sanitised: {error}"
        ) from error
    if len(Chem.GetMolFrags(product)) != 1:
        raise ValueError(
            f"the product of {Chem.MolToSmiles(mol_a)} and {Chem.MolToSmiles(mol_b)} "
            "is not one molecule: the leaving atom held more than the leaving part"
        )
    return product.GetMol()

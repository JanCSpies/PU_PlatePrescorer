"""Product checks of stage 5: BH's exact product (ADR 037) and a pattern at the formed bond.

The exact-product check is for a two-substrate substitution (rebuild.md, Stage 5).

The check rebuilds the expected product from the mapped reactants and compares the whole graph, so
a second change in the same step or an ambiguous site does not pass. Stage 5 records the result;
stage 7 decides what to do with it.
"""

from rdkit import Chem, rdBase

from platepu.classify.matching import (
    ClassRule,
    formed_bonds,
    marked_atom,
    match_reaction,
    parse_reaction,
    reacting_maps,
    role_bonds,
)
from platepu.ingest.record import reaction_fields

CONFIRMED = "confirmed"
NOT_AMIDE = "formed_bond_not_amide"


def product_graph_status(mapped_rsmi: str, rule: ClassRule) -> str:
    """``"confirmed"``, or the reason the mapped reaction fails the exact-product check."""
    with rdBase.BlockLogs():
        reason, _ = graph_match(mapped_rsmi, rule)
    return reason or CONFIRMED


# More matches than this in one product is input we have not seen; stop rather than miss one.
_MAX_MATCHES = 100_000


def formed_bond_status(mapped_rsmi: str, rule: ClassRule) -> str:
    """``"confirmed"`` when the product shows ``rule.formed_bond_smarts`` at a formed bond.

    Anchored at the bond the reaction forms, not anywhere in the product: a peptide whose new bond
    is a hemiaminal still holds an amide elsewhere (rebuild.md, Stage 6 at full scale, point 3). The
    pattern is matched without uniquifying, so a symmetric pattern is still found with ``:1`` and
    ``:2`` the right way round. A repeated atom map is ``invalid_atom_mapping``: it would make the
    formed bond's two ends ambiguous.

    Raises:
        ValueError: on a reaction RDKit cannot read, a rule without the pattern, or a product with
            more than ``_MAX_MATCHES`` matches. Stage 5 calls this only on reactions it has already
            parsed and matched to the rule.
    """
    pattern = rule.formed_bond_smarts
    if pattern is None:
        raise ValueError(f"{rule.name} has no formed_bond_smarts")
    parsed = parse_reaction(mapped_rsmi)
    if parsed is None:
        raise ValueError(f"unreadable reaction: {mapped_rsmi}")
    reactants, product = parsed
    if _repeats_a_map([*reactants, product]):
        return "invalid_atom_mapping"
    matches = product.GetSubstructMatches(
        pattern, uniquify=False, maxMatches=_MAX_MATCHES
    )
    if len(matches) >= _MAX_MATCHES:
        raise ValueError(f"over {_MAX_MATCHES} pattern matches in {mapped_rsmi}")
    at_a, at_b = marked_atom(pattern, 1), marked_atom(pattern, 2)
    shown = {(match[at_a], match[at_b]) for match in matches}
    position = {atom.GetAtomMapNum(): atom.GetIdx() for atom in product.GetAtoms()}
    for _, map_a, _, map_b in role_bonds(
        reactants, formed_bonds(reactants, product), rule
    ):
        if (position[map_a], position[map_b]) in shown:
            return CONFIRMED
    return NOT_AMIDE


def _repeats_a_map(molecules: list[Chem.Mol]) -> bool:
    """Whether a non-zero atom map occurs twice on one side; reactants count as one side."""
    *reactants, product = molecules
    for side in (reactants, [product]):
        maps = [atom.GetAtomMapNum() for mol in side for atom in mol.GetAtoms()]
        nonzero = [number for number in maps if number]
        if len(nonzero) != len(set(nonzero)):
            return True
    return False


def graph_match(
    mapped_rsmi: str, rule: ClassRule
) -> tuple[str | None, list[tuple[str, str]]]:
    """Compare the full mapped expected product, not only a count of changed bonds."""
    try:
        left, _, right = reaction_fields(mapped_rsmi)
    except ValueError:
        return "invalid_reaction", []
    reactants, product = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    if reactants is None or product is None:
        return "unparsable", []
    if len(Chem.GetMolFrags(reactants)) != 2 or len(Chem.GetMolFrags(product)) != 1:
        return "unsupported_component_count", []
    maps = [
        atom.GetAtomMapNum() for atom in reactants.GetAtoms() if atom.GetAtomMapNum()
    ]
    product_maps = [atom.GetAtomMapNum() for atom in product.GetAtoms()]
    if (
        len(maps) != len(set(maps))
        or 0 in product_maps
        or len(product_maps) != len(set(product_maps))
        or not set(product_maps) <= set(maps)
    ):
        return "invalid_atom_mapping", []
    candidates = match_reaction(mapped_rsmi, [rule])
    if not candidates:
        return "outside_bh_v1", []
    site_count = _matching_sites(reactants, product, rule)
    if site_count != 1:
        return "product_inconsistent_or_ambiguous", []
    return None, [(match[1], match[2]) for match in candidates]


def _canonical(molecule: Chem.Mol) -> str:
    return str(Chem.MolToSmiles(molecule, isomericSmiles=True))


def _role_maps(molecule: Chem.Mol, rule: ClassRule, role: str) -> set[int]:
    pattern, atom_index = (
        (rule.pattern_a, rule.reacting_a)
        if role == "a"
        else (rule.pattern_b, rule.reacting_b)
    )
    return reacting_maps(molecule, pattern, atom_index)


def _reconstruct(
    reactants: Chem.Mol, carbon: int, nitrogen: int, leaving: int
) -> str | None:
    editable = Chem.RWMol(reactants)
    amine = editable.GetAtomWithIdx(nitrogen)
    if amine.GetNumExplicitHs():
        amine.SetNumExplicitHs(amine.GetNumExplicitHs() - 1)
    editable.AddBond(carbon, nitrogen, Chem.BondType.SINGLE)
    editable.RemoveAtom(leaving)
    try:
        Chem.SanitizeMol(editable)
    except (ValueError, RuntimeError):
        return None
    return _canonical(editable)


def _matching_sites(reactants: Chem.Mol, product: Chem.Mol, rule: ClassRule) -> int:
    carbon_maps = _role_maps(reactants, rule, "a")
    nitrogen_maps = _role_maps(reactants, rule, "b")
    owner = {
        atom: fragment
        for fragment, atoms in enumerate(Chem.GetMolFrags(reactants))
        for atom in atoms
    }
    mapped = {
        atom.GetAtomMapNum(): atom.GetIdx()
        for atom in reactants.GetAtoms()
        if atom.GetAtomMapNum()
    }
    sites = set()
    for bond in product.GetBonds():
        for carbon_map, nitrogen_map in (
            (bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum()),
            (bond.GetEndAtom().GetAtomMapNum(), bond.GetBeginAtom().GetAtomMapNum()),
        ):
            if carbon_map not in carbon_maps or nitrogen_map not in nitrogen_maps:
                continue
            carbon, nitrogen = mapped[carbon_map], mapped[nitrogen_map]
            if owner[carbon] == owner[nitrogen]:
                continue
            for leaving in reactants.GetAtomWithIdx(carbon).GetNeighbors():
                if leaving.GetAtomicNum() in {17, 35, 53} and leaving.GetDegree() == 1:
                    predicted = _reconstruct(
                        reactants, carbon, nitrogen, leaving.GetIdx()
                    )
                    if predicted == _canonical(product):
                        sites.add((carbon_map, nitrogen_map))
    return len(sites)

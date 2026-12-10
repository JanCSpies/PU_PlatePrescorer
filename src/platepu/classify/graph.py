"""Product checks of stage 5: BH's exact product and a pattern at the formed bond.

For a two-substrate substitution, the check rebuilds the expected product from the mapped
reactants and compares the whole graph. This rules out a second change in the same step or an
ambiguous site. Stage 5 records the result for stage 7 to use.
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
CARBON_BOND_CHANGED = "carbon_bond_order_changed"
OUTSIDE_BH = "outside_bh_v1"
PRODUCT_AMBIGUOUS = "product_inconsistent_or_ambiguous"
# The statuses whose verdict is chemistry: the record makes another product. A mapping or parsing
# failure is not among them; it says nothing about the chemistry.
CHEMISTRY_VERDICTS = (NOT_AMIDE, CARBON_BOND_CHANGED, OUTSIDE_BH, PRODUCT_AMBIGUOUS)


def product_graph_status(mapped_rsmi: str, rule: ClassRule) -> str:
    """``"confirmed"``, or the reason the mapped reaction fails the exact-product check."""
    with rdBase.BlockLogs():
        reason, _ = graph_match(mapped_rsmi, rule)
    return reason or CONFIRMED


# No counted product exceeds this limit. Stop above it to avoid missing a match.
_MAX_MATCHES = 100_000


def formed_bond_status(mapped_rsmi: str, rule: ClassRule) -> str:
    """``"confirmed"`` when the product shows ``rule.formed_bond_smarts`` at a formed bond.

    Match at the formed bond because a product can already contain the target pattern elsewhere.
    A peptide with a newly formed hemiaminal, for example, can still contain an existing amide.
    Keep all matches so a symmetric pattern can be found with ``:1`` and ``:2`` in the right
    order. A repeated atom map is ``invalid_atom_mapping`` because it makes the bond ends ambiguous.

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
            return (
                CARBON_BOND_CHANGED
                if _carbon_bond_changed(reactants, product)
                else CONFIRMED
            )
    return NOT_AMIDE


def _carbon_bond_changed(reactants: list[Chem.Mol], product: Chem.Mol) -> bool:
    """A C-C bond changes order and the product's hydrogens do not add up: another reaction.

    The bond-change count sees bonds made and broken, not a single bond that becomes double: a
    saturated acid drawn with an unsaturated amide product (or the reverse) is another reaction,
    in the records looked at a wrong record (2026-12-09, mostly SI-gma). A tautomer drawn two ways
    (keto and enol, enamine and imine) also shifts a C-C order, but keeps every hydrogen: the
    product's mapped atoms then carry exactly one hydrogen fewer than in the reactants (the N-H
    that leaves). A wrong record is two off. Aromatic bonds are not judged, so a dihydro ring
    drawn aromatic in the product (an oxidation) passes unseen.
    """
    before = {
        frozenset(
            (bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum())
        ): bond
        for mol in reactants
        for bond in mol.GetBonds()
    }
    changed = False
    for bond in product.GetBonds():
        ends = (bond.GetBeginAtom(), bond.GetEndAtom())
        if not all(atom.GetAtomicNum() == 6 and atom.GetAtomMapNum() for atom in ends):
            continue
        old = before.get(frozenset(atom.GetAtomMapNum() for atom in ends))
        if old is None or bond.GetIsAromatic() or old.GetIsAromatic():
            continue
        changed = changed or old.GetBondType() != bond.GetBondType()
    return changed and _hydrogens_lost(reactants, product) != 1


def _hydrogens_lost(reactants: list[Chem.Mol], product: Chem.Mol) -> int:
    """Hydrogens on the product's mapped atoms in the reactants, minus those in the product."""
    in_reactants = {
        atom.GetAtomMapNum(): atom.GetTotalNumHs()
        for mol in reactants
        for atom in mol.GetAtoms()
        if atom.GetAtomMapNum()
    }
    return sum(
        in_reactants.get(atom.GetAtomMapNum(), 0) - atom.GetTotalNumHs()
        for atom in product.GetAtoms()
        if atom.GetAtomMapNum()
    )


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
        return OUTSIDE_BH, []
    site_count = _matching_sites(reactants, product, rule)
    if site_count != 1:
        return PRODUCT_AMBIGUOUS, []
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


def _a_halide_leaves_to_the_product(
    reactants: Chem.Mol, site: tuple[int, int], product_smiles: str
) -> bool:
    """True if replacing one terminal Cl, Br or I on the carbon by the nitrogen gives the product."""
    carbon, nitrogen = site
    for leaving in reactants.GetAtomWithIdx(carbon).GetNeighbors():
        if leaving.GetAtomicNum() in {17, 35, 53} and leaving.GetDegree() == 1:
            predicted = _reconstruct(reactants, carbon, nitrogen, leaving.GetIdx())
            if predicted == product_smiles:
                return True
    return False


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
    product_smiles = _canonical(product)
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
            if _a_halide_leaves_to_the_product(
                reactants, (carbon, nitrogen), product_smiles
            ):
                sites.add((carbon_map, nitrogen_map))
    return len(sites)

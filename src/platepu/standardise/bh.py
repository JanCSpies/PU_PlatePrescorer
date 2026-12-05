"""The BH substrate policy: how a Buchwald-Hartwig substrate is standardised (ADR 045)."""

from collections.abc import Iterable

from rdkit import Chem, rdBase

from platepu.reactions.smiles import strip_atom_maps
from platepu.standardise.molecule import StdConfig, StdResult, standardize


class BHStandardiser:
    """BH substrate policy: keep connected graphs and charges, not largest parents.

    ``bh-mol-v1`` refuses every multi-fragment SMILES. A stockroom writes what was bought, and
    amines are bought as hydrochlorides, so v1 refuses about 8 % of the stockroom's BH roles and
    13.7 % of its amine roles (counted 2026-11-24). ``bh-mol-v2`` (ADR 045) reads those forms, and
    only those. It is v1 plus one move: drop fragments on an explicit counter-ion allowlist,
    deprotonate a formal +1 nitrogen that still carries a hydrogen, and **use the result only when
    exactly one fragment is left and it is electrically neutral**. Anything else falls back to v1's
    answer, so a permanent cation and a zwitterion are still kept exactly as written, a metal salt
    is still refused, and no anion is ever invented from a salt of an acid.
    """

    def __init__(self, version: str, counter_ions: Iterable[str] = ()):
        # No synonyms, no condition counter-ions, and no salt rule: this policy refuses a salt
        # itself (``fragment_ambiguous``), so the library's allowlist never has to judge one.
        self.config = StdConfig(version, {}, frozenset(), frozenset())
        self.counter_ions = frozenset(_allowlist_entry(ion) for ion in counter_ions)
        if version != "bh-mol-v2" and self.counter_ions:
            raise ValueError(f"{version} takes no counter-ion allowlist")

    def transform(self, smiles: str) -> StdResult:
        """The standardised molecule, or ``fragment_ambiguous`` when it stays several molecules.

        A SMILES RDKit cannot read as a whole is ``unparsable`` before anything else, so a salt with
        one unreadable half is neither split into its readable half nor counted as ambiguous.
        """
        with rdBase.BlockLogs():
            readable = Chem.MolFromSmiles(smiles) is not None
        if not readable:
            return StdResult(
                smiles, None, "unparsable", None, None, self.config.std_version
            )
        if self.config.std_version == "bh-mol-v2":
            parent = self._neutral_parent(smiles)
            if parent is not None:
                return standardize(parent, "agent", self.config)
        if "." in smiles:
            return StdResult(
                smiles, None, "fragment_ambiguous", None, None, self.config.std_version
            )
        return standardize(smiles, "agent", self.config)

    def _neutral_parent(self, smiles: str) -> str | None:
        """The single neutral molecule this salt is written as, or None when it is not one.

        None covers every case v2 must not touch: more than one fragment survives the allowlist
        (a metal complex drawn as ions), nothing is left, or what is left still carries a charge
        (an alkali salt of an acid, a quaternary ammonium, a zwitterion). The caller then falls
        back to v1, so v2 can only ever turn a refusal into a neutral molecule.
        """
        with rdBase.BlockLogs():
            kept = [
                part
                for part in smiles.split(".")
                if part and not self._is_counter_ion(part)
            ]
            if len(kept) != 1:
                return None
            parent = _deprotonate_ammonium(kept[0])
            mol = Chem.MolFromSmiles(parent)
            if mol is None or Chem.GetFormalCharge(mol) != 0:
                return None
            return parent

    def _is_counter_ion(self, fragment: str) -> bool:
        return _canonical_fragment(fragment) in self.counter_ions


def _allowlist_entry(smiles: str) -> str:
    """Canonical SMILES of one allowlist entry.

    Raises:
        ValueError: when RDKit cannot read it. The allowlist comes from a class YAML, and a typo
            there would otherwise match nothing and silently refuse every salt it was meant to
            recover; ``molecule._canonical`` stops on the same input for the same reason.
    """
    canonical = _canonical_fragment(smiles)
    if canonical is None:
        raise ValueError(f"unparsable counter-ion SMILES: {smiles}")
    return canonical


def _canonical_fragment(smiles: str) -> str | None:
    """Canonical SMILES of one fragment, without atom maps; None when RDKit cannot read it.

    Atom maps are stripped because stage 6 reads the product out of the mapped reaction, so the
    same chloride arrives as ``[Cl-]`` from a stockroom and as ``[Cl-:90]`` from a reaction.
    ``transform`` refuses unreadable input before it gets here, so None reaches only
    ``_allowlist_entry``, which turns it into an error.
    """
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    strip_atom_maps(mol)
    return str(Chem.MolToSmiles(mol))


def _deprotonate_ammonium(smiles: str) -> str:
    """``smiles`` with every protonated nitrogen neutralised; unchanged when there is none.

    Only a formal +1 nitrogen that still carries a hydrogen is touched, so a quaternary ammonium
    stays exactly as written (ADR 045 point 3). A hydrogen written as an explicit neighbour atom,
    as deuterium is, is not seen here and leaves the nitrogen protonated; such a row then falls
    back to v1, which is what it did before v2 existed.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    changed = False
    for atom in mol.GetAtoms():
        hydrogens = atom.GetTotalNumHs()
        if atom.GetSymbol() == "N" and atom.GetFormalCharge() == 1 and hydrogens > 0:
            atom.SetFormalCharge(0)
            atom.SetNumExplicitHs(hydrogens - 1)
            atom.SetNoImplicit(False)
            changed = True
    if not changed:
        return smiles
    try:
        Chem.SanitizeMol(mol)
    except (Chem.AtomValenceException, Chem.KekulizeException):
        return smiles
    return str(Chem.MolToSmiles(mol))

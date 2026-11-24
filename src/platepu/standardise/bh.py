"""BH-specific graph validation, molecular policy and occurrence-level eligibility."""

import json
import re
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import yaml
from rdkit import Chem, rdBase

from platepu.classify.engine import load_class
from platepu.classify.graph import graph_match
from platepu.ingest.record import reaction_fields
from platepu.ingest.resolved import numeric_percent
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
        self.config = StdConfig(version, {}, frozenset())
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


def _metal_supported(participant: dict[str, Any], symbol: str, name: str) -> bool:
    """Typed same-step names or element-bearing structures; no pooled procedure text."""
    text = participant.get("name") or ""
    if not isinstance(text, str):
        raise TypeError("participant name must be a string or null")
    named = bool(
        re.search(rf"(?<![A-Za-z]){symbol}(?![a-z])", text)
        or re.search(rf"\b{name}\b", text, re.IGNORECASE)
    )
    if re.search(
        r"\b(residual|trace|ppm|content|analysis|without|no)\b|\bPd[- ]free\b",
        text,
        re.IGNORECASE,
    ):
        named = False
    smiles = participant.get("smiles")
    if not smiles:
        return named
    molecule = Chem.MolFromSmiles(smiles)
    return named or (
        molecule is not None
        and any(atom.GetSymbol() == symbol for atom in molecule.GetAtoms())
    )


class BHValidator:
    """Keep structural class, experimental evidence and candidate status separate."""

    def __init__(self, config_path: Path):
        self.rule = load_class(config_path)
        config = yaml.safe_load(config_path.read_text())
        self.standardiser = BHStandardiser(
            config["std_version"], self.rule.counter_ions
        )
        self.minimum_yield = config["positives"]["min_yield_pct"]

    def assess(self, mapped_rsmi: str, evidence: dict[str, Any]) -> dict[str, Any]:
        with rdBase.BlockLogs():
            reason, matches = graph_match(mapped_rsmi, self.rule)
            result = {
                **evidence,
                "structural_match": reason is None,
                "candidate_eligible": False,
                "training_approved": False,
                "std_version": self.standardiser.config.std_version,
            }
            reasons = [reason] if reason else []
            reasons.extend(self._evidence_reasons(evidence))
            result.update(
                pd_supported="pd_evidence_missing" not in reasons,
                competing_metal_supported="competing_metal_evidence" in reasons,
                reaction_class=self.rule.name if reason is None else None,
            )
            if not reason:
                reasons.extend(self._standardise(matches, mapped_rsmi, result))
            result.update(reasons=reasons, candidate_eligible=not reasons)
        return result

    def _standardise(
        self, matches: list[tuple[str, str]], mapped_rsmi: str, result: dict
    ) -> list[str]:
        pairs = set(matches)
        if len(pairs) != 1:
            return ["ambiguous_substrate_pair"]
        substrate_a, substrate_b = next(iter(pairs))
        reasons = []
        for role, smiles in (
            ("a", substrate_a),
            ("b", substrate_b),
            ("product", reaction_fields(mapped_rsmi)[2]),
        ):
            value = self.standardiser.transform(smiles)
            result.update(
                {
                    f"graph_{role}": smiles,
                    f"smiles_{role}": value.smiles,
                    f"key_{role}_stereo": value.key_stereo,
                    f"key_{role}_flat": value.key_flat,
                }
            )
            if value.reason:
                reasons.append(f"{role}_{value.reason}")
        step = json.loads(result["parsed_step_json"])
        source_substrates = {
            self.standardiser.transform(item["smiles"]).smiles
            for item in step["participants"]
            if item.get("role") in {"reactant", "substrate"}
        }
        if not {result["smiles_a"], result["smiles_b"]} <= source_substrates:
            reasons.append("source_substrate_role_conflict")
        source_product = self.standardiser.transform(step["products"][0]["smiles"])
        if source_product.smiles != result["smiles_product"]:
            reasons.append("source_product_conflict")
        return reasons

    def _evidence_reasons(self, evidence: dict) -> list[str]:
        entry = json.loads(evidence["parsed_entry_json"])
        step = json.loads(evidence["parsed_step_json"])
        participants = step["participants"]
        reasons = []
        # Pd in any same-step role counts (ADR 037): sources rarely type Pd as catalyst.
        if not any(_metal_supported(item, "Pd", "palladium") for item in participants):
            reasons.append("pd_evidence_missing")
        if any(
            _metal_supported(item, "Cu", "copper")
            or _metal_supported(item, "Ni", "nickel")
            for item in participants
        ):
            reasons.append("competing_metal_evidence")
        if any(
            str(item.get("outcome", "")).strip().casefold() == "failure"
            or str(item.get("entry_type", ""))
            .strip()
            .casefold()
            .startswith("unsuccessful")
            for item in (entry, step)
        ):
            reasons.append("explicit_failure")
        if (
            str(entry.get("entry_type", ""))
            .strip()
            .casefold()
            .startswith("general procedure")
        ):
            reasons.append("general_procedure_template")
        yield_pct = numeric_percent(step["products"][0])
        if yield_pct is None or not self.minimum_yield <= yield_pct <= 100:
            reasons.append("yield_not_eligible")
        return reasons

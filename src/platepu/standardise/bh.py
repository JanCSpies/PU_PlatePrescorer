"""BH-specific graph validation, molecular policy and occurrence-level eligibility."""

import json
import re
from pathlib import Path
from typing import Any

import yaml
from rdkit import Chem, rdBase

from platepu.classify.engine import ClassRule, load_class, match_reaction
from platepu.ingest.resolved import numeric_percent
from platepu.standardise.molecule import StdConfig, StdResult, standardize


class BHStandardiser:
    """Conservative bh-mol-v1: retain connected graphs and charges, not largest parents."""

    def __init__(self, version: str):
        self.config = StdConfig(version, {}, frozenset())

    def transform(self, smiles: str) -> StdResult:
        if "." in smiles:
            return StdResult(
                smiles, None, "fragment_ambiguous", None, None, self.config.std_version
            )
        return standardize(smiles, "agent", self.config)


def _canonical(molecule: Chem.Mol) -> str:
    return str(Chem.MolToSmiles(molecule, isomericSmiles=True))


def _role_maps(molecule: Chem.Mol, rule: ClassRule, role: str) -> set[int]:
    pattern, atom_index = (
        (rule.pattern_a, rule.reacting_a)
        if role == "a"
        else (rule.pattern_b, rule.reacting_b)
    )
    return {
        molecule.GetAtomWithIdx(match[atom_index]).GetAtomMapNum()
        for match in molecule.GetSubstructMatches(pattern)
    }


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


def _graph_match(
    mapped_rsmi: str, rule: ClassRule
) -> tuple[str | None, list[tuple[str, str]]]:
    """Compare full mapped expected product, not only a count of changed bonds."""
    if len(mapped_rsmi.split(">")) != 3:
        return "invalid_reaction", []
    left, _, right = mapped_rsmi.split(">")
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
        self.standardiser = BHStandardiser(config["std_version"])
        self.minimum_yield = config["positives"]["min_yield_pct"]

    def assess(self, mapped_rsmi: str, evidence: dict[str, Any]) -> dict[str, Any]:
        with rdBase.BlockLogs():
            reason, matches = _graph_match(mapped_rsmi, self.rule)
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
            ("product", mapped_rsmi.split(">")[2]),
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

"""Conservative journal-resolved adapter; source evidence never joins by reaction hash."""

import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from platepu.ingest.record import ReactionRecord


@dataclass(frozen=True)
class ResolvedMetadata:
    """Explicit external metadata; unknown rights must be routed as licensed."""

    source: str
    document_id: str
    licence: Literal["open", "licensed", "noncommercial"]
    held: bool
    evaluation_lineage_flag: bool | None
    artifact_sha256: str

    def __post_init__(self) -> None:
        if not self.source or not self.document_id:
            raise ValueError("source and document_id are required")
        if self.licence not in {"open", "licensed", "noncommercial"}:
            raise ValueError("unknown rights must use licensed routing")
        if type(self.held) is not bool:
            raise ValueError("held must be an explicit boolean")
        if (
            self.evaluation_lineage_flag is not None
            and type(self.evaluation_lineage_flag) is not bool
        ):
            raise ValueError("evaluation_lineage_flag must be boolean or null")
        if len(self.artifact_sha256) != 64 or any(
            char not in "0123456789abcdef" for char in self.artifact_sha256
        ):
            raise ValueError("artifact_sha256 must be a lowercase SHA-256 digest")


@dataclass(frozen=True)
class ResolvedBatch:
    """Accepted records plus lossless occurrence evidence and ingestion dispositions."""

    records: tuple[ReactionRecord, ...]
    evidence: tuple[dict[str, Any], ...]
    rejected: tuple[dict[str, Any], ...]
    artifact_sha256: str


def numeric_percent(product: dict[str, Any]) -> float | None:
    """Accept finite numeric percentages only; never infer units or parse text yields."""
    value = product.get("yield_value")
    if (
        product.get("yield_unit") not in {"%", "percent"}
        or not isinstance(value, (int, float))
        or isinstance(value, bool)
    ):
        return None
    try:
        return float(value) if math.isfinite(value) else None
    except OverflowError:
        return None


def read_bounded(path: Path, maximum_bytes: int) -> bytes:
    """Bound memory use even if the input grows between stat and read."""
    if path.stat().st_size > maximum_bytes:
        raise ValueError("input exceeds bounded baseline byte budget")
    with path.open("rb") as handle:
        payload = handle.read(maximum_bytes + 1)
    if len(payload) > maximum_bytes:
        raise ValueError("input exceeds bounded baseline byte budget")
    return payload


def unique_json(payload: str | bytes) -> Any:
    """Reject duplicate keys rather than silently replacing chemical or clearance evidence."""

    def object_from_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    return json.loads(payload, object_pairs_hook=object_from_pairs)


class ResolvedSourceAdapter:
    """Read one authorized artifact; metadata clearance precedes any content read."""

    def read(self, path: Path, metadata: ResolvedMetadata) -> ResolvedBatch:
        if not path.is_absolute():
            raise ValueError("resolved input path must be absolute")
        if metadata.held:
            raise ValueError("held document: content was not opened")
        payload = read_bounded(path, 64 * 1024 * 1024)
        digest = hashlib.sha256(payload).hexdigest()
        if digest != metadata.artifact_sha256:
            raise ValueError("clearance artifact hash mismatch; JSON was not parsed")
        document = unique_json(payload)
        if not isinstance(document, dict) or not isinstance(
            document.get("reactions"), list
        ):
            raise TypeError("resolved schema requires a reactions list")
        self._check_steps(document["reactions"])
        records, evidence, rejected = [], [], []
        for entry_index, entry in enumerate(document["reactions"]):
            for step_index, step in enumerate(entry.get("steps") or [None]):
                identity = f"{metadata.document_id}:{path.name}:{digest}:{entry_index}:{step_index}"
                record, detail, reason = self._step(entry, step, identity, metadata)
                detail.update(
                    artifact_sha256=digest,
                    artifact_path=str(path),
                    entry_index=entry_index,
                    step_index=step_index,
                )
                evidence.append(detail)
                if reason:
                    rejected.append(
                        {
                            "record_id": detail["record_id"],
                            "licence": metadata.licence,
                            "reason": reason,
                        }
                    )
                else:
                    if record is None:
                        raise ValueError(
                            "adapter returned neither record nor disposition"
                        )
                    records.append(record)
        return ResolvedBatch(tuple(records), tuple(evidence), tuple(rejected), digest)

    @staticmethod
    def _check_steps(entries: list[dict]) -> None:
        count = 0
        for entry in entries:
            if not isinstance(entry, dict) or not isinstance(
                entry.get("steps", []), list
            ):
                raise TypeError("resolved entry must have a steps list")
            count += max(1, len(entry.get("steps", [])))
        if count > 10_000:
            raise ValueError("bounded baseline requires at most 10000 steps")

    def _step(
        self, entry: dict, step: dict | None, identity: str, metadata: ResolvedMetadata
    ) -> tuple[ReactionRecord | None, dict, str | None]:
        detail = {
            "record_id": f"{metadata.source}:{identity}",
            "licence": metadata.licence,
            "document_id": metadata.document_id,
            "evaluation_lineage_flag": metadata.evaluation_lineage_flag,
            "parsed_entry_json": json.dumps(entry, sort_keys=True),
            "parsed_step_json": json.dumps(step, sort_keys=True),
        }
        if step is None:
            return None, detail, "entry_without_steps"
        if not isinstance(step, dict):
            raise TypeError("resolved step must be an object")
        participants = step.get("participants")
        products = step.get("products")
        if not isinstance(participants, list) or not isinstance(products, list):
            return None, detail, "missing_participants_or_products"
        if any(not isinstance(item, dict) for item in participants + products):
            raise ValueError("participants and products must be objects")
        reason = self._input_reason(participants, products)
        if reason:
            return None, detail, reason
        yield_pct = numeric_percent(products[0])
        record = ReactionRecord(
            source=metadata.source,
            source_id=identity,
            licence=metadata.licence,
            reactants=self._smiles(participants, {"reactant", "substrate"}),
            agents=self._smiles(
                participants, {"catalyst", "reagent", "base", "ligand", "additive"}
            ),
            solvents=self._smiles(participants, {"solvent"}),
            products=(products[0]["smiles"],),
            yield_pct=yield_pct,
            source_document=metadata.document_id,
            source_rxn=None,
            temperature_c=None,
            reaction_time_h=None,
            yield_kind="isolated" if yield_pct is not None else None,
            year=None,
        )
        return record, detail, None

    @staticmethod
    def _smiles(participants: list[dict], roles: set[str]) -> tuple[str, ...]:
        return tuple(
            item["smiles"]
            for item in participants
            if item.get("role") in roles and item.get("smiles")
        )

    @staticmethod
    def _input_reason(participants: list[dict], products: list[dict]) -> str | None:
        known = {
            "reactant",
            "substrate",
            "catalyst",
            "reagent",
            "base",
            "ligand",
            "additive",
            "solvent",
        }
        if any(item.get("role") not in known for item in participants):
            return "unknown_participant_role"
        if len(products) != 1:
            return "ambiguous_or_missing_product"
        substrates = [
            item for item in participants if item["role"] in {"reactant", "substrate"}
        ]
        if len(substrates) < 2:
            return "missing_substrates"
        if any(
            not isinstance(item.get("smiles"), str) or not item["smiles"].strip()
            for item in substrates + products
        ):
            return "missing_structure"
        if any("." in item["smiles"] for item in substrates + products):
            return "fragment_ambiguous"
        if any(
            item.get("smiles") is not None and not isinstance(item["smiles"], str)
            for item in participants
        ):
            raise ValueError("participant smiles must be a string or null")
        return None

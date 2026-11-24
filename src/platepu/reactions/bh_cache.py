"""Read-only, exact-input cache reuse for the bounded BH baseline; never invoke a mapper."""

import hashlib
import math
from typing import Any

import pyarrow as pa
from rdkit import Chem, rdBase

from platepu.ingest.record import reaction_fields
from platepu.reactions.mapping import CACHE_SCHEMA, join_mapped
from platepu.reactions.smiles import strip_atom_maps


def _side(smiles: str) -> tuple[str, ...]:
    fragments = []
    for component in filter(None, smiles.split(".")):
        molecule = Chem.MolFromSmiles(component)
        if molecule is None:
            raise ValueError("cache mapping contains an unreadable molecule")
        strip_atom_maps(molecule)
        fragments.append(str(Chem.MolToSmiles(molecule)))
    return tuple(sorted(fragments))


def _same_graph(source: str, mapped: str) -> bool:
    try:
        left, agents, right = reaction_fields(mapped)
    except ValueError:
        return False
    source_left, _, source_right = reaction_fields(source)
    with rdBase.BlockLogs():
        return _side(".".join(filter(None, [left, agents]))) == _side(
            source_left
        ) and _side(right) == _side(source_right)


class BHMappingCache:
    """Validate cache duplicates and input identity before the legacy cache join."""

    def __init__(self, table: pa.Table):
        if not set(CACHE_SCHEMA.names) <= set(table.column_names):
            raise ValueError("cache schema is incomplete")
        self.rows: dict[str, dict[str, Any]] = {}
        for row in table.select(CACHE_SCHEMA.names).to_pylist():
            digest = row["rsmi_hash"]
            if (
                not isinstance(row["rsmi"], str)
                or hashlib.sha1(row["rsmi"].encode()).hexdigest() != digest
            ):
                raise ValueError("cache input hash mismatch")
            if digest in self.rows and self.rows[digest] != row:
                raise ValueError("conflicting cache entries")
            self.rows[digest] = row

    def attach(self, stage2: pa.Table) -> tuple[pa.Table, list[dict[str, str]]]:
        accepted, rejected, cache_rows = [], [], []
        for row in stage2.to_pylist():
            cached = self.rows.get(row["rsmi_hash"])
            if cached is None:
                rejected.append(
                    {"record_id": row["record_id"], "reason": "cache_missing"}
                )
                continue
            if cached["rsmi"] != row["rsmi"]:
                raise ValueError("cache exact input mismatch")
            confidence = cached["confidence"]
            if (
                cached["mapped_rsmi"] is None
                or confidence is None
                or not math.isfinite(confidence)
                or confidence <= 0
            ):
                rejected.append(
                    {"record_id": row["record_id"], "reason": "mapping_failed"}
                )
                continue
            if not _same_graph(row["rsmi"], cached["mapped_rsmi"]):
                raise ValueError("cached mapping changed source graphs")
            accepted.append(row)
            cache_rows.append(cached)
        mapped, failed = join_mapped(
            pa.Table.from_pylist(accepted, schema=stage2.schema),
            pa.Table.from_pylist(cache_rows, schema=CACHE_SCHEMA),
        )
        return mapped, rejected + failed.to_pylist()

"""Bounded BH orchestration with immutable evidence and explicit disposition accounting."""

from collections import Counter
from pathlib import Path
from time import perf_counter
from typing import Any

import pyarrow as pa

from platepu.ingest.record import records_to_table
from platepu.ingest.resolved import ResolvedBatch
from platepu.reactions.bh_cache import BHMappingCache
from platepu.reactions.clean import clean_table, load_pipeline
from platepu.reactions.smiles import rsmi_table
from platepu.standardise.bh import BHValidator

BH_OUTPUT_SCHEMA = pa.schema(
    [
        (name, pa.string())
        for name in (
            "record_id",
            "licence",
            "document_id",
            "parsed_entry_json",
            "parsed_step_json",
            "artifact_sha256",
            "artifact_path",
            "std_version",
            "reaction_class",
            "rsmi_hash",
            "clean_rsmi",
            "mapped_rsmi",
            "graph_a",
            "graph_b",
            "graph_product",
            "smiles_a",
            "smiles_b",
            "smiles_product",
            "key_a_stereo",
            "key_a_flat",
            "key_b_stereo",
            "key_b_flat",
            "key_product_stereo",
            "key_product_flat",
        )
    ]
    + [
        (name, pa.bool_())
        for name in (
            "evaluation_lineage_flag",
            "structural_match",
            "candidate_eligible",
            "training_approved",
            "pd_supported",
            "competing_metal_supported",
        )
    ]
    + [
        (name, pa.int64())
        for name in (
            "entry_index",
            "step_index",
            "n_reactants",
            "n_reagents",
            "n_products",
            "n_unmapped_product_atoms",
            "n_widow_product_atoms",
            "n_dynamic_bonds",
        )
    ]
    + [("reasons", pa.list_(pa.string()))]
)


def run_bh(
    batch: ResolvedBatch, cache: BHMappingCache, root: Path
) -> tuple[list[dict], dict]:
    """Straight-line stages, no data discovery, output writes or mapping calls."""
    started = perf_counter()
    stage2, canonical_rejects = rsmi_table(records_to_table(batch.records))
    canonical_seconds = perf_counter() - started
    mapped, mapping_rejects = cache.attach(stage2)
    cache_seconds = perf_counter() - started - canonical_seconds
    cleaning_started = perf_counter()
    clean, clean_rejects = _clean(mapped, root)
    cleaning_seconds = perf_counter() - cleaning_started
    validator = BHValidator(root / "configs/classes/buchwald_hartwig.yml")
    validation_started = perf_counter()
    results = _assess(batch, clean, validator)
    for row in mapped.to_pylist():
        if row["record_id"] in results:
            results[row["record_id"]]["mapped_rsmi"] = row["mapped_rsmi"]
    rejects = (
        *batch.rejected,
        *canonical_rejects.to_pylist(),
        *mapping_rejects,
        *clean_rejects,
    )
    dispositions = _dispositions(batch, results, rejects, validator)
    report = {
        "occurrences_in": len(batch.evidence),
        "occurrences_out": len(dispositions),
        "structural_matches": sum(row["structural_match"] for row in dispositions),
        "candidate_occurrences": sum(row["candidate_eligible"] for row in dispositions),
        "training_approved": 0,
        "evaluation_clearance": "not_performed",
        "reasons": dict(
            Counter(reason for row in dispositions for reason in row["reasons"])
        ),
        "timings_seconds": {
            "canonicalise": canonical_seconds,
            "cache": cache_seconds,
            "clean": cleaning_seconds,
            "validate": perf_counter() - validation_started,
        },
    }
    return dispositions, report


def _clean(mapped: pa.Table, root: Path) -> tuple[pa.Table, list[dict]]:
    if not mapped.num_rows:
        return pa.table({"record_id": pa.array([], type=pa.string())}), []
    clean, rejected = clean_table(mapped, load_pipeline(root / "configs/clean.yml"))
    return clean, rejected.to_pylist()


def _assess(
    batch: ResolvedBatch, clean: pa.Table, validator: BHValidator
) -> dict[str, dict]:
    evidence = {row["record_id"]: row for row in batch.evidence}
    if len(evidence) != len(batch.evidence):
        raise ValueError("duplicate occurrence evidence IDs")
    results = {}
    for row in clean.to_pylist():
        identity = row["record_id"]
        if identity not in evidence or identity in results:
            raise ValueError("invalid evidence join")
        result = validator.assess(row["clean_rsmi"], evidence[identity])
        results[identity] = {**result, **row}
    return results


def _dispositions(
    batch: ResolvedBatch, results: dict, rejected: tuple, validator: BHValidator
) -> list[dict[str, Any]]:
    failures = {row["record_id"]: row["reason"] for row in rejected}
    if len(failures) != len(rejected) or set(failures) & set(results):
        raise ValueError("duplicate or conflicting dispositions")
    evidence_ids = {row["record_id"] for row in batch.evidence}
    if evidence_ids != set(failures) | set(results):
        raise ValueError("incomplete occurrence accounting")
    return [
        results.get(row["record_id"])
        or {
            **row,
            "structural_match": False,
            "candidate_eligible": False,
            "training_approved": False,
            "std_version": validator.standardiser.config.std_version,
            "reasons": [failures[row["record_id"]]],
        }
        for row in batch.evidence
    ]

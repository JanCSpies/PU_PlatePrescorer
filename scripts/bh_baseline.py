"""Bounded, private BH baseline. No mapper, dataset discovery, training or benchmark reads."""

from __future__ import annotations

import argparse
import hashlib
import importlib
import importlib.metadata
import io
import json
import os
import sys
import tempfile
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING

import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import rdBase

if TYPE_CHECKING:
    from platepu.reactions.bh_cache import BHMappingCache


def _absolute(value: str) -> Path:
    path = Path(value)
    if not path.is_absolute():
        raise argparse.ArgumentTypeError("use an absolute path")
    return path.resolve()


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in (
        "input",
        "metadata",
        "cache",
        "cache-metadata",
        "project-root",
        "data-root",
        "output",
    ):
        parser.add_argument(f"--{name}", type=_absolute, required=True)
    return parser.parse_args()


def _digest(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _cache(args: argparse.Namespace) -> tuple[BHMappingCache, dict]:
    import platepu.reactions.smiles as canonicalizer
    from platepu.ingest.resolved import read_bounded, unique_json
    from platepu.reactions.bh_cache import BHMappingCache

    payload = read_bounded(args.cache, 128 * 1024 * 1024)
    metadata_bytes = read_bounded(args.cache_metadata, 1024 * 1024)
    metadata = unique_json(metadata_bytes)
    module_path = Path(canonicalizer.__file__).resolve()
    if module_path != args.project_root / "src/platepu/reactions/smiles.py":
        raise ValueError("imported canonicalizer is outside the selected checkout")
    required = {
        "cache_sha256": _digest(payload),
        "rdkit_version": rdBase.rdkitVersion,
        "canonicalizer_sha256": _digest(module_path.read_bytes()),
        "compatibility_approved": True,
    }
    if any(metadata.get(key) != value for key, value in required.items()):
        raise ValueError(
            "cache compatibility is missing or mismatched; do not map automatically"
        )
    if metadata.get("compatibility_approved") is not True:
        raise ValueError("cache compatibility approval must be boolean true")
    if not metadata.get("mapper_version") or not metadata.get("model_identity"):
        raise ValueError("cache must identify mapper version and model")
    parquet = pq.ParquetFile(io.BytesIO(payload))
    if parquet.metadata.num_rows > 50_000:
        raise ValueError(
            "bounded baseline requires a cache subset of at most 50000 rows"
        )
    return BHMappingCache(parquet.read()), {
        "cache_sha256": _digest(payload),
        "cache_metadata_sha256": _digest(metadata_bytes),
        "cache_provenance": metadata,
    }


def _snapshot(root: Path) -> dict[str, str]:
    expected = root / "src/platepu"
    for name, module in tuple(sys.modules.items()):
        if name == "platepu" or name.startswith("platepu."):
            path = getattr(module, "__file__", None)
            if not path or not Path(path).resolve().is_relative_to(expected):
                raise ValueError(
                    "imported platepu module is outside the selected checkout"
                )
    code = sorted(expected.rglob("*.py"))
    configs = [
        root / "configs/classes/buchwald_hartwig.yml",
        root / "configs/clean.yml",
    ]
    return {
        str(path.relative_to(root)): _digest(path.read_bytes())
        for path in [*code, *configs, Path(__file__).resolve()]
    }


def _write(args: argparse.Namespace, rows: list[dict], report: dict) -> None:
    from platepu.io.tables import write_table
    from platepu.standardise.bh_run import BH_OUTPUT_SCHEMA

    args.output.mkdir(mode=0o700, parents=True, exist_ok=False)
    table = pa.Table.from_pylist(rows, schema=BH_OUTPUT_SCHEMA)
    destination = args.output / "occurrences.parquet"
    write_table(table, destination, args.data_root)
    with destination.open("rb") as handle:
        os.fsync(handle.fileno())
    report["output_sha256"] = _digest(destination.read_bytes())
    temporary = args.output / "manifest.pending"
    with temporary.open("x") as handle:
        json.dump(
            {**report, "state": "complete"},
            handle,
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(args.output / "manifest.json")


def _assert_unchanged(root: Path, snapshot: dict[str, str]) -> None:
    if _snapshot(root) != snapshot:
        raise ValueError("code or configuration changed during the run")


def _load_project(root: Path, snapshot: dict[str, str]) -> None:
    if any(name == "platepu" or name.startswith("platepu.") for name in sys.modules):
        raise ValueError(
            "BH baseline requires a fresh process without preloaded platepu"
        )
    previous_prefix = sys.pycache_prefix
    previous_write = sys.dont_write_bytecode
    with tempfile.TemporaryDirectory(prefix="bh-source-import-") as directory:
        try:
            sys.pycache_prefix = directory
            sys.dont_write_bytecode = True
            for name in (
                "platepu.ingest.resolved",
                "platepu.reactions.bh_cache",
                "platepu.standardise.bh_run",
                "platepu.io.tables",
            ):
                importlib.import_module(name)
            _assert_unchanged(root, snapshot)
        finally:
            sys.pycache_prefix = previous_prefix
            sys.dont_write_bytecode = previous_write


def main() -> None:
    args = arguments()
    if "private" not in args.output.relative_to(args.data_root).parts:
        raise ValueError("all BH baseline output must be below data-root/private/")
    if args.output.exists():
        raise ValueError("use a new output directory; no overwrite or implicit resume")
    snapshot = _snapshot(args.project_root)
    _load_project(args.project_root, snapshot)
    from platepu.ingest.resolved import (
        ResolvedMetadata,
        ResolvedSourceAdapter,
        read_bounded,
        unique_json,
    )
    from platepu.standardise.bh_run import run_bh

    metadata_bytes = read_bounded(args.metadata, 1024 * 1024)
    metadata = ResolvedMetadata(**unique_json(metadata_bytes))
    started = perf_counter()
    batch = ResolvedSourceAdapter().read(args.input, metadata)
    parsing_seconds = perf_counter() - started
    if len(batch.evidence) > 10_000 or parsing_seconds > 300:
        raise ValueError("bounded parsing budget exceeded; diagnose before continuing")
    cache, cache_provenance = _cache(args)
    rows, report = run_bh(batch, cache, args.project_root)
    _assert_unchanged(args.project_root, snapshot)
    report.update(
        cache_provenance,
        artifact_sha256=batch.artifact_sha256,
        source_metadata_sha256=_digest(metadata_bytes),
        parsing_seconds=parsing_seconds,
        source_path=str(args.input),
        policy="bh-mol-v1",
        training_status="not_approved",
        environment={
            name: importlib.metadata.version(name)
            for name in ("rdkit", "reaction-utils", "pyarrow", "pandas", "platepu")
        },
        code_and_config_sha256=snapshot,
    )
    _write(args, rows, report)


if __name__ == "__main__":
    main()

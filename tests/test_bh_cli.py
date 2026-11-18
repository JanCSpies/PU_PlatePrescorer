"""Synthetic filesystem tests for the bounded CLI, not a dynamic security audit."""

import ast
import hashlib
import inspect
import json
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path

import bh_baseline
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from rdkit import rdBase
from test_bh import ROOT, adapted, cache_for

import platepu.reactions.smiles as canonicalizer
from platepu.ingest.resolved import ResolvedMetadata, ResolvedSourceAdapter
from platepu.reactions.mapping import CACHE_SCHEMA
from platepu.standardise.bh_run import BH_OUTPUT_SCHEMA, run_bh


def cli_inputs(tmp_path):
    batch = adapted(tmp_path)
    cache = tmp_path / "cache.parquet"
    pq.write_table(cache_for(batch), cache)
    metadata = tmp_path / "metadata.json"
    metadata.write_text(
        json.dumps(
            asdict(
                ResolvedMetadata(
                    "synthetic",
                    "synthetic-doi",
                    "noncommercial",
                    False,
                    None,
                    batch.artifact_sha256,
                )
            )
        )
    )
    cache_metadata = tmp_path / "cache-metadata.json"
    cache_metadata.write_text(
        json.dumps(
            {
                "cache_sha256": hashlib.sha256(cache.read_bytes()).hexdigest(),
                "rdkit_version": rdBase.rdkitVersion,
                "canonicalizer_sha256": hashlib.sha256(
                    Path(canonicalizer.__file__).read_bytes()
                ).hexdigest(),
                "compatibility_approved": True,
                "mapper_version": "synthetic-hand-mapped",
                "model_identity": "synthetic-fixture-only-no-model",
            }
        )
    )
    return {
        "input": tmp_path / "synthetic.resolved.json",
        "metadata": metadata,
        "cache": cache,
        "cache-metadata": cache_metadata,
        "project-root": ROOT,
        "data-root": tmp_path,
        "output": tmp_path / "private/bh-synthetic",
    }


def invoke(monkeypatch, paths):
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/bh_baseline.py"),
            *[
                value
                for key, path in paths.items()
                for value in (f"--{key}", str(path))
            ],
        ],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    if result.returncode:
        raise ValueError(result.stderr)


def test_cli_writes_manifest_last_and_no_training_approval(tmp_path, monkeypatch):
    paths = cli_inputs(tmp_path)
    invoke(monkeypatch, paths)
    output = pq.read_table(paths["output"] / "occurrences.parquet")
    assert output.schema == BH_OUTPUT_SCHEMA
    assert output["licence"].to_pylist() == ["noncommercial"]
    assert output["candidate_eligible"].to_pylist() == [True]
    assert output["training_approved"].to_pylist() == [False]
    assert output["evaluation_lineage_flag"].type == pa.bool_()
    manifest = json.loads((paths["output"] / "manifest.json").read_text())
    assert manifest["state"] == "complete"
    assert manifest["artifact_sha256"]
    assert "scripts/bh_baseline.py" in manifest["code_and_config_sha256"]
    assert not (paths["output"] / "manifest.pending").exists()
    assert paths["output"].stat().st_mode & 0o777 == 0o700
    with pytest.raises(ValueError, match="new output directory"):
        invoke(monkeypatch, paths)


def test_cli_rejects_nonprivate_output_before_read(tmp_path, monkeypatch):
    paths = cli_inputs(tmp_path)
    paths["output"] = tmp_path / "public-output"
    paths["input"] = tmp_path / "does-not-exist.json"
    with pytest.raises(ValueError, match="private"):
        invoke(monkeypatch, paths)


def test_incompatible_cache_never_gets_a_complete_manifest(tmp_path, monkeypatch):
    paths = cli_inputs(tmp_path)
    paths["cache-metadata"].write_text("{}")
    with pytest.raises(ValueError, match="compatibility"):
        invoke(monkeypatch, paths)
    assert not paths["output"].exists()


def test_changed_source_cannot_borrow_clearance(tmp_path, monkeypatch):
    paths = cli_inputs(tmp_path)
    paths["input"].write_text('{"reactions": []}')
    with pytest.raises(ValueError, match="artifact hash mismatch"):
        invoke(monkeypatch, paths)
    assert not paths["output"].exists()


def test_code_change_aborts_before_manifest(tmp_path, monkeypatch):
    paths = cli_inputs(tmp_path)
    monkeypatch.setattr(bh_baseline, "_snapshot", lambda root: {"version": "after"})
    with pytest.raises(ValueError, match="changed during the run"):
        bh_baseline._assert_unchanged(ROOT, {"version": "before"})
    assert not paths["output"].exists()


def test_bootstrap_rejects_preloaded_project():
    with pytest.raises(ValueError, match="fresh process"):
        bh_baseline._load_project(ROOT, {})


@pytest.mark.parametrize("changed", [False, True])
def test_bootstrap_checks_after_import_and_restores_settings(
    tmp_path, monkeypatch, changed
):
    modules = {
        name: module
        for name, module in sys.modules.items()
        if name != "platepu" and not name.startswith("platepu.")
    }
    monkeypatch.setattr(sys, "modules", modules)
    previous_prefix, previous_write = sys.pycache_prefix, sys.dont_write_bytecode
    imported = []

    def import_source(name):
        assert sys.dont_write_bytecode is True
        assert sys.pycache_prefix != previous_prefix
        assert list(Path(sys.pycache_prefix).iterdir()) == []
        imported.append(name)

    monkeypatch.setattr(bh_baseline.importlib, "import_module", import_source)
    monkeypatch.setattr(
        bh_baseline,
        "_snapshot",
        lambda root: {"version": "after" if changed else "before"},
    )
    if changed:
        with pytest.raises(ValueError, match="changed during the run"):
            bh_baseline._load_project(ROOT, {"version": "before"})
    else:
        bh_baseline._load_project(ROOT, {"version": "before"})
    assert len(imported) == 4
    assert (sys.pycache_prefix, sys.dont_write_bytecode) == (
        previous_prefix,
        previous_write,
    )


def test_empty_cli_output_has_stable_schema(tmp_path, monkeypatch):
    paths = cli_inputs(tmp_path)
    paths["input"].write_text('{"reactions": []}')
    meta = json.loads(paths["metadata"].read_text())
    meta["artifact_sha256"] = hashlib.sha256(paths["input"].read_bytes()).hexdigest()
    paths["metadata"].write_text(json.dumps(meta))
    invoke(monkeypatch, paths)
    assert pq.read_schema(paths["output"] / "occurrences.parquet") == BH_OUTPUT_SCHEMA


def test_orchestration_under_fifty_physical_lines():
    for function in (bh_baseline.main, run_bh):
        node = ast.parse(inspect.getsource(function)).body[0]
        first_body_line = (
            node.body[1].lineno
            if isinstance(node.body[0], ast.Expr)
            else node.body[0].lineno
        )
        assert node.end_lineno - first_body_line + 1 <= 50


def test_cache_hash_mismatch_is_rejected(tmp_path):
    from platepu.reactions.bh_cache import BHMappingCache

    row = cache_for(adapted(tmp_path)).to_pylist()[0]
    row["rsmi_hash"] = "0" * 40
    with pytest.raises(ValueError, match="hash mismatch"):
        BHMappingCache(pa.Table.from_pylist([row], schema=CACHE_SCHEMA))


def test_duplicate_source_ids_across_artifacts_remain_distinct(tmp_path):
    batch = adapted(tmp_path)
    first = tmp_path / "synthetic.resolved.json"
    second = tmp_path / "second.resolved.json"
    second.write_bytes(first.read_bytes())
    metadata = ResolvedMetadata(
        "synthetic", "synthetic-doi", "open", False, None, batch.artifact_sha256
    )
    other = ResolvedSourceAdapter().read(second, metadata)
    assert batch.records[0].record_id != other.records[0].record_id

"""Tests for scripts/journals_manifest.py, on hand-written resolved.json files.

The folders mimic the SI-gma layout: a DOI folder (first '_' stands for '/') holding
``<si>.pathway_x.resolved.json``; copies under ``superseded/`` are not listed. Written 2026-12-09.
"""

import json
from pathlib import Path

import pandas as pd
import pytest
from journals_manifest import main

STEP = {
    "participants": [
        {"role": "reactant", "smiles": "Brc1ccccc1"},
        {"role": "reactant", "smiles": "CN"},
    ],
    "products": [{"smiles": "CNc1ccccc1", "yield_value": 70, "yield_unit": "%"}],
}


def write_file(folder: Path, name: str) -> Path:
    folder.mkdir(parents=True)
    path = folder / f"{name}.pathway_x.resolved.json"
    path.write_text(json.dumps({"reactions": [{"id": "1", "steps": [STEP]}]}))
    return path


def test_manifest_lists_the_live_file_and_skips_the_superseded_copy(
    tmp_path: Path,
) -> None:
    kept = write_file(tmp_path / "acs" / "10.1038_s41557-020-0001-2", "foo_u001")
    write_file(
        tmp_path / "acs" / "superseded" / "10.1038_s41557-020-0002-3", "bar_u001"
    )
    out = tmp_path / "out" / "manifest.parquet"
    out.parent.mkdir()
    main([str(out), str(tmp_path / "acs")])
    manifest = pd.read_parquet(out)
    assert list(manifest.columns) == [
        "document_id",
        "path",
        "artifact_sha256",
        "has_reactions",
    ]
    assert manifest["document_id"].tolist() == ["10.1038/s41557-020-0001-2|foo_u001"]
    assert manifest["path"].tolist() == [str(kept)]


def test_a_folder_that_is_not_a_directory_is_refused(tmp_path: Path) -> None:
    not_a_folder = tmp_path / "missing"
    with pytest.raises(ValueError, match="missing"):
        main([str(tmp_path / "manifest.parquet"), str(not_a_folder)])
    assert not (tmp_path / "manifest.parquet").exists()


def test_a_folder_without_resolved_files_is_refused(tmp_path: Path) -> None:
    (tmp_path / "empty").mkdir()
    with pytest.raises(ValueError):
        main([str(tmp_path / "manifest.parquet"), str(tmp_path / "empty")])
    assert not (tmp_path / "manifest.parquet").exists()

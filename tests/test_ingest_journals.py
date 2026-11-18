"""Tests for ingest/journals.py (docs/design/rebuild.md, "Literature sources with yields", journals).

Cases are hand-written resolved.json files in the SI-gma layout (reactions -> steps ->
participants / products); no real SI-gma row is used. Rule agreed with Luka 2026-11-18.
"""

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from platepu.ingest.journals import document_id, iter_journals, manifest_rows
from platepu.ingest.record import RejectedRow

SPRINGER_PATH = Path(
    "/x/springer/nature_chemistry_since_2000/10.1038_s41557-020-0001-2/si/"
    "foo_u001.pathway_gemini37_split_vertex_flex.resolved.json"
)
ACS_PATH = Path(
    "/x/acs/org_lett_since_2000/out/ol400542b_usi_u001/"
    "ol400542b_usi_u001.pathway_gemini37_split_vertex_flex.resolved.json"
)
ACS_SOURCE_PDF = "/data/acs/10.1021_ol400542b/ol400542b_si_001.pdf"


def step(substrates=("Brc1ccccc1", "CN"), yield_value=70, yield_unit="%"):
    participants = [{"role": "reactant", "smiles": smiles} for smiles in substrates]
    product = {"smiles": "CNc1ccccc1", "yield_value": yield_value}
    product["yield_unit"] = yield_unit
    return {"participants": participants, "products": [product]}


def write_resolved(folder: Path, name: str, steps: list[dict]) -> Path:
    path = folder / f"{name}.pathway_x.resolved.json"
    path.write_text(json.dumps({"reactions": [{"id": "1", "steps": steps}]}))
    return path


def write_manifest(tmp_path: Path, rows: list[dict]) -> Path:
    manifest = tmp_path / "manifest.parquet"
    pd.DataFrame(rows).to_parquet(manifest)
    return manifest


def manifest_row(path: Path, document: str, has_reactions: bool = True) -> dict:
    digest = (
        hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "0" * 64
    )
    return {
        "document_id": document,
        "path": str(path),
        "licence": "licensed",
        "held": False,
        "artifact_sha256": digest,
        "has_reactions": has_reactions,
    }


def test_springer_doi_comes_from_the_folder_name() -> None:
    assert document_id(SPRINGER_PATH, None) == "10.1038/s41557-020-0001-2|foo_u001"


def test_acs_doi_comes_from_the_source_pdf_parent() -> None:
    assert (
        document_id(ACS_PATH, ACS_SOURCE_PDF) == "10.1021/ol400542b|ol400542b_usi_u001"
    )


def test_path_without_doi_fails_loudly() -> None:
    with pytest.raises(ValueError):
        document_id(ACS_PATH, "/data/acs/no_doi_here/si.pdf")


def test_manifest_skips_superseded_copies(tmp_path: Path) -> None:
    kept = tmp_path / "10.1038_s41557-020-0001-2"
    old = tmp_path / "superseded" / "10.1038_s41557-020-0002-3"
    kept.mkdir()
    old.mkdir(parents=True)
    kept_path = write_resolved(kept, "foo_u001", [step()])
    old_path = write_resolved(old, "bar_u001", [step()])
    rows = manifest_rows([kept_path, old_path])
    assert [row["path"] for row in rows] == [str(kept_path)]


def test_manifest_row_describes_the_file(tmp_path: Path) -> None:
    folder = tmp_path / "10.1038_s41557-020-0001-2"
    folder.mkdir()
    path = write_resolved(folder, "foo_u001", [step()])
    (row,) = manifest_rows([path])
    assert row == {
        "document_id": "10.1038/s41557-020-0001-2|foo_u001",
        "path": str(path),
        "licence": "licensed",
        "held": False,
        "artifact_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "has_reactions": True,
    }


def test_file_without_reactions_list_has_reactions_false(tmp_path: Path) -> None:
    folder = tmp_path / "10.1021_ol400542b"
    folder.mkdir()
    path = folder / "ol400542b_usi_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"error": "extraction failed"}))
    (row,) = manifest_rows([path])
    assert row["has_reactions"] is False


def test_journal_record_is_licensed_and_isolated(tmp_path: Path) -> None:
    path = write_resolved(tmp_path, "doc_u001", [step()])
    manifest = write_manifest(tmp_path, [manifest_row(path, "10.1/abc|doc_u001")])
    ((records, rejected),) = list(iter_journals(manifest))
    assert rejected == []
    (record,) = records
    assert record.record_id.startswith("journals:")
    assert (record.source, record.licence) == ("journals", "licensed")
    assert (record.yield_pct, record.yield_kind) == (70.0, "isolated")
    assert record.source_document == "10.1/abc|doc_u001"


def test_one_substrate_step_is_rejected_with_its_reason(tmp_path: Path) -> None:
    path = write_resolved(tmp_path, "doc_u001", [step(substrates=("CN",))])
    row = manifest_row(path, "10.1/abc|doc_u001")
    ((records, rejected),) = list(iter_journals(write_manifest(tmp_path, [row])))
    source_id = f"10.1/abc|doc_u001:{path.name}:{row['artifact_sha256']}:0:0"
    assert records == []
    assert rejected == [RejectedRow("journals", source_id, "missing_substrates")]


def test_row_without_reactions_is_rejected_and_not_opened(tmp_path: Path) -> None:
    missing = tmp_path / "never_written.resolved.json"
    manifest = write_manifest(
        tmp_path, [manifest_row(missing, "10.1/abc|doc_u001", has_reactions=False)]
    )
    ((records, rejected),) = list(iter_journals(manifest))
    assert records == []
    assert rejected == [
        RejectedRow("journals", "10.1/abc|doc_u001", "no reactions list")
    ]


def test_parts_follow_manifest_order(tmp_path: Path) -> None:
    first = write_resolved(tmp_path, "a_u001", [step()])
    second = write_resolved(tmp_path, "b_u001", [step(substrates=("CN",))])
    manifest = write_manifest(
        tmp_path,
        [manifest_row(first, "10.1/a|a_u001"), manifest_row(second, "10.1/b|b_u001")],
    )
    parts = list(iter_journals(manifest))
    assert [(len(records), len(rejected)) for records, rejected in parts] == [
        (1, 0),
        (0, 1),
    ]

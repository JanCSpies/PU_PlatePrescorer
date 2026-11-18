"""Tests for scripts/ingest.py (stage 1), on the five-row ORDerly fixture."""

import hashlib
import io
import json
import tarfile
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import pytest
from ingest import ADAPTERS, main

import platepu.io
from platepu.io import source_dir

FIXTURE = Path(__file__).parent / "data" / "orderly_5rows.parquet"
CHEMLEX_FIXTURE = Path(__file__).parent / "data" / "chemlex_like_6rows.parquet"


def test_ingest_writes_records_rejected_and_report(tmp_path: Path) -> None:
    """One run writes the three stage files under <root>/<source>/, with matching counts."""
    main(["orderly", str(FIXTURE), str(tmp_path)])
    out = tmp_path / "orderly"
    assert pq.read_table(out / "1_records.parquet").num_rows == 5
    assert pq.read_table(out / "1_records.rejected.parquet").num_rows == 0
    report = json.loads((out / "1_records.report.json").read_text(encoding="utf-8"))
    assert report["stage"] == "ingest"
    assert report["rows_out"] == 5
    assert report["rejected"] == {}


def test_licensed_source_goes_under_private(tmp_path: Path) -> None:
    """Pistachio's stage tables live under <root>/private/: a layout kept by ADR 040, not a guard."""
    assert source_dir(tmp_path, "pistachio") == tmp_path / "private" / "pistachio"
    assert source_dir(tmp_path, "orderly") == tmp_path / "orderly"


def test_chemlex_goes_under_private(tmp_path: Path) -> None:
    """Chemlex tables keep their <root>/private/ folder (layout kept by ADR 040, which frozen
    outputs read); a source such as ORDerly goes to <root>/orderly."""
    assert source_dir(tmp_path, "chemlex") == tmp_path / "private" / "chemlex"
    assert source_dir(tmp_path, "orderly") == tmp_path / "orderly"


def test_private_sources_name_holds_chemlex_and_pistachio() -> None:
    """ADR 009 item 2: LICENSED_SOURCES is renamed PRIVATE_SOURCES, because membership means
    "withhold from the open outputs", and gains chemlex."""
    assert platepu.io.PRIVATE_SOURCES == {"pistachio", "chemlex"}
    assert not hasattr(platepu.io, "LICENSED_SOURCES")


def test_chemlex_ingest_is_noncommercial_and_lands_under_private(
    tmp_path: Path,
) -> None:
    """Six hand-written Chemlex-layout rows: every record is noncommercial, and the stage tables
    are written under <root>/private/chemlex/ (so the guard accepted them)."""
    raw = tmp_path / "chemlex.xlsx"
    pd.read_parquet(CHEMLEX_FIXTURE).to_excel(raw)  # the real file's format
    main(["chemlex", str(raw), str(tmp_path)])
    records = pq.read_table(
        tmp_path / "private" / "chemlex" / "1_records.parquet"
    ).to_pandas()
    assert len(records) == 6
    assert set(records["licence"]) == {"noncommercial"}
    assert not (tmp_path / "chemlex").exists()


def test_unknown_source_is_an_error(tmp_path: Path) -> None:
    """A typo in the source name stops the run instead of writing an empty folder."""
    with pytest.raises(SystemExit):
        main(["ordrely", str(FIXTURE), str(tmp_path)])


def test_uspto_adapters_are_registered() -> None:
    """Grants and applications are two sources read by the same function."""
    assert {"uspto_grants", "uspto_applications"} <= set(ADAPTERS)


@pytest.mark.parametrize("source", ["uspto_grants", "uspto_applications"])
def test_uspto_ingest_writes_records_under_its_own_source(
    tmp_path: Path, source: str
) -> None:
    """A two-row Lowe-layout CSV: one record and one rejected row, under <root>/<source>/."""
    raw = tmp_path / "uspto.csv"
    raw.write_text(
        "ReactionSmiles,PatentNumber,ParagraphNum,Year,TextMinedYield,CalculatedYield,"
        "reactants,products\n"
        "CCO.CC(=O)O>[H+]>CC(=O)OCC,US09000001,,2013,85%,,x,y\n"
        "CCO.CC(=O)O>[H+],US09000002,,2013,,,x,y\n",
        encoding="utf-8",
    )
    main([source, str(raw), str(tmp_path)])
    out = tmp_path / source
    records = pq.read_table(out / "1_records.parquet").to_pandas()
    assert list(records["record_id"]) == [f"{source}:0"]
    assert pq.read_table(out / "1_records.rejected.parquet").num_rows == 1


def test_pistachio_adapter_is_registered() -> None:
    assert "pistachio" in ADAPTERS


def test_pistachio_ingest_writes_one_table_from_all_members(tmp_path: Path) -> None:
    """Two members (2 + 1 reactions, one bad line) and an empty member give ONE records file."""
    good = json.dumps(
        {
            "title": "US20010012345A1_3",
            "data": {
                "smiles": "CCO.CC(=O)O>[H+]>CC(=O)OCC",
                "id": 3,
                "date": "20010215",
            },
            "components": [],
        }
    )
    members = {"a.json": [good, good, "{oops"], "empty.json": [], "b.json": [good]}
    raw = tmp_path / "pistachio.tar"
    with tarfile.open(raw, "w") as tar:
        for name, lines in members.items():
            payload = "".join(line + "\n" for line in lines).encode("utf-8")
            info = tarfile.TarInfo(name)
            info.size = len(payload)
            tar.addfile(info, io.BytesIO(payload))
    main(["pistachio", str(raw), str(tmp_path)])
    out = source_dir(tmp_path, "pistachio")
    records = pq.read_table(out / "1_records.parquet").to_pandas()
    assert list(records["source_id"]) == ["a.json:0", "a.json:1", "b.json:0"]
    assert pq.read_table(out / "1_records.rejected.parquet").num_rows == 1


GOOD_LINE = json.dumps(
    {
        "title": "US20010012345A1_3",
        "data": {"smiles": "CCO.CC(=O)O>[H+]>CC(=O)OCC", "id": 3},
        "components": [],
    }
)


def write_pistachio_tar(path: Path, members: dict[str, list[str]]) -> Path:
    """A tar whose members are JSON-lines files."""
    with tarfile.open(path, "w") as tar:
        for name, lines in members.items():
            payload = "".join(line + "\n" for line in lines).encode("utf-8")
            info = tarfile.TarInfo(name)
            info.size = len(payload)
            tar.addfile(info, io.BytesIO(payload))
    return path


def test_failed_pistachio_run_leaves_no_records_file(tmp_path: Path) -> None:
    """A line without "title" raises KeyError in the second member; the first member was already
    read, yet no half-written 1_records.parquet may stay behind."""
    no_title_line = json.dumps({"data": {"smiles": "CCO>>CC"}, "components": []})
    raw = write_pistachio_tar(
        tmp_path / "pistachio.tar",
        {"a.json": [GOOD_LINE], "b.json": [no_title_line]},
    )
    with pytest.raises(KeyError):
        main(["pistachio", str(raw), str(tmp_path)])
    assert not (source_dir(tmp_path, "pistachio") / "1_records.parquet").exists()


def test_member_with_only_rejected_lines_still_gives_a_valid_table(
    tmp_path: Path,
) -> None:
    raw = write_pistachio_tar(
        tmp_path / "pistachio.tar", {"a.json": [GOOD_LINE], "b.json": ["{oops"]}
    )
    main(["pistachio", str(raw), str(tmp_path)])
    out = source_dir(tmp_path, "pistachio")
    assert pq.read_table(out / "1_records.parquet").num_rows == 1
    assert pq.read_table(out / "1_records.rejected.parquet").num_rows == 1


def test_journals_adapter_is_registered() -> None:
    assert "journals" in ADAPTERS


def test_journals_ingest_writes_records_and_rejected_rows(tmp_path: Path) -> None:
    """A manifest of two hand-written files: one good step, one step with a single substrate."""
    rows = []
    for name, substrates in [("a_u001", ["Brc1ccccc1", "CN"]), ("b_u001", ["CN"])]:
        path = tmp_path / f"{name}.pathway_x.resolved.json"
        step = {
            "participants": [{"role": "reactant", "smiles": s} for s in substrates],
            "products": [
                {"smiles": "CNc1ccccc1", "yield_value": 70, "yield_unit": "%"}
            ],
        }
        path.write_text(json.dumps({"reactions": [{"id": "1", "steps": [step]}]}))
        rows.append(
            {
                "document_id": f"10.1/{name}|{name}",
                "path": str(path),
                "licence": "licensed",
                "held": False,
                "artifact_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "has_reactions": True,
            }
        )
    manifest = tmp_path / "manifest.parquet"
    pd.DataFrame(rows).to_parquet(manifest)
    main(["journals", str(manifest), str(tmp_path)])
    out = source_dir(tmp_path, "journals")
    assert pq.read_table(out / "1_records.parquet").num_rows == 1
    assert pq.read_table(out / "1_records.rejected.parquet").num_rows == 1

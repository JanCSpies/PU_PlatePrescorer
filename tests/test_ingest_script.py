"""Tests for scripts/ingest.py (stage 1), on the five-row ORDerly fixture."""

import io
import json
import tarfile
from pathlib import Path

import pyarrow.parquet as pq
import pytest
from ingest import ADAPTERS, main
from journals_manifest import main as write_journals_manifest

import platepu.io
from platepu.ingest import LITERATURE_SOURCES
from platepu.ingest.record import RECORD_SCHEMA
from platepu.io import source_dir

FIXTURE = Path(__file__).parent / "data" / "orderly_5rows.parquet"


def test_the_literature_sources_are_the_six_that_may_become_positives() -> None:
    assert LITERATURE_SOURCES == {
        "orderly",
        "uspto_grants",
        "uspto_applications",
        "choriso",
        "pistachio",
        "journals",
    }


def test_journals_is_a_literature_source() -> None:
    """SI-gma is read as a literature source."""
    assert "journals" in LITERATURE_SOURCES


def test_ingest_script_knows_journals() -> None:
    assert "journals" in ADAPTERS


def test_every_adapter_is_a_literature_source() -> None:
    """Every source the script reads may become a positive; nothing else is ingested."""
    assert set(ADAPTERS) == LITERATURE_SOURCES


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
    """Pistachio's stage tables sit under <root>/private/ as folder layout only."""
    assert source_dir(tmp_path, "pistachio") == tmp_path / "private" / "pistachio"
    assert source_dir(tmp_path, "orderly") == tmp_path / "orderly"


def test_private_sources_name_pistachio_only() -> None:
    """Pistachio's stage tables are withheld from open outputs; the module has no LICENSED_SOURCES."""
    assert platepu.io.PRIVATE_SOURCES == {"pistachio"}
    assert not hasattr(platepu.io, "LICENSED_SOURCES")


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


def test_journals_ingest_reads_the_manifest_and_counts_the_reasons(
    tmp_path: Path,
) -> None:
    """One good step and one single-substrate step, from a manifest the manifest script wrote."""
    good = {
        "participants": [
            {"role": "reactant", "smiles": "Brc1ccccc1"},
            {"role": "reactant", "smiles": "CN"},
        ],
        "products": [{"smiles": "CNc1ccccc1", "yield_value": 70, "yield_unit": "%"}],
    }
    one_substrate = {**good, "participants": good["participants"][:1]}
    folder = tmp_path / "si" / "10.1038_s41557-020-0001-2"
    folder.mkdir(parents=True)
    (folder / "foo_u001.pathway_x.resolved.json").write_text(
        json.dumps({"reactions": [{"id": "1", "steps": [good, one_substrate]}]})
    )
    manifest = tmp_path / "manifest.parquet"
    write_journals_manifest([str(manifest), str(tmp_path / "si")])
    root = tmp_path / "derived"
    main(["journals", str(manifest), str(root)])
    out = root / "journals"
    records = pq.read_table(out / "1_records.parquet")
    assert records.schema.equals(RECORD_SCHEMA)
    assert records.num_rows == 1
    assert pq.read_table(out / "1_records.rejected.parquet").num_rows == 1
    report = json.loads((out / "1_records.report.json").read_text(encoding="utf-8"))
    assert (report["rows_out"], report["rejected"]) == (1, {"missing_substrates": 1})

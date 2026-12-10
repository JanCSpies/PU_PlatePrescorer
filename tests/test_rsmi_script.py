"""Tests for scripts/rsmi.py (stage 2): the five-row ORDerly fixture after stage 1, and a
hand-written stage-1 table of eight records (2026-11-18, docs/design/methods.md).

The batch tests monkeypatch ``rsmi.BATCH_ROWS`` to 2 in the parent process; the parent cuts the
table into batches, so the monkeypatch needs not reach the --workers 2 pool processes.
"""

import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import rsmi as rsmi_module
from ingest import main as ingest
from rsmi import main as rsmi

from platepu.ingest.record import ReactionRecord, records_to_table

FIXTURE = Path(__file__).parent / "data" / "orderly_5rows.parquet"
AMIDE = "CC(=O)NCc1ccccc1"
PYBROP_PF6_CATION = (
    "F[P+](F)(F)(F)(F)F"  # PF6 written as a cation: RDKit cannot read it
)


def test_rsmi_follows_ingest(tmp_path: Path) -> None:
    """Stage 2 reads stage 1's table and writes one reaction string per record."""
    ingest(["orderly", str(FIXTURE), str(tmp_path)])
    rsmi(["orderly", str(tmp_path)])
    out = tmp_path / "orderly"
    assert pq.read_table(out / "2_rsmi.parquet").num_rows == 5
    report = json.loads((out / "2_rsmi.report.json").read_text(encoding="utf-8"))
    assert (report["rows_in"], report["rows_out"], report["rejected"]) == (5, 5, {})


def _record(
    source_id: str, reactants: tuple[str, ...], agents: tuple[str, ...] = ()
) -> ReactionRecord:
    return ReactionRecord(
        source="orderly",
        source_id=source_id,
        licence="open",
        reactants=reactants,
        agents=agents,
        solvents=(),
        products=(AMIDE,),
        source_rxn=None,
        temperature_c=None,
        reaction_time_h=None,
        yield_pct=None,
        yield_kind=None,
        year=None,
        source_document=None,
    )


def _stage_one_table() -> pa.Table:
    """Eight records: ids 1 and 4 are the same reaction (shared hash), id 6 is unreadable."""
    acid_amine = ("CC(=O)O", "NCc1ccccc1")
    records = [
        _record("1", acid_amine),
        _record("2", ("CC(=O)Cl", "NCc1ccccc1")),
        _record("3", ("CC(=O)OC(C)=O", "NCc1ccccc1")),
        _record("4", acid_amine),
        _record("5", ("CC(=O)O", "NCc1ccccc1"), ("CCN(CC)CC",)),
        _record("6", ("CC(=O)O",), (PYBROP_PF6_CATION,)),
        _record("7", ("CC(=O)OC", "NCc1ccccc1")),
        _record("8", ("CC(=O)Cl", "NCc1ccccc1"), ("c1ccncc1",)),
    ]
    return records_to_table(records)


def _run(tmp_path: Path, args: list[str]) -> Path:
    """Write the stage-1 table under tmp_path, run stage 2 with extra args, return the folder."""
    folder = tmp_path / "orderly"
    folder.mkdir(parents=True)
    pq.write_table(_stage_one_table(), folder / "1_records.parquet")
    rsmi(["orderly", str(tmp_path), *args])
    return folder


def test_workers_give_the_same_rows_in_the_same_order(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(rsmi_module, "BATCH_ROWS", 2)
    one = _run(tmp_path / "one", [])
    two = _run(tmp_path / "two", ["--workers", "2"])
    for name in ("2_rsmi.parquet", "2_rsmi.rejected.parquet"):
        assert pq.read_table(two / name).equals(pq.read_table(one / name))


def test_batches_keep_input_order_and_the_counts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(rsmi_module, "BATCH_ROWS", 3)  # batches of 3, 3 and 2 records
    folder = _run(tmp_path, [])
    table = pq.read_table(folder / "2_rsmi.parquet")
    assert table["record_id"].to_pylist() == [
        f"orderly:{i}" for i in (1, 2, 3, 4, 5, 7, 8)
    ]
    assert pq.read_table(folder / "2_rsmi.rejected.parquet")[
        "record_id"
    ].to_pylist() == ["orderly:6"]
    report = json.loads((folder / "2_rsmi.report.json").read_text(encoding="utf-8"))
    assert (report["rows_in"], report["rows_out"]) == (8, 7)
    assert report["rejected"] == {"unparsable": 1}


def test_unique_reactions_counts_distinct_hashes_across_batches(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Records 1 and 4 land in different batches yet are one reaction: 7 rows, 6 distinct."""
    monkeypatch.setattr(rsmi_module, "BATCH_ROWS", 3)
    folder = _run(tmp_path, [])
    table = pq.read_table(folder / "2_rsmi.parquet")
    report = json.loads((folder / "2_rsmi.report.json").read_text(encoding="utf-8"))
    assert report["unique_reactions"] == len(set(table["rsmi_hash"].to_pylist())) == 6


def test_no_partial_file_remains_after_a_run(tmp_path: Path) -> None:
    folder = _run(tmp_path, ["--workers", "2"])
    assert sorted(p.name for p in folder.glob("*.partial")) == []
    assert (folder / "2_rsmi.parquet").exists()


def test_keep_rejected_keeps_batch_order_and_collects_rejected() -> None:
    """The ordering contract, tested directly: workers are separate processes, so a slow first
    batch cannot be staged by a parent-side monkeypatch. ``Pool.imap`` hands results over in
    input order whatever the finishing order; ``_keep_rejected`` must not reorder them."""
    batches = [
        (
            pa.table({"record_id": [f"orderly:{i}"]}),
            pa.table({"record_id": [f"bad:{i}"]}),
        )
        for i in range(3)
    ]
    rejected: list[pa.Table] = []
    accepted = list(rsmi_module._keep_rejected(iter(batches), rejected))
    assert [t["record_id"][0].as_py() for t in accepted] == [
        "orderly:0",
        "orderly:1",
        "orderly:2",
    ]
    assert [t["record_id"][0].as_py() for t in rejected] == ["bad:0", "bad:1", "bad:2"]


def test_one_progress_line_per_batch_before_the_summary(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(rsmi_module, "BATCH_ROWS", 3)  # batches of 3, 3 and 2 records
    _run(tmp_path, [])
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 4
    for i, line in enumerate(lines[:3]):
        assert line.startswith(f"batch {i}:")
    assert lines[3].startswith("orderly:")

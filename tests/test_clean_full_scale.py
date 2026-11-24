"""Tests for stage 4 at full scale (docs/design/rebuild.md, "Stage 4 - clean", "At full scale").

Cases come from the rule agreed with Luka on 2026-11-19 (ADR 043: stages 3-6 run once per
rsmi_hash for the literature). Input rows are the 12 real mapped rows of ``mapped_12rows.parquet``
cut to the stage-3 layout (rsmi_hash, rsmi, mapped_rsmi, confidence); ``chemlex:4`` and
``chemlex:5`` share a hash, so 11 distinct reactions remain, one of them (``orderly:267359``, its
product is also a reactant) rejected as ``no_product``. No real corpus data.
"""

import fcntl
import json
import os
from pathlib import Path

import clean
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from clean import main
from rxnutils.pipeline.base import global_apply

from platepu.reactions.clean import clean_table, load_pipeline

REPO = Path(__file__).parents[1]
FIXTURE = REPO / "tests" / "data" / "mapped_12rows.parquet"
PIPELINE = REPO / "configs" / "clean.yml"
REJECTED_HASH = "03b2e1c173acb70492b8019ea44747682a9a0543"
N_DISTINCT = 11


def _mapped_table() -> pa.Table:
    """The 11 distinct reactions in stage 3's literature layout."""
    data = pq.read_table(FIXTURE).to_pandas().drop_duplicates("rsmi_hash")
    return pa.table(
        {
            "rsmi_hash": data["rsmi_hash"].tolist(),
            "rsmi": ["x>>y"] * len(data),
            "mapped_rsmi": data["mapped_rsmi"].tolist(),
            "confidence": [0.9] * len(data),
        }
    )


def _write_mapped(root: Path, table: pa.Table | None = None) -> Path:
    path = root / "reactions" / "3_mapped.parquet"
    path.parent.mkdir(parents=True)
    pq.write_table(_mapped_table() if table is None else table, path)
    return path


def _run_all_tasks(root: Path, rows: int = 5) -> None:
    for task in range(3):
        main(["--reactions", str(root), "--task", str(task), "--rows", str(rows)])


def _parts(root: Path) -> Path:
    return root / "reactions" / "4_clean"


def test_hash_only_layout_needs_no_record_id_or_licence() -> None:
    """ids=("rsmi_hash",): the output has no record_id/licence; the reject carries the hash."""
    table, rejected = clean_table(
        _mapped_table(), load_pipeline(PIPELINE), ids=("rsmi_hash",)
    )
    assert table.column_names[0] == "rsmi_hash"
    assert "record_id" not in table.column_names
    assert "licence" not in table.column_names
    assert table.num_rows == N_DISTINCT - 1
    assert rejected.column_names == ["record_id", "reason"]
    assert rejected.to_pylist() == [
        {"record_id": REJECTED_HASH, "reason": "no_product"}
    ]


def test_identity_columns_come_first_in_the_given_order() -> None:
    """ids are kept in the given order, before the computed columns."""
    table, _ = clean_table(
        pq.read_table(FIXTURE),
        load_pipeline(PIPELINE),
        ids=("licence", "rsmi_hash"),
    )
    assert table.column_names[:3] == ["licence", "rsmi_hash", "clean_rsmi"]


def test_first_id_is_the_reject_key() -> None:
    """With the default ids the reject key stays record_id, as before."""
    _, rejected = clean_table(pq.read_table(FIXTURE), load_pipeline(PIPELINE))
    assert rejected["record_id"].to_pylist() == ["orderly:267359"]


@pytest.mark.parametrize("ids", [("record_id", "licence", "rsmi_hash"), ("rsmi_hash",)])
def test_null_mapped_rsmi_stops_clean_table(ids: tuple[str, ...]) -> None:
    """Stage 3 holds no failed mapping, so a null mapped_rsmi is an error, not a reason."""
    mapped = pq.read_table(FIXTURE) if len(ids) == 3 else _mapped_table()
    broken = mapped.set_column(
        mapped.schema.get_field_index("mapped_rsmi"),
        "mapped_rsmi",
        pa.array([None] + mapped["mapped_rsmi"].to_pylist()[1:], pa.string()),
    )
    with pytest.raises(ValueError, match="mapped_rsmi"):
        clean_table(broken, load_pipeline(PIPELINE), ids=ids)


def test_task_cleans_its_slice_and_writes_three_files(tmp_path: Path) -> None:
    """Task 1 of 5 rows is rows 5-9: part-00001 with its rejects and report, no .partial."""
    _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", "1", "--rows", "5"])
    folder = _parts(tmp_path)
    assert sorted(p.name for p in folder.iterdir() if p.suffix != ".lock") == [
        "part-00001.parquet",
        "part-00001.rejected.parquet",
        "part-00001.report.json",
    ]
    expected = _mapped_table()["rsmi_hash"].to_pylist()[5:10]
    kept = pq.read_table(folder / "part-00001.parquet")
    assert kept["rsmi_hash"].to_pylist() == expected
    assert "record_id" not in kept.column_names
    report = json.loads((folder / "part-00001.report.json").read_text())
    assert (report["rows_in"], report["rows_out"], report["rejected"]) == (5, 5, {})


def test_task_with_the_rejected_reaction_reports_the_reason(tmp_path: Path) -> None:
    """orderly:267359 sits in one task of 5 rows: one no_product reject, keyed by hash."""
    table = _mapped_table()
    position = table["rsmi_hash"].to_pylist().index(REJECTED_HASH)
    task = position // 5
    _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", str(task), "--rows", "5"])
    name = f"part-{task:05d}"
    rejected = pq.read_table(_parts(tmp_path) / f"{name}.rejected.parquet")
    assert rejected.to_pylist() == [
        {"record_id": REJECTED_HASH, "reason": "no_product"}
    ]
    report = json.loads((_parts(tmp_path) / f"{name}.report.json").read_text())
    assert report["rejected"] == {"no_product": 1}
    assert report["rows_out"] == report["rows_in"] - 1


def test_last_task_is_partially_filled(tmp_path: Path) -> None:
    """11 rows, 5 per task: task 2 holds the single last row."""
    _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", "2", "--rows", "5"])
    report = json.loads((_parts(tmp_path) / "part-00002.report.json").read_text())
    assert report["rows_in"] == 1


def test_task_past_the_end_is_empty(tmp_path: Path) -> None:
    """A task beyond the table writes an empty part with rows_in 0, not an error."""
    _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", "9", "--rows", "5"])
    assert pq.read_table(_parts(tmp_path) / "part-00009.parquet").num_rows == 0
    report = json.loads((_parts(tmp_path) / "part-00009.report.json").read_text())
    assert (report["rows_in"], report["rows_out"]) == (0, 0)


def test_batch_size_does_not_change_the_result(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reading in batches of 2 gives the same part as one batch."""
    big, small = tmp_path / "big", tmp_path / "small"
    _write_mapped(big)
    _write_mapped(small)
    main(["--reactions", str(big), "--task", "0", "--rows", "11"])
    monkeypatch.setattr(clean, "BATCH_ROWS", 2)
    main(["--reactions", str(small), "--task", "0", "--rows", "11"])
    name = "part-00000.parquet"
    assert pq.read_table(_parts(small) / name).equals(pq.read_table(_parts(big) / name))
    rejected = "part-00000.rejected.parquet"
    assert pq.read_table(_parts(small) / rejected).equals(
        pq.read_table(_parts(big) / rejected)
    )


def test_existing_part_is_never_overwritten(tmp_path: Path) -> None:
    """A second run of the same task stops with FileExistsError and leaves the part unchanged."""
    _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    part = _parts(tmp_path) / "part-00000.parquet"
    before = part.read_bytes()
    with pytest.raises(FileExistsError):
        main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    assert part.read_bytes() == before


def test_null_mapped_rsmi_in_the_table_stops_the_task_and_writes_nothing(
    tmp_path: Path,
) -> None:
    """A failed mapping that reached stage 4 is an error; no part file appears."""
    table = _mapped_table()
    values = table["mapped_rsmi"].to_pylist()
    values[1] = None
    _write_mapped(
        tmp_path, table.set_column(2, "mapped_rsmi", pa.array(values, pa.string()))
    )
    with pytest.raises(ValueError, match="mapped_rsmi"):
        main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    assert (
        not [p for p in _parts(tmp_path).glob("part-*") if p.suffix != ".lock"]
        if _parts(tmp_path).exists()
        else True
    )


def test_task_runs_rxnutils_in_one_process(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Many small tasks fill the queue; each one must not fork workers of its own."""
    monkeypatch.setattr(global_apply, "max_workers", None)
    _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    assert global_apply.max_workers == 1


def test_check_sums_the_parts_into_one_report(tmp_path: Path) -> None:
    """11 distinct rows, 5 per task: three parts, 10 kept, 1 no_product, n_parts 3."""
    _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    main(["--reactions", str(tmp_path), "--check"])
    report = json.loads((tmp_path / "reactions" / "4_clean.report.json").read_text())
    assert report["rows_in"] == N_DISTINCT
    assert report["rows_out"] == N_DISTINCT - 1
    assert report["rejected"] == {"no_product": 1}
    assert report["n_parts"] == 3


def test_check_fails_when_a_part_is_missing(tmp_path: Path) -> None:
    """Deleting part 00001 loses rows: kept + rejected no longer equals the input."""
    _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    for path in _parts(tmp_path).glob("part-00001*"):
        path.unlink()
    with pytest.raises(ValueError):
        main(["--reactions", str(tmp_path), "--check"])
    assert not (tmp_path / "reactions" / "4_clean.report.json").exists()


def test_check_fails_when_a_hash_appears_twice(tmp_path: Path) -> None:
    """Part 00000 copied over part 00001: its hashes now appear twice (and others are missing)."""
    _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    folder = _parts(tmp_path)
    for suffix in (".parquet", ".rejected.parquet"):
        (folder / f"part-00001{suffix}").write_bytes(
            (folder / f"part-00000{suffix}").read_bytes()
        )
    with pytest.raises(ValueError):
        main(["--reactions", str(tmp_path), "--check"])


def test_per_source_mode_is_unchanged(tmp_path: Path) -> None:
    """clean.main([SOURCE, ROOT]) still writes 4_clean.parquet in the source folder."""
    folder = tmp_path / "orderly"
    folder.mkdir()
    pq.write_table(pq.read_table(FIXTURE), folder / "3_mapped.parquet")
    main(["orderly", str(tmp_path), "--pipeline", str(PIPELINE)])
    assert pq.read_table(folder / "4_clean.parquet").num_rows == 11
    assert pq.read_table(folder / "4_clean.rejected.parquet")[
        "record_id"
    ].to_pylist() == ["orderly:267359"]


# Review fixes agreed 2026-11-19: the part report is the "task done" marker, written last, and
# --check refuses parts that are unfinished or were cleaned with different configs.
def _report_path(root: Path, task: int) -> Path:
    return _parts(root) / f"part-{task:05d}.report.json"


def _check_report(root: Path) -> Path:
    return root / "reactions" / "4_clean.report.json"


def test_task_killed_after_the_part_was_renamed_runs_again(tmp_path: Path) -> None:
    """Part exists, report does not: the task is not done; it redoes all three files."""
    _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    folder = _parts(tmp_path)
    clean_part = (folder / "part-00000.parquet").read_bytes()
    clean_rejected = (folder / "part-00000.rejected.parquet").read_bytes()
    _report_path(tmp_path, 0).unlink()
    (folder / "part-00000.rejected.parquet").write_bytes(b"stale")
    main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    assert sorted(p.name for p in folder.iterdir() if p.suffix != ".lock") == [
        "part-00000.parquet",
        "part-00000.rejected.parquet",
        "part-00000.report.json",
    ]
    assert (folder / "part-00000.parquet").read_bytes() == clean_part
    assert (folder / "part-00000.rejected.parquet").read_bytes() == clean_rejected


def test_task_with_part_and_report_still_stops_and_changes_nothing(
    tmp_path: Path,
) -> None:
    """Part and report both exist: the task is done; a re-run raises and touches no file."""
    _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    before = {p.name: p.read_bytes() for p in _parts(tmp_path).iterdir()}
    with pytest.raises(FileExistsError):
        main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    assert {p.name: p.read_bytes() for p in _parts(tmp_path).iterdir()} == before


def test_check_fails_when_a_part_has_no_report(tmp_path: Path) -> None:
    """Part 00001 without its report is an unfinished task, even though its rows look complete."""
    _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    _report_path(tmp_path, 1).unlink()
    with pytest.raises(ValueError, match="report"):
        main(["--reactions", str(tmp_path), "--check"])
    assert not _check_report(tmp_path).exists()


def test_check_fails_when_part_reports_name_different_config_hashes(
    tmp_path: Path,
) -> None:
    """One part report edited by hand to another sha256: the parts were not cleaned alike."""
    _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    path = _report_path(tmp_path, 1)
    report = json.loads(path.read_text())
    report["configs"] = {key: "0" * 64 for key in report["configs"]}
    path.write_text(json.dumps(report))
    with pytest.raises(ValueError, match="config"):
        main(["--reactions", str(tmp_path), "--check"])
    assert not _check_report(tmp_path).exists()


def test_check_fails_when_one_task_ran_with_a_modified_pipeline(tmp_path: Path) -> None:
    """Task 1 run with a copy of clean.yml plus a comment: same chemistry, other bytes, other hash."""
    modified = tmp_path / "clean_modified.yml"
    modified.write_text(PIPELINE.read_text() + "\n# edited\n")
    root = tmp_path / "out"
    _write_mapped(root)
    for task in (0, 2):
        main(["--reactions", str(root), "--task", str(task), "--rows", "5"])
    main(
        ["--reactions", str(root), "--task", "1", "--rows", "5"]
        + ["--pipeline", str(modified)]
    )
    with pytest.raises(ValueError, match="config"):
        main(["--reactions", str(root), "--check"])
    assert not _check_report(root).exists()


def test_check_report_carries_the_common_config_hashes(tmp_path: Path) -> None:
    """4_clean.report.json holds the parts' {path: sha256} under part_configs, written once."""
    _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    part_configs = json.loads(_report_path(tmp_path, 0).read_text())["configs"]
    assert part_configs  # the pipeline file was hashed
    main(["--reactions", str(tmp_path), "--check"])
    report = json.loads(_check_report(tmp_path).read_text())
    assert report["part_configs"] == part_configs
    assert report["configs"] == {}  # write_report was given no config file


@pytest.mark.parametrize("empty_tasks", [(1,), (0, 1, 2)])
def test_check_fails_when_a_part_report_has_no_config_hashes(
    tmp_path: Path, empty_tasks: tuple[int, ...]
) -> None:
    """configs == {} means the pipeline was never hashed; one such part, or all, stops --check."""
    _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    for task in empty_tasks:
        path = _report_path(tmp_path, task)
        report = json.loads(path.read_text())
        report["configs"] = {}
        path.write_text(json.dumps(report))
    with pytest.raises(ValueError, match="config"):
        main(["--reactions", str(tmp_path), "--check"])
    assert not _check_report(tmp_path).exists()


def test_task_report_records_the_identity_of_3_mapped(tmp_path: Path) -> None:
    """stage3 = rows, bytes and mtime_ns of reactions/3_mapped.parquet."""
    mapped = _write_mapped(tmp_path)
    main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    stat = mapped.stat()
    report = json.loads(_report_path(tmp_path, 0).read_text())
    assert report["stage3"] == {
        "rows": N_DISTINCT,
        "bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def test_check_fails_when_3_mapped_was_rewritten_after_the_tasks(
    tmp_path: Path,
) -> None:
    """Same content, new mtime: the parts may come from another 3_mapped, so --check stops."""
    mapped = _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    stat = mapped.stat()
    os.utime(mapped, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10**9))
    with pytest.raises(ValueError, match="3_mapped"):
        main(["--reactions", str(tmp_path), "--check"])
    assert not _check_report(tmp_path).exists()


def test_check_fails_when_3_mapped_repeats_a_hash(tmp_path: Path) -> None:
    """Stage 3 is one row per reaction; a repeated rsmi_hash in it is an error, not a count."""
    table = _mapped_table()
    twice = pa.concat_tables([table, table.slice(0, 1)])
    _write_mapped(tmp_path, twice)
    _run_all_tasks(tmp_path)
    with pytest.raises(ValueError, match="unique|twice|duplicate"):
        main(["--reactions", str(tmp_path), "--check"])
    assert not _check_report(tmp_path).exists()


def test_failed_check_removes_the_previous_report(tmp_path: Path) -> None:
    """A success report from an earlier --check must not outlive a failed one."""
    _write_mapped(tmp_path)
    _run_all_tasks(tmp_path)
    main(["--reactions", str(tmp_path), "--check"])
    assert _check_report(tmp_path).exists()
    for path in _parts(tmp_path).glob("part-00001*"):
        path.unlink()
    with pytest.raises(ValueError):
        main(["--reactions", str(tmp_path), "--check"])
    assert not _check_report(tmp_path).exists()


@pytest.mark.parametrize("rows", [3, 4, 5, 7])
@pytest.mark.parametrize("batch_rows", [2, 3, 20_000])
def test_row_groups_do_not_change_what_a_task_cleans(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, rows: int, batch_rows: int
) -> None:
    """3_mapped in row groups of 3: ranges that start or end inside a group, and past the end,
    give the same parts as one row group."""
    whole, grouped = tmp_path / "whole", tmp_path / "grouped"
    _write_mapped(whole)
    mapped = _write_mapped(grouped, None)
    pq.write_table(_mapped_table(), mapped, row_group_size=3)
    assert pq.ParquetFile(mapped).num_row_groups == 4
    monkeypatch.setattr(clean, "BATCH_ROWS", batch_rows)
    n_tasks = -(-N_DISTINCT // rows) + 1  # the last task is past the end
    for task in range(n_tasks):
        for root in (whole, grouped):
            main(["--reactions", str(root), "--task", str(task), "--rows", str(rows)])
        for suffix in (".parquet", ".rejected.parquet"):
            name = f"part-{task:05d}{suffix}"
            assert pq.read_table(_parts(grouped) / name).equals(
                pq.read_table(_parts(whole) / name)
            )


# Lock agreed 2026-11-19: on the cluster `srun` without `-n 1` started two copies of one task;
# both wrote the same .partial and one crashed at the rename. A task holds an exclusive
# non-blocking flock on part-IIIII.lock for its whole run; the lock file itself may stay on disk.
def test_task_refuses_to_start_while_another_process_holds_its_lock(
    tmp_path: Path,
) -> None:
    """Second copy of task 0: RuntimeError "already running", and no part file is written."""
    _write_mapped(tmp_path)
    folder = _parts(tmp_path)
    folder.mkdir()
    with (folder / "part-00000.lock").open("w") as holder:
        fcntl.flock(holder, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with pytest.raises(RuntimeError, match="already running"):
            main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    assert list(folder.glob("part-*.parquet")) == []
    assert list(folder.glob("part-*.partial")) == []
    assert list(folder.glob("part-*.rejected*")) == []
    assert list(folder.glob("part-*.report.json")) == []


def test_lock_file_left_by_an_earlier_run_does_not_block_the_task(
    tmp_path: Path,
) -> None:
    """A lock file nobody holds (finished or killed run) is stale: the task runs normally."""
    _write_mapped(tmp_path)
    folder = _parts(tmp_path)
    folder.mkdir()
    (folder / "part-00000.lock").touch()
    main(["--reactions", str(tmp_path), "--task", "0", "--rows", "5"])
    assert sorted(
        path.name for path in folder.glob("part-*") if path.suffix != ".lock"
    ) == [
        "part-00000.parquet",
        "part-00000.rejected.parquet",
        "part-00000.report.json",
    ]

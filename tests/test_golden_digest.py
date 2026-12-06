"""Tests for scripts/counts/golden_digest.py: every stage table by content, or a refusal and no file.

The chain test runs the real stages 1 to 7 on the open ORDerly fixture, with the mapping cache built
from the open mapped fixture, as the command list in the script's docstring does on the real sample.
"""

import hashlib
import json
from pathlib import Path

import mapped as mapped_module
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import pytest
from classify import main as classify_stage
from clean import main as clean_stage
from counts import golden_digest
from ingest import main as ingest_stage
from mapped import main as mapped_stage
from positives import main as positives_stage
from rsmi import main as rsmi_stage
from standardise import main as standardise_stage

from platepu.io import table_digest
from platepu.reactions.mapping import CACHE_SCHEMA
from platepu.standardise.molecule import load_std_config

DATA = Path(__file__).parent / "data"


def _table(root: Path, name: str, table: pa.Table | None = None) -> Path:
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    default = pa.table({"record_id": ["b", "a"], "n": [2, 1]})
    pq.write_table(default if table is None else table, path)
    return path


def _run(root: Path, output: Path) -> dict[str, object]:
    golden_digest.main([str(root), str(output)])
    return json.loads(output.read_text(encoding="utf-8"))


def test_records_path_rows_and_digest_of_each_table(tmp_path: Path) -> None:
    root = tmp_path / "root"
    _table(root, "orderly/1_records.parquet")
    _table(root, "orderly/report.json", None).write_text("{}")
    document = _run(root, tmp_path / "golden.json")
    assert document["tables"] == [
        {
            "path": "orderly/1_records.parquet",
            "rows": 2,
            "digest": table_digest(
                pa.table({"record_id": ["a", "b"], "n": [1, 2]}), ["record_id"]
            ),
        }
    ]
    assert document["git_commit"]


def test_a_rewritten_table_with_the_same_content_keeps_its_digest(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    path = _table(root, "orderly/2_rsmi.parquet")
    first = _run(root, tmp_path / "first.json")["tables"]
    pq.write_table(pq.read_table(path).take([1, 0]), path, compression="gzip")
    assert _run(root, tmp_path / "second.json")["tables"] == first


@pytest.mark.parametrize(
    "name",
    [
        "private/benchmarks/chemlex/labels.parquet",
        "derived/Benchmarks/x/validation.parquet",
        "private/benchmarks/notes.txt",
        "somewhere/test.parquet",
        "somewhere/TEST.parquet",
        "raw/HiTEA/plate.parquet",
        "orderly/hitea_rows.csv",
        "private/chemlex/1_records.parquet",
        "chemlex_family/1_records.parquet",
    ],
)
def test_refuses_a_forbidden_path_and_never_opens_it(tmp_path: Path, name: str) -> None:
    root = tmp_path / "root"
    _table(root, "orderly/1_records.parquet")
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"not parquet: opening this would raise something else")
    with pytest.raises(SystemExit, match="refused") as caught:
        golden_digest.main([str(root), str(tmp_path / "golden.json")])
    assert name in str(caught.value)
    assert not (tmp_path / "golden.json").exists()


def test_refuses_a_root_that_is_itself_a_forbidden_folder(tmp_path: Path) -> None:
    root = tmp_path / "benchmarks" / "chemlex_family"
    _table(root, "orderly/1_records.parquet")
    with pytest.raises(SystemExit, match="refused"):
        golden_digest.main([str(root), str(tmp_path / "golden.json")])


def test_a_table_with_no_known_key_stops_the_run_with_its_path(tmp_path: Path) -> None:
    root = tmp_path / "root"
    _table(root, "orderly/1_records.parquet")
    _table(root, "orderly/9_new_stage.parquet")
    with pytest.raises(SystemExit, match="orderly/9_new_stage.parquet"):
        golden_digest.main([str(root), str(tmp_path / "golden.json")])
    assert not (tmp_path / "golden.json").exists()


def test_a_stage_table_whose_key_repeats_stops_the_run_with_its_path(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    _table(root, "orderly/2_rsmi.parquet", pa.table({"record_id": ["a", "a"]}))
    with pytest.raises(SystemExit, match="orderly/2_rsmi.parquet.*not unique"):
        golden_digest.main([str(root), str(tmp_path / "golden.json")])
    assert not (tmp_path / "golden.json").exists()


def test_a_rejected_table_without_a_usable_key_stops_the_run(tmp_path: Path) -> None:
    """Listing it would hide what a proof must show: which rows left, and why."""
    root = tmp_path / "root"
    repeats = pa.table({"record_id": ["a", "a"], "reason": ["x", "y"]})
    _table(root, "orderly/2_rsmi.rejected.parquet", repeats)
    with pytest.raises(SystemExit, match="2_rsmi.rejected.parquet"):
        golden_digest.main([str(root), str(tmp_path / "golden.json")])
    assert not (tmp_path / "golden.json").exists()


def test_an_empty_rejected_table_is_recorded_with_no_rows_and_no_digest(
    tmp_path: Path,
) -> None:
    root = tmp_path / "root"
    empty = pa.table({"record_id": pa.nulls(0), "reason": pa.nulls(0)})
    _table(root, "positives/amide_coupling/positives.rejected.parquet", empty)
    assert _run(root, tmp_path / "golden.json")["tables"] == [
        {
            "path": "positives/amide_coupling/positives.rejected.parquet",
            "rows": 0,
            "digest": None,
        }
    ]


POSITIVES_REJECTED = "positives/amide_coupling/positives.rejected.parquet"
POSITIVES_KEY = ["record_id", "rsmi_hash", "reason"]


def test_a_record_rejected_on_two_hashes_digests_by_record_hash_and_reason(
    tmp_path: Path,
) -> None:
    """Stage 7a rejects per (record, hash, reason): one record can appear twice with different hashes."""
    root = tmp_path / "root"
    table = pa.table(
        {
            "record_id": ["orderly:1", "orderly:1"],
            "rsmi_hash": ["h2", "h1"],
            "reason": ["dynamic_bonds", "below_min_yield"],
        }
    )
    _table(root, POSITIVES_REJECTED, table)
    assert _run(root, tmp_path / "golden.json")["tables"] == [
        {
            "path": POSITIVES_REJECTED,
            "rows": 2,
            "digest": table_digest(table, POSITIVES_KEY),
        }
    ]


def test_a_repeated_record_hash_reason_triple_stops_the_run(tmp_path: Path) -> None:
    root = tmp_path / "root"
    triple = ("orderly:1", "h1", "dynamic_bonds")
    repeated = pa.table({k: [v, v] for k, v in zip(POSITIVES_KEY, triple, strict=True)})
    _table(root, POSITIVES_REJECTED, repeated)
    with pytest.raises(SystemExit, match="positives.rejected.parquet"):
        golden_digest.main([str(root), str(tmp_path / "golden.json")])
    assert not (tmp_path / "golden.json").exists()


def test_a_root_with_no_stage_table_stops_the_run(tmp_path: Path) -> None:
    root = tmp_path / "root"
    root.mkdir()
    with pytest.raises(SystemExit, match="no stage table"):
        golden_digest.main([str(root), str(tmp_path / "golden.json")])
    assert not (tmp_path / "golden.json").exists()


def test_a_rejected_table_with_a_usable_key_is_digested(tmp_path: Path) -> None:
    root = tmp_path / "root"
    _table(root, "orderly/1_records.rejected.parquet")
    document = _run(root, tmp_path / "golden.json")
    assert [entry["path"] for entry in document["tables"]] == [
        "orderly/1_records.rejected.parquet"
    ]


def test_a_cache_part_is_recorded_by_bytes_and_never_opened(tmp_path: Path) -> None:
    """The open cache holds Chemlex mappings (ADR 009), so its rows stay unread (ADR 032)."""
    root = tmp_path / "root"
    part = root / "cache" / "rxnmapper-0.4.3" / "part-00000.parquet"
    part.parent.mkdir(parents=True)
    part.write_bytes(b"not parquet")
    _table(root, "orderly/1_records.parquet")
    document = _run(root, tmp_path / "golden.json")
    assert document["cache_by_bytes"] == [
        {
            "path": "cache/rxnmapper-0.4.3/part-00000.parquet",
            "sha256": hashlib.sha256(b"not parquet").hexdigest(),
        }
    ]


def test_a_leftover_shard_to_map_stops_the_run(tmp_path: Path) -> None:
    root = tmp_path / "root"
    _table(root, "cache/rxnmapper-0.4.3/todo/shard-00000.parquet")
    with pytest.raises(SystemExit, match="todo/shard-00000.parquet"):
        golden_digest.main([str(root), str(tmp_path / "golden.json")])


def test_refuses_an_output_inside_the_root(tmp_path: Path) -> None:
    root = tmp_path / "root"
    _table(root, "orderly/1_records.parquet")
    (root / "sub").mkdir()
    linked = tmp_path / "link"
    linked.symlink_to(root / "sub", target_is_directory=True)
    for output in (root / "golden.json", linked / "golden.json"):
        with pytest.raises(SystemExit, match="inside the root"):
            golden_digest.main([str(root), str(output)])
        assert not output.exists()


def test_refuses_an_output_that_exists(tmp_path: Path) -> None:
    root = tmp_path / "root"
    _table(root, "orderly/1_records.parquet")
    output = tmp_path / "golden.json"
    output.write_text("kept")
    with pytest.raises(FileExistsError):
        golden_digest.main([str(root), str(output)])
    assert output.read_text() == "kept"


def _stages_up_to_rsmi(root: Path) -> None:
    ingest_stage(["orderly", str(DATA / "orderly_5rows.parquet"), str(root)])
    rsmi_stage(["orderly", str(root)])


def _cache_from_fixture(root: Path) -> None:
    """The cache part the clone would give: this source's reactions, mapped in the open fixture."""
    stage2 = pq.read_table(root / "orderly" / "2_rsmi.parquet")
    mapped = pq.read_table(DATA / "mapped_12rows.parquet")
    mapped = mapped.filter(pc.starts_with(mapped["record_id"], "orderly:"))
    joined = stage2.select(["record_id", "rsmi", "rsmi_hash"]).join(
        mapped.select(["record_id", "mapped_rsmi", "confidence"]), "record_id"
    )
    part = root / "cache" / "rxnmapper-test" / "part-00000.parquet"
    part.parent.mkdir(parents=True)
    pq.write_table(joined.select(CACHE_SCHEMA.names).cast(CACHE_SCHEMA), part)


def _paths_file(root: Path) -> Path:
    paths = root.parent / f"{root.name}_paths.yml"
    paths.write_text(f"root: {root}\nrxnmapper_python: unused\nmapper_batch_size: 1\n")
    return paths


def _stages_one_to_seven(root: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(mapped_module, "mapper_tag", lambda _: "rxnmapper-test")
    _stages_up_to_rsmi(root)
    _cache_from_fixture(root)
    mapped_stage(["--reactions", "orderly", "--paths", str(_paths_file(root))])
    for stage in (clean_stage, classify_stage, standardise_stage):
        stage(["--reactions", str(root), "--task", "0"])
        stage(["--reactions", str(root), "--check"])
    # Stage 7a finds the amide class's test benchmark itself: an invented label table of one pair
    # that no reaction of the sample has, standardised as the sample is.
    labels = root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    labels.parent.mkdir(parents=True)
    pq.write_table(
        pa.table(
            {
                "key_a_flat": ["NONE"],
                "key_b_flat": ["NONE"],
                "std_version": [
                    load_std_config(Path("configs/standardise.yml")).std_version
                ],
            }
        ),
        labels,
    )
    positives_stage(["amide_coupling", str(root), "--sources", "orderly"])
    # The digest refuses to read a benchmark's table (ADR 032), so the placeholder goes once read.
    labels.unlink()
    labels.parent.rmdir()
    labels.parent.parent.rmdir()
    labels.parent.parent.parent.rmdir()


def test_stages_one_to_seven_give_a_document_a_second_run_reproduces(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    first, second = tmp_path / "first", tmp_path / "second"
    _stages_one_to_seven(first, monkeypatch)
    _stages_one_to_seven(second, monkeypatch)
    one = _run(first, tmp_path / "one.json")
    two = _run(second, tmp_path / "two.json")
    assert one["tables"] == two["tables"]
    paths = {entry["path"] for entry in one["tables"]}
    assert {
        "orderly/1_records.parquet",
        "orderly/2_rsmi.parquet",
        "reactions/3_mapped.parquet",
        "reactions/4_clean/part-00000.parquet",
        "reactions/5_classified/part-00000.parquet",
        "reactions/6_standardised/part-00000.parquet",
        "positives/amide_coupling/positives.parquet",
        "positives/amide_coupling/reported.parquet",
    } <= paths


def test_a_cache_miss_stops_stage_three_and_nothing_maps(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def no_mapping(*_: object) -> None:
        raise AssertionError("a mapper was started")

    monkeypatch.setattr(mapped_module, "mapper_tag", lambda _: "rxnmapper-test")
    monkeypatch.setattr("platepu.reactions.mapping.rxnmapper", no_mapping)
    root = tmp_path / "root"
    _stages_up_to_rsmi(root)
    _cache_from_fixture(root)
    part = root / "cache" / "rxnmapper-test" / "part-00000.parquet"
    pq.write_table(pq.read_table(part).slice(1), part)
    with pytest.raises(ValueError, match="not mapped yet"):
        mapped_stage(["--reactions", "orderly", "--paths", str(_paths_file(root))])
    assert not (root / "reactions" / "3_mapped.parquet").exists()
    assert not list(root.rglob("shard-*.parquet"))


def test_the_command_list_runs_every_stage_on_the_open_sample_and_maps_nothing() -> (
    None
):
    commands = golden_digest.__doc__
    assert commands is not None
    for stage in ("ingest", "rsmi", "mapped", "clean", "classify", "standardise", "positives"):  # fmt: skip
        assert f"scripts/{stage}.py" in commands
    assert "samples_2k/orderly_condition.parquet" in commands
    assert "scripts/counts/golden_digest.py" in commands
    for absent in ("map_missing", "map_shard", "samples_2k/private", "Pistachio.parquet"):  # fmt: skip
        assert absent not in commands
    assert "ingest.py chemlex" not in commands
    assert "benchmark.py" not in commands

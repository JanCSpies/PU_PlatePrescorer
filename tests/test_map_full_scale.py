"""Tests for the full-scale mapping rule (docs/design/methods.md).

Synthetic tables test the shared cache and one pass per rsmi_hash in stages 3-5.
"""

import json
from pathlib import Path

import map_missing
import mapped
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from platepu.io import load_paths
from platepu.reactions import mapping

TAG = "rxnmapper-test"
CACHE_COLUMNS = ["rsmi_hash", "rsmi", "mapped_rsmi", "confidence"]


@pytest.fixture(autouse=True)
def _fake_tag(monkeypatch: pytest.MonkeyPatch) -> None:
    """Do not start the RXNMapper interpreter just to learn its version."""
    monkeypatch.setattr(map_missing, "mapper_tag", lambda python: TAG)
    monkeypatch.setattr(mapped, "mapper_tag", lambda python: TAG)


def _cache(tmp_path: Path) -> Path:
    return tmp_path / "cache" / TAG


def _paths(tmp_path: Path) -> Path:
    paths = tmp_path / "paths.yml"
    paths.write_text(
        f"root: {tmp_path}\nrxnmapper_python: {tmp_path / 'python'}\nmapper_batch_size: 4\n"
    )
    return paths


def _source(tmp_path: Path, name: str, hashes: list[str]) -> None:
    """A stage-2 table of ``name``: record r<i> has hash hashes[i] and rsmi '<hash>>>C'."""
    folder = tmp_path / "private" / name if name == "pistachio" else tmp_path / name
    folder.mkdir(parents=True, exist_ok=True)
    table = pa.table(
        {
            "record_id": [f"r{i}" for i in range(len(hashes))],
            "licence": ["open"] * len(hashes),
            "rsmi_hash": hashes,
            "rsmi": [f"{h}>>C" for h in hashes],
        }
    )
    pq.write_table(table, folder / "2_rsmi.parquet")


def _part(
    tmp_path: Path, number: int, hashes: list[str], failed: tuple[str, ...] = ()
) -> None:
    """A cache part holding ``hashes``; those in ``failed`` are cached as failed (None)."""
    folder = _cache(tmp_path)
    folder.mkdir(parents=True, exist_ok=True)
    table = pa.table(
        {
            "rsmi_hash": hashes,
            "rsmi": [f"{h}>>C" for h in hashes],
            "mapped_rsmi": [
                None if h in failed else f"[C:1]{h}>>[C:1]" for h in hashes
            ],
            "confidence": [0.0 if h in failed else 0.9 for h in hashes],
        }
    )
    pq.write_table(table, folder / f"part-{number:05d}.parquet")


def _queued(tmp_path: Path) -> list[list[str]]:
    """Hashes of each todo shard, in shard order."""
    todo = _cache(tmp_path) / "todo"
    return [
        pq.read_table(s)["rsmi_hash"].to_pylist()
        for s in sorted(todo.glob("shard-*.parquet"))
    ]


def _run_missing(tmp_path: Path, sources: list[str], size: int = 100) -> None:
    map_missing.main(
        [*sources, "--paths", str(_paths(tmp_path)), "--shard-size", str(size)]
    )


def test_cache_dir_is_root_cache_tag(tmp_path: Path) -> None:
    """One cache for all sources: <root>/cache/<tag>, no open/private pair."""
    assert mapping.cache_dir(tmp_path, TAG) == tmp_path / "cache" / TAG


def test_missing_hashes_queue_in_first_seen_order(tmp_path: Path) -> None:
    """Sources in argument order, rows in file order; cached hashes are skipped."""
    _source(tmp_path, "uspto", ["h3", "h1", "h2"])
    _source(tmp_path, "choriso", ["h5", "h4"])
    _part(tmp_path, 0, ["h1"])
    _run_missing(tmp_path, ["uspto", "choriso"])
    assert _queued(tmp_path) == [["h3", "h2", "h5", "h4"]]


def test_hash_in_two_sources_is_queued_once(tmp_path: Path) -> None:
    """USPTO grants and applications share 732k reactions; each is mapped once."""
    _source(tmp_path, "uspto", ["h1", "h2"])
    _source(tmp_path, "choriso", ["h2", "h3", "h3"])
    _run_missing(tmp_path, ["uspto", "choriso"])
    assert _queued(tmp_path) == [["h1", "h2", "h3"]]


def test_todo_shards_hold_at_most_shard_size(tmp_path: Path) -> None:
    """Five missing reactions with --shard-size 2 give shards of 2, 2, 1."""
    _source(tmp_path, "uspto", [f"h{i}" for i in range(5)])
    _run_missing(tmp_path, ["uspto"], size=2)
    assert [len(s) for s in _queued(tmp_path)] == [2, 2, 1]


def test_todo_shard_has_hash_and_rsmi_columns(tmp_path: Path) -> None:
    """A shard is what map_shard.py reads: rsmi_hash and rsmi, nothing else."""
    _source(tmp_path, "uspto", ["h1"])
    _run_missing(tmp_path, ["uspto"])
    shard = _cache(tmp_path) / "todo" / "shard-00000.parquet"
    assert pq.read_table(shard).column_names == ["rsmi_hash", "rsmi"]


def test_batch_size_does_not_change_the_queue(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reading the sources in batches of 2 rows queues the same hashes in the same order."""
    monkeypatch.setattr(map_missing, "BATCH_ROWS", 2)
    _source(tmp_path, "uspto", ["h1", "h2", "h1", "h3", "h4"])
    _source(tmp_path, "choriso", ["h4", "h5", "h2"])
    _run_missing(tmp_path, ["uspto", "choriso"], size=3)
    assert _queued(tmp_path) == [["h1", "h2", "h3"], ["h4", "h5"]]


def test_shards_are_numbered_after_the_highest_part(tmp_path: Path) -> None:
    """With part-00000 and part-00004 cached, the first shard is shard-00005."""
    _source(tmp_path, "uspto", ["h1", "h2", "h3"])
    _part(tmp_path, 0, ["h1"])
    _part(tmp_path, 4, ["h2"])
    _run_missing(tmp_path, ["uspto"])
    todo = _cache(tmp_path) / "todo"
    assert [s.name for s in todo.glob("shard-*.parquet")] == ["shard-00005.parquet"]


def test_shards_are_numbered_from_zero_without_parts(tmp_path: Path) -> None:
    """An empty cache starts at shard-00000."""
    _source(tmp_path, "uspto", ["h1"])
    _run_missing(tmp_path, ["uspto"])
    assert (_cache(tmp_path) / "todo" / "shard-00000.parquet").exists()


def test_existing_todo_shards_stop_the_run(tmp_path: Path) -> None:
    """Shards already queued would be queued twice: stop, write nothing, leave them alone."""
    _source(tmp_path, "uspto", ["h1", "h2"])
    todo = _cache(tmp_path) / "todo"
    todo.mkdir(parents=True)
    pq.write_table(
        pa.table({"rsmi_hash": ["h1"], "rsmi": ["h1>>C"]}), todo / "shard-00000.parquet"
    )
    with pytest.raises(FileExistsError):
        _run_missing(tmp_path, ["uspto"])
    assert [p.name for p in todo.iterdir()] == ["shard-00000.parquet"]


def test_everything_cached_writes_no_todo_folder(tmp_path: Path) -> None:
    """Nothing to map leaves no empty todo folder behind."""
    _source(tmp_path, "uspto", ["h1"])
    _part(tmp_path, 0, ["h1"])
    _run_missing(tmp_path, ["uspto"])
    assert not (_cache(tmp_path) / "todo").exists()


def test_licensed_source_goes_to_the_same_cache(tmp_path: Path) -> None:
    """No private tier: a Pistachio-only hash is queued in <root>/cache, not private/cache."""
    _source(tmp_path, "pistachio", ["hp"])
    _run_missing(tmp_path, ["pistachio"])
    assert _queued(tmp_path) == [["hp"]]
    assert not (tmp_path / "private" / "cache").exists()


def _run_mapped(tmp_path: Path, sources: list[str]) -> None:
    mapped.main(["--reactions", *sources, "--paths", str(_paths(tmp_path))])


def _stage3(tmp_path: Path) -> pa.Table:
    return pq.read_table(tmp_path / "reactions" / "3_mapped.parquet")


def test_literature_stage3_has_one_row_per_distinct_hash(tmp_path: Path) -> None:
    """A hash from two sources gives one row; columns are exactly the cache columns."""
    _source(tmp_path, "uspto", ["h1", "h2"])
    _source(tmp_path, "choriso", ["h2", "h3"])
    _part(tmp_path, 0, ["h1", "h2", "h3"])
    _run_mapped(tmp_path, ["uspto", "choriso"])
    table = _stage3(tmp_path)
    assert table.column_names == CACHE_COLUMNS
    assert sorted(table["rsmi_hash"].to_pylist()) == ["h1", "h2", "h3"]


def test_cache_rows_of_other_reactions_are_not_in_stage3(tmp_path: Path) -> None:
    """The cache holds every source's reactions; stage 3 keeps only those of the given sources."""
    _source(tmp_path, "uspto", ["h1"])
    _part(tmp_path, 0, ["h1", "h9"])
    _run_mapped(tmp_path, ["uspto"])
    assert _stage3(tmp_path)["rsmi_hash"].to_pylist() == ["h1"]


def test_failed_mapping_is_rejected_by_hash(tmp_path: Path) -> None:
    """A cached failure goes to the rejects with record_id = rsmi_hash, not into 3_mapped."""
    _source(tmp_path, "uspto", ["h1", "h2"])
    _part(tmp_path, 0, ["h1", "h2"], failed=("h2",))
    _run_mapped(tmp_path, ["uspto"])
    assert _stage3(tmp_path)["rsmi_hash"].to_pylist() == ["h1"]
    rejected = pq.read_table(tmp_path / "reactions" / "3_mapped.rejected.parquet")
    assert rejected.to_pylist() == [{"record_id": "h2", "reason": "mapping_failed"}]


def test_literature_report_counts_distinct_hashes(tmp_path: Path) -> None:
    """rows_in is distinct hashes (3, not 4 records); rows_in = rows_out + rejected."""
    _source(tmp_path, "uspto", ["h1", "h2"])
    _source(tmp_path, "choriso", ["h2", "h3"])
    _part(tmp_path, 0, ["h1", "h2", "h3"], failed=("h3",))
    _run_mapped(tmp_path, ["uspto", "choriso"])
    report = json.loads((tmp_path / "reactions" / "3_mapped.report.json").read_text())
    assert (report["rows_in"], report["rows_out"]) == (3, 2)
    assert report["rejected"] == {"mapping_failed": 1}


def test_hash_missing_from_the_cache_stops_stage3(tmp_path: Path) -> None:
    """An unmapped reaction means map_missing/map_shard have not finished: ValueError, no table."""
    _source(tmp_path, "uspto", ["h1", "h2"])
    _part(tmp_path, 0, ["h1"])
    with pytest.raises(ValueError, match="not mapped"):
        _run_mapped(tmp_path, ["uspto"])
    assert not (tmp_path / "reactions" / "3_mapped.parquet").exists()


def test_hash_cached_twice_stops_stage3(tmp_path: Path) -> None:
    """Two parts holding the same hash would give two rows for one reaction: ValueError."""
    _source(tmp_path, "uspto", ["h1"])
    _part(tmp_path, 0, ["h1"])
    _part(tmp_path, 1, ["h1"])
    with pytest.raises(ValueError, match="twice|duplicate"):
        _run_mapped(tmp_path, ["uspto"])
    assert not (tmp_path / "reactions" / "3_mapped.parquet").exists()


def test_cache_part_without_mapped_rsmi_column_stops_stage3(tmp_path: Path) -> None:
    """Reading a part written without `mapped_rsmi` with schema=CACHE_SCHEMA would fill the missing
    column with nulls: every row of the part would become `mapping_failed` and no message would say
    the part is malformed. The on-disk schema must equal CACHE_SCHEMA, else ValueError and no table."""
    _source(tmp_path, "uspto", ["h1"])
    folder = _cache(tmp_path)
    folder.mkdir(parents=True)
    broken = pa.table({"rsmi_hash": ["h1"], "rsmi": ["h1>>C"], "confidence": [0.9]})
    pq.write_table(broken, folder / "part-00000.parquet")
    with pytest.raises(ValueError, match="schema"):
        _run_mapped(tmp_path, ["uspto"])
    assert not (tmp_path / "reactions" / "3_mapped.parquet").exists()


def test_without_the_reactions_flag_nothing_is_written(tmp_path: Path) -> None:
    """``--reactions`` is required: ``mapped.py SOURCE`` alone stops, and does not quietly write
    the shared ``reactions/3_mapped.parquet`` from one source."""
    _source(tmp_path, "uspto", ["h1", "h2"])
    _part(tmp_path, 0, ["h1", "h2"])
    with pytest.raises(SystemExit):
        mapped.main(["uspto", "--paths", str(_paths(tmp_path))])
    assert not (tmp_path / "uspto" / "3_mapped.parquet").exists()
    assert not (tmp_path / "reactions").exists()


def test_the_example_paths_file_loads_with_placeholders_only() -> None:
    """The tracked paths file is a template: it loads, and it names no one's home folder."""
    example = Path(__file__).parent.parent / "configs" / "paths" / "example.yml"
    paths = load_paths(example)
    assert paths.mapper_batch_size == 16
    assert str(paths.root).startswith("/path/to")

"""Tests for writing stage outputs and the stage report.

ADR 040 (2026-11-17): there is no private tier. write_table refuses nothing because of a row's
licence or the path; every table is written, the folders are created and the licence column
survives the round trip (provenance, ADR 009 item 3). strictest_licence is unchanged."""

import json
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import platepu.io as io_module
from platepu.io import load_paths, write_report, write_table

OPEN = pa.table({"record_id": ["orderly:1"], "licence": ["open"]})
LICENSED = pa.table({"record_id": ["pistachio:1"], "licence": ["licensed"]})


def assert_round_trips(table: pa.Table, path: Path) -> None:
    """The file exists and holds the same rows, licence column included."""
    assert path.exists()
    assert pq.read_table(path).equals(table)


def test_open_rows_are_written_anywhere(tmp_path: Path) -> None:
    """Open data may go to any folder; missing folders are created."""
    path = tmp_path / "orderly" / "1_records.parquet"
    write_table(OPEN, path, root=tmp_path)
    assert path.exists()


def test_licensed_rows_are_written_outside_private(tmp_path: Path) -> None:
    """Pistachio-derived rows no longer need a private/ folder (ADR 040 item 1); the folder is
    created and the licence value stays in the file."""
    path = tmp_path / "pistachio" / "1_records.parquet"
    write_table(LICENSED, path, root=tmp_path)
    assert_round_trips(LICENSED, path)


def test_licensed_rows_under_private_are_written(tmp_path: Path) -> None:
    """A folder called private is just a path now; frozen outputs still live there (ADR 032)."""
    path = tmp_path / "private" / "pistachio" / "1_records.parquet"
    write_table(LICENSED, path, root=tmp_path)
    assert_round_trips(LICENSED, path)


def test_report_records_counts_and_provenance(tmp_path: Path) -> None:
    """The report keeps the counts given and adds where and with what it was made."""
    path = tmp_path / "1_records.report.json"
    write_report(path, {"stage": "ingest", "rows_out": 5})
    report = json.loads(path.read_text(encoding="utf-8"))
    assert report["stage"] == "ingest"
    assert report["rows_out"] == 5
    assert {"git_commit", "versions", "written_at"} <= report.keys()
    assert "rdkit" in report["versions"]


def test_failed_report_write_leaves_the_existing_report_unchanged(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A write that dies half-way (kill, full disk) must not damage the report already there:
    write_report writes a .partial file and renames it over the final path."""
    path = tmp_path / "1_records.report.json"
    write_report(path, {"stage": "ingest", "rows_out": 5})
    before = path.read_bytes()
    real_write_text = Path.write_text

    def dies_half_way(self: Path, data: str, *args: object, **kwargs: object) -> int:
        real_write_text(self, data[: len(data) // 2], *args, **kwargs)  # type: ignore[arg-type]
        raise OSError("disk full")

    monkeypatch.setattr(Path, "write_text", dies_half_way)
    with pytest.raises(OSError, match="disk full"):
        write_report(path, {"stage": "ingest", "rows_out": 6})
    assert path.read_bytes() == before


def test_report_write_leaves_no_partial_file(tmp_path: Path) -> None:
    """After a successful write_report only the report itself is in the folder."""
    path = tmp_path / "1_records.report.json"
    write_report(path, {"stage": "ingest", "rows_out": 5})
    assert [p.name for p in tmp_path.iterdir()] == ["1_records.report.json"]
    assert json.loads(path.read_text(encoding="utf-8"))["rows_out"] == 5


def test_paths_file_expands_home(tmp_path: Path) -> None:
    """``~`` in a paths file means the user's home, as in configs/paths/local.yml."""
    path = tmp_path / "local.yml"
    path.write_text(
        "root: ~/derived\nrxnmapper_python: ~/envs/py\nmapper_batch_size: 16\n",
        encoding="utf-8",
    )
    paths = load_paths(path)
    assert paths.root == Path.home() / "derived"
    assert paths.mapper_batch_size == 16


def test_paths_file_without_root_stops(tmp_path: Path) -> None:
    """A missing key stops loading (KeyError); an unknown one too (TypeError)."""
    path = tmp_path / "local.yml"
    path.write_text("rxnmapper_python: ~/py\nmapper_batch_size: 16\n", encoding="utf-8")
    with pytest.raises(KeyError):
        load_paths(path)
    path.write_text(
        "root: ~/d\nrxnmapper_python: ~/py\nmapper_batch_size: 16\ngpu: true\n",
        encoding="utf-8",
    )
    with pytest.raises(TypeError):
        load_paths(path)


INTERNAL = pa.table({"container_id": ["7"], "licence": ["internal"]})


def test_internal_rows_are_written_outside_private(tmp_path: Path) -> None:
    """The group's inventory library is written to the normal root (ADR 040), licence intact."""
    path = tmp_path / "library" / "amide_coupling.parquet"
    write_table(INTERNAL, path, root=tmp_path)
    assert_round_trips(INTERNAL, path)


def test_internal_rows_under_private_are_written(tmp_path: Path) -> None:
    """Under private/ the inventory library is written as before."""
    path = tmp_path / "private" / "library" / "amide_coupling.parquet"
    write_table(INTERNAL, path, root=tmp_path)
    assert_round_trips(INTERNAL, path)


# --- Path tricks that the old guard refused (data-guardian holes, 2026-10-22): now plain writes. ---

LICENSED_AND_INTERNAL = pytest.mark.parametrize(
    "table", [INTERNAL, LICENSED], ids=["internal", "licensed"]
)


@LICENSED_AND_INTERNAL
def test_dotdot_out_of_private_is_written(tmp_path: Path, table: pa.Table) -> None:
    """``private/../library`` lands in ``library/``; with no private tier that is an ordinary
    path and the write succeeds there."""
    path = tmp_path / "private" / ".." / "library" / "a.parquet"
    write_table(table, path, root=tmp_path)
    assert_round_trips(table, tmp_path / "library" / "a.parquet")


def test_symlinked_private_pointing_outside_root_is_written(tmp_path: Path) -> None:
    """``root/private`` is a symlink to a folder outside ``root``. The path is no longer judged,
    so the bytes land in the folder the symlink points to."""
    root = tmp_path / "root"
    elsewhere = tmp_path / "elsewhere"
    root.mkdir()
    elsewhere.mkdir()
    (root / "private").symlink_to(elsewhere, target_is_directory=True)
    write_table(INTERNAL, root / "private" / "a.parquet", root=root)
    assert_round_trips(INTERNAL, elsewhere / "a.parquet")


def test_internal_rows_in_nested_private_folder_are_written(tmp_path: Path) -> None:
    """Control, must stay green: a plain private/sub/ path is fine."""
    path = tmp_path / "private" / "sub" / "a.parquet"
    write_table(INTERNAL, path, root=tmp_path)
    assert_round_trips(INTERNAL, path)


def test_internal_rows_outside_root_are_written(tmp_path: Path) -> None:
    """Today a path outside ``root`` raises (via ``relative_to``). After ADR 040 write_table need
    not look at ``root`` at all, so this is written. No other test relies on the old raise."""
    root = tmp_path / "root"
    root.mkdir()
    outside = tmp_path / "elsewhere" / "a.parquet"
    write_table(INTERNAL, outside, root=root)
    assert_round_trips(INTERNAL, outside)


def test_all_open_licence_is_written_outside_private(tmp_path: Path) -> None:
    """Control, must stay green: open data goes anywhere."""
    path = tmp_path / "orderly" / "a.parquet"
    write_table(pa.table({"licence": ["open", "open"]}), path, root=tmp_path)
    assert path.exists()


# Values that the old allow-list refused outside private/ (Luka, 2026-10-22). Now written as given.
NOT_EXACTLY_OPEN = [
    pytest.param(
        pa.table({"licence": pa.array([None], pa.string())}), id="null_licence"
    ),
    pytest.param(
        pa.table({"licence": pa.array(["open", None], pa.string())}),
        id="open_and_null_licence",
    ),
    pytest.param(pa.table({"licence": ["Internal"]}), id="wrong_case_Internal"),
    pytest.param(pa.table({"licence": ["internal "]}), id="trailing_space_internal"),
    pytest.param(pa.table({"licence": ["proprietary"]}), id="unrecognised_proprietary"),
]


@pytest.mark.parametrize("table", NOT_EXACTLY_OPEN)
def test_licence_not_exactly_open_is_written_anywhere(
    tmp_path: Path, table: pa.Table
) -> None:
    """write_table no longer judges the licence value; the column is stored unchanged."""
    path = tmp_path / "library" / "a.parquet"
    write_table(table, path, root=tmp_path)
    assert_round_trips(table, path)


def test_table_without_a_licence_column_is_written_outside_private(
    tmp_path: Path,
) -> None:
    """Pins a KNOWN, RECORDED GAP (Luka's decision, 2026-10-22); do not tidy it into a refusal.

    The guard only judges a licence column that exists. These writers have none today: the five
    ``*.rejected.parquet`` writers, ``scripts/positives.py:72``, ``scripts/map_missing.py:32``,
    ``scripts/benchmark.py:103`` and ``scripts/benchmark_split.py:64`` (rejected tables, RXNMapper
    shards, benchmark labels). A strict allow-list would break all nine; giving them a licence
    column is separate work. Read the decision before changing this test."""
    path = tmp_path / "library" / "a.parquet"
    write_table(pa.table({"record_id": ["x"]}), path, root=tmp_path)
    assert path.exists()


def test_all_open_licence_is_written_under_private(tmp_path: Path) -> None:
    """Control: private/ refuses nothing, so the fix must not make it stricter than open data needs."""
    path = tmp_path / "private" / "orderly" / "a.parquet"
    write_table(pa.table({"licence": ["open", "open"]}), path, root=tmp_path)
    assert path.exists()


# --- ADR 009 (2026-10-22): Chemlex is noncommercial; one shared precedence (unchanged by ADR 040). ---

NONCOMMERCIAL = pa.table({"record_id": ["chemlex:1"], "licence": ["noncommercial"]})


def test_noncommercial_rows_are_written_anywhere(tmp_path: Path) -> None:
    """Chemlex tables go to the normal root (ADR 040 item 1); the publication rule (item 3) is
    about what is shipped, not about where a file is written."""
    path = tmp_path / "chemlex" / "1_records.parquet"
    write_table(NONCOMMERCIAL, path, root=tmp_path)
    assert_round_trips(NONCOMMERCIAL, path)


def test_noncommercial_rows_under_private_are_written(tmp_path: Path) -> None:
    """Under a folder called private the Chemlex tables are still written."""
    path = tmp_path / "private" / "chemlex" / "1_records.parquet"
    write_table(NONCOMMERCIAL, path, root=tmp_path)
    assert_round_trips(NONCOMMERCIAL, path)


# Spelled out here, not imported: a missing name must fail the tests that use it, not hide the
# GREEN pins above by breaking the import of the whole file.
PRECEDENCE = ("internal", "licensed", "noncommercial", "open")


def strictest_licence(values: Iterable[str]) -> str:
    """Look the function up at call time, so a missing one is an AttributeError in that test only."""
    return str(io_module.strictest_licence(values))


def test_licence_precedence_is_strictest_first() -> None:
    """internal (the group's own) > licensed (Pistachio) > noncommercial (Chemlex) > open."""
    assert io_module.LICENCE_PRECEDENCE == (
        "internal",
        "licensed",
        "noncommercial",
        "open",
    )


@pytest.mark.parametrize("licence", PRECEDENCE)
def test_strictest_of_a_single_licence_is_itself(licence: str) -> None:
    """One value in, the same value out, for every licence in the precedence."""
    assert strictest_licence([licence]) == licence


@pytest.mark.parametrize(
    ("values", "expected"),
    [
        pytest.param(["open", "noncommercial"], "noncommercial", id="open_and_chemlex"),
        pytest.param(["open", "licensed"], "licensed", id="open_and_pistachio"),
        pytest.param(
            ["noncommercial", "internal"], "internal", id="chemlex_and_inventory"
        ),
        pytest.param(
            ["open", "noncommercial", "internal"], "internal", id="three_way_mix"
        ),
        pytest.param(
            ["licensed", "noncommercial"], "licensed", id="pistachio_beats_chemlex"
        ),
        pytest.param(
            ["open", "open", "noncommercial", "open"], "noncommercial", id="repeats"
        ),
    ],
)
def test_strictest_licence_of_a_mix(values: list[str], expected: str) -> None:
    """A merged table carries the most restrictive licence of its inputs (ADR 009 item 5)."""
    assert strictest_licence(values) == expected


def test_strictest_licence_accepts_a_pandas_series() -> None:
    """The two callers hand it a groupby column, so any iterable of strings must work."""
    assert strictest_licence(pd.Series(["open", "noncommercial"])) == "noncommercial"


def test_unknown_licence_stops_strictest_licence_and_is_named() -> None:
    """ "cc_by" is not in the precedence. Guessing it is open would disarm the guard, so it raises,
    and the message names the value and keeps the words "unknown licence" the features test relies on."""
    with pytest.raises(ValueError, match="unknown licence.*cc_by"):
        strictest_licence(["open", "cc_by"])


def test_unknown_licence_is_refused_even_beside_a_stricter_one() -> None:
    """Strictest-first must not stop at "internal" and never look at the rest."""
    with pytest.raises(ValueError, match="cc_by"):
        strictest_licence(["internal", "cc_by"])


def test_empty_input_stops_strictest_licence() -> None:
    """Decision: no values is an error, not "open". A group without a licence is a table that lost
    its column; the weakest default would let it through the guard. Fail loudly (CLAUDE.md §8)."""
    with pytest.raises(ValueError):
        strictest_licence([])


def test_null_among_valid_licences_stops_strictest_licence() -> None:
    """A null is not a licence: it must not be skipped on the way to "internal" or "open"."""
    with pytest.raises(ValueError, match="unknown licence"):
        strictest_licence(["open", None])  # type: ignore[list-item]


def test_read_table_returns_only_the_requested_columns(tmp_path: Path) -> None:
    """The explicit column list is the point: a column not asked for (a label) never arrives.
    (read_table is imported here so that, until it exists, only its own tests fail.)"""
    from platepu.io import read_table

    path = tmp_path / "pairs.parquet"
    pd.DataFrame(
        {"key": ["a", "b"], "licence": ["open"] * 2, "label": [0, 1]}
    ).to_parquet(path)
    frame = read_table(path, ["key", "licence"], "the pairs")
    assert list(frame.columns) == ["key", "licence"]
    assert len(frame) == 2


def test_read_table_names_the_path_and_the_input_when_the_file_is_missing(
    tmp_path: Path,
) -> None:
    """The error says which input is missing and where it was looked for."""
    from platepu.io import read_table

    path = tmp_path / "nowhere.parquet"
    with pytest.raises(ValueError, match="the positives table") as error:
        read_table(path, ["key"], "the positives table")
    assert str(path) in str(error.value)


def test_read_table_names_the_missing_column_the_input_and_the_path(
    tmp_path: Path,
) -> None:
    """A file that exists but lacks one of the requested columns (stage F written before
    morgan_near was added, 2026-11-02): ValueError naming the input, exactly the missing column and
    the path, not pyarrow's ArrowInvalid with a schema dump. The columns that are there are not
    named, so the message points at the one thing to fix."""
    from platepu.io import read_table

    path = tmp_path / "substrates.parquet"
    pd.DataFrame({"key_stereo": ["a"], "n_heavy_atoms": [1]}).to_parquet(path)
    with pytest.raises(ValueError, match="the feature table") as error:
        read_table(
            path, ["key_stereo", "n_heavy_atoms", "morgan_near"], "the feature table"
        )
    message = str(error.value)
    assert "morgan_near" in message
    assert str(path) in message
    assert "key_stereo" not in message
    assert "n_heavy_atoms'" not in message


def test_read_table_names_every_missing_column(tmp_path: Path) -> None:
    from platepu.io import read_table

    path = tmp_path / "substrates.parquet"
    pd.DataFrame({"key_stereo": ["a"]}).to_parquet(path)
    with pytest.raises(ValueError, match="the feature table") as error:
        read_table(
            path, ["key_stereo", "n_heavy_atoms", "morgan_near"], "the feature table"
        )
    assert "morgan_near" in str(error.value)
    assert "'n_heavy_atoms'" in str(error.value)


# write_parts (rebuild.md, Stage 2 "At full scale" item 2, agreed 2026-11-18): many tables, one
# file, written to <name>.partial and renamed last, so a stopped run never looks complete.
PARTS_SCHEMA = pa.schema([("record_id", pa.string()), ("licence", pa.string())])


def _part(*record_ids: str) -> pa.Table:
    """A table in PARTS_SCHEMA with the given ids, all open."""
    return pa.table(
        {"record_id": list(record_ids), "licence": ["open"] * len(record_ids)},
        schema=PARTS_SCHEMA,
    )


def _two_parts_then_error() -> Iterable[pa.Table]:
    """Yield two parts, then fail as a killed batch would."""
    yield _part("a", "b")
    yield _part("c")
    raise RuntimeError("batch 3 failed")


def test_write_parts_writes_parts_in_order_and_counts_rows(tmp_path: Path) -> None:
    path = tmp_path / "new" / "folder" / "out.parquet"
    n_rows = io_module.write_parts([_part("a", "b"), _part("c")], path, PARTS_SCHEMA)
    assert n_rows == 3
    assert pq.read_table(path).to_pydict()["record_id"] == ["a", "b", "c"]
    assert not path.with_name("out.parquet.partial").exists()


def test_write_parts_without_parts_gives_an_empty_table_with_the_schema(
    tmp_path: Path,
) -> None:
    path = tmp_path / "out.parquet"
    assert io_module.write_parts([], path, PARTS_SCHEMA) == 0
    written = pq.read_table(path)
    assert written.num_rows == 0
    assert written.schema.equals(PARTS_SCHEMA)


def test_write_parts_with_only_empty_parts_gives_an_empty_table(tmp_path: Path) -> None:
    path = tmp_path / "out.parquet"
    assert io_module.write_parts([_part(), _part()], path, PARTS_SCHEMA) == 0
    written = pq.read_table(path)
    assert (written.num_rows, written.schema.equals(PARTS_SCHEMA)) == (0, True)


def test_write_parts_error_midway_leaves_no_finished_file(tmp_path: Path) -> None:
    path = tmp_path / "out.parquet"
    with pytest.raises(RuntimeError, match="batch 3 failed"):
        io_module.write_parts(_two_parts_then_error(), path, PARTS_SCHEMA)
    assert not path.exists()
    assert not path.with_name("out.parquet.partial").exists()


def test_write_parts_error_midway_keeps_the_older_file(tmp_path: Path) -> None:
    path = tmp_path / "out.parquet"
    pq.write_table(_part("old"), path)
    with pytest.raises(RuntimeError, match="batch 3 failed"):
        io_module.write_parts(_two_parts_then_error(), path, PARTS_SCHEMA)
    assert pq.read_table(path).to_pydict()["record_id"] == ["old"]


def test_write_parts_replaces_an_older_file_at_the_end(tmp_path: Path) -> None:
    path = tmp_path / "out.parquet"
    pq.write_table(_part("old"), path)
    io_module.write_parts([_part("a")], path, PARTS_SCHEMA)
    assert pq.read_table(path).to_pydict()["record_id"] == ["a"]


# --- benchmark_labels: the label table of a named benchmark (ADR 050, moved from scripts/library.py) ---
# Written 2026-11-30 before the code. The YAML is read from ./configs/benchmarks/ (the working folder).


def test_benchmark_labels_is_exported_from_the_io_package() -> None:
    assert "benchmark_labels" in io_module.__all__
    assert callable(io_module.benchmark_labels)


def test_chemlex_labels_of_amide_test_sit_under_private_benchmarks(
    tmp_path: Path,
) -> None:
    path = io_module.benchmark_labels(tmp_path, "chemlex", "amide_coupling", "test")
    assert path == tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"


def test_benchmark_of_another_class_is_refused(tmp_path: Path) -> None:
    """Chemlex is an amide set; asking for it as a BH test set stops."""
    with pytest.raises(ValueError, match="chemlex"):
        io_module.benchmark_labels(tmp_path, "chemlex", "buchwald_hartwig", "test")


def test_validation_set_asked_for_as_test_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A made-up set that says split: validation cannot be handed over as the test side.
    (JACS.25 was the real case until 2026-12-05; no validation config is left in the repository.)"""
    folder = tmp_path / "configs" / "benchmarks"
    folder.mkdir(parents=True)
    (folder / "made_up.yml").write_text(
        "name: made_up\nclass: amide_coupling\nsplit: validation\n", encoding="utf-8"
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="made_up"):
        io_module.benchmark_labels(tmp_path, "made_up", "amide_coupling", "test")


def test_removed_benchmark_has_no_config_to_read(tmp_path: Path) -> None:
    """JACS.25 left on 2026-12-05 with its YAML: asking for it fails, it is not guessed."""
    with pytest.raises(FileNotFoundError):
        io_module.benchmark_labels(tmp_path, "jacs25", "buchwald_hartwig", "validation")


def test_test_set_asked_for_as_validation_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="chemlex"):
        io_module.benchmark_labels(tmp_path, "chemlex", "amide_coupling", "validation")


def test_benchmark_yaml_is_read_from_the_working_folder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A made-up benchmark in ./configs/benchmarks/ is found; the repository's folder is not used."""
    folder = tmp_path / "configs" / "benchmarks"
    folder.mkdir(parents=True)
    (folder / "made_up.yml").write_text(
        "name: made_up\nclass: amide_coupling\nsplit: validation\n", encoding="utf-8"
    )
    monkeypatch.chdir(tmp_path)
    path = io_module.benchmark_labels(
        tmp_path / "root", "made_up", "amide_coupling", "validation"
    )
    assert (
        path
        == tmp_path / "root" / "private" / "benchmarks" / "made_up" / "labels.parquet"
    )


@pytest.mark.parametrize(
    "name",
    [
        "../benchmarks/aichemeco",
        "aichemeco/../chemlex",
        "/tmp/aichemeco",
        "AIChemEco",
        "",
    ],
)
def test_benchmark_name_that_is_a_path_is_refused(tmp_path: Path, name: str) -> None:
    """A path as the name could let the YAML check and the label table name two different sets."""
    with pytest.raises(ValueError, match="not a benchmark name"):
        io_module.benchmark_labels(tmp_path, name, "amide_coupling", "validation")


# --- class_test_benchmarks: does this class have a test set? (ADR 054 item 4) ---
# Moved here from scripts/positives.py on 2026-12-05 after a data-guardian BLOCK, and made to refuse
# an answer it cannot derive after an independent review the same day.


def test_class_test_benchmarks_is_exported_from_the_io_package() -> None:
    assert "class_test_benchmarks" in io_module.__all__
    assert callable(io_module.class_test_benchmarks)


def test_amide_has_chemlex_as_its_one_test_benchmark() -> None:
    """Read from the repository's own configs/benchmarks/ (ADR 055 left Chemlex alone)."""
    assert io_module.class_test_benchmarks("amide_coupling") == ["chemlex"]


def test_buchwald_hartwig_has_no_test_benchmark() -> None:
    """JnJ25 left on 2026-12-05: BH rests on the prospective plate (ADR 055)."""
    assert io_module.class_test_benchmarks("buchwald_hartwig") == []


# --- space_path: one rule turns a space name into a table path (ADR 063) ---


def test_space_path_is_exported_from_the_io_package() -> None:
    assert "space_path" in io_module.__all__
    assert callable(io_module.space_path)


@pytest.mark.parametrize("space", ["library", "chemlex", "shelf_2"])
def test_any_space_name_follows_the_one_path_rule(tmp_path: Path, space: str) -> None:
    path = io_module.space_path(tmp_path, "amide_coupling", space)
    assert (
        path == tmp_path / "private" / "spaces" / "amide_coupling" / f"{space}.parquet"
    )


def test_two_classes_give_two_folders(tmp_path: Path) -> None:
    amide = io_module.space_path(tmp_path, "amide_coupling", "library")
    bh = io_module.space_path(tmp_path, "buchwald_hartwig", "library")
    assert amide.parent != bh.parent
    assert amide.name == bh.name == "library.parquet"


@pytest.mark.parametrize("space", ["../x", "a/b", "Library", "", "lib.rary", "a b"])
def test_a_name_that_is_not_a_space_name_is_refused(tmp_path: Path, space: str) -> None:
    with pytest.raises(ValueError, match="space"):
        io_module.space_path(tmp_path, "amide_coupling", space)


def _write_benchmark(tmp_path: Path, body: str, name: str = "made_up.yml") -> Path:
    """A benchmark config in ./configs/benchmarks/, with the class it names declared beside it.

    The class has to exist: `class_test_benchmarks` refuses a benchmark whose class has no config,
    because a misspelled class matches nothing and so reads as "this class has no test set".
    """
    folder = tmp_path / "configs" / "benchmarks"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / name).write_text(body, encoding="utf-8")
    classes = tmp_path / "configs" / "classes"
    classes.mkdir(parents=True, exist_ok=True)
    (classes / "nitro_reduction.yml").write_text(
        "name: nitro_reduction\n", encoding="utf-8"
    )
    return folder


def test_a_test_benchmark_of_a_made_up_class_is_found(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write_benchmark(tmp_path, "name: made_up\nclass: nitro_reduction\nsplit: test\n")
    monkeypatch.chdir(tmp_path)
    assert io_module.class_test_benchmarks("nitro_reduction") == ["made_up"]


def test_a_validation_benchmark_is_not_a_test_benchmark(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write_benchmark(
        tmp_path, "name: made_up\nclass: nitro_reduction\nsplit: validation\n"
    )
    monkeypatch.chdir(tmp_path)
    assert io_module.class_test_benchmarks("nitro_reduction") == []


def test_a_missing_benchmark_folder_stops_instead_of_answering_none(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A renamed or absent configs/benchmarks/ must not read as "this class has no test set".

    Two stages act on the empty answer: the library stops refusing test substrates from the plate
    frame, and stage 7a stops counting the leakage. Both silently, both towards the held-out set.
    """
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="no benchmark config"):
        io_module.class_test_benchmarks("amide_coupling")


def test_an_empty_benchmark_folder_stops_as_well(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    (tmp_path / "configs" / "benchmarks").mkdir(parents=True)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="no benchmark config"):
        io_module.class_test_benchmarks("amide_coupling")


def test_a_benchmark_config_without_a_split_key_stops(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A dropped `split:` would have read as "not a test set" while the file is clearly one."""
    _write_benchmark(tmp_path, "name: made_up\nclass: nitro_reduction\n")
    monkeypatch.chdir(tmp_path)
    with pytest.raises(KeyError, match="split"):
        io_module.class_test_benchmarks("nitro_reduction")


def test_a_benchmark_config_without_a_class_key_stops(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write_benchmark(tmp_path, "name: made_up\nsplit: test\n")
    monkeypatch.chdir(tmp_path)
    with pytest.raises(KeyError, match="class"):
        io_module.class_test_benchmarks("nitro_reduction")


@pytest.mark.parametrize("split", ["Test", "TEST", "tests", "holdout", ""])
def test_a_split_the_configs_do_not_use_stops(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, split: str
) -> None:
    """`split: Test` used to read as "not the test set", so the class looked as if it had none.

    Then `scripts/library.py` builds the amide plate frame with no `test_substrate` rejection and
    `scripts/positives.py` counts no leakage, both silently and both towards the held-out set. An
    independent review found it on 2026-12-05, the day the function was written; only `test` and
    `validation` are accepted.
    """
    _write_benchmark(
        tmp_path, f"name: made_up\nclass: nitro_reduction\nsplit: {split}\n"
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="not one of"):
        io_module.class_test_benchmarks("nitro_reduction")


def test_a_benchmark_naming_a_class_with_no_config_stops(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A misspelled class matches nothing, so every class would read as "no test set"."""
    folder = tmp_path / "configs" / "benchmarks"
    folder.mkdir(parents=True)
    (folder / "made_up.yml").write_text(
        "name: made_up\nclass: amide_couplin\nsplit: test\n", encoding="utf-8"
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="no class config"):
        io_module.class_test_benchmarks("amide_coupling")


def test_a_benchmark_config_written_as_yaml_stops(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every config in this project ends in .yml; a .yaml file is read by nothing."""
    _write_benchmark(tmp_path, "name: made_up\nclass: nitro_reduction\nsplit: test\n")
    (tmp_path / "configs" / "benchmarks" / "other.yaml").write_text(
        "name: other\nclass: nitro_reduction\nsplit: test\n", encoding="utf-8"
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match=r"\.yaml"):
        io_module.class_test_benchmarks("nitro_reduction")

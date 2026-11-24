"""Tests for stage 5 in parts: ``scripts/classify.py --reactions ROOT --task I`` and ``--check``.

Rule agreed with Luka on 2026-11-23 (rebuild.md, "Stage 5", "At full scale", point 4): task I
classifies ``reactions/4_clean/part-IIIII`` into ``reactions/5_classified/part-IIIII.{parquet,
rejected.parquet,report.json}`` with the safeguards of stage 4 (lock, report written last,
unfinished part discarded); ``--check`` needs every part, one set of class configs, the current
``4_clean`` part identity, and every ``4_clean`` hash in exactly one of matched and rejected.
Input is built by hand: four reactions in two ``4_clean`` parts, no corpus data.
"""

import fcntl
import json
import os
import shutil
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import classify
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from platepu.io import file_identity
from platepu.reactions.clean import clean_schema

ROOT = Path(__file__).parents[1]
AMIDE_YAML = ROOT / "configs" / "classes" / "amide_coupling.yml"
BH_YAML = ROOT / "configs" / "classes" / "buchwald_hartwig.yml"

AMIDE_ONLY = "[CH3:1][C:2](=[O:3])O.[NH2:4][CH3:5]>>[CH3:1][C:2](=[O:3])[NH:4][CH3:5]"
BH_CLEAN = (
    "[c:1]1([Br:7])[cH:2][cH:3][cH:4][cH:5][cH:6]1.[CH3:8][NH2:9]>>"
    "[c:1]1([NH:9][CH3:8])[cH:2][cH:3][cH:4][cH:5][cH:6]1"
)
# 2-bromobenzoic acid + ethylenediamine: both classes match, so the reaction has two rows.
BOTH_CLASSES = (
    "[c:1]1([Br:7])[cH:2][cH:3][cH:4][cH:5][c:6]1[C:13](=[O:14])[OH:15]."
    "[NH2:8][CH2:9][CH2:11][NH2:12]>>"
    "[c:1]1([NH:8][CH2:9][CH2:11][NH:12]2)[cH:2][cH:3][cH:4][cH:5][c:6]1[C:13]2=[O:14]"
)
LACTAM = "[NH2:1][CH2:2][CH2:3][CH2:4][C:5](=[O:6])O>>[NH:1]1[CH2:2][CH2:3][CH2:4][C:5]1=[O:6]"
PART_ROWS = [
    [("hash-amide", AMIDE_ONLY), ("hash-bh", BH_CLEAN)],
    [("hash-both", BOTH_CLASSES), ("hash-lactam", LACTAM)],
]


def _write_4_clean(
    root: Path, part_rows: Sequence[Sequence[tuple[str, str]]] = PART_ROWS
) -> None:
    """Two ``4_clean`` parts of two reactions each (literature layout, hash only) and the stage-4
    report ``--check`` requires, which names the parts on disk."""
    folder = root / "reactions" / "4_clean"
    folder.mkdir(parents=True)
    for task, rows in enumerate(part_rows):
        columns: dict[str, list[object]] = {
            "rsmi_hash": [key for key, _ in rows],
            "clean_rsmi": [rsmi for _, rsmi in rows],
        }
        for name in clean_schema(("rsmi_hash",)).names[2:]:
            columns[name] = [0] * len(rows)
        table = pa.table(columns, schema=clean_schema(("rsmi_hash",)))
        pq.write_table(table, folder / f"part-{task:05d}.parquet")
    _stage4_report(root, {"n_parts": 2, "rows_out": 4})


def _stage4_report(root: Path, counts: dict[str, Any]) -> None:
    (root / "reactions" / "4_clean.report.json").write_text(json.dumps(counts))


def _task(root: Path, task: int, *classes: Path) -> None:
    given = classes or (AMIDE_YAML, BH_YAML)
    classify.main(
        ["--reactions", str(root), "--task", str(task), "--classes"]
        + [str(path) for path in given]
    )


def _run_all_tasks(root: Path) -> None:
    for task in (0, 1):
        _task(root, task)


def _check(root: Path) -> None:
    classify.main(["--reactions", str(root), "--check"])


def _folder(root: Path) -> Path:
    return root / "reactions" / "5_classified"


def _part(root: Path, task: int, suffix: str = ".parquet") -> Path:
    return _folder(root) / f"part-{task:05d}{suffix}"


def _check_report(root: Path) -> Path:
    return root / "reactions" / "5_classified.report.json"


@pytest.fixture
def root(tmp_path: Path) -> Path:
    _write_4_clean(tmp_path)
    return tmp_path


# --- One task ----------------------------------------------------------------------------------


def test_task_classifies_its_part_and_writes_three_files(root: Path) -> None:
    """Part 0: the amide and the BH reaction match; nothing rejected; hash is the key."""
    _task(root, 0)
    assert sorted(p.name for p in _folder(root).iterdir() if p.suffix != ".lock") == [
        "part-00000.parquet",
        "part-00000.rejected.parquet",
        "part-00000.report.json",
    ]
    table = pq.read_table(_part(root, 0))
    assert table.schema.names[0] == "rsmi_hash"
    assert "record_id" not in table.schema.names
    assert dict(zip(table["rsmi_hash"].to_pylist(), table["class"].to_pylist())) == {
        "hash-amide": "amide_coupling",
        "hash-bh": "buchwald_hartwig",
    }
    assert pq.read_table(_part(root, 0, ".rejected.parquet")).num_rows == 0


def test_task_writes_the_rejected_reaction_under_its_hash(root: Path) -> None:
    """Part 1: the lactam forms no bond between two molecules; the both-class reaction has two rows."""
    _task(root, 1)
    assert pq.read_table(_part(root, 1, ".rejected.parquet")).to_pylist() == [
        {"record_id": "hash-lactam", "reason": "no_formed_bond"}
    ]
    assert sorted(pq.read_table(_part(root, 1))["class"].to_pylist()) == [
        "amide_coupling",
        "buchwald_hartwig",
    ]


def test_task_report_counts_rows_in_and_rejected_by_reason(root: Path) -> None:
    """rows_in is the number of 4_clean rows of the part; rejected is by reason; configs hashed."""
    _task(root, 1)
    report = json.loads(_part(root, 1, ".report.json").read_text())
    assert report["rows_in"] == 2
    assert report["rejected"] == {"no_formed_bond": 1}
    assert set(report["configs"]) == {str(AMIDE_YAML), str(BH_YAML)}


def test_existing_finished_part_stops_and_changes_nothing(root: Path) -> None:
    """Part and report both exist: the task is done; a rerun raises and touches no file."""
    _task(root, 0)
    before = {p.name: p.read_bytes() for p in _folder(root).iterdir()}
    with pytest.raises(FileExistsError):
        _task(root, 0)
    assert {p.name: p.read_bytes() for p in _folder(root).iterdir()} == before


def test_part_without_a_report_is_discarded_and_rerun(root: Path) -> None:
    """A task killed after the rename leaves a part without a report; it runs again, all three files."""
    _task(root, 0)
    kept = _part(root, 0).read_bytes()
    rejected = _part(root, 0, ".rejected.parquet").read_bytes()
    _part(root, 0, ".report.json").unlink()
    _part(root, 0, ".rejected.parquet").write_bytes(b"stale")
    _task(root, 0)
    assert sorted(p.name for p in _folder(root).iterdir() if p.suffix != ".lock") == [
        "part-00000.parquet",
        "part-00000.rejected.parquet",
        "part-00000.report.json",
    ]
    assert _part(root, 0).read_bytes() == kept
    assert _part(root, 0, ".rejected.parquet").read_bytes() == rejected


def test_second_concurrent_writer_stops_while_the_lock_is_held(root: Path) -> None:
    """A second copy of task 0 (srun without -n 1): RuntimeError, and no output file."""
    _folder(root).mkdir()
    with (_folder(root) / "part-00000.lock").open("w") as holder:
        fcntl.flock(holder, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with pytest.raises(RuntimeError, match="already running"):
            _task(root, 0)
    assert [p for p in _folder(root).iterdir() if p.suffix != ".lock"] == []


# --- The check ---------------------------------------------------------------------------------


def test_check_passes_on_a_good_two_part_run_and_sums_the_parts(root: Path) -> None:
    """Two parts, one config set; the reaction in both classes (two rows, one hash) is no duplicate."""
    _run_all_tasks(root)
    _check(root)
    report = json.loads(_check_report(root).read_text())
    assert report["rows_in"] == 4
    assert report["rejected"] == {"no_formed_bond": 1}


def test_check_fails_when_a_part_is_missing(root: Path) -> None:
    """Only task 0 ran: the hashes of 4_clean/part-00001 are in neither table."""
    _task(root, 0)
    with pytest.raises(ValueError):
        _check(root)
    assert not _check_report(root).exists()


def test_check_fails_when_a_part_has_no_report(root: Path) -> None:
    """Part 00001 without its report is an unfinished task, even though its rows look complete."""
    _run_all_tasks(root)
    _part(root, 1, ".report.json").unlink()
    with pytest.raises(ValueError, match="report"):
        _check(root)
    assert not _check_report(root).exists()


def test_check_fails_when_parts_ran_with_different_class_configs(
    root: Path, tmp_path_factory: pytest.TempPathFactory
) -> None:
    """Task 1 run with a copy of the BH file plus a comment: same chemistry, other bytes, other hash."""
    modified = tmp_path_factory.mktemp("configs") / "buchwald_hartwig.yml"
    modified.write_text(BH_YAML.read_text() + "\n# edited\n")
    _task(root, 0)
    _task(root, 1, AMIDE_YAML, modified)
    with pytest.raises(ValueError, match="config"):
        _check(root)
    assert not _check_report(root).exists()


def test_check_fails_when_one_task_used_fewer_classes(root: Path) -> None:
    """Task 1 run with the amide file alone: its report names another set of class configs."""
    _task(root, 0)
    _task(root, 1, AMIDE_YAML)
    with pytest.raises(ValueError, match="config"):
        _check(root)


def test_check_fails_when_4_clean_part_was_rewritten_after_the_tasks(
    root: Path,
) -> None:
    """Same rows, new mtime: the part may come from another 4_clean, so --check stops."""
    _run_all_tasks(root)
    source = root / "reactions" / "4_clean" / "part-00000.parquet"
    stat = source.stat()
    os.utime(source, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10**9))
    with pytest.raises(ValueError, match="4_clean"):
        _check(root)
    assert not _check_report(root).exists()


def test_check_fails_when_a_hash_is_in_both_matched_and_rejected(root: Path) -> None:
    """hash-amide matched in part 0 and also listed as rejected: each hash is in one table only."""
    _run_all_tasks(root)
    twice = pa.table(
        {"record_id": ["hash-amide"], "reason": ["no_class"]},
        schema=pq.read_schema(_part(root, 0, ".rejected.parquet")),
    )
    pq.write_table(twice, _part(root, 0, ".rejected.parquet"))
    with pytest.raises(ValueError):
        _check(root)
    assert not _check_report(root).exists()


def test_check_fails_when_a_hash_is_in_neither_table(root: Path) -> None:
    """hash-lactam's reject row is gone: the tables no longer cover 4_clean."""
    _run_all_tasks(root)
    empty = pq.read_schema(_part(root, 1, ".rejected.parquet")).empty_table()
    pq.write_table(empty, _part(root, 1, ".rejected.parquet"))
    with pytest.raises(ValueError):
        _check(root)
    assert not _check_report(root).exists()


def test_failed_check_removes_the_previous_report(root: Path) -> None:
    """A success report from an earlier --check must not outlive a failed one."""
    _run_all_tasks(root)
    _check(root)
    assert _check_report(root).exists()
    for path in _folder(root).glob("part-00001*"):
        path.unlink()
    with pytest.raises(ValueError):
        _check(root)
    assert not _check_report(root).exists()


# --- Stricter check (decided after two reviews, 2026-11-23) -------------------------------------


@pytest.mark.parametrize("damage", ["missing", "n_parts", "rows_out", "lost_part"])
def test_check_needs_the_stage_4_report_to_agree_with_the_parts(
    root: Path, damage: str
) -> None:
    """4_clean.report.json is required; its n_parts and rows_out must equal the 4_clean parts.

    "lost_part": 4_clean part 1 and 5_classified part 1 are both gone, so the hashes of the
    remaining parts cover each other, but the stage-4 report still says two parts and four rows.
    """
    _run_all_tasks(root)
    if damage == "missing":
        (root / "reactions" / "4_clean.report.json").unlink()
    elif damage == "n_parts":
        _stage4_report(root, {"n_parts": 3, "rows_out": 4})
    elif damage == "rows_out":
        _stage4_report(root, {"n_parts": 2, "rows_out": 5})
    else:
        for folder in (root / "reactions" / "4_clean", _folder(root)):
            for path in folder.glob("part-00001*"):
                path.unlink()
    with pytest.raises(ValueError, match="4_clean"):
        _check(root)
    assert not _check_report(root).exists()


def test_check_fails_when_a_5_classified_part_has_no_4_clean_part(root: Path) -> None:
    """part-00002 in 5_classified, copied from part 0, belongs to no 4_clean part."""
    _run_all_tasks(root)
    for suffix in (".parquet", ".rejected.parquet", ".report.json"):
        shutil.copy(_part(root, 0, suffix), _part(root, 2, suffix))
    with pytest.raises(ValueError):
        _check(root)
    assert not _check_report(root).exists()


def test_check_fails_when_a_part_differs_from_what_its_report_recorded(
    root: Path,
) -> None:
    """The amide row of hash-both is cut from part 1 and the file rewritten: the hash is still
    matched, so only the report (rows_out, file identity) can tell."""
    _run_all_tasks(root)
    table = pq.read_table(_part(root, 1))
    kept = table.filter(
        pa.array(
            [
                not (key == "hash-both" and name == "amide_coupling")
                for key, name in zip(
                    table["rsmi_hash"].to_pylist(),
                    table["class"].to_pylist(),
                    strict=True,
                )
            ]
        )
    )
    assert kept.num_rows == table.num_rows - 1
    pq.write_table(kept, _part(root, 1))
    with pytest.raises(ValueError, match="report"):
        _check(root)
    assert not _check_report(root).exists()


def test_check_fails_when_the_hashes_of_two_parts_are_swapped(
    root: Path, tmp_path_factory: pytest.TempPathFactory
) -> None:
    """Part 0's files hold the reactions of 4_clean part 1 and the other way round.

    The swapped parts are the real output of a run on a 4_clean with its parts exchanged, so each
    part is self-consistent; only the stage-4 identity in each report is refreshed to the real
    4_clean part. Together the parts still cover every hash once, but each must cover its own part.
    """
    swapped = tmp_path_factory.mktemp("swapped")
    _write_4_clean(swapped, PART_ROWS[::-1])
    _run_all_tasks(swapped)
    _folder(root).mkdir()
    for task in (0, 1):
        for suffix in (".parquet", ".rejected.parquet", ".report.json"):
            shutil.copy(_part(swapped, task, suffix), _part(root, task, suffix))
        report = json.loads(_part(root, task, ".report.json").read_text())
        report["stage4"] = file_identity(
            root / "reactions" / "4_clean" / f"part-{task:05d}.parquet"
        )
        _part(root, task, ".report.json").write_text(json.dumps(report))
    with pytest.raises(ValueError):
        _check(root)
    assert not _check_report(root).exists()


def _change_4_clean_part(root: Path) -> None:
    source = root / "reactions" / "4_clean" / "part-00000.parquet"
    stat = source.stat()
    os.utime(source, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10**9))


def _change_class_copy(copy: Path) -> None:
    copy.write_text(copy.read_text() + "\n# edited during the run\n")


@pytest.mark.parametrize("changed", ["4_clean_part", "class_file"])
def test_input_that_changes_during_classification_stops_the_task(
    root: Path,
    tmp_path_factory: pytest.TempPathFactory,
    monkeypatch: pytest.MonkeyPatch,
    changed: str,
) -> None:
    """The report would name an identity the output was not made from: ValueError, no report."""
    configs = tmp_path_factory.mktemp("classes")
    amide, bh = (
        shutil.copy(path, configs / path.name) for path in (AMIDE_YAML, BH_YAML)
    )
    original = classify.classify_table

    def classify_then_change(*args: Any, **kwargs: Any) -> Any:
        result = original(*args, **kwargs)
        if changed == "4_clean_part":
            _change_4_clean_part(root)
        else:
            _change_class_copy(Path(bh))
        return result

    monkeypatch.setattr(classify, "classify_table", classify_then_change)
    with pytest.raises(ValueError):
        _task(root, 0, Path(amide), Path(bh))
    assert not _part(root, 0, ".report.json").exists()


def test_orphan_report_is_deleted_before_the_retry_publishes_a_part(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Part parquet gone, old report left: the retry removes the old report and rejected file
    first, so a kill right after the parquet is published leaves no report and the next retry
    runs instead of raising FileExistsError."""
    _task(root, 0)
    kept = _part(root, 0).read_bytes()
    _part(root, 0).unlink()
    _part(root, 0, ".rejected.parquet").write_bytes(b"stale")
    original = classify.write_report

    def killed(*args: Any, **kwargs: Any) -> None:
        raise RuntimeError("killed after the part was published")

    monkeypatch.setattr(classify, "write_report", killed)
    with pytest.raises(RuntimeError, match="killed"):
        _task(root, 0)
    assert _part(root, 0).exists()
    assert not _part(root, 0, ".report.json").exists()
    monkeypatch.setattr(classify, "write_report", original)
    _task(root, 0)
    assert _part(root, 0, ".report.json").exists()
    assert _part(root, 0).read_bytes() == kept
    assert pq.read_table(_part(root, 0, ".rejected.parquet")).num_rows == 0


@pytest.mark.parametrize("flag", [["--check"], ["--task", "0"]])
def test_source_with_a_literature_flag_stops_and_writes_nothing(
    tmp_path: Path, flag: list[str]
) -> None:
    """``classify.py orderly ROOT --check`` is a mistake (it would silently run source mode)."""
    folder = tmp_path / "orderly"
    folder.mkdir()
    cleaned = pa.table(
        {
            "record_id": ["orderly:1"],
            "licence": ["open"],
            "clean_rsmi": [AMIDE_ONLY],
            "n_reactants": [2],
            "n_products": [1],
            "n_dynamic_bonds": [2],
        }
    )
    pq.write_table(cleaned, folder / "4_clean.parquet")
    before = {path for path in tmp_path.rglob("*")}
    with pytest.raises(SystemExit):
        classify.main(["orderly", str(tmp_path), *flag, "--classes", str(AMIDE_YAML)])
    assert {path for path in tmp_path.rglob("*")} == before


def test_default_class_discovery_ignores_a_hidden_appledouble_file(
    root: Path,
    tmp_path_factory: pytest.TempPathFactory,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """macOS leaves ``._buchwald_hartwig.yml`` (binary) next to a copied YAML; it is no class file."""
    work = tmp_path_factory.mktemp("repo_copy")
    folder = work / "configs" / "classes"
    folder.mkdir(parents=True)
    for path in (AMIDE_YAML, BH_YAML):
        shutil.copy(path, folder / path.name)
    (folder / "._buchwald_hartwig.yml").write_bytes(b"\x00\x05\x16\x07\xff\xfe\x80")
    monkeypatch.chdir(work)
    classify.main(["--reactions", str(root), "--task", "0"])
    report = json.loads(_part(root, 0, ".report.json").read_text())
    assert sorted(Path(name).name for name in report["configs"]) == [
        "amide_coupling.yml",
        "buchwald_hartwig.yml",
    ]


# --- The old mode stays ------------------------------------------------------------------------


def test_source_mode_still_writes_the_single_files(tmp_path: Path) -> None:
    """``SOURCE ROOT``: record_id and licence layout, graph_status included, one 5_classified file."""
    folder = tmp_path / "orderly"
    folder.mkdir()
    cleaned = pa.table(
        {
            "record_id": ["orderly:1"],
            "licence": ["open"],
            "clean_rsmi": [AMIDE_ONLY],
            "n_reactants": [2],
            "n_products": [1],
            "n_dynamic_bonds": [2],
        }
    )
    pq.write_table(cleaned, folder / "4_clean.parquet")
    classify.main(["orderly", str(tmp_path), "--classes", str(AMIDE_YAML)])
    table = pq.read_table(folder / "5_classified.parquet")
    assert table["record_id"].to_pylist() == ["orderly:1"]
    assert table["graph_status"].to_pylist() == ["confirmed"]

"""Tests for stage 6 in parts: ``scripts/standardise.py --reactions ROOT --task I`` and ``--check``.

Rule of 2026-11-24 (docs/design/methods.md): task I standardises
``reactions/5_classified/part-IIIII`` into ``reactions/6_standardised/part-IIIII.{parquet,
rejected.parquet,report.json}`` with the safeguards of stages 4 and 5. A row whose substrate or
product cannot be standardised goes to the rejected table with its reason and its ``rsmi_hash``
and the stage continues (399 amide and 7,516 BH rows in the full corpus); the id is ``rsmi_hash``;
``graph_status`` and ``clean_rsmi`` pass through; the column ``reagent_elements`` reads the raw
reagent side; the standardiser follows the class YAML's ``std_version``.
Input is built by hand: five classified rows in two parts, no corpus data. Pinned names (the
design doc does not give them): the rejected table has ``rsmi_hash`` and ``reason``; a reason is
``<role>_<reason>`` with role ``substrate_a``, ``substrate_b`` or ``product`` (first failing role).
"""

import json
import shutil
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import standardise

from platepu.classify.engine import CLASSIFIED_SCHEMA

ROOT = Path(__file__).parents[1]
AMIDE_YAML = ROOT / "configs" / "classes" / "amide_coupling.yml"
BH_YAML = ROOT / "configs" / "classes" / "buchwald_hartwig.yml"
CONFIG = ROOT / "configs" / "standardise.yml"
COLUMNS = [
    *["rsmi_hash", "class", "substrate_a", "substrate_b"],
    *["n_reactants", "n_products", "n_dynamic_bonds", "clean_rsmi", "graph_status"],
]

# (hash, class, substrate_a, substrate_b, clean_rsmi, graph_status)
AMIDE_OK = (
    "h-amide-ok", "amide_coupling", "CC(=O)O", "CN",
    "CC(=O)O.CN>CN(C)C=O>CNC(C)=O", "confirmed",
)  # fmt: skip
# Acid with a dummy atom: parses, but has no InChIKey.
AMIDE_DUMMY = (
    "h-amide-dummy", "amide_coupling", "*C(=O)O", "CN",
    "*C(=O)O.CN>>*C(=O)NC", "confirmed",
)  # fmt: skip
# Bromobenzene + methylamine, trimethylphosphine->Pd as the agent (dative bond in the agent field).
BH_PD_DATIVE = (
    "h-bh-pd", "buchwald_hartwig", "Brc1ccccc1", "CN",
    "Brc1ccccc1.CN>CP(C)C->[Pd].CN(C)C=O>CNc1ccccc1", "exact",
)  # fmt: skip
# Propylamine sold as its hydrochloride ([H+].[Cl-]): v2 must return the free base, which only
# happens when the YAML's counter_ions reach the standardiser (the wiring pin).
BH_SALT = (
    "h-bh-salt", "buchwald_hartwig", "Brc1ccccc1", "CCCN.[H+].[Cl-]",
    "Brc1ccccc1.CCCN.[H+].[Cl-]>[Pd]>CCCNc1ccccc1", "exact",
)  # fmt: skip
# The product is written with a second carbon-bearing molecule after a ".".
BH_PRODUCT_WITH_DOT = (
    "h-bh-dot", "buchwald_hartwig", "Brc1ccccc1", "CN",
    "Brc1ccccc1.CN>[Pd]>CNc1ccccc1.CCO", "exact",
)  # fmt: skip
# One reagent cannot be parsed: the row stays, reagent_elements and condition_key are null.
BH_UNREADABLE_REAGENT = (
    "h-bh-unreadable", "buchwald_hartwig", "Brc1ccccc1", "CN",
    "Brc1ccccc1.CN>[Pd].C(=O>CNc1ccccc1", "exact",
)  # fmt: skip
PART_ROWS = [
    [AMIDE_OK, AMIDE_DUMMY],
    [BH_PD_DATIVE, BH_PRODUCT_WITH_DOT, BH_UNREADABLE_REAGENT, BH_SALT],
]


def _write_5_classified(root: Path, part_rows: Any = PART_ROWS) -> None:
    """Hash-keyed ``5_classified`` parts and the stage-5 report that ``--check`` requires."""
    folder = root / "reactions" / "5_classified"
    folder.mkdir(parents=True)
    for task, rows in enumerate(part_rows):
        columns: dict[str, list[Any]] = {name: [] for name in COLUMNS}
        for key, name, a, b, rsmi, status in rows:
            values = (key, name, a, b, 2, 1, 2, rsmi, status)
            for column, value in zip(COLUMNS, values, strict=True):
                columns[column].append(value)
        table = pa.table(columns, schema=CLASSIFIED_SCHEMA)
        pq.write_table(table, folder / f"part-{task:05d}.parquet")
    n_rows = sum(len(rows) for rows in part_rows)
    report = {"n_parts": len(part_rows), "rows_out": n_rows}
    (root / "reactions" / "5_classified.report.json").write_text(json.dumps(report))


def _task(root: Path, task: int, *classes: Path) -> None:
    given = classes or (AMIDE_YAML, BH_YAML)
    standardise.main(
        ["--reactions", str(root), "--task", str(task), "--config", str(CONFIG)]
        + ["--classes", *[str(path) for path in given]]
    )


def _check(root: Path) -> None:
    standardise.main(["--reactions", str(root), "--check"])


def _folder(root: Path) -> Path:
    return root / "reactions" / "6_standardised"


def _part(root: Path, task: int, suffix: str = ".parquet") -> Path:
    return _folder(root) / f"part-{task:05d}{suffix}"


def _rows(root: Path, task: int) -> dict[str, dict[str, Any]]:
    return {r["rsmi_hash"]: r for r in pq.read_table(_part(root, task)).to_pylist()}


@pytest.fixture
def root(tmp_path: Path) -> Path:
    _write_5_classified(tmp_path)
    return tmp_path


# --- A row that cannot be standardised is a reject, not a stop ---------------------------------


def test_dummy_atom_acid_is_rejected_under_its_hash_and_the_stage_continues(
    root: Path,
) -> None:
    """The amide row with ``*C(=O)O`` has no InChIKey: it is rejected, the next row is written."""
    _task(root, 0)
    assert list(_rows(root, 0)) == ["h-amide-ok"]
    rejected = pq.read_table(_part(root, 0, ".rejected.parquet")).to_pylist()
    assert [(r["rsmi_hash"], r["reason"]) for r in rejected] == [
        ("h-amide-dummy", "substrate_a_no_inchikey+product_no_inchikey")
    ]


def test_bh_product_written_with_a_dot_is_rejected_as_fragment_ambiguous(
    root: Path,
) -> None:
    """Product ``CNc1ccccc1.CCO``: two carbon-bearing fragments, so no product to standardise."""
    _task(root, 1)
    assert "h-bh-dot" not in _rows(root, 1)
    rejected = pq.read_table(_part(root, 1, ".rejected.parquet")).to_pylist()
    assert [(r["rsmi_hash"], r["reason"]) for r in rejected] == [
        ("h-bh-dot", "product_fragment_ambiguous")
    ]


def test_rows_in_equal_rows_out_plus_rejected_in_the_part_report(root: Path) -> None:
    """Part 1: four rows in, three out, one rejected by reason; the configs are hashed."""
    _task(root, 1)
    report = json.loads(_part(root, 1, ".report.json").read_text())
    assert report["rows_in"] == 4
    assert report["rows_out"] == 3
    assert report["rejected"] == {"product_fragment_ambiguous": 1}
    assert report["rows_in"] == report["rows_out"] + sum(report["rejected"].values())
    assert set(report["configs"]) == {str(CONFIG), str(AMIDE_YAML), str(BH_YAML)}


def test_task_writes_its_three_files(root: Path) -> None:
    _task(root, 0)
    assert sorted(p.name for p in _folder(root).iterdir() if p.suffix != ".lock") == [
        "part-00000.parquet",
        "part-00000.rejected.parquet",
        "part-00000.report.json",
    ]


def test_finished_part_stops_and_changes_nothing(root: Path) -> None:
    _task(root, 0)
    before = {p.name: p.read_bytes() for p in _folder(root).iterdir()}
    with pytest.raises(FileExistsError):
        _task(root, 0)
    assert {p.name: p.read_bytes() for p in _folder(root).iterdir()} == before


# --- The id and the carried columns ------------------------------------------------------------


def test_stage_6_table_is_keyed_by_rsmi_hash_without_record_id_or_licence(
    root: Path,
) -> None:
    """reactions/5_classified has neither column; stage 6 must not ask for them."""
    _task(root, 0)
    names = pq.read_table(_part(root, 0)).schema.names
    assert names[0] == "rsmi_hash"
    assert "record_id" not in names and "licence" not in names
    assert {"graph_status", "clean_rsmi", "reagent_elements", "std_version"} <= set(
        names
    )


def test_graph_status_and_clean_rsmi_pass_through_unchanged(root: Path) -> None:
    """Stage 7 gates on them: BH 'exact' and amide 'confirmed' arrive as classified."""
    _task(root, 0)
    _task(root, 1)
    amide, bh = _rows(root, 0)["h-amide-ok"], _rows(root, 1)["h-bh-pd"]
    assert (amide["graph_status"], amide["clean_rsmi"]) == (AMIDE_OK[5], AMIDE_OK[4])
    assert (bh["graph_status"], bh["clean_rsmi"]) == (BH_PD_DATIVE[5], BH_PD_DATIVE[4])


# --- reagent_elements in the table -------------------------------------------------------------


def test_dative_pd_row_keeps_pd_in_the_elements_though_its_condition_key_is_null(
    root: Path,
) -> None:
    """The 4,714-row case in miniature: the key is null (dative Pd has no InChIKey), Pd is found."""
    _task(root, 1)
    row = _rows(root, 1)["h-bh-pd"]
    assert row["condition_key"] is None
    assert row["reagent_elements"] == ["C", "N", "O", "P", "Pd"]


def test_unreadable_reagent_keeps_the_row_with_null_elements_and_null_key(
    root: Path,
) -> None:
    """Unreadable reagents are not a reject: the substrates are fine; stage 7 fails closed on null."""
    _task(root, 1)
    row = _rows(root, 1)["h-bh-unreadable"]
    assert row["reagent_elements"] is None
    assert row["condition_key"] is None


# --- std_version follows the class YAML --------------------------------------------------------


def test_every_row_carries_the_std_version_of_its_class(root: Path) -> None:
    """Amide rows: the default molecule policy, ``2`` of standardise.yml; BH rows: bh-mol-v2."""
    _task(root, 0)
    _task(root, 1)
    assert _rows(root, 0)["h-amide-ok"]["std_version"] == "2"
    assert {r["std_version"] for r in _rows(root, 1).values()} == {"bh-mol-v2"}


@pytest.mark.parametrize("version", ["bh-mol-v9", "bh-mol-x1"])
def test_unknown_std_version_in_a_class_yaml_stops_the_task(
    root: Path, tmp_path_factory: pytest.TempPathFactory, version: str
) -> None:
    """No guessing: a BH YAML naming a version nothing implements raises, and no output part
    appears."""
    odd = tmp_path_factory.mktemp("classes") / "buchwald_hartwig.yml"
    odd.write_text(BH_YAML.read_text().replace("bh-mol-v2", version))
    assert version in odd.read_text()
    with pytest.raises(ValueError, match=version):
        _task(root, 1, AMIDE_YAML, odd)
    assert not _part(root, 1).exists()


# --- The check ---------------------------------------------------------------------------------


def test_check_passes_and_sums_rows_in_out_and_rejected(root: Path) -> None:
    _task(root, 0)
    _task(root, 1)
    _check(root)
    report = json.loads((root / "reactions" / "6_standardised.report.json").read_text())
    assert report["rows_in"] == 6
    assert report["rows_out"] == 4
    assert report["rejected"] == {
        "substrate_a_no_inchikey+product_no_inchikey": 1,
        "product_fragment_ambiguous": 1,
    }
    assert report["rows_in"] == report["rows_out"] + sum(report["rejected"].values())


def test_check_report_lists_the_parts_it_approved(root: Path) -> None:
    """Stage 7a compares the folder with this list, so a part lost later is named, not missed."""
    _task(root, 0)
    _task(root, 1)
    _check(root)
    report = json.loads((root / "reactions" / "6_standardised.report.json").read_text())
    assert report["parts"] == ["part-00000.parquet", "part-00001.parquet"]


def test_check_fails_when_a_part_is_missing(root: Path) -> None:
    _task(root, 0)
    with pytest.raises(ValueError):
        _check(root)
    assert not (root / "reactions" / "6_standardised.report.json").exists()


def test_check_fails_when_a_rejected_row_is_removed(root: Path) -> None:
    """Rows in do not equal rows out plus rejected: a row went missing."""
    _task(root, 0)
    _task(root, 1)
    empty = pq.read_schema(_part(root, 0, ".rejected.parquet")).empty_table()
    pq.write_table(empty, _part(root, 0, ".rejected.parquet"))
    with pytest.raises(ValueError):
        _check(root)


def test_check_fails_when_a_row_carries_another_class_than_its_stage_5_row(
    root: Path,
) -> None:
    """The same hashes in the same numbers, but one written under the other class: a class row
    standing in for another would pass a check on hashes alone."""
    _task(root, 0)
    _task(root, 1)
    kept = pq.read_table(_part(root, 0))
    swapped = kept.set_column(
        kept.schema.get_field_index("class"),
        "class",
        pa.array(["buchwald_hartwig"] * kept.num_rows, type=pa.string()),
    )
    pq.write_table(swapped, _part(root, 0))
    # Re-recorded, as a task whose code wrote the wrong class would have recorded it.
    report = json.loads(_part(root, 0, ".report.json").read_text(encoding="utf-8"))
    report["outputs"] = standardise._output_identity(_part(root, 0))
    _part(root, 0, ".report.json").write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="same reactions"):
        _check(root)


def test_check_fails_when_parts_ran_with_different_class_configs(
    root: Path, tmp_path_factory: pytest.TempPathFactory
) -> None:
    modified = tmp_path_factory.mktemp("configs") / "buchwald_hartwig.yml"
    shutil.copy(BH_YAML, modified)
    modified.write_text(modified.read_text() + "\n# edited\n")
    _task(root, 0)
    _task(root, 1, AMIDE_YAML, modified)
    with pytest.raises(ValueError, match="config"):
        _check(root)


def test_every_failing_role_is_in_the_reject_reason_and_the_class_is_recorded(
    root: Path,
) -> None:
    """The dummy-atom acid fails as substrate_a and as product; both are named, joined with ``+``,
    and the rejected table says which class the row was."""
    _task(root, 0)
    (row,) = pq.read_table(_part(root, 0, ".rejected.parquet")).to_pylist()
    assert row["class"] == "amide_coupling"
    assert row["reason"].split("+") == [
        "substrate_a_no_inchikey",
        "product_no_inchikey",
    ]


def test_amine_hydrochloride_substrate_reaches_the_table_as_the_free_base(
    root: Path,
) -> None:
    """Wiring pin: YAML counter_ions -> load_class -> ClassRule -> BHStandardiser. Without the
    allowlist reaching the standardiser the row would be rejected as substrate_b_fragment_ambiguous."""
    _task(root, 1)
    row = _rows(root, 1)["h-bh-salt"]
    assert row["substrate_b"] == "CCCN"
    assert row["std_version"] == "bh-mol-v2"


def test_bh_row_with_an_unparsable_product_is_rejected_not_a_crash(
    tmp_path: Path,
) -> None:
    """Product ``C(=O`` in a BH row (7,516 BH rows fail in the corpus): rejected as unparsable."""
    row = (
        "h-bh-bad",
        "buchwald_hartwig",
        "Brc1ccccc1",
        "CN",
        "Brc1ccccc1.CN>[Pd]>C(=O",
        "exact",
    )
    _write_5_classified(tmp_path, [[row]])
    _task(tmp_path, 0)
    (rejected,) = pq.read_table(_part(tmp_path, 0, ".rejected.parquet")).to_pylist()
    assert (rejected["rsmi_hash"], rejected["reason"]) == (
        "h-bh-bad",
        "product_unparsable",
    )


def test_a_part_whose_kept_and_rejected_tables_are_both_empty_matches_an_empty_source(
    tmp_path: Path,
) -> None:
    empty = pa.table(
        {"rsmi_hash": pa.array([], pa.string()), "class": pa.array([], pa.string())}
    )
    for name in ("part.parquet", "part.rejected.parquet", "source.parquet"):
        pq.write_table(empty, tmp_path / name)
    standardise._same_multiset(tmp_path / "part.parquet", tmp_path / "source.parquet")


def test_a_row_without_a_hash_is_refused_by_the_check(tmp_path: Path) -> None:
    """(null, A) and (null, B) would both join to null and count as one key."""
    table = pa.table(
        {"rsmi_hash": pa.array([None], pa.string()), "class": ["amide_coupling"]}
    )
    pq.write_table(table, tmp_path / "part.parquet")
    with pytest.raises(ValueError, match="without rsmi_hash or class"):
        standardise._keys(tmp_path / "part.parquet")

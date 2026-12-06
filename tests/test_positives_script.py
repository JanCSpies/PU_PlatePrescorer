"""Tests for scripts/positives.py on a hand-written stage-6 parts layout in a tmp root.

Rule agreed with Luka on 2026-11-27 (rebuild.md, "Stage 7a at full scale"): the script reads
``ROOT/reactions/6_standardised/part-*.parquet`` (not ``*.rejected.parquet``), keeps the rows of one
class, joins each given source's ``2_rsmi`` (record_id, rsmi_hash, licence) and ``1_records``
(record_id, source, yield_pct, year, source_document), and writes only
``ROOT/positives/<class>/``. No private folder (ADR 040). Rows are synthetic: three amide hashes and
one Buchwald-Hartwig hash, two sources. Since 2026-12-06 the test benchmark's label table is found by
the script itself (``configs/benchmarks/`` names it, ``ROOT/private/benchmarks/<name>/labels.parquet``
holds it): ``_benchmark`` writes an invented one with the key columns and ``std_version`` only, and
only literature sources (``platepu.ingest.LITERATURE_SOURCES``) may be read.

- h-ab    A + B   orderly:1 (80 %), uspto:1 (30 %)        -> positive, 2 records
- h-ef    E + F   orderly:2 (5 %)                          -> known negative
- h-cd    C + D   orderly:3 (75 %), 4 dynamic bonds        -> structural reject, reported unlabeled
- h-bh    bromobenzene + methylamine, Pd, orderly:4 (80 %), its source_document a DOI -> positive
"""

import json
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from positives import main as positives

from platepu.ingest import LITERATURE_SOURCES
from platepu.io import sha256
from platepu.positives.build import load_positives_config
from platepu.positives.join import check_roster
from platepu.standardise.molecule import load_std_config, standardize

ROOT = Path(__file__).parents[1]
STD = load_std_config(ROOT / "configs" / "standardise.yml")
A, B, C, D = "CC(=O)O", "NCc1ccccc1", "OC(=O)c1ccccc1", "CNC"
E, F = "OC(=O)CC1CC1", "NC1CCCC1"
NEVES = "10.1038/S43588-026-01017-6|stem"


def _stage6_row(
    rsmi_hash: str, cls: str, a: str, b: str, dyn: int = 2, elements: Any = ()
) -> dict[str, Any]:
    """One stage-6 row with keys computed like stage 6."""
    sub_a, sub_b = standardize(a, "substrate", STD), standardize(b, "substrate", STD)
    return {
        "rsmi_hash": rsmi_hash,
        "class": cls,
        "substrate_a": sub_a.smiles,
        "key_a_stereo": sub_a.key_stereo,
        "key_a_flat": sub_a.key_flat,
        "substrate_b": sub_b.smiles,
        "key_b_stereo": sub_b.key_stereo,
        "key_b_flat": sub_b.key_flat,
        "product": "CNC(C)=O",
        "condition_key": ["CCO"],
        "reagent_elements": list(elements),
        "n_reactants": 2,
        "n_products": 1,
        "n_dynamic_bonds": dyn,
        "graph_status": "confirmed",
        "std_version": STD.std_version,
    }


HATU_FAMILY = "HATU_DIPEA_DMF"
AMIDE_YAML = ROOT / "configs" / "classes" / "amide_coupling.yml"


def _in_hatu_family(row: dict[str, Any]) -> dict[str, Any]:
    """The stage-6 row with the condition key of the amide class's one family."""
    members = load_positives_config(AMIDE_YAML, STD).families[HATU_FAMILY]
    return {**row, "condition_key": sorted(members)}


STAGE6_NO_FAMILY = [
    [
        _stage6_row("h-ab", "amide_coupling", A, B),
        _stage6_row("h-ef", "amide_coupling", E, F),
    ],
    [
        _stage6_row("h-cd", "amide_coupling", C, D, dyn=4),
        _stage6_row("h-bh", "buchwald_hartwig", "Brc1ccccc1", "CN", elements=["Pd"]),
    ],
]
# The same rows with the one positive under the amide class's one declared condition family. Since
# 2026-12-04 stage 7a refuses a declared family that matched no pair, so the fixture every ordinary
# run uses has to exercise HATU_DIPEA_DMF; the lists above keep a run that does not.
STAGE6_PARTS = [
    [_in_hatu_family(STAGE6_NO_FAMILY[0][0]), STAGE6_NO_FAMILY[0][1]],
    STAGE6_NO_FAMILY[1],
]
# source -> (record_id, rsmi_hash, yield_pct, year, source_document)
RECORDS = {
    "orderly": [
        ("orderly:1", "h-ab", 80.0, 2010, "US20010000039A1"),
        ("orderly:2", "h-ef", 5.0, 2011, "US20010000040A1"),
        ("orderly:3", "h-cd", 75.0, 2012, "US20010000041A1"),
        ("orderly:4", "h-bh", 80.0, 2013, NEVES),
    ],
    "uspto_grants": [("uspto:1", "h-ab", 30.0, 2005, "US20050000001A1")],
}


def _write_source(root: Path, source: str, records: list[tuple[Any, ...]]) -> None:
    folder = root / source
    folder.mkdir(parents=True)
    ids, hashes, yields, years, documents = zip(*records, strict=True)
    pd.DataFrame({"record_id": ids, "rsmi_hash": hashes, "licence": "open"}).to_parquet(
        folder / "2_rsmi.parquet"
    )
    pd.DataFrame(
        {
            "record_id": ids,
            "source": source,
            "yield_pct": yields,
            "year": years,
            "source_document": documents,
        }
    ).to_parquet(folder / "1_records.parquet")


def _build(
    root: Path,
    parts: list[list[dict[str, Any]]] = STAGE6_PARTS,
    records: dict[str, list[tuple[Any, ...]]] = RECORDS,
    roster: list[str] | None = ["uspto_grants"],  # noqa: B006
) -> None:
    """Stage-6 parts (plus a rejected table that must be ignored), both sources, the stage-3
    report whose ``sources`` is the roster every run must cover (None writes no report), and the
    Chemlex label table of the pair A + F (read only by a class that has a test benchmark)."""
    _benchmark(root, A, F)
    folder = root / "reactions" / "6_standardised"
    folder.mkdir(parents=True)
    if roster is not None:
        (root / "reactions" / "3_mapped.report.json").write_text(
            json.dumps({"sources": roster})
        )
    for task, rows in enumerate(parts):
        pd.DataFrame(rows).to_parquet(folder / f"part-{task:05d}.parquet")
    # What ``standardise.py --check`` leaves behind: the list of parts it approved.
    approved = [f"part-{task:05d}.parquet" for task in range(len(parts))]
    (root / "reactions" / "6_standardised.report.json").write_text(
        json.dumps({"parts": approved})
    )
    pd.DataFrame(
        {"rsmi_hash": ["h-junk"], "reason": ["substrate_a_no_inchikey"]}
    ).to_parquet(folder / "part-00000.rejected.parquet")
    for source, rows in records.items():
        _write_source(root, source, rows)


def _benchmark(root: Path, a: str, b: str, std_version: str = STD.std_version) -> Path:
    """The invented Chemlex label table of one pair, where the script looks for it."""
    path = root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {
            "key_a_flat": [standardize(a, "substrate", STD).key_flat],
            "key_b_flat": [standardize(b, "substrate", STD).key_flat],
            "std_version": [std_version],
        }
    ).to_parquet(path)
    return path


def _run(
    root: Path,
    name: str,
    *sources: str,
    retired: tuple[str, ...] = (),
) -> Path:
    """Run the script; the benchmark labels are never passed, the script finds them itself."""
    positives(
        [name, str(root), "--sources", *(sources or ("orderly", "uspto_grants"))]
        + (["--retired", *retired] if retired else [])
    )
    return root / "positives" / name


def _report(out: Path) -> dict[str, Any]:
    return json.loads((out / "positives.report.json").read_text(encoding="utf-8"))


@pytest.fixture
def amide_out(tmp_path: Path) -> Path:
    _build(tmp_path)
    return _run(tmp_path, "amide_coupling")


def test_amide_run_writes_the_four_files_and_no_private_folder(amide_out: Path) -> None:
    names = {path.name for path in amide_out.iterdir()}
    assert names == {
        "positives.parquet",
        "positives.rejected.parquet",
        "reported.parquet",
        "positives.report.json",
    }
    # The invented label table is the only file under private/: the script wrote nothing there.
    private = amide_out.parents[1] / "private"
    assert [path.name for path in private.rglob("*") if path.is_file()] == [
        "labels.parquet"
    ]


def test_amide_run_counts_match_rows_times_records(amide_out: Path) -> None:
    """Three amide hashes join four records; the BH hash and the rejected part are not read."""
    report = _report(amide_out)
    assert report["stage"] == "positives"
    assert report["class"] == "amide_coupling"
    assert (report["rows_in"], report["stage6_rows"]) == (4, 3)
    assert report["rejected"] == {"dynamic_bonds": 1, "below_min_yield": 1}
    assert report["rejected_pairs"] == {"dynamic_bonds": 1, "below_min_yield": 1}
    assert report["p_records"] == 2  # orderly:1 and uspto:1 pass every filter


def test_amide_run_pairs_and_provenance(amide_out: Path) -> None:
    pairs = pd.read_parquet(amide_out / "positives.parquet")
    only = pairs.iloc[0]
    # The one pair is written twice: at the class width, and at the family its condition key is in.
    assert list(pairs["family"]) == ["all", HATU_FAMILY]
    assert (only["n_reports"], only["n_below_min"], only["n_sources"]) == (2, 0, 2)
    assert sorted(only["record_ids"]) == ["orderly:1", "uspto:1"]
    assert (only["first_year"], only["max_yield"], only["licence"]) == (
        2005,
        80.0,
        "open",
    )
    rejected = pd.read_parquet(amide_out / "positives.rejected.parquet")
    assert list(rejected.columns) == ["record_id", "rsmi_hash", "reason"]


def test_amide_run_reports_every_stage6_pair_with_its_label(amide_out: Path) -> None:
    reported = pd.read_parquet(amide_out / "reported.parquet")
    labels = dict(zip(reported["substrate_a"], reported["label"], strict=True))
    assert labels == {
        standardize(A, "substrate", STD).smiles: "positive",
        standardize(E, "substrate", STD).smiles: "negative",
        standardize(C, "substrate", STD).smiles: "unlabeled",
    }
    assert _report(amide_out)["reported_per_label"] == {
        "positive": 1,
        "negative": 1,
        "unlabeled": 1,
    }


def test_amide_report_sizes_leakage_and_removals(amide_out: Path) -> None:
    """The benchmark pair is A + F: the acid A and the amine F each occur, the pair does not."""
    report = _report(amide_out)
    assert report["pairs_per_family"] == {"all": 1, HATU_FAMILY: 1}
    assert set(report["sizes_by_yield_cutoff"]) == {
        "min_yield_0",
        "min_yield_10",
        "min_yield_20",
    }
    assert report["sizes_by_yield_cutoff"] == {
        # A + B and the 5 % pair E + F; C + D fails dynamic_bonds. A + B is the HATU pair.
        "min_yield_0": {"all": 2, HATU_FAMILY: 1},
        "min_yield_10": {"all": 1, HATU_FAMILY: 1},
        "min_yield_20": {"all": 1, HATU_FAMILY: 1},
    }
    assert report["substrates_removed_by_groups"] == {"a": 0, "b": 0}
    assert report["leak_substrates_a"] == 1
    assert report["leak_substrates_b"] == 0  # F's only pair, E + F, is not in P
    assert (report["leak_pairs_one_side"], report["leak_pairs_both_sides"]) == (1, 0)


def test_amide_positives_carry_no_leak_columns(amide_out: Path) -> None:
    """ADR 010: the open table holds no benchmark-derived column; the report keeps the counts."""
    table = pd.read_parquet(amide_out / "positives.parquet")
    assert not {c for c in table.columns if c.startswith("leak_")}


def test_bh_run_keeps_a_record_whose_source_document_is_a_doi(tmp_path: Path) -> None:
    """The DOI guard of ADR 041 point 5 was removed on 2026-12-05: a DOI is no longer a reason.

    It never matched a training source after the journals went, and with the BH test set gone it
    protected nothing. The record is a plain positive now, and this pins that on purpose.
    """
    _build(tmp_path)
    out = _run(tmp_path, "buchwald_hartwig")
    report = _report(out)
    assert (report["rows_in"], report["stage6_rows"]) == (1, 1)
    assert report["rejected"] == {}
    assert report["p_records"] == 1
    assert "doi_removed" not in report
    assert list(pd.read_parquet(out / "positives.parquet")["family"]) == ["all"]
    assert list(pd.read_parquet(out / "reported.parquet")["label"]) == ["positive"]


def test_bh_dihalide_counts_in_substrates_removed_by_groups(tmp_path: Path) -> None:
    """1-bromo-4-iodobenzene fails multiple_groups: one distinct role-A substrate, none of role B."""
    parts = [
        [
            _stage6_row(
                "h-di", "buchwald_hartwig", "Brc1ccc(I)cc1", "CN", elements=["Pd"]
            )
        ]
    ]
    records = {
        "orderly": [("orderly:9", "h-di", 80.0, 2014, "US20010000099A1")],
        "uspto_grants": [("uspto:9", "h-di", 80.0, 2014, "US20140000099A1")],
    }
    _build(tmp_path, parts, records)
    report = _report(_run(tmp_path, "buchwald_hartwig"))
    assert report["rejected"] == {"multiple_groups": 2}  # two records, one pair
    assert report["rejected_pairs"] == {"multiple_groups": 1}
    assert report["substrates_removed_by_groups"] == {"a": 1, "b": 0}


def test_stage6_hash_without_a_record_fails_loudly(tmp_path: Path) -> None:
    """Every stage-6 row came from some source: a hash with no record means a source is missing."""
    _build(tmp_path)
    with pytest.raises(ValueError, match="rsmi_hash|record|source"):
        _run(tmp_path, "amide_coupling", "uspto_grants")
    assert not (tmp_path / "positives").exists()


def test_amide_run_without_its_label_table_writes_nothing(tmp_path: Path) -> None:
    """The amide class has a test benchmark (Chemlex, ``configs/benchmarks/chemlex.yml``) but its
    label table is not on disk: the overlap cannot be counted, so no file is written.

    Which classes have a test set is read from those configs and not from the operator's word, so a
    missing table cannot look like "no overlap".
    """
    _build(tmp_path)
    (tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet").unlink()
    with pytest.raises(FileNotFoundError):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_the_benchmark_labels_flag_is_gone(tmp_path: Path) -> None:
    """A table handed in by hand could be any table; the script resolves the labels itself."""
    _build(tmp_path)
    with pytest.raises(SystemExit):
        positives(
            ["amide_coupling", str(tmp_path), "--sources", "orderly", "uspto_grants"]
            + ["--benchmark-labels", str(tmp_path / "private" / "x.parquet")]
        )
    assert not (tmp_path / "positives").exists()


def test_a_label_table_of_another_standardisation_is_refused(tmp_path: Path) -> None:
    """Keys of another std_version would not match any pair, and the overlap would read as 0."""
    _build(tmp_path)
    _benchmark(tmp_path, A, F, std_version="some_other_version")
    with pytest.raises(ValueError, match="some_other_version"):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_an_empty_label_table_is_refused(tmp_path: Path) -> None:
    _build(tmp_path)
    path = tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    pd.read_parquet(path).iloc[:0].to_parquet(path)
    with pytest.raises(ValueError, match="empty"):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_a_label_table_without_a_substrate_key_is_refused(tmp_path: Path) -> None:
    _build(tmp_path)
    path = tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    pd.read_parquet(path).drop(columns=["key_b_flat"]).to_parquet(path)
    with pytest.raises(ValueError, match="key_b_flat"):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_a_label_table_with_a_null_key_is_refused(tmp_path: Path) -> None:
    _build(tmp_path)
    path = tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    pd.read_parquet(path).assign(key_b_flat=[None]).to_parquet(path)
    with pytest.raises(ValueError, match="missing substrate keys"):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_bh_has_no_test_benchmark_so_no_label_table_is_read(tmp_path: Path) -> None:
    """Buchwald-Hartwig has none since 2026-12-05: its run needs no table, and a broken one
    lying in the root is not looked at."""
    _build(tmp_path)
    (tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet").write_bytes(
        b"x"
    )
    out = _run(tmp_path, "buchwald_hartwig")
    assert (out / "positives.parquet").exists()


def test_bh_report_names_no_benchmark_and_counts_no_overlap(tmp_path: Path) -> None:
    """A class with no test set reports an empty ``test_benchmarks`` and no leakage count at all.

    A 0 would read as "checked, none found". The absence of the keys, next to the empty list of
    test benchmarks, is what says the overlap was never checked -- the same choice the library
    stage makes with its empty ``labels``.
    """
    _build(tmp_path)
    report = _report(_run(tmp_path, "buchwald_hartwig"))
    assert report["test_benchmarks"] == []
    assert not {
        "leak_substrates_a",
        "leak_substrates_b",
        "leak_pairs_one_side",
        "leak_pairs_both_sides",
    } & set(report)


def test_the_report_names_the_test_benchmark_and_no_longer_the_label_files(
    amide_out: Path,
) -> None:
    report = _report(amide_out)
    assert report["test_benchmarks"] == ["chemlex"]
    assert "benchmark_labels" not in report


def test_the_report_vouches_for_the_positives_and_the_reported_table(
    amide_out: Path,
) -> None:
    """Stage S reads both tables and trusts these two hashes to say they are one run's."""
    report = _report(amide_out)
    assert report["table_sha256"] == sha256(amide_out / "positives.parquet")
    assert report["reported_sha256"] == sha256(amide_out / "reported.parquet")
    assert report["table_sha256"] != report["reported_sha256"]


def test_report_counts_distinct_records_and_pairs_not_rows(tmp_path: Path) -> None:
    """One hash holds two stage-6 rows (two pairs), both failing dynamic_bonds, joined to one record:
    one rejected record, two rejected pairs, and one rejected row for the (record, hash, reason)."""
    parts = [
        [
            _stage6_row("h-two", "amide_coupling", A, B, dyn=4),
            _stage6_row("h-two", "amide_coupling", E, F, dyn=4),
        ]
    ]
    records = {"uspto_grants": [("uspto:5", "h-two", 80.0, 2005, "US20050000005A1")]}
    _build(tmp_path, parts, records)
    out = _run(tmp_path, "amide_coupling", "uspto_grants")
    report = _report(out)
    assert report["rows_in"] == 2
    assert report["rejected"] == {"dynamic_bonds": 1}
    assert report["rejected_pairs"] == {"dynamic_bonds": 2}
    assert report["p_records"] == 0
    assert len(pd.read_parquet(out / "positives.rejected.parquet")) == 1


def test_record_of_a_selected_hash_missing_from_1_records_fails_loudly(
    tmp_path: Path,
) -> None:
    """2_rsmi knows orderly:99 but 1_records does not: a silent inner join would drop it."""
    _build(tmp_path)
    folder = tmp_path / "orderly"
    rsmi = pd.read_parquet(folder / "2_rsmi.parquet")
    extra = pd.DataFrame(
        {"record_id": ["orderly:99"], "rsmi_hash": ["h-ab"], "licence": ["open"]}
    )
    pd.concat([rsmi, extra]).to_parquet(folder / "2_rsmi.parquet")
    with pytest.raises(ValueError, match="1_records"):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_a_roster_source_missing_from_sources_fails_loudly(tmp_path: Path) -> None:
    """3_mapped.report.json lists uspto and chemlex; running orderly + uspto leaves chemlex out."""
    _build(tmp_path, roster=["uspto_grants", "chemlex"])
    with pytest.raises(ValueError, match="chemlex"):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_extra_sources_beyond_the_roster_are_allowed(tmp_path: Path) -> None:
    """The roster is uspto; orderly is an extra source, and the run is fine."""
    _build(tmp_path, roster=["uspto_grants"])
    _run(tmp_path, "amide_coupling")


def test_a_benchmark_named_as_a_source_is_refused(tmp_path: Path) -> None:
    """Chemlex has a ``1_records.parquet`` like any source; its conversions must never be yields.

    Stages 4 to 6 are keyed by the reaction hash alone, so a benchmark named in ``--sources``
    would join wherever a hash coincides and hand a measured outcome to P (found 2026-12-06).
    """
    _build(tmp_path)
    with pytest.raises(ValueError, match="not literature sources"):
        _run(tmp_path, "amide_coupling", "uspto_grants", "chemlex")
    assert not (tmp_path / "positives").exists()


@pytest.mark.parametrize("name", ["chemlex", "journals", "bh_hte", "orderlly", "uspto"])
def test_a_source_outside_the_literature_roster_is_refused(
    tmp_path: Path, name: str
) -> None:
    """A benchmark, a retired lane, a deleted adapter and a typo are all refused by name, even
    when stage 3's roster lists them."""
    _build(tmp_path, roster=["uspto_grants", name])
    with pytest.raises(ValueError, match=name):
        _run(tmp_path, "amide_coupling", "uspto_grants", name)
    assert not (tmp_path / "positives").exists()


def test_every_literature_source_is_accepted_by_the_roster_check(
    tmp_path: Path,
) -> None:
    (tmp_path / "reactions").mkdir()
    (tmp_path / "reactions" / "3_mapped.report.json").write_text(
        json.dumps({"sources": sorted(LITERATURE_SOURCES)})
    )
    check_roster(tmp_path, sorted(LITERATURE_SOURCES))


def test_a_retired_lane_still_on_disk_cannot_be_read_as_a_source(
    tmp_path: Path,
) -> None:
    """``journals`` has records on a root mapped before 2026-12-05; naming it as a source is refused
    where naming it as retired is the one honest way."""
    _retired_root(tmp_path)
    with pytest.raises(ValueError, match="journals"):
        _run(tmp_path, "amide_coupling", "orderly", "uspto_grants", "journals")
    assert not (tmp_path / "positives").exists()


def test_missing_stage3_report_fails_loudly(tmp_path: Path) -> None:
    _build(tmp_path, roster=None)
    with pytest.raises((ValueError, FileNotFoundError)):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_a_source_with_no_rows_does_not_crash(tmp_path: Path) -> None:
    """A source folder whose 2_rsmi and 1_records have zero rows adds nothing and breaks nothing."""
    _build(tmp_path, roster=["uspto_grants", "uspto_applications"])
    empty = tmp_path / "uspto_applications"
    empty.mkdir()
    pd.DataFrame({"record_id": [], "rsmi_hash": [], "licence": []}).to_parquet(
        empty / "2_rsmi.parquet"
    )
    pd.DataFrame(
        {
            "record_id": [],
            "source": [],
            "yield_pct": [],
            "year": [],
            "source_document": [],
        }
    ).to_parquet(empty / "1_records.parquet")
    out = _run(
        tmp_path,
        "amide_coupling",
        "orderly",
        "uspto_grants",
        "uspto_applications",
    )
    assert _report(out)["rows_in"] == 4


# --- a configured family with no pairs (2026-12-04) --------------------------------------------
#
# Survey 4.1: ``pairs_per_family`` was ``Counter(pairs["family"])``, so a family that matched nothing
# was absent from the report and a later run at that width selected no positives. All rows are
# hand-written.


def test_declared_family_with_no_pairs_is_reported_as_zero(tmp_path: Path) -> None:
    """STAGE6_NO_FAMILY has one amide pair at condition CCO, so HATU_DIPEA_DMF matches nothing.

    Decided 2026-12-04 (survey 4.1 and 4.9): zero is a true statement about this corpus, not a
    broken run, so stage 7a reports the number instead of refusing. Before, the family was absent
    from ``pairs_per_family`` and "declared but none here" could not be told from "never declared".
    Training on an empty selection is the hazard, and ``positives/width.at_width`` refuses that.
    """
    _build(tmp_path, STAGE6_NO_FAMILY)
    out = _run(tmp_path, "amide_coupling")
    assert _report(out)["pairs_per_family"] == {"all": 1, HATU_FAMILY: 0}


def test_positives_accepts_a_configured_family_with_pairs(tmp_path: Path) -> None:
    parts = [[_in_hatu_family(_stage6_row("h-ab", "amide_coupling", A, B))]]
    records = {"uspto_grants": [("uspto:1", "h-ab", 80.0, 2005, "US20050000001A1")]}
    _build(tmp_path, parts, records)
    out = _run(tmp_path, "amide_coupling", "uspto_grants")
    assert _report(out)["pairs_per_family"] == {"all": 1, HATU_FAMILY: 1}


def test_report_names_the_class_test_benchmarks_even_when_there_are_none(
    tmp_path: Path,
) -> None:
    """ "No test set" has to be a statement in the report, not the absence of one.

    The leakage keys are absent for a class with no test set, because a 0 would read as "checked,
    none found". That absence is only legible to a reader who knows the layout, so the class's test
    benchmarks are named too: an empty list for BH (data-guardian, 2026-12-05).
    """
    _build(tmp_path)
    report = _report(_run(tmp_path, "buchwald_hartwig"))
    assert report["test_benchmarks"] == []


# --- a retired source lane (ADR 058) ------------------------------------------------------------
# Stage 3 on the cluster mapped six sources, `journals` among them; ADR 054 deleted that adapter.
# Demanding the full roster made the honest run impossible and let only the forbidden one start
# (independent review, 2026-12-05). Measured the same day on the real root: 725,526 of the 10.78 M
# reactions came from journals alone, 13,150 of them carry the amide class in stage 6 (2.45 %) and
# 5,182 the BH class (1.68 %). Those are the rows these cases stand for.

RETIRED_ROSTER = ["uspto_grants", "journals"]
# One reaction only the retired lane brought, in the amide class's declared family and at a yield
# that would make it a positive: if its records were read, the run's pair count would rise.
STAGE6_WITH_RETIRED = [
    [*STAGE6_PARTS[0], _in_hatu_family(_stage6_row("h-jj", "amide_coupling", C, D))],
    STAGE6_PARTS[1],
]
RECORDS_WITH_RETIRED = {
    **RECORDS,
    "journals": [("journals:1", "h-jj", 90.0, 2014, "10.1021/jacs.0c00001")],
}


def _retired_root(root: Path) -> None:
    _build(
        root,
        parts=STAGE6_WITH_RETIRED,
        records=RECORDS_WITH_RETIRED,
        roster=RETIRED_ROSTER,
    )


def test_a_retired_lane_may_be_left_out_of_sources_when_it_is_named(
    tmp_path: Path,
) -> None:
    """The run ADR 054 asks for: the five live sources, journals named as retired."""
    _retired_root(tmp_path)
    out = _run(
        tmp_path,
        "amide_coupling",
        "orderly",
        "uspto_grants",
        retired=("journals",),
    )
    assert (out / "positives.parquet").exists()


def test_a_reaction_only_the_retired_lane_brought_is_dropped_and_counted(
    tmp_path: Path,
) -> None:
    """Its pair must not reach P, and the report must say how many rows went."""
    _retired_root(tmp_path)
    out = _run(
        tmp_path,
        "amide_coupling",
        "orderly",
        "uspto_grants",
        retired=("journals",),
    )
    report = _report(out)
    assert report["retired_sources"] == ["journals"]
    assert report["stage6_rows_only_from_retired"] == 1
    # The three amide rows of the live sources; `stage6_rows` counts what was kept, and the
    # retired lane's own row is counted beside it rather than inside it.
    assert report["stage6_rows"] == 3
    pairs = pd.read_parquet(out / "positives.parquet")
    assert all("journals" not in names for names in pairs["sources"])
    assert not (
        pairs["key_a_stereo"] == standardize(C, "substrate", STD).key_stereo
    ).any()


def test_a_retired_lane_leaves_no_record_in_the_counts(tmp_path: Path) -> None:
    """Its record is not read at all: `records_in` counts only the read sources' records."""
    _retired_root(tmp_path)
    out = _run(
        tmp_path,
        "amide_coupling",
        "orderly",
        "uspto_grants",
        retired=("journals",),
    )
    assert _report(out)["records_in"] == 4  # three orderly amide rows + one uspto


def test_a_hash_in_no_source_at_all_still_fails_loudly(tmp_path: Path) -> None:
    """The guard the retired list must not weaken: a forgotten source still stops the run."""
    _build(
        tmp_path,
        parts=STAGE6_WITH_RETIRED,
        records=RECORDS,  # no journals folder, so h-jj is nowhere
        roster=RETIRED_ROSTER,
    )
    (tmp_path / "journals").mkdir()
    pd.DataFrame({"record_id": [], "rsmi_hash": [], "licence": []}).to_parquet(
        tmp_path / "journals" / "2_rsmi.parquet"
    )
    with pytest.raises(ValueError, match="no record in sources"):
        _run(
            tmp_path,
            "amide_coupling",
            "orderly",
            "uspto_grants",
            retired=("journals",),
        )
    assert not (tmp_path / "positives").exists()


def test_a_source_given_as_both_read_and_retired_stops(tmp_path: Path) -> None:
    _retired_root(tmp_path)
    with pytest.raises(ValueError, match="both read and retired"):
        _run(
            tmp_path,
            "amide_coupling",
            "orderly",
            "uspto_grants",
            retired=("uspto_grants",),
        )
    assert not (tmp_path / "positives").exists()


def test_retiring_a_source_stage_3_never_mapped_stops(tmp_path: Path) -> None:
    """A typo must not quietly excuse a real source from the roster check."""
    _retired_root(tmp_path)
    with pytest.raises(ValueError, match="never mapped"):
        _run(
            tmp_path,
            "amide_coupling",
            "orderly",
            "uspto_grants",
            retired=("journal",),
        )
    assert not (tmp_path / "positives").exists()


def test_leaving_a_roster_source_out_without_retiring_it_names_the_remedy(
    tmp_path: Path,
) -> None:
    _retired_root(tmp_path)
    with pytest.raises(ValueError, match="--retired"):
        _run(tmp_path, "amide_coupling", "orderly", "uspto_grants")
    assert not (tmp_path / "positives").exists()


def test_a_run_with_no_retired_lane_reports_an_empty_list_and_zero(
    amide_out: Path,
) -> None:
    """A statement, not the absence of one: nothing was retired and nothing was dropped."""
    report = _report(amide_out)
    assert report["retired_sources"] == []
    assert report["stage6_rows_only_from_retired"] == 0


def test_two_rows_of_one_retired_reaction_are_counted_as_two_rows(
    tmp_path: Path,
) -> None:
    """One `rsmi_hash` can carry several substrate pairs of one class.

    Measured in rebuild.md, "Stage 7a at full scale": 2,901 amide and 2,231 BH keys do. Counting
    dropped *hashes* instead of rows left `stage6_rows + stage6_rows_only_from_retired` short of the
    class's stage-6 row count, so the report could not be reconciled with ADR 058's measured 13,150
    and 5,182, which are row counts. Found by an independent review on 2026-12-05.
    """
    two_pairs = [
        _in_hatu_family(_stage6_row("h-jj", "amide_coupling", C, D)),
        _in_hatu_family(_stage6_row("h-jj", "amide_coupling", E, F)),
    ]
    _build(
        tmp_path,
        parts=[[*STAGE6_PARTS[0], *two_pairs], STAGE6_PARTS[1]],
        records=RECORDS_WITH_RETIRED,
        roster=RETIRED_ROSTER,
    )
    out = _run(
        tmp_path,
        "amide_coupling",
        "orderly",
        "uspto_grants",
        retired=("journals",),
    )
    report = _report(out)
    assert report["stage6_rows_only_from_retired"] == 2
    # Kept plus dropped is the class's whole stage-6 row count, which is what makes the report
    # reconcilable (CLAUDE.md §6).
    assert report["stage6_rows"] + report["stage6_rows_only_from_retired"] == 5


# --- Stage 6 must be complete (2026-12-06) -------------------------------------------------------
# Stage 6 runs as one task per part. The stage read "whatever parts are there", so a task that
# never ran, or a part deleted later, gave fewer positives and no message.


def test_missing_stage_6_part_is_an_error_that_names_the_part(tmp_path: Path) -> None:
    """part-00001 was approved by the check and is gone: refused by name, nothing written."""
    _build(tmp_path)
    (tmp_path / "reactions" / "6_standardised" / "part-00001.parquet").unlink()
    with pytest.raises(ValueError, match=r"missing parts \['part-00001.parquet'\]"):
        _run(tmp_path, "amide_coupling")
    assert not (tmp_path / "positives").exists()


def test_stage_6_part_the_check_never_saw_is_refused(tmp_path: Path) -> None:
    """A part written after the check was approved by nobody."""
    _build(tmp_path)
    folder = tmp_path / "reactions" / "6_standardised"
    (folder / "part-00007.parquet").write_bytes(
        (folder / "part-00000.parquet").read_bytes()
    )
    with pytest.raises(ValueError, match=r"never saw \['part-00007.parquet'\]"):
        _run(tmp_path, "amide_coupling")


def test_stage_6_without_its_check_report_is_refused(tmp_path: Path) -> None:
    """The tasks ran but ``standardise.py --check`` did not: nobody knows the parts are complete."""
    _build(tmp_path)
    (tmp_path / "reactions" / "6_standardised.report.json").unlink()
    with pytest.raises(ValueError, match="standardise.py --check"):
        _run(tmp_path, "amide_coupling")


def test_check_report_from_before_the_part_list_is_refused(tmp_path: Path) -> None:
    """A report written before 2026-12-06 lists no parts; the check has to be run again."""
    _build(tmp_path)
    (tmp_path / "reactions" / "6_standardised.report.json").write_text(
        json.dumps({"n_parts": 2, "rows_out": 3})
    )
    with pytest.raises(ValueError, match="lists no parts"):
        _run(tmp_path, "amide_coupling")

"""Tests for scripts/positives.py on a hand-written stage-6 parts layout in a tmp root.

Rule agreed with Luka on 2026-11-27 (rebuild.md, "Stage 7a at full scale"): the script reads
``ROOT/reactions/6_standardised/part-*.parquet`` (not ``*.rejected.parquet``), keeps the rows of one
class, joins each given source's ``2_rsmi`` (record_id, rsmi_hash, licence) and ``1_records``
(record_id, source, yield_pct, year, source_document), and writes only
``ROOT/positives/<class>/``. No private folder (ADR 040). Rows are synthetic: three amide hashes and
one Buchwald-Hartwig hash, two sources.

- h-ab    A + B   orderly:1 (80 %), uspto:1 (30 %)        -> positive, 2 records
- h-ef    E + F   orderly:2 (5 %)                          -> known negative
- h-cd    C + D   orderly:3 (75 %), 4 dynamic bonds        -> structural reject, reported unlabeled
- h-bh    bromobenzene + methylamine, Pd, orderly:4 with the Neves DOI in capitals -> BH doi removal
"""

import json
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from positives import main as positives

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


STAGE6_PARTS = [
    [
        _stage6_row("h-ab", "amide_coupling", A, B),
        _stage6_row("h-ef", "amide_coupling", E, F),
    ],
    [
        _stage6_row("h-cd", "amide_coupling", C, D, dyn=4),
        _stage6_row("h-bh", "buchwald_hartwig", "Brc1ccccc1", "CN", elements=["Pd"]),
    ],
]
# source -> (record_id, rsmi_hash, yield_pct, year, source_document)
RECORDS = {
    "orderly": [
        ("orderly:1", "h-ab", 80.0, 2010, "US20010000039A1"),
        ("orderly:2", "h-ef", 5.0, 2011, "US20010000040A1"),
        ("orderly:3", "h-cd", 75.0, 2012, "US20010000041A1"),
        ("orderly:4", "h-bh", 80.0, 2013, NEVES),
    ],
    "uspto": [("uspto:1", "h-ab", 30.0, 2005, "US20050000001A1")],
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
    roster: list[str] | None = ["uspto"],  # noqa: B006
) -> None:
    """Stage-6 parts (plus a rejected table that must be ignored), both sources, and the stage-3
    report whose ``sources`` is the roster every run must cover (None writes no report)."""
    folder = root / "reactions" / "6_standardised"
    folder.mkdir(parents=True)
    if roster is not None:
        (root / "reactions" / "3_mapped.report.json").write_text(
            json.dumps({"sources": roster})
        )
    for task, rows in enumerate(parts):
        pd.DataFrame(rows).to_parquet(folder / f"part-{task:05d}.parquet")
    pd.DataFrame(
        {"rsmi_hash": ["h-junk"], "reason": ["substrate_a_no_inchikey"]}
    ).to_parquet(folder / "part-00000.rejected.parquet")
    for source, rows in records.items():
        _write_source(root, source, rows)


def _benchmark(root: Path, a: str, b: str) -> Path:
    path = root / "benchmark.parquet"
    pd.DataFrame(
        {
            "key_a_flat": [standardize(a, "substrate", STD).key_flat],
            "key_b_flat": [standardize(b, "substrate", STD).key_flat],
        }
    ).to_parquet(path)
    return path


def _run(root: Path, name: str, benchmark: Path, *sources: str) -> Path:
    positives(
        [name, str(root), "--sources", *(sources or ("orderly", "uspto"))]
        + ["--benchmark-labels", str(benchmark)]
    )
    return root / "positives" / name


def _report(out: Path) -> dict[str, Any]:
    return json.loads((out / "positives.report.json").read_text(encoding="utf-8"))


@pytest.fixture
def amide_out(tmp_path: Path) -> Path:
    _build(tmp_path)
    return _run(tmp_path, "amide_coupling", _benchmark(tmp_path, A, F))


def test_amide_run_writes_the_four_files_and_no_private_folder(amide_out: Path) -> None:
    names = {path.name for path in amide_out.iterdir()}
    assert names == {
        "positives.parquet",
        "positives.rejected.parquet",
        "reported.parquet",
        "positives.report.json",
    }
    assert not (amide_out.parents[1] / "private").exists()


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
    assert len(pairs) == 1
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
    assert report["pairs_per_family"] == {"all": 1}
    assert set(report["sizes_by_yield_cutoff"]) == {
        "min_yield_0",
        "min_yield_10",
        "min_yield_20",
    }
    assert report["sizes_by_yield_cutoff"] == {
        "min_yield_0": {
            "all": 2
        },  # A + B and the 5 % pair E + F; C + D fails dynamic_bonds
        "min_yield_10": {"all": 1},
        "min_yield_20": {"all": 1},
    }
    assert report["doi_removed"] == {}
    assert report["substrates_removed_by_groups"] == {"a": 0, "b": 0}
    assert report["leak_substrates_a"] == 1
    assert report["leak_substrates_b"] == 0  # F's only pair, E + F, is not in P
    assert (report["leak_pairs_one_side"], report["leak_pairs_both_sides"]) == (1, 0)


def test_amide_positives_carry_no_leak_columns(amide_out: Path) -> None:
    """ADR 010: the open table holds no benchmark-derived column; the report keeps the counts."""
    table = pd.read_parquet(amide_out / "positives.parquet")
    assert not {c for c in table.columns if c.startswith("leak_")}


def test_bh_run_removes_the_neves_doi_and_reports_it(tmp_path: Path) -> None:
    """The only BH record carries the Neves paper's DOI in capitals: no P, one doi_removed."""
    _build(tmp_path)
    out = _run(tmp_path, "buchwald_hartwig", _benchmark(tmp_path, A, B))
    report = _report(out)
    assert (report["rows_in"], report["stage6_rows"]) == (1, 1)
    assert report["rejected"] == {"excluded_doi": 1}
    assert report["rejected_pairs"] == {"excluded_doi": 1}
    assert report["p_records"] == 0
    assert report["doi_removed"] == {"10.1038/s43588-026-01017-6": 1}
    assert pd.read_parquet(out / "positives.parquet").empty
    assert list(pd.read_parquet(out / "reported.parquet")["label"]) == ["unlabeled"]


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
        "uspto": [("uspto:9", "h-di", 80.0, 2014, "US20140000099A1")],
    }
    _build(tmp_path, parts, records)
    report = _report(_run(tmp_path, "buchwald_hartwig", _benchmark(tmp_path, A, B)))
    assert report["rejected"] == {"multiple_groups": 2}  # two records, one pair
    assert report["rejected_pairs"] == {"multiple_groups": 1}
    assert report["substrates_removed_by_groups"] == {"a": 1, "b": 0}


def test_stage6_hash_without_a_record_fails_loudly(tmp_path: Path) -> None:
    """Every stage-6 row came from some source: a hash with no record means a source is missing."""
    _build(tmp_path)
    with pytest.raises(ValueError, match="rsmi_hash|record|source"):
        _run(tmp_path, "amide_coupling", _benchmark(tmp_path, A, B), "uspto")
    assert not (tmp_path / "positives").exists()


def test_run_without_benchmark_labels_writes_nothing(tmp_path: Path) -> None:
    """Without --benchmark-labels the report said leak 0 and 0 when no overlap was ever checked.
    The run must stop, before any file is written."""
    _build(tmp_path)
    with pytest.raises((ValueError, SystemExit)):
        positives(["amide_coupling", str(tmp_path), "--sources", "orderly", "uspto"])
    assert not (tmp_path / "positives").exists()


def test_report_counts_distinct_records_and_pairs_not_rows(tmp_path: Path) -> None:
    """One hash holds two stage-6 rows (two pairs), both failing dynamic_bonds, joined to one record:
    one rejected record, two rejected pairs, and one rejected row for the (record, hash, reason)."""
    parts = [
        [
            _stage6_row("h-two", "amide_coupling", A, B, dyn=4),
            _stage6_row("h-two", "amide_coupling", E, F, dyn=4),
        ]
    ]
    records = {"uspto": [("uspto:5", "h-two", 80.0, 2005, "US20050000005A1")]}
    _build(tmp_path, parts, records)
    out = _run(tmp_path, "amide_coupling", _benchmark(tmp_path, A, B), "uspto")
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
        _run(tmp_path, "amide_coupling", _benchmark(tmp_path, A, B))
    assert not (tmp_path / "positives").exists()


def test_a_roster_source_missing_from_sources_fails_loudly(tmp_path: Path) -> None:
    """3_mapped.report.json lists uspto and chemlex; running orderly + uspto leaves chemlex out."""
    _build(tmp_path, roster=["uspto", "chemlex"])
    with pytest.raises(ValueError, match="chemlex"):
        _run(tmp_path, "amide_coupling", _benchmark(tmp_path, A, B))
    assert not (tmp_path / "positives").exists()


def test_extra_sources_beyond_the_roster_are_allowed(tmp_path: Path) -> None:
    """The roster is uspto; orderly is an extra source, and the run is fine."""
    _build(tmp_path, roster=["uspto"])
    _run(tmp_path, "amide_coupling", _benchmark(tmp_path, A, B))


def test_missing_stage3_report_fails_loudly(tmp_path: Path) -> None:
    _build(tmp_path, roster=None)
    with pytest.raises((ValueError, FileNotFoundError)):
        _run(tmp_path, "amide_coupling", _benchmark(tmp_path, A, B))
    assert not (tmp_path / "positives").exists()


def test_a_source_with_no_rows_does_not_crash(tmp_path: Path) -> None:
    """A source folder whose 2_rsmi and 1_records have zero rows adds nothing and breaks nothing."""
    _build(tmp_path)
    empty = (
        tmp_path / "uspto_empty"
    )  # not "chemlex": a private source lives under private/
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
        _benchmark(tmp_path, A, B),
        "orderly",
        "uspto",
        "uspto_empty",
    )
    assert _report(out)["rows_in"] == 4

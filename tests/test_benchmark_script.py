"""Tests for scripts/benchmark.py (stage 7b labels) and the licence of its table, ADR 009 item 3.

Run on the six hand-written Chemlex-layout rows (tests/data/chemlex_like_6rows.parquet, no Chemlex
data), ingested by scripts/ingest.py into a tmp root. The script reads the real
configs/classes/amide_coupling.yml and configs/standardise.yml, so run from the repository root.
Written 2026-10-22 before the code.
"""

from pathlib import Path

import benchmark as benchmark_script
import pandas as pd
import pyarrow.parquet as pq
import pytest
import yaml
from benchmark import main as benchmark
from benchmark import summary
from ingest import main as ingest

from platepu.io import write_table

FIXTURE = Path(__file__).parent / "data" / "chemlex_like_6rows.parquet"
CONFIG = Path("configs/benchmarks/chemlex.yml")


def prepare(root: Path) -> Path:
    """Stage 1 for the fixture, and a stage-5 table that puts every record in amide_coupling.
    Returns the raw .xlsx (the real file's format, written from the fixture rows) for the splits."""
    raw = root / "chemlex.xlsx"
    pd.read_parquet(FIXTURE).to_excel(raw)
    ingest(["chemlex", str(raw), str(root)])
    records = pq.read_table(root / "private" / "chemlex" / "1_records.parquet")
    classified = pd.DataFrame(
        {"record_id": records["record_id"].to_pylist(), "class": "amide_coupling"}
    )
    classified.to_parquet(root / "private" / "chemlex" / "5_classified.parquet")
    return raw


def test_chemlex_config_declares_the_benchmark_licence() -> None:
    """The licence comes from the benchmark config (ADR 009 item 3), not from the code."""
    config = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    assert config["licence"] == "noncommercial"


def test_labels_are_written_under_private_with_the_config_licence(
    tmp_path: Path,
) -> None:
    """labels.parquet moves to <root>/private/benchmarks/chemlex/ and carries licence in every row."""
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    labels = pd.read_parquet(
        tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    )
    assert set(labels["licence"]) == {"noncommercial"}
    assert not (tmp_path / "benchmarks").exists()


def test_labels_licence_is_read_from_the_config_not_hard_coded(tmp_path: Path) -> None:
    """A copy of the config that says licence: internal gives internal labels."""
    raw = prepare(tmp_path)
    config = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    config["licence"] = "internal"
    other = tmp_path / "chemlex_internal.yml"
    other.write_text(yaml.safe_dump(config), encoding="utf-8")
    benchmark(["chemlex", str(tmp_path), str(raw), "--config", str(other)])
    labels = pd.read_parquet(
        tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    )
    assert set(labels["licence"]) == {"internal"}


def test_labels_are_written_outside_private_and_keep_their_licence(
    tmp_path: Path,
) -> None:
    """ADR 040: write_table no longer refuses the old open location. ADR 009 item 3 stays as
    provenance: the labels table still carries its licence column."""
    raw = prepare(tmp_path)
    benchmark(["chemlex", str(tmp_path), str(raw)])
    labels = pq.read_table(
        tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    )
    assert "licence" in labels.column_names
    outside = tmp_path / "benchmarks" / "chemlex" / "labels.parquet"
    write_table(labels, outside, root=tmp_path)
    assert pq.read_table(outside).equals(labels)


def test_labels_report_averages_only_over_rows_outside_the_test_side() -> None:
    """positive_share and the per-condition shares of labels.report.json averaged over every labelled
    row, test included, which published a test-side outcome (CLAUDE.md §6: never tune on TEST).
    Here the non-test rows are 3 of 4 positive (condition X: 2 of 3) and the five test rows are all
    negative, so the old figures were 3/9 overall and 2/7 for X, and condition T (test rows only)
    appeared in top_conditions.

    The keys carry ``_outside_test`` on purpose (agreed 2026-10-22): the first fix of this defect
    removed one test-side mean but left ``positive_share`` and ``top_conditions`` averaging over the
    test rows, and a comment claimed the opposite, because nothing in the key said which rows it
    covered. A key that names its rows cannot be misread the same way."""
    rows = [
        ("X", True, "train"),
        ("X", True, None),
        ("X", False, "train"),
        ("Y", True, None),
        ("X", False, "test"),
        ("X", False, "test"),
        ("X", False, "test"),
        ("X", False, "test"),
        ("T", False, "test"),
    ]
    labels = pd.DataFrame(rows, columns=["condition", "label", "both_unseen"]).assign(
        label=lambda t: t["label"].astype("boolean"),
        status="ok",
        split_conflict=False,
        n_mapped_in_class=1,
        n_measurements=1,
    )
    report = summary(labels, pd.DataFrame({"in_class": [True] * len(labels)}))
    assert report["positive_share_outside_test"] == 0.75
    assert report["labelled_outside_test"] == 4
    top = report["top_conditions_outside_test"]
    assert isinstance(top, dict)
    assert top["X"]["positive_share"] == round(2 / 3, 4)
    assert "T" not in top


# --- bh_hte (JnJ25, ADR 041): made-up CSV, never the real file; written 2026-11-27 ---

BH_CONFIG = Path("configs/benchmarks/bh_hte.yml")
BH_FORBIDDEN = ("positive", "label", "share", "yield")


def prepare_bh(root: Path) -> tuple[Path, Path]:
    """Synthetic CSV, ingested into root, and a config copy pinning its sha256."""
    from bh_hte_synthetic import sha256, write_csv

    raw = write_csv(root / "bh.csv")
    ingest(["bh_hte", str(raw), str(root)])
    config = {
        "name": "bh_hte", "licence": "open", "class": "buchwald_hartwig",
        "roles": ["aryl_halide", "amine"], "label_source": "authors",
        "raw_sha256": sha256(raw),
    }  # fmt: skip
    pinned = root / "bh_hte.yml"
    pinned.write_text(yaml.safe_dump(config), encoding="utf-8")
    return raw, pinned


def test_bh_hte_config_declares_authors_labels() -> None:
    config = yaml.safe_load(BH_CONFIG.read_text(encoding="utf-8"))
    assert config["class"] == "buchwald_hartwig"
    assert config["label_source"] == "authors"
    assert config["licence"] == "open"
    assert "all_test" not in config
    assert len(config["raw_sha256"]) == 64


def test_ingest_has_a_bh_hte_adapter() -> None:
    from ingest import ADAPTERS

    assert "bh_hte" in ADAPTERS


def test_bh_hte_labels_one_row_per_reaction_and_keep_bromochlorobenzene(
    tmp_path: Path,
) -> None:
    raw, pinned = prepare_bh(tmp_path)
    benchmark(["bh_hte", str(tmp_path), str(raw), "--config", str(pinned)])
    labels = pd.read_parquet(
        tmp_path / "private" / "benchmarks" / "bh_hte" / "labels.parquet"
    )
    assert len(labels) == 4
    assert any("Cl" in smiles and "Br" in smiles for smiles in labels["substrate_a"])


def test_bh_hte_report_holds_structure_counts_only(tmp_path: Path) -> None:
    import json

    raw, pinned = prepare_bh(tmp_path)
    benchmark(["bh_hte", str(tmp_path), str(raw), "--config", str(pinned)])
    path = tmp_path / "private" / "benchmarks" / "bh_hte" / "labels.report.json"
    report = json.loads(path.read_text(encoding="utf-8"))
    assert report["rows"] == 4
    assert report["rows_in_class"] == 4
    assert report["reactions"] == 4
    assert report["pairs"] == 3
    assert report["conditions_per_pair"] == {"2": 1, "1": 2}
    assert report["reactions_outside_single_site"] == 1
    assert not [key for key in report if any(w in key for w in BH_FORBIDDEN)]


def test_bh_hte_printed_line_shows_no_share(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    raw, pinned = prepare_bh(tmp_path)
    capsys.readouterr()
    benchmark(["bh_hte", str(tmp_path), str(raw), "--config", str(pinned)])
    printed = capsys.readouterr().out
    assert "%" not in printed
    assert not any(word in printed for word in ("share", "positive"))


def test_bh_hte_sha_mismatch_writes_nothing(tmp_path: Path) -> None:
    raw, pinned = prepare_bh(tmp_path)
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    config["raw_sha256"] = "0" * 64
    pinned.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises((ValueError, SystemExit)):
        benchmark(["bh_hte", str(tmp_path), str(raw), "--config", str(pinned)])
    assert not (tmp_path / "private" / "benchmarks" / "bh_hte").exists()


def pin(raw: Path, pinned: Path) -> None:
    """Point the pinned config at the sha256 of ``raw``."""
    from bh_hte_synthetic import sha256

    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    config["raw_sha256"] = sha256(raw)
    pinned.write_text(yaml.safe_dump(config), encoding="utf-8")


def test_sha_mismatch_never_calls_the_label_reader(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw, pinned = prepare_bh(tmp_path)
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    config["raw_sha256"] = "0" * 64
    pinned.write_text(yaml.safe_dump(config), encoding="utf-8")

    def forbidden(*_: object) -> None:
        raise AssertionError("labels were read before the sha256 matched")

    monkeypatch.setattr(benchmark_script, "authors_labels", forbidden)
    with pytest.raises((ValueError, SystemExit)):
        benchmark(["bh_hte", str(tmp_path), str(raw), "--config", str(pinned)])
    assert not (tmp_path / "private" / "benchmarks" / "bh_hte").exists()


def test_records_ingested_from_another_csv_stop_the_stage(tmp_path: Path) -> None:
    """Same ids, one product SMILES changed: stage-1 records differ from the rebuilt ones."""
    from bh_hte_synthetic import ROWS, write_csv

    _, pinned = prepare_bh(tmp_path)
    other_rows = [(*ROWS[0][:7], "c1ccc(cc1)N1CCOCC1C", *ROWS[0][8:]), *ROWS[1:]]
    other = write_csv(tmp_path / "other.csv", other_rows)
    pin(other, pinned)
    with pytest.raises(ValueError):
        benchmark(["bh_hte", str(tmp_path), str(other), "--config", str(pinned)])
    assert not (tmp_path / "private" / "benchmarks" / "bh_hte").exists()


def test_out_of_class_row_stays_in_labels_and_rows_in_class_drops(
    tmp_path: Path,
) -> None:
    import json

    from bh_hte_synthetic import ROWS, sha256, write_csv

    benzene = (15, "JNJ HTE 2024", "Brc1ccccc1", "c1ccccc1", *ROWS[0][4:8], "x", 1)
    raw = write_csv(tmp_path / "bh.csv", [*ROWS, benzene])
    ingest(["bh_hte", str(raw), str(tmp_path)])
    pinned = tmp_path / "bh_hte.yml"
    config = yaml.safe_load(BH_CONFIG.read_text(encoding="utf-8"))
    pinned.write_text(
        yaml.safe_dump({**config, "raw_sha256": sha256(raw)}), encoding="utf-8"
    )
    benchmark(["bh_hte", str(tmp_path), str(raw), "--config", str(pinned)])
    out = tmp_path / "private" / "benchmarks" / "bh_hte"
    labels = pd.read_parquet(out / "labels.parquet")
    assert len(labels) == 5
    assert labels["in_class"].tolist().count(False) == 1
    report = json.loads((out / "labels.report.json").read_text(encoding="utf-8"))
    assert report["rows"] == 5
    assert report["rows_in_class"] == 4

"""Tests for scripts/benchmark.py (stage 7b labels) and the licence of its table, ADR 009 item 3.

Run on the six hand-written Chemlex-layout rows (tests/data/chemlex_like_6rows.parquet, no Chemlex
data), ingested by scripts/ingest.py into a tmp root. The script reads the real
configs/classes/amide_coupling.yml and configs/standardise.yml, so run from the repository root.
Written 2026-10-22 before the code.
"""

import argparse
from pathlib import Path

import benchmark as benchmark_script
import pandas as pd
import pyarrow.parquet as pq
import pytest
import yaml
from benchmark import main as benchmark
from benchmark import summary
from ingest import main as ingest

from platepu.classify.engine import load_class
from platepu.io import write_table
from platepu.standardise.molecule import load_std_config, standardize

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
        "roles": ["aryl_halide", "amine"], "label_source": "authors", "split": "test",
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


# --- aichemeco (amide validation set, ADR 046): made-up CSV, never the real file; written 2026-11-27 ---

AICHEMECO_CONFIG = Path("configs/benchmarks/aichemeco.yml")


STD = load_std_config(Path("configs/standardise.yml"))
PIVALIC_ACID = "CC(C)(C)C(=O)O"  # in no made-up AIChemEco well
CYCLOHEXYLAMINE = "NC1CCCCC1"  # likewise
BENZOIC_ACID_OTHER_SPELLING = "OC(=O)c1ccccc1"


def flat_key(smiles: str) -> str:
    """Flat InChIKey of a made-up substrate, through the project's own standardisation."""
    key = standardize(smiles, "substrate", STD).key_flat
    assert key is not None
    return key


def stereo_key(smiles: str) -> str:
    key = standardize(smiles, "substrate", STD).key_stereo
    assert key is not None
    return key


def write_chemlex_like(
    root: Path, acid: str, amine: str, version: str = STD.std_version
) -> Path:
    """Made-up labels of the test set 'chemlex': one row, its two substrates, and a `label` column
    holding an object the stage must never read. Never a row of the real file (CC BY-NC-ND)."""
    path = root / "private" / "benchmarks" / "chemlex" / "labels.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {
            "key_a_stereo": [stereo_key(acid)],
            "key_b_stereo": [stereo_key(amine)],
            "key_a_flat": [flat_key(acid)],
            "key_b_flat": [flat_key(amine)],
            "std_version": [version],
            "label": [True],
        }
    ).to_parquet(path)
    return path


def prepare_aichemeco(root: Path) -> tuple[Path, Path]:
    """Synthetic CSV, ingested into root, a config copy pinning its sha256, and Chemlex-like labels
    that share no substrate with it (ADR 052), so a test of another rule keeps its meaning."""
    from aichemeco_synthetic import sha256, write_csv

    raw = write_csv(root / "aichemeco.csv")
    ingest(["aichemeco", str(raw), str(root)])
    write_chemlex_like(root, PIVALIC_ACID, CYCLOHEXYLAMINE)
    config = yaml.safe_load(AICHEMECO_CONFIG.read_text(encoding="utf-8"))
    pinned = root / "aichemeco.yml"
    pinned.write_text(
        yaml.safe_dump({**config, "raw_sha256": sha256(raw)}), encoding="utf-8"
    )
    return raw, pinned


def run_aichemeco(root: Path, raw: Path, pinned: Path) -> None:
    benchmark(["aichemeco", str(root), str(raw), "--config", str(pinned)])


def aichemeco_out(root: Path) -> Path:
    return root / "private" / "benchmarks" / "aichemeco"


def test_aichemeco_config_declares_any_well_labels() -> None:
    config = yaml.safe_load(AICHEMECO_CONFIG.read_text(encoding="utf-8"))
    assert config["name"] == "aichemeco"
    assert config["licence"] == "open"
    assert config["class"] == "amide_coupling"
    assert config["roles"] == ["acid", "amine"]
    assert config["label_source"] == "any_well"
    assert config["label_rule"] == {"positive_min_pct": 20}
    assert len(config["raw_sha256"]) == 64
    int(config["raw_sha256"], 16)


def test_ingest_has_an_aichemeco_adapter() -> None:
    from ingest import ADAPTERS

    assert "aichemeco" in ADAPTERS


def test_aichemeco_labels_one_row_per_reaction_with_licence(tmp_path: Path) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    run_aichemeco(tmp_path, raw, pinned)
    labels = pd.read_parquet(aichemeco_out(tmp_path) / "labels.parquet")
    assert len(labels) == 6
    assert set(labels["licence"]) == {"open"}
    assert labels["in_class"].tolist().count(False) == 2
    assert set(labels["condition"]) == {"R2/A5/B1/S1", "R2/A5/B1/S2", "R1/A1/B2/S3"}


def test_aichemeco_report_counts_and_shares(tmp_path: Path) -> None:
    """Eight wells, six reactions (ids 9 and 75 merge), five pairs, three conditions; in class four
    reactions (two positive) and three pairs (benzoic acid + benzylamine and acetic acid + aniline
    positive, benzoic acid + morpholine not)."""
    import json

    raw, pinned = prepare_aichemeco(tmp_path)
    run_aichemeco(tmp_path, raw, pinned)
    report = json.loads(
        (aichemeco_out(tmp_path) / "labels.report.json").read_text(encoding="utf-8")
    )
    assert report["rows"] == 8
    assert report["rows_in_class"] == 6
    assert report["reactions"] == 6
    assert report["pairs"] == 5
    assert report["conditions"] == 3
    assert report["reactions_with_replicates"] == 2
    assert report["positive_share_reactions_in_class"] == pytest.approx(0.5, abs=1e-3)
    assert report["positive_share_pairs_in_class"] == pytest.approx(2 / 3, abs=1e-3)
    assert report["rows"] == report["rows_in_class"] + 2  # the two out-of-class wells
    assert report["configs"]  # hashes of the config files


def test_aichemeco_sha_mismatch_writes_nothing_and_reads_no_labels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    config["raw_sha256"] = "0" * 64
    pinned.write_text(yaml.safe_dump(config), encoding="utf-8")

    def forbidden(*_: object, **__: object) -> None:
        raise AssertionError("the file was read before the sha256 matched")

    monkeypatch.setattr(benchmark_script, "condition_ids", forbidden)
    monkeypatch.setattr(benchmark_script, "any_well_labels", forbidden)
    with pytest.raises((ValueError, SystemExit)):
        run_aichemeco(tmp_path, raw, pinned)
    assert not aichemeco_out(tmp_path).exists()


def test_aichemeco_records_ingested_from_another_csv_stop_the_stage(
    tmp_path: Path,
) -> None:
    """Same idx, one product SMILES changed: stage-1 records differ from those rebuilt from the bytes."""
    from aichemeco_synthetic import WELLS, sha256, write_csv

    _, pinned = prepare_aichemeco(tmp_path)
    changed = (*WELLS[0][:4], "O=C(NCc1ccccc1)c1ccccc1C", *WELLS[0][5:])
    other = write_csv(tmp_path / "other.csv", [changed, *WELLS[1:]])
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    pinned.write_text(
        yaml.safe_dump({**config, "raw_sha256": sha256(other)}), encoding="utf-8"
    )
    with pytest.raises(ValueError):
        run_aichemeco(tmp_path, other, pinned)
    assert not aichemeco_out(tmp_path).exists()


def test_aichemeco_records_with_other_yields_stop_the_stage(tmp_path: Path) -> None:
    """Same idx and structures, one yield changed: the labels come from the stage-1 yields, so
    the record check must compare them too (found by the Codex review, 2026-11-27)."""
    from aichemeco_synthetic import WELLS, sha256, write_csv

    _, pinned = prepare_aichemeco(tmp_path)
    changed = (*WELLS[0][:9], 0.0, *WELLS[0][10:])
    other = write_csv(tmp_path / "other.csv", [changed, *WELLS[1:]])
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    pinned.write_text(
        yaml.safe_dump({**config, "raw_sha256": sha256(other)}), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="pinned raw file"):
        run_aichemeco(tmp_path, other, pinned)
    assert not aichemeco_out(tmp_path).exists()


def test_aichemeco_in_class_rows_are_scored_and_the_rest_are_not(
    tmp_path: Path,
) -> None:
    """ADR 050, item 2: the labels carry a bool `scored` = in_class and not group_fails. The six
    made-up reactions: four in class (benzoic acid + benzylamine twice, acetic acid + aniline,
    benzoic acid + morpholine) are scored; the N,O-dimethylhydroxylamine and methanesulfonamide
    rows are in no class and are not."""
    raw, pinned = prepare_aichemeco(tmp_path)
    run_aichemeco(tmp_path, raw, pinned)
    labels = pd.read_parquet(aichemeco_out(tmp_path) / "labels.parquet")
    assert labels["scored"].dtype == bool
    assert labels.loc[labels["in_class"], "scored"].all()
    assert not labels.loc[~labels["in_class"], "scored"].any()
    assert labels["scored"].sum() == 4


def test_aichemeco_sulfonamide_amine_is_never_scored(tmp_path: Path) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    run_aichemeco(tmp_path, raw, pinned)
    labels = pd.read_parquet(aichemeco_out(tmp_path) / "labels.parquet")
    sulfonamide = labels["substrate_b"] == "CS(N)(=O)=O"
    assert sulfonamide.sum() == 1
    assert not labels.loc[sulfonamide, "scored"].any()


# --- AIChemEco rows that share a Chemlex substrate (ADR 052); made-up Chemlex keys; written 2026-12-01 ---


def test_aichemeco_config_names_chemlex_as_its_test() -> None:
    config = yaml.safe_load(AICHEMECO_CONFIG.read_text(encoding="utf-8"))
    assert config["test"] == "chemlex"


def aichemeco_labels(root: Path) -> pd.DataFrame:
    return pd.read_parquet(aichemeco_out(root) / "labels.parquet")


def test_benzoic_acid_in_chemlex_flags_and_unscores_its_aichemeco_rows(
    tmp_path: Path,
) -> None:
    """Chemlex holds benzoic acid (another spelling, same flat key) as an acid: the three in-class
    benzoic acid reactions are flagged and not scored; acetic acid + aniline stays scored."""
    raw, pinned = prepare_aichemeco(tmp_path)
    write_chemlex_like(tmp_path, BENZOIC_ACID_OTHER_SPELLING, CYCLOHEXYLAMINE)
    run_aichemeco(tmp_path, raw, pinned)
    labels = aichemeco_labels(tmp_path)
    in_class = labels[labels["in_class"]]
    assert labels["shares_test_substrate"].dtype == bool
    benzoic = in_class["substrate_a"] == "O=C(O)c1ccccc1"
    assert benzoic.sum() == 3
    assert in_class.loc[benzoic, "shares_test_substrate"].all()
    assert not in_class.loc[benzoic, "scored"].any()
    assert not in_class.loc[~benzoic, "shares_test_substrate"].any()
    assert in_class.loc[~benzoic, "scored"].all()
    assert len(labels) == 6  # the six reactions of the eight wells; flagged rows stay


def test_morpholine_in_chemlex_flags_the_one_aichemeco_row_with_it(
    tmp_path: Path,
) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    write_chemlex_like(tmp_path, PIVALIC_ACID, "C1COCCN1")
    run_aichemeco(tmp_path, raw, pinned)
    labels = aichemeco_labels(tmp_path)
    in_class = labels[labels["in_class"]]
    morpholine = in_class["substrate_b"] == "C1COCCN1"
    assert morpholine.sum() == 1
    assert in_class.loc[morpholine, "shares_test_substrate"].all()
    assert not in_class.loc[morpholine, "scored"].any()
    assert in_class.loc[~morpholine, "scored"].sum() == 3


def test_a_chemlex_amine_equal_to_an_aichemeco_acid_flags_nothing(
    tmp_path: Path,
) -> None:
    """Roles are not exchangeable: benzoic acid as a Chemlex amine, morpholine as a Chemlex acid."""
    raw, pinned = prepare_aichemeco(tmp_path)
    write_chemlex_like(tmp_path, "C1COCCN1", BENZOIC_ACID_OTHER_SPELLING)
    run_aichemeco(tmp_path, raw, pinned)
    labels = aichemeco_labels(tmp_path)
    assert not labels["shares_test_substrate"].any()
    assert labels["scored"].sum() == 4


def test_report_counts_the_rows_sharing_a_chemlex_substrate(tmp_path: Path) -> None:
    import json

    raw, pinned = prepare_aichemeco(tmp_path)
    write_chemlex_like(tmp_path, BENZOIC_ACID_OTHER_SPELLING, CYCLOHEXYLAMINE)
    run_aichemeco(tmp_path, raw, pinned)
    labels = aichemeco_labels(tmp_path)
    report = json.loads(
        (aichemeco_out(tmp_path) / "labels.report.json").read_text(encoding="utf-8")
    )
    flagged = int(labels["shares_test_substrate"].sum())
    assert flagged >= 3
    assert report["rows_sharing_test_substrate"] == flagged
    assert report["rows_scored"] == int(labels["scored"].sum()) == 1
    assert not (labels["scored"] & labels["shares_test_substrate"]).any()


def test_report_of_a_set_sharing_nothing_counts_zero(tmp_path: Path) -> None:
    import json

    raw, pinned = prepare_aichemeco(tmp_path)
    run_aichemeco(tmp_path, raw, pinned)
    report = json.loads(
        (aichemeco_out(tmp_path) / "labels.report.json").read_text(encoding="utf-8")
    )
    assert report["rows_sharing_test_substrate"] == 0
    assert report["rows_scored"] == 4


def test_aichemeco_config_without_a_test_stops_naming_adr_052(tmp_path: Path) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    del config["test"]
    pinned.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises(ValueError, match="052"):
        run_aichemeco(tmp_path, raw, pinned)
    assert not aichemeco_out(tmp_path).exists()


@pytest.mark.parametrize("not_a_test", ["jacs25", "aichemeco"])
def test_aichemeco_whose_test_is_a_validation_set_stops(
    tmp_path: Path, not_a_test: str
) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    pinned.write_text(yaml.safe_dump({**config, "test": not_a_test}), encoding="utf-8")
    with pytest.raises(ValueError, match="not the test set"):
        run_aichemeco(tmp_path, raw, pinned)
    assert not aichemeco_out(tmp_path).exists()


def test_aichemeco_without_chemlex_labels_stops_and_writes_nothing(
    tmp_path: Path,
) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    (tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet").unlink()
    with pytest.raises((FileNotFoundError, ValueError)):
        run_aichemeco(tmp_path, raw, pinned)
    assert not aichemeco_out(tmp_path).exists()


def test_chemlex_keys_of_another_std_version_stop_the_stage(tmp_path: Path) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    write_chemlex_like(tmp_path, PIVALIC_ACID, CYCLOHEXYLAMINE, version="bh-mol-v2")
    with pytest.raises(ValueError, match="bh-mol-v2"):
        run_aichemeco(tmp_path, raw, pinned)
    assert not aichemeco_out(tmp_path).exists()


def test_chemlex_labels_are_read_for_their_key_columns_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Spy on both parquet readers: every read of the Chemlex file names columns, never `label`."""
    raw, pinned = prepare_aichemeco(tmp_path)
    chemlex = str(tmp_path / "private" / "benchmarks" / "chemlex" / "labels.parquet")
    seen: list[set[str] | None] = []
    real_read_table, real_read_parquet = pq.read_table, pd.read_parquet

    def spy_table(source: object, *args: object, **kwargs: object) -> object:
        columns = kwargs.get("columns", args[0] if args else None)
        if str(source) == chemlex:
            seen.append(None if columns is None else set(columns))  # type: ignore[call-overload]
        return real_read_table(source, *args, **kwargs)  # type: ignore[arg-type]

    def spy_pandas(path: object, *args: object, **kwargs: object) -> object:
        columns = kwargs.get("columns")
        if str(path) == chemlex:
            seen.append(None if columns is None else set(columns))  # type: ignore[call-overload]
        return real_read_parquet(path, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(pq, "read_table", spy_table)
    monkeypatch.setattr(pd, "read_parquet", spy_pandas)
    run_aichemeco(tmp_path, raw, pinned)
    assert seen
    assert all(
        columns == {"key_a_flat", "key_b_flat", "std_version"} for columns in seen
    )


S_PHENYLPROPANOIC_ACID = "C[C@H](c1ccccc1)C(=O)O"
R_PHENYLPROPANOIC_ACID = "C[C@@H](c1ccccc1)C(=O)O"


def test_chemlex_enantiomer_flags_an_aichemeco_acid_by_its_flat_key(
    tmp_path: Path,
) -> None:
    """Chemlex holds (R)-2-phenylpropanoic acid, the set holds (S): same flat key, different stereo
    key. The match is flat, so the (S) row is flagged; a benzoic acid row is not."""
    assert flat_key(S_PHENYLPROPANOIC_ACID) == flat_key(R_PHENYLPROPANOIC_ACID)
    assert stereo_key(S_PHENYLPROPANOIC_ACID) != stereo_key(R_PHENYLPROPANOIC_ACID)
    write_chemlex_like(tmp_path, R_PHENYLPROPANOIC_ACID, CYCLOHEXYLAMINE)
    rows = pd.DataFrame(
        {
            "key_a_flat": [
                flat_key(S_PHENYLPROPANOIC_ACID),
                flat_key(BENZOIC_ACID_OTHER_SPELLING),
            ],
            "key_b_flat": [flat_key("NCc1ccccc1")] * 2,
            "key_a_stereo": [
                stereo_key(S_PHENYLPROPANOIC_ACID),
                stereo_key(BENZOIC_ACID_OTHER_SPELLING),
            ],
            "key_b_stereo": [stereo_key("NCc1ccccc1")] * 2,
            "std_version": [STD.std_version] * 2,
        }
    )
    config = yaml.safe_load(AICHEMECO_CONFIG.read_text(encoding="utf-8"))
    args = argparse.Namespace(config=AICHEMECO_CONFIG, root=tmp_path, name="aichemeco")
    rule = load_class(Path("configs/classes/amide_coupling.yml"))
    shared = benchmark_script.shares_named_test_substrate(args, config, rule, rows)
    assert shared.tolist() == [True, False]


def test_report_counts_left_out_rows_apart_from_all_flagged_rows(
    tmp_path: Path,
) -> None:
    """Benzoic acid in Chemlex flags four rows: three in class (left out of scoring) and the
    out-of-class N,O-dimethylhydroxylamine amide, which would not have been scored anyway."""
    import json

    raw, pinned = prepare_aichemeco(tmp_path)
    write_chemlex_like(tmp_path, BENZOIC_ACID_OTHER_SPELLING, CYCLOHEXYLAMINE)
    run_aichemeco(tmp_path, raw, pinned)
    labels = aichemeco_labels(tmp_path)
    report = json.loads(
        (aichemeco_out(tmp_path) / "labels.report.json").read_text(encoding="utf-8")
    )
    flagged = labels["shares_test_substrate"]
    assert report["rows_sharing_test_substrate"] == int(flagged.sum()) == 4
    assert report["rows_left_out_for_test_substrate"] == int(
        (flagged & labels["in_class"]).sum()
    )
    assert report["rows_left_out_for_test_substrate"] == 3


def test_aichemeco_printed_line_counts_the_left_out_rows(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    raw, pinned = prepare_aichemeco(tmp_path)
    write_chemlex_like(tmp_path, BENZOIC_ACID_OTHER_SPELLING, CYCLOHEXYLAMINE)
    capsys.readouterr()
    run_aichemeco(tmp_path, raw, pinned)
    assert "(3 left out for a test substrate)" in capsys.readouterr().out


def test_aichemeco_sharing_nothing_leaves_out_zero_rows(tmp_path: Path) -> None:
    import json

    raw, pinned = prepare_aichemeco(tmp_path)
    run_aichemeco(tmp_path, raw, pinned)
    report = json.loads(
        (aichemeco_out(tmp_path) / "labels.report.json").read_text(encoding="utf-8")
    )
    assert report["rows_left_out_for_test_substrate"] == 0


def test_in_class_row_whose_amine_has_two_nh_groups_is_not_scored() -> None:
    """`scored_rows` is in_class AND the single-group rule: piperazine carries two amine groups, so
    a row marked in class with it is still not scored (the group_fails half of ADR 050 item 2)."""
    rule = load_class(Path("configs/classes/amide_coupling.yml"))
    rows = pd.DataFrame(
        {
            "substrate_a": ["O=C(O)c1ccccc1", "O=C(O)c1ccccc1"],
            "substrate_b": ["NCc1ccccc1", "C1CNCCN1"],
            "in_class": [True, True],
        }
    )
    none_shared = pd.Series([False, False])
    assert benchmark_script.scored_rows(rows, rule, none_shared).tolist() == [
        True,
        False,
    ]


# --- jacs25 (BH validation set, ADR 046, ADR 049): made-up CSV, never the real file; written 2026-11-27 ---

JACS_CONFIG = Path("configs/benchmarks/jacs25.yml")


def jacs_out(root: Path) -> Path:
    return root / "private" / "benchmarks" / "jacs25"


def run_jacs(root: Path, raw: Path, pinned: Path) -> None:
    benchmark(["jacs25", str(root), str(raw), "--config", str(pinned)])


def prepare_jacs(root: Path) -> tuple[Path, Path]:
    """Synthetic two-source CSV, its JACS.25 rows ingested, and the real jacs25 config pinned to it."""
    from bh_hte_synthetic import BOTH_ROWS, sha256, write_csv

    raw = write_csv(root / "bh.csv", BOTH_ROWS)
    ingest(["jacs25", str(raw), str(root)])
    config = yaml.safe_load(JACS_CONFIG.read_text(encoding="utf-8"))
    pinned = root / "jacs25.yml"
    pinned.write_text(
        yaml.safe_dump({**config, "raw_sha256": sha256(raw)}), encoding="utf-8"
    )
    return raw, pinned


def test_jacs25_config_is_a_validation_set_pinned_to_the_same_file_as_bh_hte() -> None:
    config = yaml.safe_load(JACS_CONFIG.read_text(encoding="utf-8"))
    jnj = yaml.safe_load(BH_CONFIG.read_text(encoding="utf-8"))
    assert config["name"] == "jacs25"
    assert config["licence"] == "open"
    assert config["class"] == "buchwald_hartwig"
    assert config["roles"] == ["aryl_halide", "amine"]
    assert config["label_source"] == "authors"
    assert config["split"] == "validation"
    assert config["raw_sha256"] == jnj["raw_sha256"]


def test_bh_hte_config_says_it_is_the_test_split() -> None:
    assert yaml.safe_load(BH_CONFIG.read_text(encoding="utf-8"))["split"] == "test"


def test_ingest_has_a_jacs25_adapter() -> None:
    from ingest import ADAPTERS

    assert "jacs25" in ADAPTERS


def test_ingest_of_jacs25_holds_only_merck_records(tmp_path: Path) -> None:
    prepare_jacs(tmp_path)
    records = pq.read_table(tmp_path / "jacs25" / "1_records.parquet")
    assert records.column("record_id").to_pylist() == [
        f"jacs25:{i}" for i in range(20, 25)
    ]


def test_jacs25_flags_the_rows_with_a_jnj25_aryl_halide_or_amine(
    tmp_path: Path,
) -> None:
    """Bromobenzene (other spelling) and morpholine (other spelling) match by flat key, not string."""
    from rdkit import Chem

    raw, pinned = prepare_jacs(tmp_path)
    run_jacs(tmp_path, raw, pinned)
    labels = pd.read_parquet(jacs_out(tmp_path) / "labels.parquet")
    assert len(labels) == 5
    assert pd.api.types.is_bool_dtype(labels["shares_test_substrate"])
    flagged = dict(
        zip(labels["substrate_a"], labels["shares_test_substrate"], strict=True)
    )
    expected = {
        Chem.CanonSmiles(smiles): shares
        for smiles, shares in {
            "Brc1ccccc1": True,
            "Cc1ccc(Br)cc1": True,
            "COc1ccc(Br)cc1": False,
            "Nc1ccc(Br)cc1": False,
            "N#Cc1ccc(Br)cc1": False,
        }.items()
    }
    assert flagged == expected
    assert sorted(labels["label"]) == [False, False, True, True, True]
    assert labels["in_class"].all()


def test_jacs25_report_counts_what_is_shared_and_what_is_scored(tmp_path: Path) -> None:
    import json

    raw, pinned = prepare_jacs(tmp_path)
    run_jacs(tmp_path, raw, pinned)
    report = json.loads(
        (jacs_out(tmp_path) / "labels.report.json").read_text(encoding="utf-8")
    )
    assert report["benchmark"] == "jacs25"
    assert report["rows"] == 5
    assert report["rows_in_class"] == 5
    assert report["reactions"] == 5
    assert report["pairs"] == 5
    assert report["conditions_per_pair"] == {"1": 5}
    assert report["reactions_outside_single_site"] == 1  # 4-bromoaniline, free NH2
    assert report["rows_sharing_test_substrate"] == 2
    assert (
        report["rows_left_out_for_test_substrate"] == 2
    )  # both in class, both single-site
    assert report["rows_scored"] == 2  # 4-bromoanisole (1) and 4-bromobenzonitrile (0)
    assert report["positive_share_scored"] == 0.5


def test_jacs25_never_reads_a_jnj25_label(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The reader is called for 'jacs25' only; JnJ keys come from structure columns."""
    raw, pinned = prepare_jacs(tmp_path)
    calls: list[tuple[object, ...]] = []
    real = benchmark_script.authors_labels

    def spy(raw_file: object, name: str = "bh_hte") -> pd.DataFrame:
        calls.append((name,))
        return real(raw_file, name)  # type: ignore[arg-type]

    monkeypatch.setattr(benchmark_script, "authors_labels", spy)
    run_jacs(tmp_path, raw, pinned)
    assert calls
    assert set(calls) == {("jacs25",)}


def test_jacs25_printed_line_may_show_a_share(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    raw, pinned = prepare_jacs(tmp_path)
    capsys.readouterr()
    run_jacs(tmp_path, raw, pinned)
    printed = capsys.readouterr().out
    assert printed.startswith("jacs25:")
    assert "%" in printed


def test_jacs25_sha_mismatch_writes_nothing(tmp_path: Path) -> None:
    raw, pinned = prepare_jacs(tmp_path)
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    config["raw_sha256"] = "0" * 64
    pinned.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises((ValueError, SystemExit)):
        run_jacs(tmp_path, raw, pinned)
    assert not jacs_out(tmp_path).exists()


def test_jacs25_and_bh_hte_write_into_their_own_folders(tmp_path: Path) -> None:
    """Both run on one two-source file; neither touches the other's folder. Here the JnJ rows
    carry valid labels, because bh_hte reads them; only the other source's label is garbage."""
    from bh_hte_synthetic import MERCK_ROWS, OTHER_ROW, ROWS, sha256, write_csv

    raw = write_csv(
        tmp_path / "bh.csv",
        [*ROWS[:4], *MERCK_ROWS, OTHER_ROW[:-1] + ("do-not-read",)],
    )
    ingest(["jacs25", str(raw), str(tmp_path)])
    ingest(["bh_hte", str(raw), str(tmp_path)])
    config = yaml.safe_load(JACS_CONFIG.read_text(encoding="utf-8"))
    pinned = tmp_path / "jacs25.yml"
    pinned.write_text(
        yaml.safe_dump({**config, "raw_sha256": sha256(raw)}), encoding="utf-8"
    )
    bh_config = yaml.safe_load(BH_CONFIG.read_text(encoding="utf-8"))

    bh_pinned = tmp_path / "bh_hte.yml"
    bh_pinned.write_text(
        yaml.safe_dump({**bh_config, "raw_sha256": sha256(raw)}), encoding="utf-8"
    )
    run_jacs(tmp_path, raw, pinned)
    benchmark(["bh_hte", str(tmp_path), str(raw), "--config", str(bh_pinned)])
    jacs = pd.read_parquet(jacs_out(tmp_path) / "labels.parquet")
    jnj = pd.read_parquet(
        tmp_path / "private" / "benchmarks" / "bh_hte" / "labels.parquet"
    )
    assert (len(jacs), len(jnj)) == (5, 4)
    assert "shares_test_substrate" not in jnj.columns


def test_authors_split_without_a_split_key_stops(tmp_path: Path) -> None:
    raw, pinned = prepare_jacs(tmp_path)
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    del config["split"]
    pinned.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises(ValueError, match="split must be one of"):
        run_jacs(tmp_path, raw, pinned)
    assert not jacs_out(tmp_path).exists()


def test_jacs25_labels_carry_the_scored_column_the_report_counts(
    tmp_path: Path,
) -> None:
    """The scored rows are decided once, in the stage, and written as a column, so evaluation
    reads them rather than rebuilding the rule (pr-reviewer, 2026-11-27). Of the five Merck rows
    the two sharing a JnJ25 substrate and the free-NH2 aryl bromide are not scored."""
    raw, pinned = prepare_jacs(tmp_path)
    run_jacs(tmp_path, raw, pinned)
    labels = pd.read_parquet(jacs_out(tmp_path) / "labels.parquet")
    assert int(labels["scored"].sum()) == 2
    assert not (labels["scored"] & labels["shares_test_substrate"]).any()
    assert not (labels["scored"] & ~labels["in_class"]).any()


def test_jacs25_config_cannot_call_itself_a_test(tmp_path: Path) -> None:
    """split: test on jacs25 would skip the ADR 049 flag; the stage refuses it before any label is
    read (Codex review, 2026-11-27)."""
    raw, pinned = prepare_jacs(tmp_path)
    config = yaml.safe_load(pinned.read_text(encoding="utf-8"))
    pinned.write_text(yaml.safe_dump({**config, "split": "test"}), encoding="utf-8")
    with pytest.raises(ValueError, match="'validation' for jacs25"):
        run_jacs(tmp_path, raw, pinned)
    assert not jacs_out(tmp_path).exists()


def test_jacs25_with_nothing_scored_writes_counts_and_no_share(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Only the row sharing a JnJ25 aryl halide: no row is scored, the share is null, the count of
    rows left out is still written and printed."""
    import json

    from bh_hte_synthetic import MERCK_ROWS, ROWS, sha256, write_csv

    raw = write_csv(tmp_path / "bh.csv", [*ROWS[:4], MERCK_ROWS[0]])
    ingest(["jacs25", str(raw), str(tmp_path)])
    config = yaml.safe_load(JACS_CONFIG.read_text(encoding="utf-8"))
    pinned = tmp_path / "jacs25.yml"
    pinned.write_text(
        yaml.safe_dump({**config, "raw_sha256": sha256(raw)}), encoding="utf-8"
    )
    run_jacs(tmp_path, raw, pinned)
    report = json.loads((jacs_out(tmp_path) / "labels.report.json").read_text())
    assert report["rows_scored"] == 0
    assert report["rows_sharing_test_substrate"] == 1
    assert report["rows_left_out_for_test_substrate"] == 1
    assert report["positive_share_scored"] is None
    printed = capsys.readouterr().out
    assert "n/a" in printed
    assert "(1 left out for a test substrate)" in printed
    assert "JnJ25 substrate" not in printed


def test_reading_jacs25_never_parses_a_line_of_another_source(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every line handed to the parser for the labels or structure of jacs25 is a Merck line: the
    skiprows filter keeps the header and the set's own lines only (Codex review, 2026-11-27)."""
    from bh_hte_synthetic import BOTH_ROWS, write_csv

    import platepu.ingest.bh_hte as module

    raw = write_csv(tmp_path / "bh.csv", BOTH_ROWS)
    parsed: list[pd.DataFrame] = []
    real = pd.read_csv

    def spy(*args: object, **kwargs: object) -> pd.DataFrame:
        table = real(*args, **kwargs)  # type: ignore[call-overload]
        if kwargs.get("usecols") != ["Source"]:
            parsed.append(table)
        return table

    monkeypatch.setattr(module.pd, "read_csv", spy)
    module.read_bh_hte(raw, name="jacs25")
    module.authors_labels(raw, name="jacs25")
    assert parsed
    assert all(set(table["Source"]) == {"Merck 2025"} for table in parsed)


# --- the report names the labels file it was written with (Codex review, 2026-12-01) ---------


def test_aichemeco_report_names_the_labels_file_by_table_sha256(tmp_path: Path) -> None:
    import json

    from platepu.io import sha256

    raw, pinned = prepare_aichemeco(tmp_path)
    run_aichemeco(tmp_path, raw, pinned)
    report = json.loads(
        (aichemeco_out(tmp_path) / "labels.report.json").read_text(encoding="utf-8")
    )
    assert report["table_sha256"] == sha256(aichemeco_out(tmp_path) / "labels.parquet")


def test_jacs25_report_names_the_labels_file_by_table_sha256(tmp_path: Path) -> None:
    import json

    from platepu.io import sha256

    raw, pinned = prepare_jacs(tmp_path)
    run_jacs(tmp_path, raw, pinned)
    report = json.loads(
        (jacs_out(tmp_path) / "labels.report.json").read_text(encoding="utf-8")
    )
    assert report["table_sha256"] == sha256(jacs_out(tmp_path) / "labels.parquet")

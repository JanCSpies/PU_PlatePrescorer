"""Tests for scripts/score.py, stage S: the stage F guard and one run on a tiny invented tree.

The contract: the stage F report carries the hashes of its inputs and of its table
(``table_sha256``), the reported table holds every positive pair (``check_reported``), and stage
7a's report must vouch for both of its tables (``positives.report.json`` with ``table_sha256`` and
``reported_sha256``, written by ``vouch_stage_7a``). Every molecule is invented (open, hand-written; no
Pistachio or inventory row) and every key is a made-up string, the flat key being the stereo
key in lower case unless a test says otherwise.

The tree (amide_coupling), built by ``write_tree``:

- library space: 4 acids (``LA1``..``LA4``) and 4 amines (``LN1``..``LN4``), small and aliphatic; the
  grid is 4 x 4 = 16 pairs. ``LA3`` is a stereocentre, ``CC[C@H](C)C(=O)O``.
- P, 16 rows of width ``all``: 12 literature pairs (4 biaryl or naphthyl acids x 3 aryl amines, none
  in the library) and 4 rows in the grid: (LA1, LN1), (LA2, LN2), (LA3S, LN1) and (LA3, LN1), where
  ``LA3S`` is the other enantiomer of ``LA3`` and shares its flat key ``la3``. The last two are one
  flat pair, so P is 15 flat pairs; the one the flat de-duplication drops is (LA3, LN1).
- reported, 18 pairs: the 16 rows of P, the grid pair (LA4, LN4) that was reported and failed (label
  ``negative``), and one pair outside the grid.

So the grid holds 16 pairs, 3 leave as ``pair_in_p``, 1 as ``pair_reported``, and 12 are ranked.
"""

import hashlib
import json
import re
from pathlib import Path

import features as features_script
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import yaml
from score import main as score_main
from select_space import main as select_main

from platepu.classify.engine import load_class
from platepu.features.substrate import FeatureConfig
from platepu.io import config_digest, sha256, space_path
from platepu.library.pairs import FLAT_KEYS, PAIR_KEYS
from platepu.library.select import Campaign
from platepu.score.config import load_score_config
from platepu.score.fit import out_of_fold_scores
from platepu.score.pairs import cut_over_cap, pair_heavy_atoms, pair_matrix

CLASS = "amide_coupling"
STD = "std1"
FEATURES = FeatureConfig(near_radius=2, near_bits=2048, near_distance=5)

CONFIG_YAML = """\
p_width: {p_width}
size_bin_min_positives: {min_positives}
n_folds: 2
learner_params:
  max_iter: 20
  early_stopping: false
  min_samples_leaf: 1
seed: 7
"""

LIBRARY = [
    ("acid", "LA1", "CC(=O)O"),
    ("acid", "LA2", "CCC(=O)O"),
    ("acid", "LA3", "CC[C@H](C)C(=O)O"),
    ("acid", "LA4", "OC(=O)C1CCCC1"),
    ("amine", "LN1", "CCN"),
    ("amine", "LN2", "CCCN"),
    ("amine", "LN3", "NC1CCCCC1"),
    ("amine", "LN4", "CCCCN"),
]
LITERATURE_ACIDS = {
    "PA1": "OC(=O)c1ccc(cc1)c1ccccc1",
    "PA2": "OC(=O)c1ccc2ccccc2c1",
    "PA3": "OC(=O)c1ccc(Cl)cc1c1ccccc1",
    "PA4": "OC(=O)c1cccc2ccccc12",
}
LITERATURE_AMINES = {
    "PN1": "NCc1ccc(cc1)c1ccccc1",
    "PN2": "NCc1ccc2ccccc2c1",
    "PN3": "Nc1ccc(cc1)c1ccccc1",
}
SMILES = (
    {key: smiles for _, key, smiles in LIBRARY} | LITERATURE_ACIDS | LITERATURE_AMINES
)
SMILES["LA3S"] = "CC[C@@H](C)C(=O)O"
FLAT = {"LA3S": "la3"}
GRID_P_PAIRS = [("LA1", "LN1"), ("LA2", "LN2"), ("LA3S", "LN1"), ("LA3", "LN1")]
REPORTED_ONLY = ("LA4", "LN4")
EXPECTED_KNOWN = {
    ("LA1", "LN1"): "pair_in_p",
    ("LA2", "LN2"): "pair_in_p",
    ("LA3", "LN1"): "pair_in_p",
    ("LA4", "LN4"): "pair_reported",
}
SCORE_COLUMNS = [
    "key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat", "substrate_a", "substrate_b",
    "score", "fold", "std_version", "licence",
]  # fmt: skip


def pair_frame(pairs: list[tuple[str, str]]) -> pd.DataFrame:
    """The pair columns of stage 7a's tables, the SMILES taken from ``SMILES``."""
    return pd.DataFrame(
        {
            "key_a_stereo": [a for a, _ in pairs],
            "key_b_stereo": [b for _, b in pairs],
            "key_a_flat": [FLAT.get(a, a.lower()) for a, _ in pairs],
            "key_b_flat": [FLAT.get(b, b.lower()) for _, b in pairs],
            "substrate_a": [SMILES.get(a, "C") for a, _ in pairs],
            "substrate_b": [SMILES.get(b, "C") for _, b in pairs],
            "n_reports": 1,
            "std_version": STD,
            "licence": "open",
        }
    )


def write_tree(root: Path) -> None:
    """Positives, reported and the ``library`` space under ``root`` at the designed paths."""
    literature = [(a, n) for a in LITERATURE_ACIDS for n in LITERATURE_AMINES]
    p_pairs = literature + GRID_P_PAIRS
    positives = pair_frame(p_pairs).assign(family="all")
    reported = pd.concat(
        [
            pair_frame(p_pairs).assign(label="positive"),
            pair_frame([REPORTED_ONLY, ("LA4", "OUTSIDE")]).assign(label="negative"),
        ],
        ignore_index=True,
    )
    for name, frame in (("positives", positives), ("reported", reported)):
        path = root / "positives" / CLASS / f"{name}.parquet"
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_parquet(path)
    vouch_stage_7a(root)
    write_space(root, "library", LIBRARY)


def vouch_stage_7a(root: Path) -> None:
    """Write the ``positives.report.json`` stage 7a leaves, vouching for both tables as they are.

    A test that rewrites one of the two tables calls this again when it wants to get past the
    check that the pair is one run's and reach a later refusal.
    """
    folder = root / "positives" / CLASS
    report = {
        "table_sha256": sha256(folder / "positives.parquet"),
        "reported_sha256": sha256(folder / "reported.parquet"),
        "class_config_digest": config_digest(Path(f"configs/classes/{CLASS}.yml")),
    }
    (folder / "positives.report.json").write_text(json.dumps(report), encoding="utf-8")


def write_space(root: Path, space: str, rows: list[tuple[str, str, str]]) -> None:
    """A space table of (role, key, smiles) rows at ``space_path``, internal licence.

    Like the inventory's, it carries ``source_smiles``, one container per compound, which the
    select step reads.
    """
    table = pd.DataFrame(
        {
            "role": [role for role, _, _ in rows],
            "key_stereo": [key for _, key, _ in rows],
            "key_flat": [key.lower() for _, key, _ in rows],
            "smiles": [smiles for _, _, smiles in rows],
            "source_smiles": [[smiles] for _, _, smiles in rows],
            "std_version": STD,
            "licence": "internal",
        }
    )
    path = space_path(root, CLASS, space)
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_parquet(path)


def run_features(root: Path, space: str = "library") -> Path:
    features_script.main([CLASS, str(root), "--space", space])
    return root / "private" / "features" / CLASS / f"{space}.parquet"


def write_config(
    directory: Path,
    p_width: str = "all",
    name: str = "pu_hgb_test.yml",
    min_positives: str = "1",
) -> Path:
    path = directory / name
    path.write_text(
        CONFIG_YAML.format(p_width=p_width, min_positives=min_positives),
        encoding="utf-8",
    )
    return path


def run(root: Path, config: Path, space: str = "library") -> Path:
    score_main([CLASS, str(root), "--space", space, "--config", str(config)])
    return root / "private" / "scores" / CLASS / space / f"{config.stem}"


@pytest.fixture
def tree(tmp_path: Path) -> Path:
    """A root with every input of stage S written, stage F included."""
    root = tmp_path / "derived"
    write_tree(root)
    run_features(root)
    return root


# --- one run ------------------------------------------------------------------------------------


def test_the_scores_land_at_the_designed_path_with_the_designed_columns(
    tree: Path,
) -> None:
    stem = run(tree, write_config(tree.parent))
    assert stem == tree / "private" / "scores" / CLASS / "library" / "pu_hgb_test"
    table = pq.read_table(stem.with_suffix(".parquet"))
    assert table.column_names == SCORE_COLUMNS
    types = {field.name: field.type for field in table.schema}
    assert types["score"] == pa.float32()
    assert types["fold"] == pa.int8()
    for name in ("key_a_stereo", "substrate_a", "std_version", "licence"):
        assert pa.types.is_string(types[name]) or pa.types.is_large_string(types[name])
    assert (stem.parent / "pu_hgb_test.rejected.parquet").exists()
    assert (stem.parent / "pu_hgb_test.report.json").exists()


def test_the_scored_pairs_are_the_grid_without_the_known_pairs(tree: Path) -> None:
    stem = run(tree, write_config(tree.parent))
    scores = pd.read_parquet(stem.with_suffix(".parquet"))
    scored = set(zip(scores["key_a_stereo"], scores["key_b_stereo"], strict=True))
    grid = {(a, n) for _, a, _ in LIBRARY[:4] for _, n, _ in LIBRARY[4:]}
    assert len(scores) == 12
    assert scored == grid - set(EXPECTED_KNOWN)


def test_the_rejected_rows_are_exactly_the_known_grid_pairs_with_their_reasons(
    tree: Path,
) -> None:
    stem = run(tree, write_config(tree.parent))
    rejected = pd.read_parquet(stem.parent / "pu_hgb_test.rejected.parquet")
    found = {
        (a, b): reason
        for a, b, reason in zip(
            rejected["key_a_stereo"],
            rejected["key_b_stereo"],
            rejected["reason"],
            strict=True,
        )
    }
    assert found == EXPECTED_KNOWN
    assert len(rejected) == 4


def test_the_score_table_is_stamped_with_one_std_version_and_the_strictest_licence(
    tree: Path,
) -> None:
    """P is open, the library is internal: every row is internal."""
    stem = run(tree, write_config(tree.parent))
    scores = pd.read_parquet(stem.with_suffix(".parquet"))
    assert set(scores["std_version"]) == {STD}
    assert set(scores["licence"]) == {"internal"}


def test_every_pair_is_scored_by_one_of_the_folds(tree: Path) -> None:
    stem = run(tree, write_config(tree.parent))
    scores = pd.read_parquet(stem.with_suffix(".parquet"))
    assert set(scores["fold"]) <= {0, 1}
    assert scores["score"].between(0, 1).all()


def test_the_report_holds_the_counts_and_keys_of_the_design(tree: Path) -> None:
    config = write_config(tree.parent)
    stem = run(tree, config)
    report = json.loads(stem.with_suffix(".report.json").read_text(encoding="utf-8"))
    assert (report["stage"], report["class"], report["space"]) == (
        "score",
        CLASS,
        "library",
    )
    assert (report["config"], report["p_width"], report["std_version"]) == (
        str(config),
        "all",
        STD,
    )
    assert report["rows_in"] == {
        "positives": 16, "reported": 18, "space_a": 4, "space_b": 4, "substrates": 16,
    }  # fmt: skip
    assert set(report["inputs_sha256"]) == {
        "positives",
        "reported",
        "space",
        "features",
    }
    assert re.fullmatch(r"[0-9a-f]{64}", report["inputs_sha256"]["features"])
    assert (report["grid_pairs"], report["rows_out"]) == (16, 12)
    assert report["known"] == {
        "pair_in_p": 3,
        "pair_reported": 1,
        "product_over_cap": 0,
    }
    for key in (
        "n_positives", "n_positives_in_grid", "n_unlabeled_flat", "size_bin_min_positives",
        "positive_score_deciles", "score_deciles", "n_distinct_scores", "largest_tie",
        "spearman_heavy_atoms", "in_grid_positive_auc", "folds", "size_weights",
        "configs", "git_commit", "written_at",
    ):  # fmt: skip
        assert key in report
    assert report["n_positives"] == 15  # 16 rows, one flat pair twice
    assert report["n_positives_in_grid"] == 3
    assert report["n_unlabeled_flat"] == 12
    assert report["size_weights"]["effective_positives"] <= report["n_positives"]


def test_two_runs_are_identical_apart_from_the_time(tree: Path) -> None:
    config = write_config(tree.parent)
    stem = run(tree, config)
    first = pd.read_parquet(stem.with_suffix(".parquet"))
    first_report = json.loads(
        stem.with_suffix(".report.json").read_text(encoding="utf-8")
    )
    run(tree, config)
    second = pd.read_parquet(stem.with_suffix(".parquet"))
    second_report = json.loads(
        stem.with_suffix(".report.json").read_text(encoding="utf-8")
    )
    assert first.equals(second)
    first_report.pop("written_at")
    second_report.pop("written_at")
    assert first_report == second_report


# --- what it refuses ----------------------------------------------------------------------------


def test_a_space_whose_stage_f_table_was_never_built_is_refused(tmp_path: Path) -> None:
    """The tree has positives and a library but stage F never ran: the missing table is named."""
    root = tmp_path / "derived"
    write_tree(root)
    with pytest.raises(ValueError, match="stage F"):
        run(root, write_config(tmp_path))
    assert not (root / "private" / "scores").exists()


def test_a_space_name_that_is_not_a_plain_name_is_refused(tree: Path) -> None:
    with pytest.raises(ValueError, match="space"):
        run(tree, write_config(tree.parent), space="../x")
    assert not (tree / "private" / "scores").exists()


def test_a_second_space_is_ranked_beside_the_first_and_touches_none_of_its_files(
    tree: Path,
) -> None:
    """One config, two inventories: two score tables under their own space folders."""
    config = write_config(tree.parent)
    first = run(tree, config)
    before = {
        path: path.read_bytes()
        for path in first.parent.iterdir()
        if path.suffix != ".json"
    }
    write_space(
        tree,
        "other",
        [
            ("acid", "OA1", "CCCC(=O)O"),
            ("acid", "OA2", "OC(=O)C1CC1"),
            ("amine", "ON1", "CCCCCN"),
            ("amine", "ON2", "NC1CCCC1"),
        ],
    )
    run_features(tree, "other")
    second = run(tree, config, space="other")
    assert second.parent != first.parent
    assert second.with_suffix(".parquet").exists()
    assert len(pd.read_parquet(second.with_suffix(".parquet"))) == 4
    assert {path: path.read_bytes() for path in before} == before


def test_a_width_the_class_does_not_declare_is_refused_and_nothing_is_written(
    tree: Path,
) -> None:
    config = write_config(tree.parent, p_width="NOT_A_FAMILY")
    with pytest.raises(ValueError, match="NOT_A_FAMILY"):
        run(tree, config)
    assert not (tree / "private" / "scores").exists()


def test_a_declared_width_that_selects_no_positive_is_refused(tree: Path) -> None:
    """HATU_DIPEA_DMF is a family of the class, but every positive of the tree is of width 'all'."""
    with pytest.raises(ValueError, match="HATU_DIPEA_DMF"):
        run(tree, write_config(tree.parent, p_width="HATU_DIPEA_DMF"))
    assert not (tree / "private" / "scores").exists()


def refresh_stage_f_hashes(root: Path) -> None:
    """Make the stage F report of ``library`` carry the hashes of the inputs on disk.

    For a test that changes an input after stage F and wants to reach a refusal further on than the
    hash check: stage F is not re-run, only its record of the inputs is brought up to date.
    """
    path = root / "private" / "features" / CLASS / "library.report.json"
    report = json.loads(path.read_text(encoding="utf-8"))
    report["inputs_sha256"] = {
        "positives": sha256(root / "positives" / CLASS / "positives.parquet"),
        "space": sha256(space_path(root, CLASS, "library")),
    }
    path.write_text(json.dumps(report), encoding="utf-8")


def test_a_space_of_another_standardisation_than_the_positives_is_refused(
    tree: Path,
) -> None:
    """The library table is rewritten as std2 and stage F's record of it brought up to date, so the
    hash check passes and the refusal is the standardisation's. One run, one standardisation."""
    path = space_path(tree, CLASS, "library")
    pd.read_parquet(path).assign(std_version="std2").to_parquet(path)
    refresh_stage_f_hashes(tree)
    with pytest.raises(ValueError, match="std_version"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_a_space_changed_after_stage_f_is_refused_by_its_hash(tree: Path) -> None:
    """A substrate is added to the library after stage F: the feature table has no row for it."""
    write_space(tree, "library", [*LIBRARY, ("amine", "LN5", "CCCCCN")])
    with pytest.raises(ValueError, match="inputs_sha256") as raised:
        run(tree, write_config(tree.parent))
    assert "re-run stage F" in str(raised.value)
    assert not (tree / "private" / "scores").exists()


def test_positives_changed_after_stage_f_are_refused_by_their_hash(tree: Path) -> None:
    path = tree / "positives" / CLASS / "positives.parquet"
    pd.read_parquet(path).iloc[:-1].to_parquet(path)
    vouch_stage_7a(
        tree
    )  # stage 7a's own report is brought up to date: stage F's is not
    with pytest.raises(ValueError, match="inputs_sha256"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_a_reported_table_that_lacks_a_positive_pair_is_refused(tree: Path) -> None:
    """(LA1, LN1) is in P but not in the reported table: the two are not from one stage 7a run."""
    path = tree / "positives" / CLASS / "reported.parquet"
    reported = pd.read_parquet(path)
    gone = (reported["key_a_stereo"] == "LA1") & (reported["key_b_stereo"] == "LN1")
    reported[~gone].to_parquet(path)
    vouch_stage_7a(tree)  # the hashes agree, so it is the pair check that refuses
    with pytest.raises(ValueError, match="not in the reported table"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_a_reported_table_swapped_after_stage_7a_is_refused(tree: Path) -> None:
    """Another run's reported table: (LA1, LN1), a positive pair, is missing."""
    path = tree / "positives" / CLASS / "reported.parquet"
    reported = pd.read_parquet(path)
    gone = (reported["key_a_stereo"] == "LA1") & (reported["key_b_stereo"] == "LN1")
    reported[~gone].to_parquet(path)
    with pytest.raises(ValueError, match="re-run stage 7a"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_a_reported_table_that_keeps_every_positive_but_lacks_a_reported_only_pair_is_refused(
    tree: Path,
) -> None:
    """(LA4, LN4) was reported and failed. Without it the pair-subset check passes, and the pair
    would be ranked as unknown: only the hash of the reported table tells the two runs apart."""
    path = tree / "positives" / CLASS / "reported.parquet"
    reported = pd.read_parquet(path)
    gone = (reported["key_a_stereo"] == "LA4") & (reported["key_b_stereo"] == "LN4")
    assert gone.sum() == 1
    reported[~gone].to_parquet(path)
    with pytest.raises(ValueError, match="re-run stage 7a"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_positives_swapped_after_stage_7a_are_refused(tree: Path) -> None:
    """The report says which positives stage 7a wrote; these are not they."""
    path = tree / "positives" / CLASS / "positives.parquet"
    pd.read_parquet(path).iloc[:-1].to_parquet(path)
    with pytest.raises(ValueError, match="re-run stage 7a"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_positives_without_a_stage_7a_report_are_refused(tree: Path) -> None:
    (tree / "positives" / CLASS / "positives.report.json").unlink()
    with pytest.raises(ValueError, match="re-run stage 7a"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_a_stage_7a_report_without_the_reported_hash_is_refused(tree: Path) -> None:
    """A stage 7a report that hashes only the positives."""
    path = tree / "positives" / CLASS / "positives.report.json"
    report = json.loads(path.read_text(encoding="utf-8"))
    del report["reported_sha256"]
    path.write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="re-run stage 7a"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_a_feature_table_with_the_same_schema_but_other_bytes_is_refused(
    tree: Path,
) -> None:
    """The table is rewritten without its first substrate: schema, widths and the report's
    other fields all still agree, so only the hash of the bytes can tell."""
    path = tree / "private" / "features" / CLASS / "library.parquet"
    table = pq.read_table(path)
    pq.write_table(table.slice(1), path)
    assert pq.read_schema(path).equals(table.schema)
    with pytest.raises(ValueError, match="re-run stage F"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


def test_a_feature_report_that_does_not_hash_its_table_is_refused(tree: Path) -> None:
    """A stage F report without ``table_sha256``."""
    path = tree / "private" / "features" / CLASS / "library.report.json"
    report = json.loads(path.read_text(encoding="utf-8"))
    del report["table_sha256"]
    path.write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="re-run stage F"):
        run(tree, write_config(tree.parent))
    assert not (tree / "private" / "scores").exists()


# --- what it writes ------------------------------------------------------------------------------


def test_the_report_names_the_score_table_by_its_bytes_and_the_class_config(
    tree: Path,
) -> None:
    stem = run(tree, write_config(tree.parent))
    report = json.loads(stem.with_suffix(".report.json").read_text(encoding="utf-8"))
    table_bytes = stem.with_suffix(".parquet").read_bytes()
    assert report["table_sha256"] == hashlib.sha256(table_bytes).hexdigest()
    assert report["class_config"] == f"configs/classes/{CLASS}.yml"
    assert f"configs/classes/{CLASS}.yml" in report["configs"]


def test_the_report_names_the_known_table_and_the_model_config_by_their_bytes(
    tree: Path,
) -> None:
    """The plate step trusts these two hashes to know it reads this run's known pairs and config."""
    config = write_config(tree.parent)
    stem = run(tree, config)
    report = json.loads(stem.with_suffix(".report.json").read_text(encoding="utf-8"))
    known = stem.parent / "pu_hgb_test.rejected.parquet"
    assert report["known_sha256"] == hashlib.sha256(known.read_bytes()).hexdigest()
    assert report["config_sha256"] == hashlib.sha256(config.read_bytes()).hexdigest()
    assert report["known_sha256"] != report["table_sha256"]


def test_the_report_hashes_are_those_of_the_files_the_run_read(tree: Path) -> None:
    stem = run(tree, write_config(tree.parent))
    report = json.loads(stem.with_suffix(".report.json").read_text(encoding="utf-8"))
    read = {
        "positives": tree / "positives" / CLASS / "positives.parquet",
        "reported": tree / "positives" / CLASS / "reported.parquet",
        "space": space_path(tree, CLASS, "library"),
        "features": tree / "private" / "features" / CLASS / "library.parquet",
    }
    assert report["inputs_sha256"] == {
        name: sha256(path) for name, path in read.items()
    }


def test_p_is_one_row_per_flat_pair_in_the_fit(tree: Path) -> None:
    """(LA3, LN1) and (LA3S, LN1) are stereoisomers of one pair: 16 rows in P, 15 flat pairs fitted,
    so a pair is never scored by a model that saw its twin."""
    positives = pd.read_parquet(tree / "positives" / CLASS / "positives.parquet")
    assert len(positives) == 16
    assert len(positives.drop_duplicates(["key_a_flat", "key_b_flat"])) == 15
    stem = run(tree, write_config(tree.parent))
    report = json.loads(stem.with_suffix(".report.json").read_text(encoding="utf-8"))
    assert report["n_positives"] == 15
    assert report["rows_in"]["positives"] == 16


def test_each_score_was_written_against_its_own_pair(tree: Path) -> None:
    """Rebuild the matrix by hand (P one row per flat pair, then the unlabeled grid pairs in grid
    order), fit it directly and compare pair by pair: a score written against the wrong row
    differs."""
    config = write_config(tree.parent)
    stem = run(tree, config)
    scores = pd.read_parquet(stem.with_suffix(".parquet"))
    acids = [key for role, key, _ in LIBRARY if role == "acid"]
    amines = [key for role, key, _ in LIBRARY if role == "amine"]
    grid_order = [(a, n) for a in acids for n in amines if (a, n) not in EXPECTED_KNOWN]
    assert list(zip(scores["key_a_stereo"], scores["key_b_stereo"], strict=True)) == (
        grid_order
    )
    positives = pd.read_parquet(
        tree / "positives" / CLASS / "positives.parquet"
    ).drop_duplicates(FLAT_KEYS)
    features = pd.read_parquet(
        tree / "private" / "features" / CLASS / "library.parquet"
    )
    rows = pd.concat([positives[PAIR_KEYS], scores[PAIR_KEYS]], ignore_index=True)
    target = (np.arange(len(rows)) < len(positives)).astype(int)
    loaded = load_score_config(config)
    sizes = pair_heavy_atoms(rows, features)
    direct, fold = out_of_fold_scores(
        pair_matrix(rows, features), target, loaded, sizes
    )
    assert np.array_equal(scores["score"].to_numpy(), direct[len(positives) :])
    assert np.array_equal(scores["fold"].to_numpy(), fold[len(positives) :])


def test_a_size_weighted_run_describes_its_weights(tree: Path) -> None:
    """The literature pairs of the tree are larger than the grid's: the small positives weigh more.

    Whether the weights move the scores is tested on noise in test_score_fit: on this tree P and
    U are separable, every leaf is pure and a weight cancels in its leaf value."""
    weighted = run(tree, write_config(tree.parent))
    report = json.loads(
        weighted.with_suffix(".report.json").read_text(encoding="utf-8")
    )
    assert report["size_bin_min_positives"] == 1
    assert (
        report["size_weights"]["weight_max"] > 1 > report["size_weights"]["weight_min"]
    )
    assert report["size_weights"]["effective_positives"] < 15


@pytest.mark.parametrize("strict", ["internal", "licensed"])
def test_the_licence_stamp_counts_a_stereo_row_the_flat_deduplication_drops(
    tree: Path, strict: str
) -> None:
    """Everything is open except one P row, (LA3, LN1), the twin that the flat de-duplication drops
    (it keeps (LA3S, LN1), the first). The stamp is still that row's licence."""
    positives_path = tree / "positives" / CLASS / "positives.parquet"
    positives = pd.read_parquet(positives_path)
    dropped = (positives["key_a_stereo"] == "LA3") & (
        positives["key_b_stereo"] == "LN1"
    )
    assert dropped.sum() == 1
    positives.assign(licence=np.where(dropped, strict, "open")).to_parquet(
        positives_path
    )
    vouch_stage_7a(tree)
    space_file = space_path(tree, CLASS, "library")
    pd.read_parquet(space_file).assign(licence="open").to_parquet(space_file)
    run_features(tree)
    stem = run(tree, write_config(tree.parent))
    scores = pd.read_parquet(stem.with_suffix(".parquet"))
    assert set(scores["licence"]) == {strict}


def test_positives_built_under_another_class_rule_are_refused(
    tree: Path, tmp_path: Path
) -> None:
    """Stage F re-run after a family changed, stage 7a not: the old positives lack the new recipe."""
    report_file = tree / "positives" / CLASS / "positives.report.json"
    report = json.loads(report_file.read_text(encoding="utf-8"))
    report["class_config_digest"] = "0" * 64
    report_file.write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="another configs/classes"):
        run(tree, write_config(tmp_path))


# --- --campaign: a pair over the lab's product-mass cap is known, not unlabeled -------------------
# The campaign's space is written by scripts/select_space.py from ``library`` under the campaign
# file's own name, as in a real run; stage S refuses any other table.


def write_campaign(
    directory: Path,
    name: str,
    cls: str = CLASS,
    cap: float = 160,
    space: str = "library",
) -> Path:
    path = directory / f"{name}.yml"
    path.write_text(
        yaml.safe_dump(
            {
                "class": cls,
                "space": space,
                "excluded_elements": [],
                "excluded_compounds": [],
                "max_product_mass": cap,
                "retained_acid_groups": ["[CX3](=O)[OX2H1,OX1-]"],
            }
        ),
        encoding="utf-8",
    )
    return path


def selected(root: Path, name: str, cap: float = 160) -> Path:
    """Write the campaign file ``name`` and cut ``library`` with it; the campaign file's path."""
    campaign = write_campaign(root.parent, name, cap=cap)
    select_main([CLASS, str(root), "--campaign", str(campaign)])
    return campaign


def run_capped(root: Path, config: Path, campaign: Path, space: str) -> Path:
    score_main(
        [CLASS, str(root), "--space", space, "--config", str(config)]
        + ["--campaign", str(campaign)]
    )
    return root / "private" / "scores" / CLASS / space / config.stem


def test_pair_over_the_cap_is_known_not_unlabeled(tree: Path) -> None:
    """Cap 160: N-cyclohexyl-2-methylbutanamide (183.30) and N-cyclohexylcyclopentanecarboxamide
    (195.31) are over. N-butylcyclopentanecarboxamide (169.27) is over too, and was reported: since
    2026-12-09 a known pair over the cap is ``product_over_cap`` as well (it cannot be measured, so
    it is not run). Every compound has a partner under 160, so the select step keeps the library."""
    campaign = selected(tree, "lab_cap")
    assert len(pd.read_parquet(space_path(tree, CLASS, "lab_cap"))) == len(LIBRARY)
    run_features(tree, "lab_cap")
    stem = run_capped(tree, write_config(tree.parent), campaign, "lab_cap")
    scores = pd.read_parquet(stem.with_suffix(".parquet"))
    rejected = pd.read_parquet(stem.parent / f"{stem.name}.rejected.parquet")
    found = {
        (a, b): r
        for a, b, r in zip(
            rejected["key_a_stereo"],
            rejected["key_b_stereo"],
            rejected["reason"],
            strict=True,
        )
    }
    assert found == EXPECTED_KNOWN | {
        ("LA3", "LN3"): "product_over_cap",
        ("LA4", "LN3"): "product_over_cap",
        ("LA4", "LN4"): "product_over_cap",
    }
    assert len(scores) == 10
    scored = set(zip(scores["key_a_stereo"], scores["key_b_stereo"], strict=True))
    assert ("LA3", "LN3") not in scored
    assert ("LA4", "LN3") not in scored
    report = json.loads(stem.with_suffix(".report.json").read_text(encoding="utf-8"))
    assert report["max_product_mass"] == 160
    assert report["campaign"] == str(campaign)
    assert str(campaign) in report["configs"]
    assert report["known"] == {
        "pair_in_p": 3,
        "pair_reported": 0,
        "product_over_cap": 3,
    }


def test_a_run_without_a_campaign_reports_no_campaign_and_no_cap(tree: Path) -> None:
    stem = run(tree, write_config(tree.parent))
    report = json.loads(stem.with_suffix(".report.json").read_text(encoding="utf-8"))
    assert report["campaign"] is None
    assert report["max_product_mass"] is None


def test_a_positive_pair_over_the_cap_is_product_over_cap_but_stays_in_the_grid_count(
    tree: Path,
) -> None:
    """Cap 110 keeps acetic and propionic acid and ethylamine and propylamine; the other four
    compounds have no partner under it. Propionic acid + propylamine (114.16) is over the cap and a
    positive: since 2026-12-09 it is ``product_over_cap`` (not run), yet the in-grid positive count
    still holds it, because that count reads the grid and not the unlabeled pairs."""
    campaign = selected(tree, "lab_low", cap=110)
    kept = pd.read_parquet(space_path(tree, CLASS, "lab_low"))
    assert sorted(kept["key_stereo"]) == ["LA1", "LA2", "LN1", "LN2"]
    run_features(tree, "lab_low")
    stem = run_capped(tree, write_config(tree.parent), campaign, "lab_low")
    report = json.loads(stem.with_suffix(".report.json").read_text(encoding="utf-8"))
    assert report["known"] == {
        "pair_in_p": 1,
        "pair_reported": 0,
        "product_over_cap": 1,
    }
    assert report["n_positives_in_grid"] == 2


# --- cut_over_cap on its own: the cap reaches the known pairs too (decided 2026-12-09) -------------

AMIDE = load_class(
    Path(__file__).parents[1] / "configs" / "classes" / "amide_coupling.yml"
)
CAP_SPACE = pd.DataFrame(
    {
        "role": ["acid", "acid", "amine", "amine"],
        "key_stereo": ["ACETIC", "BENZOIC", "ETHYLAMINE", "BENZYLAMINE"],
        "smiles": ["CC(=O)O", "OC(=O)c1ccccc1", "CCN", "NCc1ccccc1"],
    }
)


def pair_row(a: str, b: str, reason: str | None = None) -> dict[str, object]:
    row: dict[str, object] = {"key_a_stereo": a, "key_b_stereo": b}
    return row | ({} if reason is None else {"reason": reason})


def cut(unlabeled: list[dict], known: list[dict], cap: float = 150.0) -> tuple:
    """``cut_over_cap`` on small tables: acetic acid + benzylamine is 149.19, benzoic acid +
    benzylamine 211.26, acetic acid + ethylamine 71.09."""
    campaign = Campaign(CLASS, "library", (), (), cap, ())
    columns = ["key_a_stereo", "key_b_stereo"]
    return cut_over_cap(
        (
            pd.DataFrame(unlabeled, columns=columns),
            pd.DataFrame(known, columns=[*columns, "reason"]),
        ),
        CAP_SPACE,
        AMIDE,
        campaign,
    )


@pytest.mark.parametrize("reason", ["pair_in_p", "pair_reported"])
def test_a_known_pair_over_the_cap_becomes_product_over_cap(reason: str) -> None:
    _, known = cut([], [pair_row("BENZOIC", "BENZYLAMINE", reason)])
    assert known["reason"].tolist() == ["product_over_cap"]


@pytest.mark.parametrize("reason", ["pair_in_p", "pair_reported"])
def test_a_known_pair_under_the_cap_keeps_its_reason(reason: str) -> None:
    _, known = cut([], [pair_row("ACETIC", "ETHYLAMINE", reason)])
    assert known["reason"].tolist() == [reason]


def test_an_unlabeled_pair_over_the_cap_still_becomes_known_and_one_under_stays() -> (
    None
):
    unlabeled, known = cut(
        [pair_row("ACETIC", "ETHYLAMINE"), pair_row("BENZOIC", "ETHYLAMINE")],
        [],
        cap=100.0,
    )
    assert unlabeled["key_b_stereo"].tolist() == ["ETHYLAMINE"]
    assert unlabeled["key_a_stereo"].tolist() == ["ACETIC"]
    assert known["reason"].tolist() == ["product_over_cap"]


def test_a_space_cut_by_select_is_refused_without_its_campaign(tree: Path) -> None:
    """Ranking it without the cap would rank pairs the laboratory cannot measure."""
    selected(tree, "lab_cap")
    run_features(tree, "lab_cap")
    with pytest.raises(ValueError, match="give its --campaign"):
        run(tree, write_config(tree.parent), "lab_cap")
    assert not (tree / "private" / "scores").exists()


def test_a_campaign_edited_after_select_is_refused(tree: Path) -> None:
    campaign = selected(tree, "lab_cap")
    run_features(tree, "lab_cap")
    write_campaign(tree.parent, "lab_cap", cap=200)
    with pytest.raises(ValueError, match="was not written by select_space.py"):
        run_capped(tree, write_config(tree.parent), campaign, "lab_cap")


def test_a_cut_space_rewritten_after_select_is_refused(tree: Path) -> None:
    campaign = selected(tree, "lab_cap")
    write_space(tree, "lab_cap", LIBRARY[:-1])
    with pytest.raises(ValueError, match="re-run select_space.py"):
        run_capped(tree, write_config(tree.parent), campaign, "lab_cap")


def test_a_campaign_for_a_space_select_did_not_write_is_refused(tree: Path) -> None:
    """``library`` is the inventory's own table: no report of the select step stands beside it."""
    campaign = write_campaign(tree.parent, "library")
    with pytest.raises(ValueError, match="was not written by select_space.py"):
        run_capped(tree, write_config(tree.parent), campaign, "library")


def test_a_report_of_another_stage_does_not_vouch_for_a_campaign_space(
    tree: Path,
) -> None:
    """A space with the right hashes but a report whose stage is not ``select`` is refused."""
    campaign = write_campaign(tree.parent, "lab_hand")
    write_space(tree, "lab_hand", LIBRARY)
    out = space_path(tree, CLASS, "lab_hand")
    report = {
        "stage": "features",
        "table_sha256": sha256(out),
        "campaign_sha256": sha256(campaign),
    }
    out.with_suffix(".report.json").write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="was not written by select_space.py"):
        run_capped(tree, write_config(tree.parent), campaign, "lab_hand")


def test_campaign_of_another_class_is_refused(tree: Path) -> None:
    campaign = write_campaign(tree.parent, "library", cls="buchwald_hartwig")
    with pytest.raises(ValueError, match="not amide_coupling"):
        run_capped(tree, write_config(tree.parent), campaign, "library")


def test_campaign_whose_name_is_not_the_space_is_refused(tree: Path) -> None:
    campaign = write_campaign(tree.parent, "lab_other")
    with pytest.raises(SystemExit):
        run_capped(tree, write_config(tree.parent), campaign, "library")
    assert not (tree / "private" / "scores").exists()

"""Tests for scripts/plate.py: three plates (model, random, popular) of one ranked space, with a report.

Written 2026-12-06 from the script docstring; since the second audit the score report must record the
hashes of the positives, the known pairs and the model config file, and ``fitted_run`` refuses any of
the four files that is not the one it describes (the positives are written before the scores, so
their hash is the one recorded). The tree is invented: 4 acids (``a1``..``a4``) and 5
amines (``n1``..``n5``), a 4 x 5 grid of 20 pairs. Two pairs are known, (a1, n1) and (a2, n2); the
other 18 are ranked with score ``10 * acid + amine`` (a1 = 1, n1 = 1), all different. The plate is
the 2 x 3 one of ``PLATE_YAML`` (the shipped plate is 8 x 12 and does not fit), patched in as
``PLATE_CONFIG``.

By hand: the 18 scores in order are 12, 13, 14, 15, 21, 23, 24, 25, 31..35, 41..45, so 33, 34, 35 have
ranks 11, 12, 13 and 43, 44, 45 ranks 16, 17, 18 of 18. The model plate is rows a3, a4 by columns
n3, n4, n5, no known well on it; its mean utility is (11 + 12 + 13 + 16 + 17 + 18) / 6 / 18 = 14.5 / 18
and its lowest 11 / 18.

The positives (``write_positives``) are six invented flat pairs of family ``all``: (a3,n1), (a3,n2),
(a3,n3), (a2,n1), (a2,n2), (a1,n1), so the acids are used a3 3x, a2 2x, a1 1x, a4 0x and the amines
n1 3x, n2 2x, n3 1x, n4 and n5 0x. Four rows of family ``fam_x`` use a4 with n1..n4.

The popular plate is the model plate's rule applied to the popularity ranking (count + 1 on each
side, multiplied). Factors a1 2, a2 3, a3 4, a4 1 and n1 4, n2 3, n3 2, n4 1, n5 1 give, for the 18
unlabeled pairs, scores 1 (2x), 2 (3x), 3 (3x), 4 (4x), 6 (2x), 8, 12 (2x), 16, which rank 1.5, 4,
7, 10.5, 13.5, 15, 16.5, 18. The matrix of ranks (known pairs 0), columns n1..n5:

    a1:   0   13.5  10.5   4     4
    a2: 16.5   0    13.5   7     7
    a3: 18    16.5  15    10.5  10.5
    a4: 10.5   7     4    1.5   1.5

Every start column picks rows a2, a3 (the best of its column, or a1, a3 from n2, which sums less),
and then columns n1, n3, n4 (sum 34.5 + 28.5 + 17.5 = 80.5; n4 beats n5 on a tie). The popular plate
is a2, a3 by n1, n3, n4. The old rule (the most used bottles, a2, a3 by n1, n2, n3) would have put
the known pair (a2, n2) on the plate; under the new rule that block is worth 79.5 and loses. The
popular plate shares (a3, n3) and (a3, n4) with the model plate. Its wells are scored by the
model: a2 gives 21, 23, 24 and a3 31, 33, 34 on n1, n3, n4, ranks 5, 6, 7, 9, 11, 12 of 18.
"""

import hashlib
import json
from pathlib import Path

import pandas as pd
import plate as plate_script
import pytest

from platepu.io import rejected_path, report_path, sha256

CLASS = "amide_coupling"
STEM = "pu_spy_test"
PLATE_YAML = "n_a: 2\nn_b: 3\nseed: 5\n"
KNOWN = {("a1", "n1"): "pair_in_p", ("a2", "n2"): "pair_reported"}


def pair_frame(pairs: list[tuple[str, str]]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "key_a_stereo": [a for a, _ in pairs],
            "key_b_stereo": [n for _, n in pairs],
            "key_a_flat": [a for a, _ in pairs],
            "key_b_flat": [n for _, n in pairs],
            "substrate_a": "CC(=O)O",
            "substrate_b": "CCN",
            "std_version": "std1",
            "licence": "open",
        }
    )


POSITIVES = [
    ("a3", "n1"),
    ("a3", "n2"),
    ("a3", "n3"),
    ("a2", "n1"),
    ("a2", "n2"),
    ("a1", "n1"),
]
OTHER_FAMILY = [("a4", "n1"), ("a4", "n2"), ("a4", "n3"), ("a4", "n4")]


def positive_rows(pairs: list[tuple[str, str]], family: str) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "key_a_flat": [a for a, _ in pairs],
            "key_b_flat": [n for _, n in pairs],
            "family": family,
        }
    )


def write_positives(root: Path, extra: pd.DataFrame | None = None) -> Path:
    """The stage 7a table: the six pairs of family ``all`` and four of ``fam_x``, plus ``extra``."""
    rows = [positive_rows(POSITIVES, "all"), positive_rows(OTHER_FAMILY, "fam_x")]
    path = root / "positives" / CLASS / "positives.parquet"
    path.parent.mkdir(parents=True)
    pd.concat(
        [*rows, *([] if extra is None else [extra])], ignore_index=True
    ).to_parquet(path)
    return path


def write_scores(root: Path, model_config: Path) -> Path:
    """The stage S table, its rejected table and the report stage S writes: the hash of the table,
    of the known pairs, of the positives as they are now and of the model config file.

    Call it after ``write_positives``: the report records the positives it finds."""
    grid = [(f"a{i}", f"n{j}") for i in range(1, 5) for j in range(1, 6)]
    ranked = [pair for pair in grid if pair not in KNOWN]
    scores = pair_frame(ranked).assign(
        score=[10.0 * int(a[1]) + int(n[1]) for a, n in ranked]
    )
    path = root / "private" / "scores" / CLASS / "library" / f"{STEM}.parquet"
    path.parent.mkdir(parents=True)
    scores.to_parquet(path)
    pair_frame(list(KNOWN)).assign(reason=list(KNOWN.values())).to_parquet(
        rejected_path(path)
    )
    positives = root / "positives" / CLASS / "positives.parquet"
    report = {
        "table_sha256": sha256(path),
        "known_sha256": sha256(rejected_path(path)),
        "config_sha256": sha256(model_config),
        "inputs_sha256": {"positives": sha256(positives)},
        "p_width": "all",
    }
    report_path(path).write_text(json.dumps(report), encoding="utf-8")
    return path


@pytest.fixture
def setup(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path]:
    """A root with the score tables, the model config file, and the small plate patched in."""
    plate_config = tmp_path / "plate.yml"
    plate_config.write_text(PLATE_YAML, encoding="utf-8")
    monkeypatch.setattr(plate_script, "PLATE_CONFIG", plate_config)
    model_config = tmp_path / f"{STEM}.yml"
    model_config.write_text("seed: 7\n", encoding="utf-8")
    root = tmp_path / "derived"
    write_positives(root)
    write_scores(root, model_config)
    return root, model_config


def run(root: Path, model_config: Path) -> Path:
    plate_script.main(
        [CLASS, str(root), "--space", "library", "--config", str(model_config)]
    )
    return root / "private" / "plates" / CLASS / "library" / f"{STEM}.parquet"


def test_the_plates_land_at_the_designed_path_as_2_by_n_a_by_n_b_wells(
    setup: tuple[Path, Path],
) -> None:
    out = run(*setup)
    wells = pd.read_parquet(out)
    assert out.name == f"{STEM}.parquet" and out.parent.name == "library"
    assert len(wells) == 3 * 2 * 3
    assert wells["arm"].value_counts().to_dict() == {
        "model": 6,
        "random": 6,
        "popular": 6,
    }
    assert report_path(out).exists()


def test_the_model_plate_is_the_two_best_acids_by_the_three_best_amines(
    setup: tuple[Path, Path],
) -> None:
    wells = pd.read_parquet(run(*setup))
    model = wells[wells["arm"] == "model"]
    assert model["well"].tolist() == ["A1", "A2", "A3", "B1", "B2", "B3"]
    assert set(model["key_a_stereo"]) == {"a3", "a4"}
    assert set(model["key_b_stereo"]) == {"n3", "n4", "n5"}
    assert model["known_reason"].isna().all()


def test_the_random_plate_is_a_full_2_by_3_matrix_of_the_grid(
    setup: tuple[Path, Path],
) -> None:
    wells = pd.read_parquet(run(*setup))
    random = wells[wells["arm"] == "random"]
    assert random["key_a_stereo"].nunique() == 2
    assert random["key_b_stereo"].nunique() == 3
    assert random["well"].tolist() == ["A1", "A2", "A3", "B1", "B2", "B3"]


def test_the_report_names_the_stage_the_plate_and_the_three_arms(
    setup: tuple[Path, Path],
) -> None:
    out = run(*setup)
    report = json.loads(report_path(out).read_text(encoding="utf-8"))
    assert (report["stage"], report["class"], report["space"]) == (
        "plate",
        CLASS,
        "library",
    )
    assert report["plate"] == {"n_a": 2, "n_b": 3, "seed": 5}
    assert report["p_width"] == "all"
    assert report["bottles"] == {"role_a": 4, "role_b": 5}
    assert set(report["arms"]) == {"model", "random", "popular"}
    assert report["arms"]["model"]["wells"] == 6
    assert report["arms"]["model"]["unlabeled_wells"] == 6
    assert report["arms"]["model"]["known_wells"] == {}
    assert report["arms"]["model"]["mean_rank_of_unlabeled_wells"] == pytest.approx(
        14.5 / 18
    )
    assert report["arms"]["model"]["lowest_rank_of_unlabeled_wells"] == pytest.approx(
        11 / 18
    )
    for key in ("configs", "git_commit", "written_at"):
        assert key in report


def test_the_report_holds_the_sha256_of_the_plate_table_and_of_the_three_inputs(
    setup: tuple[Path, Path],
) -> None:
    root, model_config = setup
    out = run(root, model_config)
    report = json.loads(report_path(out).read_text(encoding="utf-8"))
    scores = root / "private" / "scores" / CLASS / "library" / f"{STEM}.parquet"
    positives = root / "positives" / CLASS / "positives.parquet"
    assert report["table_sha256"] == hashlib.sha256(out.read_bytes()).hexdigest()
    assert report["inputs_sha256"] == {
        "scores": hashlib.sha256(scores.read_bytes()).hexdigest(),
        "known": hashlib.sha256(rejected_path(scores).read_bytes()).hexdigest(),
        "positives": hashlib.sha256(positives.read_bytes()).hexdigest(),
    }


def test_wells_shared_counts_the_pairs_the_model_plate_has_in_common_with_the_others(
    setup: tuple[Path, Path],
) -> None:
    """Model a3, a4 by n3, n4, n5 and popular a2, a3 by n1, n3, n4 meet in (a3, n3) and (a3, n4)."""
    out = run(*setup)
    wells = pd.read_parquet(out)
    report = json.loads(report_path(out).read_text(encoding="utf-8"))
    pairs = {
        arm: set(zip(rows["key_a_stereo"], rows["key_b_stereo"], strict=True))
        for arm, rows in wells.groupby("arm")
    }
    assert set(report["wells_shared"]) == {"model_random", "model_popular"}
    assert report["wells_shared"]["model_random"] == len(
        pairs["model"] & pairs["random"]
    )
    assert pairs["model"] & pairs["popular"] == {("a3", "n3"), ("a3", "n4")}
    assert report["wells_shared"]["model_popular"] == 2


def test_the_popular_plate_is_the_model_rule_on_the_popularity_ranking(
    setup: tuple[Path, Path],
) -> None:
    """Row A is a2, row B is a3; columns 1, 2, 3 are n1, n3, n4 (see the module docstring)."""
    wells = pd.read_parquet(run(*setup))
    popular = wells[wells["arm"] == "popular"]
    assert popular["well"].tolist() == ["A1", "A2", "A3", "B1", "B2", "B3"]
    assert list(zip(popular["key_a_stereo"], popular["key_b_stereo"], strict=True)) == [
        ("a2", "n1"),
        ("a2", "n3"),
        ("a2", "n4"),
        ("a3", "n1"),
        ("a3", "n3"),
        ("a3", "n4"),
    ]


def test_the_popular_plate_leaves_out_the_known_pair_the_most_used_bottles_would_hold(
    setup: tuple[Path, Path],
) -> None:
    """The most used acids a3, a2 and amines n1, n2, n3 would hold the known (a2, n2); the popular
    plate swaps n2 for n4 and has no known well."""
    out = run(*setup)
    wells = pd.read_parquet(out)
    popular = wells[wells["arm"] == "popular"]
    assert "n2" not in set(popular["key_b_stereo"])
    assert popular["known_reason"].isna().all()
    report = json.loads(report_path(out).read_text(encoding="utf-8"))
    assert report["arms"]["popular"]["known_wells"] == {}


def test_the_popular_wells_carry_the_models_score_not_the_popularity_count(
    setup: tuple[Path, Path],
) -> None:
    """The score of a well is ``10 * acid + amine`` whichever arm picked it."""
    wells = pd.read_parquet(run(*setup))
    popular = wells[wells["arm"] == "popular"]
    expected = [
        10.0 * int(a[1]) + int(n[1])
        for a, n in zip(popular["key_a_stereo"], popular["key_b_stereo"], strict=True)
    ]
    assert popular["score"].tolist() == expected


def test_the_popular_plate_report_ranks_its_wells_by_the_models_percentile(
    setup: tuple[Path, Path],
) -> None:
    """The six wells score 21, 23, 24, 31, 33, 34: ranks 5, 6, 7, 9, 11, 12 of 18, so the mean
    utility is 50 / 6 / 18 and the lowest 5 / 18."""
    out = run(*setup)
    report = json.loads(report_path(out).read_text(encoding="utf-8"))
    popular = report["arms"]["popular"]
    assert popular["wells"] == 6
    assert popular["unlabeled_wells"] == 6
    assert popular["known_wells"] == {}
    assert popular["mean_rank_of_unlabeled_wells"] == pytest.approx(50 / 6 / 18)
    assert popular["lowest_rank_of_unlabeled_wells"] == pytest.approx(5 / 18)


def test_positives_of_another_family_are_not_counted_when_p_width_is_all(
    setup: tuple[Path, Path],
) -> None:
    """Counting the four fam_x rows would make a4's factor 5 instead of 1 and put it on the plate;
    at width all it stays out and the plate is the one of the module docstring."""
    wells = pd.read_parquet(run(*setup))
    popular = wells[wells["arm"] == "popular"]
    assert set(popular["key_a_stereo"]) == {"a2", "a3"}
    assert set(popular["key_b_stereo"]) == {"n1", "n3", "n4"}


def test_only_the_positives_of_the_family_named_by_p_width_are_counted(
    setup: tuple[Path, Path],
) -> None:
    """At width fam_x the factors are a4 5, a1..a3 1 and n1..n4 2, n5 1; the six ``all`` rows do not
    count. The 18 scores: a4 10 (n1..n4) and 5 (n5); the rest 2, except n5 at 1. Ranks: 1 (3x) 2,
    2 (10x) 8.5, 5 14, 10 (4x) 16.5. Every start column ends on 75 (a4 row 66 + 9 for the other
    row; ties go to the earlier key), and the first, n1, gives rows a2, a4 and columns n1, n3, n4."""
    root, model_config = setup
    scores = root / "private" / "scores" / CLASS / "library" / f"{STEM}.parquet"
    report_file = report_path(scores)
    report = json.loads(report_file.read_text(encoding="utf-8"))
    report_file.write_text(json.dumps({**report, "p_width": "fam_x"}), encoding="utf-8")
    out = run(root, model_config)
    wells = pd.read_parquet(out)
    popular = wells[wells["arm"] == "popular"]
    assert set(popular["key_a_stereo"]) == {"a2", "a4"}
    assert set(popular["key_b_stereo"]) == {"n1", "n3", "n4"}
    assert (
        json.loads(report_path(out).read_text(encoding="utf-8"))["p_width"] == "fam_x"
    )


def test_a_flat_pair_repeated_in_the_positives_is_counted_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """(a1, n1) is added three more times. Counted once the plate stays a2, a3 by n1, n3, n4; counted
    four times a1 would have factor 5 and n1 factor 7, and the plate would be a1, a3 by n1, n2, n3."""
    plate_config = tmp_path / "plate.yml"
    plate_config.write_text(PLATE_YAML, encoding="utf-8")
    monkeypatch.setattr(plate_script, "PLATE_CONFIG", plate_config)
    model_config = tmp_path / f"{STEM}.yml"
    model_config.write_text("seed: 7\n", encoding="utf-8")
    root = tmp_path / "derived"
    write_positives(root, positive_rows([("a1", "n1")] * 3, "all"))
    write_scores(root, model_config)
    wells = pd.read_parquet(run(root, model_config))
    popular = wells[wells["arm"] == "popular"]
    assert set(popular["key_a_stereo"]) == {"a2", "a3"}
    assert set(popular["key_b_stereo"]) == {"n1", "n3", "n4"}


def test_two_runs_write_the_same_table(setup: tuple[Path, Path]) -> None:
    root, model_config = setup
    first = pd.read_parquet(run(root, model_config))
    second = pd.read_parquet(run(root, model_config))
    assert first.equals(second)


def test_a_score_table_whose_bytes_differ_from_its_report_is_refused(
    setup: tuple[Path, Path],
) -> None:
    root, model_config = setup
    scores = root / "private" / "scores" / CLASS / "library" / f"{STEM}.parquet"
    pd.read_parquet(scores).assign(score=0.0).to_parquet(scores)
    with pytest.raises(ValueError, match="re-run stage S"):
        run(root, model_config)
    assert not (root / "private" / "plates").exists()


# --- the four files must be the ones of one stage S run -------------------------------------------


def test_a_positives_table_changed_after_stage_s_is_refused(
    setup: tuple[Path, Path],
) -> None:
    """Popularity would be counted on positives the model was not fitted on."""
    root, model_config = setup
    write_path = root / "positives" / CLASS / "positives.parquet"
    extra = positive_rows([("a4", "n5")], "all")
    pd.concat([pd.read_parquet(write_path), extra]).to_parquet(write_path)
    with pytest.raises(ValueError, match="positives") as raised:
        run(root, model_config)
    assert "re-run stage S" in str(raised.value)
    assert not (root / "private" / "plates").exists()


def test_a_known_table_changed_after_stage_s_is_refused(
    setup: tuple[Path, Path],
) -> None:
    """A known pair dropped from the rejected table would be put on a plate as if unlabeled."""
    root, model_config = setup
    scores = root / "private" / "scores" / CLASS / "library" / f"{STEM}.parquet"
    known = rejected_path(scores)
    pd.read_parquet(known).iloc[:1].to_parquet(known)
    with pytest.raises(ValueError, match="recorded as its known") as raised:
        run(root, model_config)
    assert "re-run stage S" in str(raised.value)
    assert not (root / "private" / "plates").exists()


def test_a_model_config_changed_after_stage_s_is_refused(
    setup: tuple[Path, Path],
) -> None:
    root, model_config = setup
    model_config.write_text("seed: 8\n", encoding="utf-8")
    with pytest.raises(ValueError, match="recorded as its config") as raised:
        run(root, model_config)
    assert "re-run stage S" in str(raised.value)
    assert not (root / "private" / "plates").exists()


@pytest.mark.parametrize("field", ["known_sha256", "config_sha256", "inputs_sha256"])
def test_a_score_report_that_never_recorded_a_hash_is_refused(
    setup: tuple[Path, Path], field: str
) -> None:
    """A report written before stage S recorded the field proves nothing about that file."""
    root, model_config = setup
    scores = root / "private" / "scores" / CLASS / "library" / f"{STEM}.parquet"
    report = json.loads(report_path(scores).read_text(encoding="utf-8"))
    del report[field]
    report_path(scores).write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="re-run stage S"):
        run(root, model_config)
    assert not (root / "private" / "plates").exists()


def test_a_score_table_without_a_report_is_refused(setup: tuple[Path, Path]) -> None:
    root, model_config = setup
    scores = root / "private" / "scores" / CLASS / "library" / f"{STEM}.parquet"
    report_path(scores).unlink()
    with pytest.raises(ValueError, match="re-run stage S"):
        run(root, model_config)
    assert not (root / "private" / "plates").exists()

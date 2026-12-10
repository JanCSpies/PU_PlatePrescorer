"""Tests for scripts/plate.py: two plates (model, random) of one ranked space, with a report.

The score report records the hashes of the known pairs and the model config file, and
``fitted_run`` refuses either that is not the one it describes. The tree is invented: 4 acids
(``a1``..``a4``) and 5 amines (``n1``..``n5``), a 4 x 5 grid of 20 pairs. Two pairs are known,
(a1, n1) and (a2, n2); the other 18 are ranked with score ``10 * acid + amine`` (a1 = 1, n1 = 1),
all different. The plate is the 2 x 3 one of ``PLATE_YAML`` (the shipped plate is 8 x 12 and does
not fit), patched in as ``PLATE_CONFIG``.

By hand: the 18 scores in order are 12, 13, 14, 15, 21, 23, 24, 25, 31..35, 41..45, so 33, 34, 35 have
ranks 11, 12, 13 and 43, 44, 45 ranks 16, 17, 18 of 18. The model plate is rows a3, a4 by columns
n3, n4, n5, no known well on it; its mean utility is (11 + 12 + 13 + 16 + 17 + 18) / 6 / 18 = 14.5 / 18
and its lowest 11 / 18.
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


def write_scores(root: Path, model_config: Path) -> Path:
    """The stage S table, its rejected table and the report stage S writes: the hash of the table,
    of the known pairs and of the model config file."""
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
    report = {
        "table_sha256": sha256(path),
        "known_sha256": sha256(rejected_path(path)),
        "config_sha256": sha256(model_config),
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
    assert len(wells) == 2 * 2 * 3
    assert wells["arm"].value_counts().to_dict() == {"model": 6, "random": 6}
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


def test_the_report_names_the_stage_the_plate_and_the_two_arms(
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
    assert set(report["arms"]) == {"model", "random"}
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


def test_the_report_holds_the_sha256_of_the_plate_table_and_of_its_two_inputs(
    setup: tuple[Path, Path],
) -> None:
    root, model_config = setup
    out = run(root, model_config)
    report = json.loads(report_path(out).read_text(encoding="utf-8"))
    scores = root / "private" / "scores" / CLASS / "library" / f"{STEM}.parquet"
    assert report["table_sha256"] == hashlib.sha256(out.read_bytes()).hexdigest()
    assert report["inputs_sha256"] == {
        "scores": hashlib.sha256(scores.read_bytes()).hexdigest(),
        "known": hashlib.sha256(rejected_path(scores).read_bytes()).hexdigest(),
    }


def test_wells_shared_counts_the_pairs_the_two_plates_have_in_common(
    setup: tuple[Path, Path],
) -> None:
    out = run(*setup)
    wells = pd.read_parquet(out)
    report = json.loads(report_path(out).read_text(encoding="utf-8"))
    pairs = {
        arm: set(zip(rows["key_a_stereo"], rows["key_b_stereo"], strict=True))
        for arm, rows in wells.groupby("arm")
    }
    assert report["wells_shared"] == len(pairs["model"] & pairs["random"])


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


# --- the three files must be the ones of one stage S run -------------------------------------------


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


@pytest.mark.parametrize("field", ["known_sha256", "config_sha256"])
def test_a_score_report_that_never_recorded_a_hash_is_refused(
    setup: tuple[Path, Path], field: str
) -> None:
    """A report that does not record the field proves nothing about that file."""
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

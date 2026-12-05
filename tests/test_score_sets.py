"""Direct tests for ``platepu.score.sets``: the library set that stage S2b scores.

Written 2026-12-01 before the module; cut down on 2026-12-05, when the validation sets left the
pipeline. ``read_scored_sets`` now returns the library cross product alone, so the tests of
``read_validation_pairs``, of the label table and of the validation licence are gone with their subject.
``pairs_found`` and ``overlap`` are unchanged; ``overlap`` still takes any number of named sets, and
the second name in its test is made up.

Everything is made up. The library is 2 acids x 2 amines. The ``in_repo`` fixture copies the class
config into ``tmp_path/repo`` and works there, because ``load_class`` reads
``configs/classes/<name>.yml`` relative to the working folder.
"""

import dataclasses
import shutil
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

REPOSITORY = Path(__file__).parents[1]
CLASS = "amide_coupling"
STD = "std1"
PAIR_KEYS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]


@pytest.fixture(autouse=True)
def in_repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    repo = tmp_path / "repo"
    (repo / "configs" / "classes").mkdir(parents=True)
    shutil.copy(
        REPOSITORY / "configs" / "classes" / f"{CLASS}.yml",
        repo / "configs" / "classes" / f"{CLASS}.yml",
    )
    monkeypatch.chdir(repo)


def library_path(root: Path) -> Path:
    return root / "private" / "library" / f"{CLASS}.parquet"


def write_library(
    root: Path, *, extra_role: bool = False, missing_role: str | None = None
) -> None:
    """The library at its designed path: 2 acids, 2 amines, optionally an alcohol."""
    library = pd.DataFrame(
        {
            "role": ["acid", "acid", "amine", "amine"]
            + (["alcohol"] if extra_role else []),
            "key_stereo": ["A1", "A2", "N1", "N2"] + (["AL0"] if extra_role else []),
            "key_flat": ["a1", "a2", "n1", "n2"] + (["al0"] if extra_role else []),
            "smiles": "CC",
            "std_version": STD,
            "licence": "internal",
        }
    )
    if missing_role:
        library = library[library["role"] != missing_role]
    library_path(root).parent.mkdir(parents=True, exist_ok=True)
    library.to_parquet(library_path(root))


def read(root: Path) -> Any:
    """``read_scored_sets``, imported here so that each test fails by itself until it exists."""
    from platepu.score.sets import read_scored_sets

    return read_scored_sets(root, CLASS)


def read_library(root: Path) -> Any:
    from platepu.score.sets import read_library_pairs

    return read_library_pairs(root, CLASS)


def test_read_scored_sets_returns_the_library_set_alone(tmp_path: Path) -> None:
    write_library(tmp_path)
    scored = read(tmp_path)
    assert list(scored.sets) == ["library"]
    assert list(scored.checked) == ["library"]


def test_the_library_set_is_the_cross_product_and_internal(tmp_path: Path) -> None:
    write_library(tmp_path)
    library = read(tmp_path).sets["library"]
    pairs = list(zip(library["key_a_stereo"], library["key_b_stereo"], strict=True))
    assert sorted(pairs) == [("A1", "N1"), ("A1", "N2"), ("A2", "N1"), ("A2", "N2")]
    assert set(library["licence"]) == {"internal"}


def test_checked_is_the_whole_library_table_not_its_cross_product(
    tmp_path: Path,
) -> None:
    """The std_version check reads the 4 compounds, not the 4 pairs they make."""
    write_library(tmp_path)
    checked = read(tmp_path).checked["library"]
    assert len(checked) == 4
    assert {"role", "key_stereo", "std_version"} <= set(checked.columns)


def test_configs_are_the_class_yaml_the_run_hashes(tmp_path: Path) -> None:
    write_library(tmp_path)
    assert read(tmp_path).configs == [Path(f"configs/classes/{CLASS}.yml")]


def test_the_scored_record_is_frozen(tmp_path: Path) -> None:
    write_library(tmp_path)
    with pytest.raises(dataclasses.FrozenInstanceError):
        read(tmp_path).configs = []


def test_scored_sets_have_no_labels_field(tmp_path: Path) -> None:
    """The label table left the stage with the validation set."""
    write_library(tmp_path)
    assert "labels" not in {field.name for field in dataclasses.fields(read(tmp_path))}


def test_a_library_role_outside_the_class_raises_naming_it(tmp_path: Path) -> None:
    write_library(tmp_path, extra_role=True)
    with pytest.raises(ValueError, match="alcohol"):
        read(tmp_path)


def test_a_library_with_one_role_absent_raises_naming_the_set(tmp_path: Path) -> None:
    """No amines: the cross product is empty, and the run must stop saying which set."""
    write_library(tmp_path, missing_role="amine")
    with pytest.raises(ValueError, match="library"):
        read(tmp_path)


def test_library_pairs_are_the_cross_product_and_the_library_table(
    tmp_path: Path,
) -> None:
    write_library(tmp_path)
    pairs, library = read_library(tmp_path)
    keys = list(zip(pairs["key_a_stereo"], pairs["key_b_stereo"], strict=True))
    assert sorted(keys) == [("A1", "N1"), ("A1", "N2"), ("A2", "N1"), ("A2", "N2")]
    assert len(library) == 4


def test_read_scored_sets_is_read_library_pairs(tmp_path: Path) -> None:
    write_library(tmp_path)
    scored = read(tmp_path)
    pairs, library = read_library(tmp_path)
    pd.testing.assert_frame_equal(scored.sets["library"], pairs)
    pd.testing.assert_frame_equal(scored.checked["library"], library)


# --- pairs_found and overlap: how many scored pairs are already in P or in a U draw ---------------
# Moved here from scripts/score_baselines.py so that S1 and S2c report the same thing the same way.
# Stereo keys of a pair differ from its flat keys on purpose: A1 and A2 are two stereoisomers of one
# flat acid "a", so (A1, N1) and (A2, N1) are two stereo pairs but one flat pair.


def keyed_pairs(*rows: tuple[str, str, str, str]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=PAIR_KEYS)


SCORED = keyed_pairs(
    ("A1", "N1", "a", "n1"),
    ("A2", "N1", "a", "n1"),
    ("A1", "N2", "a", "n2"),
)


def test_pairs_found_counts_stereo_and_flat_matches_separately() -> None:
    from platepu.score.sets import pairs_found

    known = keyed_pairs(("A1", "N1", "a", "n1"))
    assert pairs_found(SCORED, known) == {"stereo": 1, "flat": 2}


def test_pairs_found_counts_a_scored_pair_once_however_often_it_is_known() -> None:
    from platepu.score.sets import pairs_found

    known = keyed_pairs(("A1", "N1", "a", "n1"), ("A1", "N1", "a", "n1"))
    assert pairs_found(SCORED, known) == {"stereo": 1, "flat": 2}


def test_pairs_found_is_ordered_so_a_swapped_pair_is_not_found() -> None:
    from platepu.score.sets import pairs_found

    known = keyed_pairs(("N1", "A1", "n1", "a"))
    assert pairs_found(SCORED, known) == {"stereo": 0, "flat": 0}


def test_pairs_found_in_nothing_is_zero() -> None:
    from platepu.score.sets import pairs_found

    known = keyed_pairs(("Z", "Z", "z", "z"))
    assert pairs_found(SCORED, known) == {"stereo": 0, "flat": 0}


def test_overlap_reports_each_set_against_p_and_each_draw_in_order() -> None:
    from platepu.score.sets import overlap

    other = keyed_pairs(("B1", "M1", "b", "m1"))
    positives = keyed_pairs(("A1", "N1", "a", "n1"))
    draws = [
        keyed_pairs(("A1", "N2", "a", "n2"), ("A2", "N1", "a", "n1")),
        keyed_pairs(("Z", "Z", "z", "z")),
    ]
    assert overlap({"library": SCORED, "second": other}, positives, draws) == {
        "library": {
            "in_p": {"stereo": 1, "flat": 2},
            "in_u": [
                {"draw": 0, "stereo": 2, "flat": 3},
                {"draw": 1, "stereo": 0, "flat": 0},
            ],
        },
        "second": {
            "in_p": {"stereo": 0, "flat": 0},
            "in_u": [
                {"draw": 0, "stereo": 0, "flat": 0},
                {"draw": 1, "stereo": 0, "flat": 0},
            ],
        },
    }


def test_overlap_removes_nothing_from_the_scored_sets() -> None:
    from platepu.score.sets import overlap

    scored = SCORED.copy()
    overlap({"library": scored}, SCORED, [SCORED])
    pd.testing.assert_frame_equal(scored, SCORED)

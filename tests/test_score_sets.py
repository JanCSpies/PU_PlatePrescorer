"""Direct tests for ``platepu.score.sets.read_scored_sets``, written 2026-12-01 BEFORE the module.

Added 2026-12-01 (moment (a), piece D1), before the code: ``read_scored_sets`` is split in two,
``read_validation_pairs`` (labels and configs only, so stage E needs no library file) and
``read_library_pairs`` (the library only), and ``read_scored_sets`` is built on them with the same
interface. The tests of the two new functions are at the end of the file.

The function is ``scored_sets`` of ``scripts/score_pu_scores.py`` moved verbatim into ``src/`` so that
stage S1 and stage S2b read the two scored sets the same way (docs/design/modeling.md "Stage S at
full scale" item 8, 9). Its behaviour through S2b is pinned in tests/test_score_pu_scores_script.py;
the cases here are the ones worth pinning on the function itself.

Everything is made up. The library is 2 acids x 2 amines; the label table holds 3 scored pairs, one of
them in two conditions with different licences, and one unscored row. The ``in_repo`` fixture copies
the real benchmark and class configs into ``tmp_path/repo`` and works there, because
``io.benchmark_labels`` reads ``configs/benchmarks/<name>.yml`` relative to the working folder.
"""

import dataclasses
import shutil
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow.parquet as pq
import pytest

REPOSITORY = Path(__file__).parents[1]
CLASS = "amide_coupling"
BENCH = "aichemeco"
STD = "std1"
PAIR_KEYS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat"]
SCORED_PAIRS = [
    ("A1", "N1"),
    ("A1", "N1"),
    ("A2", "N2"),
    ("A1", "N2"),
]  # (A1, N1) twice


@pytest.fixture(autouse=True)
def in_repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    repo = tmp_path / "repo"
    (repo / "configs" / "classes").mkdir(parents=True)
    shutil.copytree(
        REPOSITORY / "configs" / "benchmarks", repo / "configs" / "benchmarks"
    )
    shutil.copy(
        REPOSITORY / "configs" / "classes" / f"{CLASS}.yml",
        repo / "configs" / "classes" / f"{CLASS}.yml",
    )
    monkeypatch.chdir(repo)


def labels_path(root: Path, benchmark: str = BENCH) -> Path:
    return root / "private" / "benchmarks" / benchmark / "labels.parquet"


def write_inputs(
    root: Path,
    *,
    licences: list[str] | None = None,
    std: list[str] | None = None,
    scored_dtype: str = "bool",
    benchmark: str = BENCH,
    extra_library_role: bool = False,
    none_scored: bool = False,
    missing_role: str | None = None,
) -> None:
    """The label table (5 rows, the last unscored) and the library, at the designed paths."""
    rows = [*SCORED_PAIRS, ("NO_A", "NO_B")]
    labels = pd.DataFrame(
        {
            "key_a_stereo": [a for a, _ in rows],
            "key_b_stereo": [b for _, b in rows],
            "key_a_flat": [a.lower() for a, _ in rows],
            "key_b_flat": [b.lower() for _, b in rows],
            "licence": licences or ["open"] * len(rows),
            "std_version": std or [STD] * len(rows),
            "condition": ["c1", "c1", "c2", "c1", "c1"],
            "label": [True, False, True, False, True],
            "conversion_mean": [5.0, 6.0, 7.0, 8.0, 9.0],
        }
    )
    scored = [False] * 5 if none_scored else [True] * 4 + [False]
    labels["scored"] = (
        scored if scored_dtype == "bool" else pd.array([1, 1, 1, 1, 0], dtype="Int64")
    )
    labels_path(root, benchmark).parent.mkdir(parents=True, exist_ok=True)
    labels.to_parquet(labels_path(root, benchmark))
    library = pd.DataFrame(
        {
            "role": ["acid", "acid", "amine", "amine"]
            + (["alcohol"] if extra_library_role else []),
            "key_stereo": ["A1", "A2", "N1", "N2"]
            + (["AL0"] if extra_library_role else []),
            "key_flat": ["a1", "a2", "n1", "n2"]
            + (["al0"] if extra_library_role else []),
            "smiles": "CC",
            "std_version": STD,
            "licence": "internal",
        }
    )
    if missing_role:
        library = library[library["role"] != missing_role]
    path = root / "private" / "library" / f"{CLASS}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    library.to_parquet(path)


def read(root: Path, validation: str = BENCH) -> Any:
    """``read_scored_sets``, imported here so that each test fails by itself until it exists."""
    from platepu.score.sets import read_scored_sets

    return read_scored_sets(root, CLASS, validation)


def test_the_two_sets_are_validation_then_library(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    assert list(read(tmp_path).sets) == ["validation", "library"]


def test_validation_is_one_row_per_ordered_stereo_pair(tmp_path: Path) -> None:
    """(A1, N1) is in two conditions; the unscored row is not a pair of this set."""
    write_inputs(tmp_path)
    validation = read(tmp_path).sets["validation"]
    pairs = list(
        zip(validation["key_a_stereo"], validation["key_b_stereo"], strict=True)
    )
    assert sorted(pairs) == [("A1", "N1"), ("A1", "N2"), ("A2", "N2")]
    assert {*PAIR_KEYS, "licence", "std_version"} <= set(validation.columns)
    assert not {"label", "conversion_mean", "scored"} & set(validation.columns)


def test_the_set_licence_is_the_strictest_of_all_scored_rows_not_of_the_kept_ones(
    tmp_path: Path,
) -> None:
    """Row 1 repeats (A1, N1) as noncommercial; deduplication keeps row 0, which is open."""
    write_inputs(tmp_path, licences=["open", "noncommercial", "open", "open", "open"])
    assert set(read(tmp_path).sets["validation"]["licence"]) == {"noncommercial"}


def test_an_unscored_row_does_not_widen_the_licence(tmp_path: Path) -> None:
    write_inputs(tmp_path, licences=["open", "open", "open", "open", "internal"])
    assert set(read(tmp_path).sets["validation"]["licence"]) == {"open"}


def test_the_library_is_the_cross_product_and_internal(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    library = read(tmp_path).sets["library"]
    pairs = list(zip(library["key_a_stereo"], library["key_b_stereo"], strict=True))
    assert sorted(pairs) == [("A1", "N1"), ("A1", "N2"), ("A2", "N1"), ("A2", "N2")]
    assert set(library["licence"]) == {"internal"}


def test_a_library_role_outside_the_class_raises_naming_it(tmp_path: Path) -> None:
    write_inputs(tmp_path, extra_library_role=True)
    with pytest.raises(ValueError, match="alcohol"):
        read(tmp_path)


def test_checked_holds_every_scored_row_and_the_whole_library(tmp_path: Path) -> None:
    """The std_version check reads all 4 scored rows (not the deduplicated 3, not the unscored
    row) and the library table itself, not its cross product."""
    write_inputs(tmp_path)
    scored = read(tmp_path)
    assert len(scored.checked["validation"]) == 4
    assert len(scored.checked["library"]) == 4
    assert {"std_version"} <= set(scored.checked["library"].columns)
    assert set(scored.checked) == {"validation", "library"}


def test_labels_and_configs_are_the_paths_the_run_hashes(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    scored = read(tmp_path)
    assert scored.labels == labels_path(tmp_path)
    assert scored.configs == [
        Path(f"configs/classes/{CLASS}.yml"),
        Path(f"configs/benchmarks/{BENCH}.yml"),
    ]


def test_the_record_is_frozen(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    scored = read(tmp_path)
    with pytest.raises(dataclasses.FrozenInstanceError):
        scored.labels = Path("elsewhere")


def test_a_scored_column_that_is_not_bool_raises(tmp_path: Path) -> None:
    write_inputs(tmp_path, scored_dtype="Int64")
    with pytest.raises(ValueError, match="scored"):
        read(tmp_path)


def test_a_test_set_name_is_refused_before_any_table_is_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """chemlex.yml says split: test; benchmark_labels refuses it before a parquet is opened."""
    write_inputs(tmp_path)
    write_inputs(tmp_path, benchmark="chemlex")
    reads: list[str] = []
    real_pandas, real_arrow = pd.read_parquet, pq.read_table

    def pandas_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        reads.append(str(path))
        return real_pandas(path, *args, **kwargs)

    def arrow_spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        reads.append(str(path))
        return real_arrow(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", pandas_spy)
    monkeypatch.setattr(pq, "read_table", arrow_spy)
    with pytest.raises(ValueError, match="chemlex is a .test. set"):
        read(tmp_path, "chemlex")
    assert reads == []


def test_a_validation_set_with_no_scored_row_raises_naming_it(tmp_path: Path) -> None:
    """Zero scored rows would score nothing and report a clean run."""
    write_inputs(tmp_path, none_scored=True)
    with pytest.raises(ValueError, match="validation"):
        read(tmp_path)


def test_a_library_with_one_role_absent_raises_naming_the_set(tmp_path: Path) -> None:
    """No amines: the cross product is empty, and the run must stop saying which set."""
    write_inputs(tmp_path, missing_role="amine")
    with pytest.raises(ValueError, match="library"):
        read(tmp_path)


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
    assert overlap({"library": SCORED, "validation": other}, positives, draws) == {
        "library": {
            "in_p": {"stereo": 1, "flat": 2},
            "in_u": [
                {"draw": 0, "stereo": 2, "flat": 3},
                {"draw": 1, "stereo": 0, "flat": 0},
            ],
        },
        "validation": {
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


# --- the split: read_validation_pairs and read_library_pairs (2026-12-01) --------------------------


def read_validation(root: Path, validation: str = BENCH) -> Any:
    from platepu.score.sets import read_validation_pairs

    return read_validation_pairs(root, CLASS, validation)


def read_library(root: Path) -> Any:
    from platepu.score.sets import read_library_pairs

    return read_library_pairs(root, CLASS)


def library_path(root: Path) -> Path:
    return root / "private" / "library" / f"{CLASS}.parquet"


def test_validation_pairs_are_one_row_per_ordered_stereo_pair_with_the_set_licence(
    tmp_path: Path,
) -> None:
    write_inputs(tmp_path, licences=["open", "noncommercial", "open", "open", "open"])
    pairs = read_validation(tmp_path).pairs
    keys = list(zip(pairs["key_a_stereo"], pairs["key_b_stereo"], strict=True))
    assert sorted(keys) == [("A1", "N1"), ("A1", "N2"), ("A2", "N2")]
    assert {*PAIR_KEYS, "licence", "std_version"} <= set(pairs.columns)
    assert not {"label", "conversion_mean", "scored", "condition"} & set(pairs.columns)
    assert set(pairs["licence"]) == {"noncommercial"}


def test_validation_rows_are_every_scored_row_with_its_condition(
    tmp_path: Path,
) -> None:
    """4 scored rows, not the 3 pairs and not the unscored fifth; ``condition`` is there to check."""
    write_inputs(tmp_path)
    rows = read_validation(tmp_path).rows
    assert len(rows) == 4
    assert {*PAIR_KEYS, "licence", "std_version", "condition"} <= set(rows.columns)
    assert "label" not in rows.columns


def test_validation_pairs_need_no_library_file(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    library_path(tmp_path).unlink()
    assert len(read_validation(tmp_path).pairs) == 3


def test_validation_pairs_never_ask_for_the_label(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    write_inputs(tmp_path)
    columns_read: list[list[str] | None] = []
    real = pd.read_parquet

    def spy(path: Any, *args: Any, columns: Any = None, **kwargs: Any) -> Any:
        columns_read.append(None if columns is None else list(columns))
        return real(path, *args, columns=columns, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", spy)
    read_validation(tmp_path)
    assert columns_read
    assert all(
        columns is not None and "label" not in columns for columns in columns_read
    )


def test_validation_pairs_record_is_frozen_and_names_labels_and_configs(
    tmp_path: Path,
) -> None:
    write_inputs(tmp_path)
    validation = read_validation(tmp_path)
    assert validation.labels == labels_path(tmp_path)
    assert validation.configs == [
        Path(f"configs/classes/{CLASS}.yml"),
        Path(f"configs/benchmarks/{BENCH}.yml"),
    ]
    with pytest.raises(dataclasses.FrozenInstanceError):
        validation.labels = Path("elsewhere")


def test_validation_pairs_refuse_a_test_set_before_any_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    write_inputs(tmp_path, benchmark="chemlex")
    reads: list[str] = []
    real = pd.read_parquet

    def spy(path: Any, *args: Any, **kwargs: Any) -> Any:
        reads.append(str(path))
        return real(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", spy)
    with pytest.raises(ValueError, match="chemlex is a .test. set"):
        read_validation(tmp_path, "chemlex")
    assert reads == []


def test_validation_pairs_with_no_scored_row_raise_naming_the_set(
    tmp_path: Path,
) -> None:
    write_inputs(tmp_path, none_scored=True)
    with pytest.raises(ValueError, match="validation"):
        read_validation(tmp_path)


def test_validation_pairs_with_scored_that_is_not_bool_raise(tmp_path: Path) -> None:
    write_inputs(tmp_path, scored_dtype="Int64")
    with pytest.raises(ValueError, match="scored"):
        read_validation(tmp_path)


def test_library_pairs_are_the_cross_product_and_the_library_table(
    tmp_path: Path,
) -> None:
    write_inputs(tmp_path)
    pairs, library = read_library(tmp_path)
    keys = list(zip(pairs["key_a_stereo"], pairs["key_b_stereo"], strict=True))
    assert sorted(keys) == [("A1", "N1"), ("A1", "N2"), ("A2", "N1"), ("A2", "N2")]
    assert set(pairs["licence"]) == {"internal"}
    assert len(library) == 4
    assert {"role", "key_stereo", "std_version"} <= set(library.columns)


def test_library_pairs_need_no_labels_file(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    labels_path(tmp_path).unlink()
    pairs, _ = read_library(tmp_path)
    assert len(pairs) == 4


def test_library_pairs_with_a_role_outside_the_class_raise_naming_it(
    tmp_path: Path,
) -> None:
    write_inputs(tmp_path, extra_library_role=True)
    with pytest.raises(ValueError, match="alcohol"):
        read_library(tmp_path)


def test_library_pairs_with_one_role_absent_raise_naming_the_set(
    tmp_path: Path,
) -> None:
    write_inputs(tmp_path, missing_role="amine")
    with pytest.raises(ValueError, match="library"):
        read_library(tmp_path)


def test_read_scored_sets_is_the_two_functions_together(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    scored = read(tmp_path)
    validation = read_validation(tmp_path)
    pairs, library = read_library(tmp_path)
    pd.testing.assert_frame_equal(scored.sets["validation"], validation.pairs)
    pd.testing.assert_frame_equal(scored.sets["library"], pairs)
    pd.testing.assert_frame_equal(scored.checked["validation"], validation.rows)
    pd.testing.assert_frame_equal(scored.checked["library"], library)
    assert (scored.labels, scored.configs) == (validation.labels, validation.configs)

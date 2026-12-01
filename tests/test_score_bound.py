"""Tests for platepu.score.bound, the bound-inputs helper of stages S2a, S2b and S2c.

Written BEFORE the module exists (2026-12-01): until src/platepu/score/bound.py is written this file
fails with ImportError, and that is intended. Rule agreed with Luka 2026-11-30 (docs/design/
modeling.md "Stage S at full scale", item 4 and item 14; ADR 051 item 2): S2a stamps the sha256 of the
P, F and draw-i files it read as constant columns of its table, together with ``draw``; S2b reads the
same three files, hashes them, and raises unless all three equal the columns and the table's ``draw``
is its own. This stops old d = 6 negatives meeting d = 5 features, a rebuilt P meeting old negatives,
and draw j's negatives meeting draw i's U.

Everything is made up: three tiny files of a few bytes and a three-row table. The expected hashes are
taken with ``hashlib`` here and not with ``platepu.io.sha256``, so a wrong choice of function (a hash
of the path, of the parsed rows) shows.
"""

import hashlib
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import pytest

from platepu.score.bound import (
    HASH_COLUMNS,
    check_bound,
    input_hashes,
    unlabeled_draw_path,
)

if TYPE_CHECKING:
    from platepu.score.bound import Draw

WHAT = "the negatives table of draw 0"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def files(tmp_path: Path) -> dict[str, Path]:
    """Three files whose bytes differ, under the three names the helper uses."""
    paths = {
        "positives": tmp_path / "positives.parquet",
        "features": tmp_path / "substrates.parquet",
        "unlabeled": tmp_path / "draw-0.parquet",
    }
    for name, path in paths.items():
        path.write_bytes(f"bytes of the {name} file".encode())
    return paths


@pytest.fixture
def hashes(files: dict[str, Path]) -> dict[str, str]:
    return input_hashes(files["positives"], files["features"], files["unlabeled"])


def bound_table(hashes: dict[str, str], draw: int = 0) -> pd.DataFrame:
    """Three rows of an S2a-like table: the constant columns and one more column."""
    return pd.DataFrame(
        {
            "score": [0.1, 0.2, 0.3],
            "draw": np.int8(draw),
            **{k: [v] * 3 for k, v in hashes.items()},
        }
    )


def test_the_hash_columns_are_the_three_names_in_the_designed_order() -> None:
    assert HASH_COLUMNS == ("positives_sha256", "features_sha256", "unlabeled_sha256")


def test_input_hashes_is_the_sha256_of_each_files_bytes_under_the_three_names(
    files: dict[str, Path], hashes: dict[str, str]
) -> None:
    assert list(hashes) == list(HASH_COLUMNS)
    assert hashes == {
        "positives_sha256": digest(files["positives"]),
        "features_sha256": digest(files["features"]),
        "unlabeled_sha256": digest(files["unlabeled"]),
    }


def test_input_hashes_follows_the_bytes_of_the_file(
    files: dict[str, Path], hashes: dict[str, str]
) -> None:
    files["features"].write_bytes(b"one byte more.")
    changed = input_hashes(files["positives"], files["features"], files["unlabeled"])
    assert changed["features_sha256"] != hashes["features_sha256"]
    assert changed["positives_sha256"] == hashes["positives_sha256"]
    assert changed["unlabeled_sha256"] == hashes["unlabeled_sha256"]


def test_input_hashes_of_a_missing_file_raises(files: dict[str, Path]) -> None:
    files["unlabeled"].unlink()
    with pytest.raises((FileNotFoundError, ValueError), match="draw-0.parquet"):
        input_hashes(files["positives"], files["features"], files["unlabeled"])


def test_a_table_bound_to_the_same_files_and_draw_passes(
    hashes: dict[str, str],
) -> None:
    check_bound(bound_table(hashes), hashes, 0, WHAT)


def test_a_table_of_draw_three_passes_for_draw_three(hashes: dict[str, str]) -> None:
    check_bound(bound_table(hashes, draw=3), hashes, 3, WHAT)


@pytest.mark.parametrize("column", HASH_COLUMNS)
def test_a_hash_that_differs_raises_naming_the_column_and_what(
    hashes: dict[str, str], column: str
) -> None:
    table = bound_table({**hashes, column: "0" * 64})
    with pytest.raises(ValueError, match=column) as raised:
        check_bound(table, hashes, 0, WHAT)
    assert WHAT in str(raised.value)


@pytest.mark.parametrize("column", HASH_COLUMNS)
def test_a_column_with_two_values_raises_naming_it_even_if_one_is_right(
    hashes: dict[str, str], column: str
) -> None:
    table = bound_table(hashes)
    table.loc[0, column] = "0" * 64
    with pytest.raises(ValueError, match=column):
        check_bound(table, hashes, 0, WHAT)


def test_a_table_of_another_draw_raises_naming_draw(hashes: dict[str, str]) -> None:
    with pytest.raises(ValueError, match="draw") as raised:
        check_bound(bound_table(hashes, draw=1), hashes, 0, WHAT)
    assert WHAT in str(raised.value)


def test_a_draw_column_with_two_draws_raises(hashes: dict[str, str]) -> None:
    table = bound_table(hashes, draw=0)
    table.loc[0, "draw"] = np.int8(1)
    with pytest.raises(ValueError, match="draw"):
        check_bound(table, hashes, 0, WHAT)


def test_the_draw_file_path_is_root_unlabeled_name_stem_draw_i() -> None:
    root = Path("/derived")
    assert unlabeled_draw_path(root, "amide_coupling", "u_stem", 7) == Path(
        "/derived/unlabeled/amide_coupling/u_stem/draw-7.parquet"
    )
    assert (
        unlabeled_draw_path(root, "buchwald_hartwig", "u_stem", 0).name
        == "draw-0.parquet"
    )


# --- Draw: the file layout of one draw of one class, in one place (pr-reviewer, 2026-12-01) -----------


def test_a_draw_names_the_p_and_f_files_of_its_class() -> None:
    from platepu.score.bound import Draw

    draw = Draw(Path("/derived"), "amide_coupling", 3)
    assert draw.positives == Path("/derived/positives/amide_coupling/positives.parquet")
    assert draw.features == Path(
        "/derived/private/features/amide_coupling/substrates.parquet"
    )


def test_a_draw_names_the_u_negatives_and_scores_files_of_its_draw() -> None:
    from platepu.score.bound import Draw

    draw = Draw(Path("/derived"), "amide_coupling", 3)
    assert draw.unlabeled("u_stem") == unlabeled_draw_path(
        Path("/derived"), "amide_coupling", "u_stem", 3
    )
    assert draw.negatives("s2a_stem") == Path(
        "/derived/pu/amide_coupling/s2a_stem/draw-3.negatives.parquet"
    )
    assert draw.scores("s2b_stem") == Path(
        "/derived/private/scores/amide_coupling/s2b_stem/draw-3.parquet"
    )


def test_a_draw_is_frozen() -> None:
    import dataclasses

    from platepu.score.bound import Draw

    draw = Draw(Path("/derived"), "amide_coupling", 0)
    with pytest.raises(dataclasses.FrozenInstanceError):
        draw.draw = 1  # type: ignore[misc]


def test_a_negative_draw_raises_at_construction() -> None:
    from platepu.score.bound import Draw

    with pytest.raises(ValueError, match="draw"):
        Draw(Path("/derived"), "amide_coupling", -1)


def test_the_stamp_is_the_draw_and_the_hashes_of_p_f_and_its_u_file(
    tmp_path: Path,
) -> None:
    from platepu.score.bound import Draw

    draw = Draw(tmp_path, "amide_coupling", 2)
    for path in (draw.positives, draw.features, draw.unlabeled("u_stem")):
        path.parent.mkdir(parents=True)
        path.write_bytes(f"bytes of {path.name}".encode())
    assert draw.stamp("u_stem") == {
        "draw": 2,
        "positives_sha256": digest(draw.positives),
        "features_sha256": digest(draw.features),
        "unlabeled_sha256": digest(draw.unlabeled("u_stem")),
    }


def test_the_stamp_of_a_missing_u_draw_raises_naming_its_path(tmp_path: Path) -> None:
    from platepu.score.bound import Draw

    draw = Draw(tmp_path, "amide_coupling", 5)
    for path in (draw.positives, draw.features):
        path.parent.mkdir(parents=True)
        path.write_bytes(b"x")
    with pytest.raises(ValueError, match="draw-5.parquet"):
        draw.stamp("u_stem")


# --- unlabeled_draws: the number of U draws, read from the stage U config --------------------------


@pytest.fixture
def models(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """An empty ``configs/models`` under a temporary working folder, as the stages see it."""
    folder = tmp_path / "repo" / "configs" / "models"
    folder.mkdir(parents=True)
    monkeypatch.chdir(tmp_path / "repo")
    return folder


def test_unlabeled_draws_is_the_draws_key_of_the_stage_u_config(models: Path) -> None:
    from platepu.score.bound import unlabeled_draws

    (models / "u_stem.yml").write_text("k: 10\ndraws: 8\nseed: 1\n", encoding="utf-8")
    assert unlabeled_draws("u_stem") == 8


def test_unlabeled_draws_of_a_missing_config_raises_naming_its_path(
    models: Path,
) -> None:
    from platepu.score.bound import unlabeled_draws

    with pytest.raises(ValueError, match=r"configs/models/no_such_stem\.yml"):
        unlabeled_draws("no_such_stem")


@pytest.mark.parametrize("draws", ["two", "2.5", "0", "-3", "null", "true"])
def test_unlabeled_draws_that_is_not_a_positive_integer_raises_naming_draws(
    models: Path, draws: str
) -> None:
    from platepu.score.bound import unlabeled_draws

    (models / "u_stem.yml").write_text(f"draws: {draws}\n", encoding="utf-8")
    with pytest.raises(ValueError, match="draws"):
        unlabeled_draws("u_stem")


def test_unlabeled_draws_without_the_key_raises_naming_draws(models: Path) -> None:
    from platepu.score.bound import unlabeled_draws

    (models / "u_stem.yml").write_text("k: 10\n", encoding="utf-8")
    with pytest.raises(ValueError, match="draws"):
        unlabeled_draws("u_stem")


# --- Draw.verify: hash and read the same bytes (Codex review item 3) ------------------------------------


@pytest.fixture
def draw_on_disk(tmp_path: Path) -> "Draw":
    """A draw whose P, F and U files exist, a few bytes each."""
    from platepu.score.bound import Draw

    draw = Draw(tmp_path, "amide_coupling", 1)
    for path in (draw.positives, draw.features, draw.unlabeled("u_stem")):
        path.parent.mkdir(parents=True)
        path.write_bytes(f"bytes of {path.name}".encode())
    return draw


def test_verify_passes_when_no_file_changed_since_the_stamp(
    draw_on_disk: "Draw",
) -> None:
    stamp = draw_on_disk.stamp("u_stem")
    assert draw_on_disk.verify(stamp, "u_stem") is None


@pytest.mark.parametrize(
    ("column", "attribute"),
    [("positives_sha256", "positives"), ("features_sha256", "features")],
)
def test_verify_raises_naming_the_column_of_a_file_changed_after_the_stamp(
    draw_on_disk: "Draw", column: str, attribute: str
) -> None:
    stamp = draw_on_disk.stamp("u_stem")
    getattr(draw_on_disk, attribute).write_bytes(b"rebuilt while the run read it")
    with pytest.raises(ValueError, match=column) as raised:
        draw_on_disk.verify(stamp, "u_stem")
    assert "changed while the run read it" in str(raised.value)


def test_verify_raises_naming_unlabeled_sha256_of_a_u_draw_changed_after_the_stamp(
    draw_on_disk: "Draw",
) -> None:
    stamp = draw_on_disk.stamp("u_stem")
    draw_on_disk.unlabeled("u_stem").write_bytes(b"another draw")
    with pytest.raises(ValueError, match="unlabeled_sha256") as raised:
        draw_on_disk.verify(stamp, "u_stem")
    assert "changed while the run read it" in str(raised.value)


def test_verify_names_only_the_column_that_changed(draw_on_disk: "Draw") -> None:
    stamp = draw_on_disk.stamp("u_stem")
    draw_on_disk.features.write_bytes(b"rebuilt")
    with pytest.raises(ValueError) as raised:
        draw_on_disk.verify(stamp, "u_stem")
    assert "positives_sha256" not in str(raised.value)
    assert "unlabeled_sha256" not in str(raised.value)

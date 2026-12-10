"""Tests for scripts/plate_read.py: a frozen plate and invented outcomes give the pre-registered report.

The plate is two invented 2 x 2 arms with distinct bottles. Model wells all hit, random wells all
miss: rates 1 and 0.
"""

import json
from pathlib import Path

import pandas as pd
import plate_read
import pytest
import yaml

from platepu.io import (
    code_sha256,
    config_digest,
    plate_results_path,
    plates_path,
    sha256,
)

CLASS, STEM = "amide_coupling", "pu_hgb_test"
ARMS = {
    "model": (["m1", "m2"], ["x1", "x2"]),
    "random": (["r1", "r2"], ["y1", "y2"]),
}


def write_plate(root: Path) -> Path:
    rows = [
        {"arm": arm, "key_a_stereo": a, "key_b_stereo": b, "known_reason": None}
        for arm, (a_keys, b_keys) in ARMS.items()
        for a in a_keys
        for b in b_keys
    ]
    path = plates_path(root, CLASS, "library", STEM)
    path.parent.mkdir(parents=True)
    pd.DataFrame(rows).to_parquet(path)
    vouch(path, root)
    return path


def vouch(path: Path, root: Path) -> None:
    """The plate report: the table's hash, the class, space and model config it was picked for."""
    model_config = root.parent / f"{STEM}.yml"
    model_config.write_text("seed: 1\n", encoding="utf-8")
    report = {
        "table_sha256": sha256(path),
        "class": CLASS,
        "space": "library",
        "configs": {str(model_config): sha256(model_config)},
    }
    path.with_suffix(".report.json").write_text(json.dumps(report), encoding="utf-8")


def write_outcomes(tmp_path: Path) -> Path:
    def hit(arm: str, a: str) -> bool:
        return arm == "model"

    rows = [
        {
            "key_a_stereo": a,
            "key_b_stereo": b,
            "status": "measured",
            "product_confirmed": True,
            "yield_pct": 60.0 if hit(arm, a) else 2.0,
        }
        for arm, (a_keys, b_keys) in ARMS.items()
        for a in a_keys
        for b in b_keys
    ]
    path = tmp_path / "outcomes.parquet"
    pd.DataFrame(rows).to_parquet(path)
    return path


def write_freeze(
    tmp_path: Path, plate: Path, digest: str | None = None, code: str | None = None
) -> Path:
    """The freeze file as it is committed before any well runs."""
    path = tmp_path / "plate_freeze.yml"
    digest = digest or config_digest(plate_read.READOUT_CONFIG)
    code = code or code_sha256()
    plates = {f"{CLASS}/library/{STEM}": sha256(plate)}
    frozen = {"readout_config_digest": digest, "code_sha256": code, "plates": plates}
    path.write_text(
        yaml.safe_dump(frozen),
        encoding="utf-8",
    )
    return path


def read(tmp_path: Path, freeze: Path) -> Path:
    """Run the read on the plate under ``tmp_path / "derived"``; the result's path."""
    root = tmp_path / "derived"
    model_config = tmp_path / f"{STEM}.yml"
    plate_read.main(
        [CLASS, str(root), "--space", "library", "--config", str(model_config),
         "--outcomes", str(write_outcomes(tmp_path)), "--freeze", str(freeze)]
    )  # fmt: skip
    return plate_results_path(root, CLASS, "library", STEM)


@pytest.fixture
def report(tmp_path: Path) -> dict:
    plate = write_plate(tmp_path / "derived")
    out = read(tmp_path, write_freeze(tmp_path, plate))
    return json.loads(out.read_text(encoding="utf-8"))


def test_the_report_gives_each_arms_hit_rate(report: dict) -> None:
    rates = {arm: values["hit_rate"] for arm, values in report["arms"].items()}
    assert rates == {"model": 1.0, "random": 0.0}


def test_the_report_states_the_outcome_and_the_step(report: dict) -> None:
    assert report["model_minus_random"]["point"] == 1.0
    assert report["outcome"] in {"success", "failure", "inconclusive"}
    assert report["readout"]["hit_min_yield_pct"] == 20.0


def test_a_plate_table_changed_after_the_plate_step_is_refused(tmp_path: Path) -> None:
    path = write_plate(tmp_path / "derived")
    freeze = write_freeze(tmp_path, path)
    pd.read_parquet(path).head(3).to_parquet(path)
    with pytest.raises(ValueError, match="re-run the plate step"):
        read(tmp_path, freeze)


def test_a_plate_re_picked_after_the_freeze_is_refused(tmp_path: Path) -> None:
    """The new table and its report agree with each other, but not with the freeze."""
    path = write_plate(tmp_path / "derived")
    freeze = write_freeze(tmp_path, path)
    table = pd.read_parquet(path).head(7)
    table.to_parquet(path)
    vouch(path, tmp_path / "derived")
    with pytest.raises(ValueError, match="not the plate that was frozen"):
        read(tmp_path, freeze)


def test_a_readout_config_changed_after_the_freeze_is_refused(tmp_path: Path) -> None:
    """A cut-off moved from 20 to 21 % after the wells are seen changes the config's digest."""
    freeze = write_freeze(tmp_path, write_plate(tmp_path / "derived"), "0" * 64)
    with pytest.raises(ValueError, match="not the readout config that was frozen"):
        read(tmp_path, freeze)


def test_a_plate_is_read_once(tmp_path: Path) -> None:
    freeze = write_freeze(tmp_path, write_plate(tmp_path / "derived"))
    read(tmp_path, freeze)
    with pytest.raises(ValueError, match="read once"):
        read(tmp_path, freeze)


def test_the_report_gives_the_variance_terms_the_next_plate_is_sized_on(
    report: dict,
) -> None:
    assert set(report["variance_terms"]) == {"model", "random"}
    assert {"row", "column", "well", "floor", "used"} <= set(
        report["variance_terms"]["model"]
    )


def test_code_changed_after_the_freeze_is_refused(tmp_path: Path) -> None:
    """An interval edited after the wells are seen changes the code hash."""
    freeze = write_freeze(tmp_path, write_plate(tmp_path / "derived"), code="0" * 64)
    with pytest.raises(ValueError, match="not the code that was frozen"):
        read(tmp_path, freeze)


def test_a_model_config_other_than_the_plate_s_is_refused(tmp_path: Path) -> None:
    freeze = write_freeze(tmp_path, write_plate(tmp_path / "derived"))
    (tmp_path / f"{STEM}.yml").write_text("seed: 2\n", encoding="utf-8")
    model_config = tmp_path / f"{STEM}.yml"
    with pytest.raises(ValueError, match="not the model config"):
        plate_read.main(
            [CLASS, str(tmp_path / "derived"), "--space", "library", "--config",
             str(model_config), "--outcomes", str(write_outcomes(tmp_path)),
             "--freeze", str(freeze)]
        )  # fmt: skip


def test_config_given_by_another_path_is_the_same_config(tmp_path: Path) -> None:
    """``dir/../x.yml`` and ``x.yml`` name one file: the plate report's key and the argument are
    compared by resolved path, so the read is not refused for how the path is written."""
    plate = write_plate(tmp_path / "derived")
    freeze = write_freeze(tmp_path, plate)
    (tmp_path / "elsewhere").mkdir()
    roundabout = tmp_path / "elsewhere" / ".." / f"{STEM}.yml"
    assert str(roundabout) != str(tmp_path / f"{STEM}.yml")
    plate_read.main(
        [CLASS, str(tmp_path / "derived"), "--space", "library", "--config",
         str(roundabout), "--outcomes", str(write_outcomes(tmp_path)),
         "--freeze", str(freeze)]
    )  # fmt: skip
    assert plate_results_path(tmp_path / "derived", CLASS, "library", STEM).exists()

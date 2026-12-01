"""Tests for ``platepu.evaluate.config.load_evaluate_config`` and the real ``configs/evaluate.yml``.

Written 2026-12-01, BEFORE the code (modeling.md "Stage S at full scale" item 11). The real file is
written by the code author; its values are pinned here because they are the pre-registered beat
rule: the spy arm against the size control G, 2,000 replicates, seed 20261102 (ADR 031 item 5).

Piece D2 (2026-12-01, before the code): ``strata`` maps a class to the F column its validation rows
are cut by; only amide_coupling is listed, cut by ``subclass``.
"""

import dataclasses
from pathlib import Path

import pytest

from platepu.evaluate.config import load_evaluate_config

REPOSITORY = Path(__file__).parents[1]
REAL = REPOSITORY / "configs" / "evaluate.yml"
VALID = """\
primary: pu_score_spy_morgan_near
control: pu_score_size
reported: [pu_score_naive_morgan_near]
resamples: 2000
seed: 20261102
measure: {aichemeco: within_condition, jacs25: pooled}
strata: {amide_coupling: subclass}
"""


def write(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "evaluate_under_test.yml"
    path.write_text(text, encoding="utf-8")
    return path


def test_real_file_pins_the_beat_rule() -> None:
    config = load_evaluate_config(REAL)
    assert config.primary == "pu_score_spy_morgan_near"
    assert config.control == "pu_score_size"
    assert list(config.reported) == ["pu_score_naive_morgan_near"]
    assert config.resamples == 2000
    assert config.seed == 20261102
    assert dict(config.measure) == {"aichemeco": "within_condition", "jacs25": "pooled"}


def test_real_file_cuts_amide_coupling_by_subclass_and_no_other_class() -> None:
    assert dict(load_evaluate_config(REAL).strata) == {"amide_coupling": "subclass"}


def test_strata_are_read_as_strings_by_class(tmp_path: Path) -> None:
    config = load_evaluate_config(write(tmp_path, VALID))
    assert dict(config.strata) == {"amide_coupling": "subclass"}


@pytest.mark.parametrize("bad", ["[amide_coupling]", "subclass", "[[a, b]]"])
def test_strata_that_is_not_a_mapping_raises_naming_the_file(
    tmp_path: Path, bad: str
) -> None:
    path = write(tmp_path, VALID.replace("{amide_coupling: subclass}", bad))
    with pytest.raises(ValueError, match="evaluate_under_test.yml"):
        load_evaluate_config(path)


def test_real_file_names_models_that_have_a_config() -> None:
    config = load_evaluate_config(REAL)
    for stem in [config.primary, config.control, *config.reported]:
        assert (REPOSITORY / "configs" / "models" / f"{stem}.yml").is_file()


def test_config_is_frozen(tmp_path: Path) -> None:
    config = load_evaluate_config(write(tmp_path, VALID))
    with pytest.raises(dataclasses.FrozenInstanceError):
        config.seed = 1  # type: ignore[misc]


def test_unknown_key_raises_naming_the_file(tmp_path: Path) -> None:
    path = write(tmp_path, VALID + "bonferroni: true\n")
    with pytest.raises(ValueError, match="evaluate_under_test.yml"):
        load_evaluate_config(path)


@pytest.mark.parametrize(
    "missing", ["primary", "control", "reported", "resamples", "seed", "measure"]
)
def test_missing_key_raises_naming_the_file(tmp_path: Path, missing: str) -> None:
    kept = [line for line in VALID.splitlines() if not line.startswith(f"{missing}:")]
    path = write(tmp_path, "\n".join(kept) + "\n")
    with pytest.raises(ValueError, match="evaluate_under_test.yml"):
        load_evaluate_config(path)


def test_measure_other_than_the_two_is_refused(tmp_path: Path) -> None:
    path = write(tmp_path, VALID.replace("pooled", "median_within_condition"))
    with pytest.raises(ValueError, match="median_within_condition"):
        load_evaluate_config(path)


@pytest.mark.parametrize("key", ["resamples", "seed"])
@pytest.mark.parametrize("bad", ["1.5", '"x"', "[2000]", "null"])
def test_resamples_and_seed_that_are_not_integers_raise_naming_the_key(
    tmp_path: Path, key: str, bad: str
) -> None:
    lines = [
        f"{key}: {bad}" if line.startswith(f"{key}:") else line
        for line in VALID.splitlines()
    ]
    with pytest.raises(ValueError, match=key):
        load_evaluate_config(write(tmp_path, "\n".join(lines) + "\n"))


@pytest.mark.parametrize("bad", ["0", "-5"])
def test_resamples_below_one_raise_naming_the_key(tmp_path: Path, bad: str) -> None:
    path = write(tmp_path, VALID.replace("resamples: 2000", f"resamples: {bad}"))
    with pytest.raises(ValueError, match="resamples"):
        load_evaluate_config(path)

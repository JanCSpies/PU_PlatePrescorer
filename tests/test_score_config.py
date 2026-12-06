"""Tests for platepu.score.config: the seven keys of a stage S run (docs/design/modeling.md, "The config").

Written 2026-12-06 before the code, for ADR 063. The four shipped configs are read as they are;
every refusal is a YAML written into ``tmp_path`` that differs from a good one in one line.
"""

from pathlib import Path

import pytest

from platepu.score.config import load_spy_config

GOOD = """\
p_width: all
spy_source: all
spy_fraction: 0.2
spy_recall: 0.95
n_folds: 5
learner_params:
  max_iter: 200
  early_stopping: false
seed: 7
"""


def write(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "spy_test.yml"
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize(
    ("stem", "spy_source"),
    [
        ("pu_spy", "all"),
        ("pu_spy_hatu", "all"),
        ("pu_spy_xantphos", "all"),
        ("pu_spy_grid", "in_grid"),
    ],
)
def test_the_shipped_configs_load(stem: str, spy_source: str) -> None:
    config = load_spy_config(Path(f"configs/models/{stem}.yml"))
    assert config.spy_source == spy_source
    assert config.n_folds >= 2
    assert config.learner_params["early_stopping"] is False


def test_the_three_all_spy_configs_differ_in_p_width_only() -> None:
    configs = [
        load_spy_config(Path(f"configs/models/{stem}.yml"))
        for stem in ("pu_spy", "pu_spy_hatu", "pu_spy_xantphos")
    ]
    assert configs[0].p_width == "all"
    assert len({config.p_width for config in configs}) == 3
    rest = {
        (
            c.spy_source,
            c.spy_fraction,
            c.spy_recall,
            c.n_folds,
            c.seed,
            tuple(c.learner_params.items()),
        )
        for c in configs
    }
    assert len(rest) == 1


def test_a_good_config_is_read_value_for_value(tmp_path: Path) -> None:
    config = load_spy_config(write(tmp_path, GOOD))
    assert (
        config.p_width,
        config.spy_source,
        config.spy_fraction,
        config.spy_recall,
    ) == (
        "all",
        "all",
        0.2,
        0.95,
    )
    assert (config.n_folds, config.seed) == (5, 7)
    assert dict(config.learner_params) == {"max_iter": 200, "early_stopping": False}


@pytest.mark.parametrize(
    "old_key",
    [
        "spy_scoring: out_of_fold",
        "model: pair_hgb",
        "feature_block: morgan_near",
        "unlabeled: u",
    ],
)
def test_a_key_the_code_no_longer_reads_is_refused_naming_the_file(
    tmp_path: Path, old_key: str
) -> None:
    path = write(tmp_path, GOOD + old_key + "\n")
    with pytest.raises(ValueError, match="spy_test.yml"):
        load_spy_config(path)


def test_a_missing_key_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="spy_test.yml"):
        load_spy_config(write(tmp_path, GOOD.replace("n_folds: 5\n", "")))


def test_a_config_without_spy_source_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="spy_source"):
        load_spy_config(write(tmp_path, GOOD.replace("spy_source: all\n", "")))


def test_a_spy_source_that_is_not_all_or_in_grid_is_refused(tmp_path: Path) -> None:
    text = GOOD.replace("spy_source: all", "spy_source: grid")
    with pytest.raises(ValueError, match="spy_source"):
        load_spy_config(write(tmp_path, text))


def test_early_stopping_left_out_is_refused(tmp_path: Path) -> None:
    """scikit-learn would turn it on above 10,000 rows and split off a validation set unseeded."""
    text = GOOD.replace("  early_stopping: false\n", "")
    with pytest.raises(ValueError, match="early_stopping"):
        load_spy_config(write(tmp_path, text))


def test_early_stopping_true_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="early_stopping"):
        load_spy_config(
            write(
                tmp_path, GOOD.replace("early_stopping: false", "early_stopping: true")
            )
        )


def test_max_iter_left_out_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="max_iter"):
        load_spy_config(write(tmp_path, GOOD.replace("  max_iter: 200\n", "")))


def test_seed_true_is_not_read_as_one(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="seed"):
        load_spy_config(write(tmp_path, GOOD.replace("seed: 7", "seed: true")))


def test_a_fractional_n_folds_is_not_rounded(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="n_folds"):
        load_spy_config(write(tmp_path, GOOD.replace("n_folds: 5", "n_folds: 7.9")))


def test_a_blank_p_width_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="p_width"):
        load_spy_config(write(tmp_path, GOOD.replace("p_width: all", "p_width:")))


@pytest.mark.parametrize("key", ["spy_fraction", "spy_recall"])
@pytest.mark.parametrize("value", ["0", "1", "1.5", "-0.1"])
def test_a_fraction_outside_the_open_interval_is_refused(
    tmp_path: Path, key: str, value: str
) -> None:
    text = GOOD.replace(
        f"{key}: {0.2 if key == 'spy_fraction' else 0.95}", f"{key}: {value}"
    )
    with pytest.raises(ValueError, match=key):
        load_spy_config(write(tmp_path, text))


def test_one_fold_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="n_folds"):
        load_spy_config(write(tmp_path, GOOD.replace("n_folds: 5", "n_folds: 1")))

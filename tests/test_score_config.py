"""Tests for platepu.score.config: the five keys of a stage S run (docs/design/methods.md).

The shipped configs are read as they are; every refusal is a YAML written into ``tmp_path`` that
differs from a good one in one line.
"""

from pathlib import Path

import pytest

from platepu.score.config import load_score_config

GOOD = """\
p_width: all
size_bin_min_positives: 200
n_folds: 5
learner_params:
  max_iter: 200
  early_stopping: false
seed: 7
"""

SHIPPED = ("pu_hgb_hatu", "pu_hgb_xantphos")


def write(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "score_test.yml"
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize("stem", SHIPPED)
def test_the_shipped_configs_load(stem: str) -> None:
    config = load_score_config(Path(f"configs/models/{stem}.yml"))
    assert config.n_folds >= 2
    assert config.learner_params["early_stopping"] is False


def test_the_shipped_configs_differ_only_in_p_width() -> None:
    configs = {
        stem: load_score_config(Path(f"configs/models/{stem}.yml")) for stem in SHIPPED
    }
    assert [configs[stem].p_width for stem in SHIPPED] == [
        "HATU_DIPEA_DMF",
        "Xantphos_Cs2CO3",
    ]
    rest = {
        (c.size_bin_min_positives, c.n_folds, c.seed, tuple(c.learner_params.items()))
        for c in configs.values()
    }
    assert len(rest) == 1


def test_a_good_config_is_read_value_for_value(tmp_path: Path) -> None:
    config = load_score_config(write(tmp_path, GOOD))
    assert (config.p_width, config.size_bin_min_positives) == ("all", 200)
    assert (config.n_folds, config.seed) == (5, 7)
    assert dict(config.learner_params) == {"max_iter": 200, "early_stopping": False}


def test_a_null_minimum_is_refused(tmp_path: Path) -> None:
    """Every fit is weighted to U's pair sizes; there is no unweighted run."""
    text = GOOD.replace("size_bin_min_positives: 200", "size_bin_min_positives: null")
    with pytest.raises(ValueError, match="size_bin_min_positives"):
        load_score_config(write(tmp_path, text))


@pytest.mark.parametrize(
    "old_key",
    ["spy_source: all", "spy_fraction: 0.2", "spy_recall: 0.95", "model: pair_hgb"],
)
def test_a_key_the_code_does_not_read_is_refused_naming_the_file(
    tmp_path: Path, old_key: str
) -> None:
    """The keys of the retired spy method among them: a config of the old method does not load."""
    with pytest.raises(ValueError, match="score_test.yml"):
        load_score_config(write(tmp_path, GOOD + old_key + "\n"))


def test_an_extra_key_is_refused_and_named(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match=r"unknown \['alpha'\]"):
        load_score_config(write(tmp_path, GOOD + "alpha: 0.05\n"))


def test_a_missing_key_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="size_bin_min_positives"):
        load_score_config(
            write(tmp_path, GOOD.replace("size_bin_min_positives: 200\n", ""))
        )


@pytest.mark.parametrize("value", ["0", "-3", "2.5", "true", "many"])
def test_a_minimum_that_is_not_a_positive_whole_number_is_refused(
    tmp_path: Path, value: str
) -> None:
    text = GOOD.replace(
        "size_bin_min_positives: 200", f"size_bin_min_positives: {value}"
    )
    with pytest.raises(ValueError, match="size_bin_min_positives"):
        load_score_config(write(tmp_path, text))


def test_class_weight_is_refused(tmp_path: Path) -> None:
    """It would multiply the size weights and undo the balance they keep."""
    text = GOOD.replace(
        "  early_stopping: false\n",
        "  early_stopping: false\n  class_weight: balanced\n",
    )
    with pytest.raises(ValueError, match="class_weight"):
        load_score_config(write(tmp_path, text))


def test_early_stopping_left_out_is_refused(tmp_path: Path) -> None:
    """scikit-learn would turn it on above 10,000 rows and split off a validation set unseeded."""
    with pytest.raises(ValueError, match="early_stopping"):
        load_score_config(
            write(tmp_path, GOOD.replace("  early_stopping: false\n", ""))
        )


def test_early_stopping_true_is_refused(tmp_path: Path) -> None:
    text = GOOD.replace("early_stopping: false", "early_stopping: true")
    with pytest.raises(ValueError, match="early_stopping"):
        load_score_config(write(tmp_path, text))


def test_max_iter_left_out_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="max_iter"):
        load_score_config(write(tmp_path, GOOD.replace("  max_iter: 200\n", "")))


def test_seed_true_is_not_read_as_one(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="seed"):
        load_score_config(write(tmp_path, GOOD.replace("seed: 7", "seed: true")))


def test_a_fractional_n_folds_is_not_rounded(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="n_folds"):
        load_score_config(write(tmp_path, GOOD.replace("n_folds: 5", "n_folds: 7.9")))


def test_a_blank_p_width_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="p_width"):
        load_score_config(write(tmp_path, GOOD.replace("p_width: all", "p_width:")))


def test_one_fold_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="n_folds"):
        load_score_config(write(tmp_path, GOOD.replace("n_folds: 5", "n_folds: 1")))

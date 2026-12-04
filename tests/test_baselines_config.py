"""Tests for load_baselines_config on tiny YAML files in tmp_path, and the two real per-class files
configs/models/baselines_amide_coupling.yml and baselines_buchwald_hartwig.yml (read from the
repository root, as the script does).

Rewritten 2026-12-01, BEFORE the code, to docs/design/modeling.md "Stage S at full scale" item 7
(ADR 051): one baselines config per class, with the models it runs, the stage U stem whose draws the
report counts against. The number of draws is not here: it is the ``draws`` key of that stage U config
(configs/models/<unlabeled>.yml), read by the script. B3 and B8 are not run at full scale, and the amine
subclass scores exist only when a subclass baseline (B4, B5, B6) is listed. Every refusal is a
ValueError that names the file, because the caller sees only a path.

Piece D2 (2026-12-01, before the code): ``adversarial: {block, seed, repeats, resamples}`` is a
required key, the settings of the label-free provenance AUC that S1 reports (ADR 008 item 7;
``platepu.score.axes.provenance_auc``). It arrives as ``config.adversarial``, a frozen record.
"""

import dataclasses
from pathlib import Path

import pytest

from platepu.score.baselines import load_baselines_config

AMIDE = Path("configs/models/baselines_amide_coupling.yml")
BUCHWALD_HARTWIG = Path("configs/models/baselines_buchwald_hartwig.yml")
FILE = "baselines_test.yml"
SCORES = "amine_subclass_scores:\n  aniline: 1\n  other: 2.5\n"
ADVERSARIAL = "adversarial:\n  block: morgan_near\n  seed: 20261102\n  repeats: 5\n  resamples: 500\n"
P_WIDTH = "p_width: all\n"
BASE = "model: baselines\nseed: 7\nunlabeled: u_stem\n" + ADVERSARIAL + P_WIDTH


def write(tmp_path: Path, text: str) -> Path:
    """Write a model YAML and return its path."""
    path = tmp_path / FILE
    path.write_text(text, encoding="utf-8")
    return path


def refused(tmp_path: Path, text: str, *needles: str) -> None:
    """The text is refused with a ValueError that names the file and every needle."""
    with pytest.raises(ValueError, match=FILE) as error:
        load_baselines_config(write(tmp_path, text))
    message = str(error.value).replace(
        str(tmp_path), ""
    )  # the folder name holds test names
    for needle in needles:
        assert needle in message


def test_real_amide_config_runs_the_seven_models_with_the_five_subclass_scores() -> (
    None
):
    config = load_baselines_config(AMIDE)
    assert config.seed == 20261021
    assert config.models == ("B0", "B1", "B2", "B4", "B5", "B6", "B7")
    assert config.unlabeled == "unlabeled_literature_k10"
    assert config.amine_subclass_scores == {
        "heteroaryl_amine": 0.0,
        "aniline": 1.0,
        "other": 1.0,
        "aliphatic_secondary": 2.0,
        "aliphatic_primary": 3.0,
    }


def test_real_buchwald_hartwig_config_has_no_subclass_scores() -> None:
    """BH has no amine subclasses (item 7), so the key is absent and the value is None."""
    config = load_baselines_config(BUCHWALD_HARTWIG)
    assert config.seed == 20261021
    assert config.models == ("B0", "B1", "B2", "B7")
    assert config.unlabeled == "unlabeled_literature_k10"
    assert config.amine_subclass_scores is None


def test_models_keep_the_order_of_the_file_as_a_tuple(tmp_path: Path) -> None:
    config = load_baselines_config(write(tmp_path, BASE + "models: [B7, B0, B2]\n"))
    assert config.models == ("B7", "B0", "B2")
    assert isinstance(config.models, tuple)


def test_scores_become_floats_keyed_by_string(tmp_path: Path) -> None:
    """YAML integer 1 and float 2.5 both arrive as float."""
    config = load_baselines_config(write(tmp_path, BASE + "models: [B4]\n" + SCORES))
    assert config.amine_subclass_scores == {"aniline": 1.0, "other": 2.5}
    assert all(type(v) is float for v in config.amine_subclass_scores.values())


def test_seed_given_as_a_numeric_string_is_coerced(tmp_path: Path) -> None:
    """Pinned on purpose: coercion with int(), as load_feature_config does, not an isinstance
    check. The quoted '20261021' becomes the integer 20261021."""
    text = BASE.replace("seed: 7", 'seed: "20261021"') + "models: [B0]\n"
    config = load_baselines_config(write(tmp_path, text))
    assert config.seed == 20261021
    assert type(config.seed) is int


@pytest.mark.parametrize("missing", ["model", "seed", "models", "unlabeled"])
def test_a_missing_required_key_names_the_file(tmp_path: Path, missing: str) -> None:
    lines = (BASE + "models: [B0]\n").splitlines()
    kept = [line for line in lines if not line.startswith(f"{missing}:")]
    refused(tmp_path, "\n".join(kept) + "\n", missing)


def test_seed_that_is_not_a_number_names_the_file(tmp_path: Path) -> None:
    refused(
        tmp_path, BASE.replace("seed: 7", "seed: twelve") + "models: [B0]\n", "seed"
    )


def test_an_unknown_key_is_refused_naming_it(tmp_path: Path) -> None:
    refused(tmp_path, BASE + "models: [B0]\nfamily: HATU\n", "family")


def test_an_empty_models_list_is_refused(tmp_path: Path) -> None:
    refused(tmp_path, BASE + "models: []\n", "models")


def test_a_duplicated_model_is_refused_naming_it(tmp_path: Path) -> None:
    refused(tmp_path, BASE + "models: [B0, B2, B0]\n", "B0")


def test_a_model_outside_the_baselines_is_refused_naming_it(tmp_path: Path) -> None:
    refused(tmp_path, BASE + "models: [B0, B9]\n", "B9")


@pytest.mark.parametrize("model", ["B3", "B8"])
def test_b3_and_b8_are_refused_as_not_run_at_full_scale(
    tmp_path: Path, model: str
) -> None:
    """B3 did not differ from B2; B8 isolated what fitting adds on `morgan_centre`, and the model is
    on `morgan_near` now (item 7). The message points at the ADR."""
    refused(
        tmp_path,
        BASE + f"models: [B0, {model}]\n",
        model,
        "not run at full scale (ADR 051)",
    )


@pytest.mark.parametrize("model", ["B4", "B5", "B6"])
def test_a_subclass_baseline_without_subclass_scores_is_refused(
    tmp_path: Path, model: str
) -> None:
    refused(tmp_path, BASE + f"models: [B0, {model}]\n", model, "amine_subclass_scores")


def test_subclass_scores_with_no_subclass_baseline_are_refused_as_inert(
    tmp_path: Path,
) -> None:
    """A key nothing reads would look like a choice that was made: B0, B1, B2, B7 never use it."""
    refused(
        tmp_path, BASE + "models: [B0, B1, B2, B7]\n" + SCORES, "amine_subclass_scores"
    )


def test_one_subclass_baseline_among_others_accepts_the_scores(tmp_path: Path) -> None:
    config = load_baselines_config(
        write(tmp_path, BASE + "models: [B0, B6]\n" + SCORES)
    )
    assert config.models == ("B0", "B6")


def test_n_draws_is_an_unknown_key_now(tmp_path: Path) -> None:
    """The number of draws is the stage U config's `draws`; a second copy here could disagree."""
    refused(tmp_path, BASE + "models: [B0]\nn_draws: 2\n", "n_draws")


def test_the_record_has_no_n_draws() -> None:
    assert not hasattr(load_baselines_config(AMIDE), "n_draws")


@pytest.mark.parametrize("model", ["fit", "pu"])
def test_a_model_other_than_baselines_is_refused_naming_model(
    tmp_path: Path, model: str
) -> None:
    refused(
        tmp_path,
        BASE.replace("model: baselines", f"model: {model}") + "models: [B0]\n",
        "model",
    )


@pytest.mark.parametrize(
    "scores", ["amine_subclass_scores:\n", "amine_subclass_scores: {}\n"]
)
def test_null_or_empty_subclass_scores_with_a_subclass_baseline_are_refused(
    tmp_path: Path, scores: str
) -> None:
    """B4 over no scores would fail only when the first amine is scored, far from the file."""
    refused(tmp_path, BASE + "models: [B4, B5, B6]\n" + scores, "amine_subclass_scores")


def test_scores_given_as_a_list_name_the_file(tmp_path: Path) -> None:
    refused(tmp_path, BASE + "models: [B4]\namine_subclass_scores: [1, 2]\n")


@pytest.mark.parametrize("path", [AMIDE, BUCHWALD_HARTWIG])
def test_real_configs_carry_the_adversarial_settings(path: Path) -> None:
    adversarial = load_baselines_config(path).adversarial
    assert adversarial.block == "morgan_near"
    assert adversarial.seed == 20261102
    assert adversarial.repeats == 5
    assert adversarial.resamples == 500


def test_adversarial_is_a_frozen_record(tmp_path: Path) -> None:
    config = load_baselines_config(write(tmp_path, BASE + "models: [B0]\n"))
    assert dataclasses.is_dataclass(config.adversarial)
    with pytest.raises(dataclasses.FrozenInstanceError):
        config.adversarial.seed = 1  # type: ignore[misc]


def test_a_missing_adversarial_key_is_refused_naming_it(tmp_path: Path) -> None:
    refused(
        tmp_path,
        BASE.replace(ADVERSARIAL, "") + "models: [B0]\n",
        "adversarial",
    )


@pytest.mark.parametrize("inner", ["block", "seed", "repeats", "resamples"])
def test_an_adversarial_setting_that_is_missing_is_refused_naming_it(
    tmp_path: Path, inner: str
) -> None:
    kept = [
        line for line in ADVERSARIAL.splitlines(keepends=True)
        if not line.startswith(f"  {inner}:")
    ]  # fmt: skip
    refused(
        tmp_path, BASE.replace(ADVERSARIAL, "".join(kept)) + "models: [B0]\n", inner
    )


@pytest.mark.parametrize("inner", ["seed", "repeats", "resamples"])
@pytest.mark.parametrize("bad", ["twelve", "[5]"])
def test_an_adversarial_count_that_is_not_a_whole_number_is_refused_naming_it(
    tmp_path: Path, inner: str, bad: str
) -> None:
    lines = [
        f"  {inner}: {bad}\n" if line.startswith(f"  {inner}:") else line
        for line in ADVERSARIAL.splitlines(keepends=True)
    ]
    refused(
        tmp_path, BASE.replace(ADVERSARIAL, "".join(lines)) + "models: [B0]\n", inner
    )


@pytest.mark.parametrize(
    "bad", ["adversarial: morgan_near\n", "adversarial: [morgan_near]\n"]
)
def test_adversarial_that_is_not_a_mapping_is_refused_naming_it(
    tmp_path: Path, bad: str
) -> None:
    refused(tmp_path, BASE.replace(ADVERSARIAL, bad) + "models: [B0]\n", "adversarial")


def test_p_width_is_read_into_the_record(tmp_path: Path) -> None:
    config = load_baselines_config(
        write(
            tmp_path,
            BASE.replace(P_WIDTH, "p_width: HATU_DIPEA_DMF\n") + "models: [B0]\n",
        )
    )
    assert config.p_width == "HATU_DIPEA_DMF"


def test_a_config_without_p_width_is_refused_naming_the_file(tmp_path: Path) -> None:
    refused(tmp_path, BASE.replace(P_WIDTH, "") + "models: [B0]\n", "p_width")


@pytest.mark.parametrize("path", [AMIDE, BUCHWALD_HARTWIG])
def test_real_configs_stay_at_the_class_width(path: Path) -> None:
    """Both committed files say ``all``, so the ADR 051 result is reproduced unchanged."""
    assert load_baselines_config(path).p_width == "all"


def test_an_unknown_key_is_still_refused_when_p_width_is_present(
    tmp_path: Path,
) -> None:
    refused(tmp_path, BASE + "models: [B0]\ncolour: red\n", "colour")


# --- repeats and resamples must be positive whole numbers (2026-12-04) --------------------------
# repeats 0 skips the loop in provenance_auc that guards the bootstrap, and resamples 0 or less
# makes the interval meaningless; both are refused at load, not discovered mid-run.
def _with_adversarial(inner: str, value: str) -> str:
    lines = [
        f"  {inner}: {value}\n" if line.startswith(f"  {inner}:") else line
        for line in ADVERSARIAL.splitlines(keepends=True)
    ]
    return BASE.replace(ADVERSARIAL, "".join(lines)) + "models: [B0]\n"


@pytest.mark.parametrize("inner", ["repeats", "resamples"])
@pytest.mark.parametrize("bad", ["0", "-3", "2.5"])
def test_a_non_positive_or_fractional_repeats_or_resamples_is_refused_naming_it(
    tmp_path: Path, inner: str, bad: str
) -> None:
    refused(tmp_path, _with_adversarial(inner, bad), inner)


def test_the_shipped_repeats_and_resamples_still_load(tmp_path: Path) -> None:
    adversarial = load_baselines_config(
        write(tmp_path, _with_adversarial("repeats", "5"))
    ).adversarial
    assert (adversarial.repeats, adversarial.resamples) == (5, 500)

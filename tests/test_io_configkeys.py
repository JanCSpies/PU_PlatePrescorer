"""Tests for platepu.io.configkeys: a key no code reads stops the run.

A key in a YAML that no code reads looks configured and does nothing. Three cases -- an
``excluded_dois`` list, a ``subclasses`` block under a role, a second feature section -- each have
a test below, by name.

The class, features and standardise YAMLs are the repository's own, copied into ``tmp_path`` and
edited there; nothing writes to ``configs/``.
"""

import re
from pathlib import Path
from typing import Any

import pytest
import yaml

from platepu.classify.engine import load_class
from platepu.features.substrate import load_feature_config
from platepu.io import (
    KNOWN_KEYS,
    check_exact_keys,
    check_known_keys,
)
from platepu.positives.config import load_positives_config
from platepu.standardise.molecule import load_std_config

ROOT = Path(__file__).parents[1]
CONFIGS = ROOT / "configs"
AMIDE_YAML = CONFIGS / "classes" / "amide_coupling.yml"
STD_YAML = CONFIGS / "standardise.yml"
FEATURES_YML = CONFIGS / "features.yml"


def edited(source: Path, target: Path, change: dict[str, Any]) -> Path:
    """``source`` with ``change`` merged into its top level, written to ``target``."""
    config = yaml.safe_load(source.read_text(encoding="utf-8"))
    config.update(change)
    target.write_text(yaml.safe_dump(config), encoding="utf-8")
    return target


# --- three keys that would look configured ---------------------------------------------------------


def test_an_excluded_dois_key_stops_the_class_load(tmp_path: Path) -> None:
    """No code reads ``excluded_dois``.

    In the file it would read as "these papers are filtered out of training" while nothing filters
    anything.
    """
    path = edited(AMIDE_YAML, tmp_path / "amide.yml", {"excluded_dois": ["10.1021/x"]})
    with pytest.raises(ValueError, match="excluded_dois"):
        load_class(path)


def test_a_subclasses_block_under_a_role_stops_the_class_load(
    tmp_path: Path,
) -> None:
    """A role has no subclasses: the block is a key nothing reads."""
    config = yaml.safe_load(AMIDE_YAML.read_text(encoding="utf-8"))
    config["roles"]["amine"]["subclasses"] = {"aniline": "c1ccccc1[NH2]"}
    path = tmp_path / "amide.yml"
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises(ValueError, match="subclasses"):
        load_class(path)


@pytest.mark.parametrize("block", ["morgan", "morgan_centre", "electron_withdrawing"])
def test_a_second_feature_section_stops_stage_f(tmp_path: Path, block: str) -> None:
    """Stage F writes one block, ``morgan_near``; a second section is not silently unused."""
    path = edited(
        FEATURES_YML, tmp_path / "features.yml", {block: {"radius": 2, "n_bits": 2048}}
    )
    with pytest.raises(ValueError, match=block):
        load_feature_config(path, "amide_coupling")


# --- every loader that owns a config -------------------------------------------------------------


def test_every_repository_config_a_checked_loader_owns_still_loads() -> None:
    """The guard must not refuse what is shipped.

    Every config whose loader calls ``check_known_keys``: each class YAML (twice, for the roles and
    for the positives block), ``standardise.yml`` and ``features.yml`` per class. The
    stage S configs (``configs/models/``) are not here because their loader, ``score/config.py``,
    derives its key set from its own dataclass.
    """
    std = load_std_config(STD_YAML)
    classes = sorted((CONFIGS / "classes").glob("*.yml"))
    assert classes, "no class config to check"
    for class_yaml in classes:
        rule = load_class(class_yaml)
        load_positives_config(class_yaml, std)
        load_feature_config(FEATURES_YML, rule.name)


def test_an_unknown_key_in_the_positives_block_stops(tmp_path: Path) -> None:
    config = yaml.safe_load(AMIDE_YAML.read_text(encoding="utf-8"))
    config["positives"]["min_yield_pc"] = 20.0  # the typo, beside the right key
    path = tmp_path / "amide.yml"
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises(ValueError, match="min_yield_pc"):
        load_positives_config(path, load_std_config(STD_YAML))


def test_an_unknown_key_in_standardise_stops(tmp_path: Path) -> None:
    path = edited(STD_YAML, tmp_path / "std.yml", {"droppable_element": ["Na"]})
    with pytest.raises(ValueError, match="droppable_element"):
        load_std_config(path)


def test_an_unknown_key_in_the_morgan_near_block_stops(tmp_path: Path) -> None:
    config = yaml.safe_load(FEATURES_YML.read_text(encoding="utf-8"))
    config["morgan_near"]["n_bit"] = 1024
    path = tmp_path / "features.yml"
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises(ValueError, match="n_bit"):
        load_feature_config(path, "amide_coupling")


# --- the checker itself ---------------------------------------------------------------------------


def test_the_message_names_the_file_the_unknown_key_and_what_is_read(
    tmp_path: Path,
) -> None:
    path = tmp_path / "made_up.yml"
    with pytest.raises(ValueError) as error:
        check_known_keys(path, {"std_version": "v1", "nonsense": 1}, "standardise")
    message = str(error.value)
    assert "made_up.yml" in message
    assert "nonsense" in message
    assert "droppable_elements" in message  # what is read


def test_the_message_names_the_block_when_one_is_given(tmp_path: Path) -> None:
    path = tmp_path / "made_up.yml"
    with pytest.raises(ValueError, match=r"made_up\.yml:roles\.amine"):
        check_known_keys(path, {"subclasses": {}}, "class.role", "roles.amine")


@pytest.mark.parametrize("value", [None, ["a", "b"], 5, "text"])
def test_a_block_that_is_not_settings_stops(tmp_path: Path, value: object) -> None:
    """A blank `morgan_near:` is None, and a list of names is not a block of settings."""
    with pytest.raises(ValueError, match="not a block of settings"):
        check_known_keys(tmp_path / "x.yml", value, "features.morgan_near")


def test_an_empty_block_is_fine() -> None:
    """Nothing unknown in it; a missing required key is the loader's own refusal, with its message."""
    check_known_keys(Path("x.yml"), {}, "standardise")


def test_an_unknown_kind_is_a_programming_error() -> None:
    with pytest.raises(KeyError):
        check_known_keys(Path("x.yml"), {}, "no_such_kind")


@pytest.mark.parametrize(
    "kind",
    ["clean", "paths", "pu", "unlabeled", "learner_params"],
)
def test_a_kind_whose_loader_is_already_strict_is_not_listed(kind: str) -> None:
    """Each absence has a reason in the module docstring; a second copy of a key set can drift."""
    assert kind not in KNOWN_KEYS


def test_every_listed_kind_has_a_call_site() -> None:
    """Every listed key set must be checked by a loader, so dead copies cannot drift.

    This greps the package and the scripts rather than trusting the table.
    """
    called = set()
    for path in [*(ROOT / "src").rglob("*.py"), *(ROOT / "scripts").rglob("*.py")]:
        for call in re.finditer(r"check_known_keys\(([^)]*)\)", path.read_text()):
            # The call also carries a `where` label ("morgan_near"), so only the strings that are
            # kinds count.
            called |= {
                name for name in re.findall(r'"([a-z_.]+)"', call.group(1))
            } & set(KNOWN_KEYS)
    assert set(KNOWN_KEYS) == called


# --- lab limits (2026-12-09) ----------------------------------------------------------------------


def test_a_role_may_say_which_atom_leaves() -> None:
    assert "leaving_atom" in KNOWN_KEYS["class.role"]


def test_a_campaign_file_has_six_keys_and_an_excluded_compound_two() -> None:
    assert KNOWN_KEYS["campaign"] == {
        "class",
        "space",
        "excluded_elements",
        "excluded_compounds",
        "max_product_mass",
        "retained_acid_groups",
    }
    assert KNOWN_KEYS["campaign.excluded_compound"] == {"key_flat", "reason"}


# --- check_exact_keys: the one check behind the loaders whose settings are one dataclass ---------

WANTED = {"seed", "n_draws"}
CONFIG_PATH = Path("some/lab.yml")


def test_exact_keys_pass() -> None:
    check_exact_keys(CONFIG_PATH, {"seed": 1, "n_draws": 10}, WANTED)


def test_a_missing_key_is_named() -> None:
    with pytest.raises(ValueError, match=r"missing \['n_draws'\], unknown \[\]"):
        check_exact_keys(CONFIG_PATH, {"seed": 1}, WANTED)


def test_an_unknown_key_is_named() -> None:
    with pytest.raises(ValueError, match=r"missing \[\], unknown \['alpha'\]"):
        check_exact_keys(CONFIG_PATH, {"seed": 1, "n_draws": 10, "alpha": 0.05}, WANTED)


def test_a_number_key_beside_a_text_key_is_named_not_a_type_error() -> None:
    """YAML reads ``1:`` as an int key; the message must still name it."""
    with pytest.raises(ValueError, match=r"unknown \[1, 'alpha'\]"):
        check_exact_keys(
            CONFIG_PATH, {"seed": 1, "n_draws": 2, 1: 0, "alpha": 0}, WANTED
        )


def test_the_message_names_the_file_and_the_wanted_keys() -> None:
    with pytest.raises(
        ValueError,
        match=r"some/lab.yml must hold exactly the keys \['n_draws', 'seed'\]",
    ):
        check_exact_keys(CONFIG_PATH, {"seed": 1}, WANTED)


@pytest.mark.parametrize(
    "config", [["seed", "n_draws"], None, "seed"], ids=["list", "none", "text"]
)
def test_a_config_that_is_not_a_mapping_is_refused(config: Any) -> None:
    with pytest.raises(ValueError, match="must hold exactly the keys"):
        check_exact_keys(CONFIG_PATH, config, WANTED)


def test_the_block_name_appears_in_the_message() -> None:
    with pytest.raises(ValueError, match=r"some/lab.yml:read must hold"):
        check_exact_keys(CONFIG_PATH, {"seed": 1}, WANTED, where="read")


def test_without_a_block_name_the_message_has_no_colon_after_the_file() -> None:
    with pytest.raises(ValueError) as caught:
        check_exact_keys(CONFIG_PATH, {}, WANTED)
    assert "some/lab.yml must hold" in str(caught.value)

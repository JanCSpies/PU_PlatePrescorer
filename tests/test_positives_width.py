"""Tests for the condition-family width of a run (survey 4.1, agreed 2026-12-04, before the code).

A run trains at one width: ``p_width`` is ``all`` (the class) or one key of the class YAML's
``condition_families``. Today only S1 refuses a width that selects no positives, and a mistyped
family elsewhere gives a constant score table or a misleading message. The helpers below do not
exist yet: ``platepu.positives.width`` (new, small) is where I think they belong, because stage U
(positives/unlabeled.py) and every stage S script need them and imports run positives -> score.

    at_width(positives, p_width) -> rows of that family, ValueError when there are none
    check_p_width(p_width, declared_families) -> None, ValueError unless ``all`` or declared

The positives table below is hand-written: two families (``all`` and ``HATU_DIPEA_DMF``) and one
pair each. The class YAMLs are the real ones, read from the repository root.
"""

from pathlib import Path

import pandas as pd
import pytest
import yaml

from platepu.positives import width

ROOT = Path(__file__).parents[1]
AMIDE_YAML = ROOT / "configs" / "classes" / "amide_coupling.yml"
BH_YAML = ROOT / "configs" / "classes" / "buchwald_hartwig.yml"
POSITIVES = pd.DataFrame(
    {
        "family": ["all", "all", "HATU_DIPEA_DMF"],
        "key_a_stereo": ["a1", "a2", "a1"],
        "key_b_stereo": ["b1", "b2", "b1"],
    }
)


def declared(class_yaml: Path) -> list[str]:
    """The condition family names a class YAML declares."""
    return list(
        yaml.safe_load(class_yaml.read_text(encoding="utf-8"))["condition_families"]
    )


def test_at_width_returns_the_rows_of_the_family() -> None:
    rows = width.at_width(POSITIVES, "HATU_DIPEA_DMF")
    assert list(rows["key_a_stereo"]) == ["a1"]


def test_at_width_refuses_a_family_with_no_rows() -> None:
    with pytest.raises(
        ValueError, match=r"(?s)(?=.*Xantphos_Cs2CO3)(?=.*HATU_DIPEA_DMF)(?=.*all)"
    ):
        width.at_width(POSITIVES, "Xantphos_Cs2CO3")


def test_p_width_all_is_always_declared() -> None:
    width.check_p_width("all", declared(AMIDE_YAML))


def test_p_width_naming_a_declared_family_is_accepted() -> None:
    width.check_p_width("HATU_DIPEA_DMF", declared(AMIDE_YAML))
    width.check_p_width("Xantphos_Cs2CO3", declared(BH_YAML))


def test_p_width_must_name_a_declared_condition_family() -> None:
    """A BH family is not an amide family: the mistyped run stops at load, naming what is declared."""
    with pytest.raises(
        ValueError, match=r"(?s)(?=.*Xantphos_Cs2CO3)(?=.*HATU_DIPEA_DMF)"
    ):
        width.check_p_width("Xantphos_Cs2CO3", declared(AMIDE_YAML))


def test_p_width_with_a_wrong_case_is_refused() -> None:
    with pytest.raises(ValueError, match="hatu_dipea_dmf"):
        width.check_p_width("hatu_dipea_dmf", declared(AMIDE_YAML))


# --- p_width_from_config and declared_families --------------------------------------------------
# Both live in src/ and had no test of their own until an independent review on 2026-12-05; the
# fault p_width_from_config was written for -- a blank `p_width:` stamped on every score row as the
# word "None" -- was unpinned.


def test_p_width_from_config_returns_the_name() -> None:
    assert width.p_width_from_config({"p_width": "HATU_DIPEA_DMF"}) == "HATU_DIPEA_DMF"


def test_a_blank_p_width_is_refused_and_not_read_as_the_word_none() -> None:
    """``p_width:`` with nothing after it is ``None`` in YAML, and ``str(None) == "None"``."""
    with pytest.raises(TypeError, match="p_width must be a string"):
        width.p_width_from_config(yaml.safe_load("p_width:\n"))


@pytest.mark.parametrize("value", [None, 5, True, ["all"], {"a": 1}])
def test_a_p_width_that_is_not_a_string_is_refused(value: object) -> None:
    with pytest.raises(TypeError, match="p_width must be a string"):
        width.p_width_from_config({"p_width": value})


@pytest.mark.parametrize("value", ["", " ", "\t", "\n"])
def test_an_empty_or_blank_p_width_string_is_refused(value: str) -> None:
    with pytest.raises(ValueError, match="must not be blank"):
        width.p_width_from_config({"p_width": value})


def test_a_config_without_p_width_stops_with_a_key_error() -> None:
    """The key is not defaulted to ``all``: a run's width is a decision, never a guess."""
    with pytest.raises(KeyError, match="p_width"):
        width.p_width_from_config({"draws": 8})


def test_declared_families_reads_the_class_yaml_names() -> None:
    """The real configs: the amide and the BH family names, as ``check_p_width`` compares them."""
    assert width.declared_families(AMIDE_YAML) == declared(AMIDE_YAML)
    assert width.declared_families(BH_YAML) == declared(BH_YAML)
    assert "HATU_DIPEA_DMF" in width.declared_families(AMIDE_YAML)
    assert "Xantphos_Cs2CO3" in width.declared_families(BH_YAML)


def test_declared_families_of_a_class_without_the_block_stops(tmp_path: Path) -> None:
    """A class YAML with no ``condition_families`` cannot silently declare none."""
    path = tmp_path / "made_up.yml"
    path.write_text("name: made_up\n", encoding="utf-8")
    with pytest.raises(KeyError, match="condition_families"):
        width.declared_families(path)

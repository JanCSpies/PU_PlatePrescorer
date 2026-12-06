"""Tests for platepu.benchmarks.config: the settings of the one benchmark read (ADR 059, 064).

Written 2026-12-06 with the statistics' tests and moved here unchanged when ``ReadRule`` and
``load_read_rule`` got their own module. The blocks are invented; the shipped Chemlex config is
read for its ``read`` block only.
"""

from pathlib import Path

import pytest

from platepu.benchmarks.config import load_read_rule

CHEMLEX_YAML = Path(__file__).parents[1] / "configs" / "benchmarks" / "chemlex.yml"


def test_the_shipped_chemlex_config_holds_the_read_rule_of_adr_064() -> None:
    rule = load_read_rule(CHEMLEX_YAML)
    assert (rule.condition_family, rule.k, rule.n_draws, rule.seed) == (
        "HATU_DIPEA_DMF",
        96,
        2000,
        20261022,
    )


def test_the_model_configs_of_the_read_are_a_tuple_of_stems() -> None:
    """``configs`` names the model configs the benchmark may be read for; frozen, so a tuple."""
    rule = load_read_rule(CHEMLEX_YAML)
    assert isinstance(rule.configs, tuple)
    assert all(isinstance(stem, str) for stem in rule.configs)
    assert rule.configs
    assert list(rule.configs) == list(dict.fromkeys(rule.configs))  # no stem twice


def write_block(tmp_path: Path, lines: str) -> Path:
    path = tmp_path / "bench.yml"
    path.write_text("read:\n" + lines, encoding="utf-8")
    return path


def test_a_read_block_with_a_missing_key_is_refused(tmp_path: Path) -> None:
    path = write_block(tmp_path, "  condition_family: X\n  k: 96\n  n_draws: 10\n")
    with pytest.raises(ValueError, match="read must hold exactly"):
        load_read_rule(path)


def test_a_read_block_with_an_extra_key_is_refused(tmp_path: Path) -> None:
    lines = "  condition_family: X\n  k: 96\n  n_draws: 10\n  seed: 1\n  top: 5\n"
    with pytest.raises(ValueError, match="read must hold exactly"):
        load_read_rule(write_block(tmp_path, lines))


READ_REST = "  condition_family: X\n  k: 96\n  n_draws: 10\n  seed: 1\n"


def test_a_read_block_with_a_list_of_stems_gives_a_tuple_in_order(
    tmp_path: Path,
) -> None:
    rule = load_read_rule(
        write_block(tmp_path, "  configs: [pu_spy_hatu, pu_spy]\n" + READ_REST)
    )
    assert rule.configs == ("pu_spy_hatu", "pu_spy")


def test_a_read_block_without_configs_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="read must hold exactly"):
        load_read_rule(write_block(tmp_path, READ_REST))


@pytest.mark.parametrize(
    "value", ["pu_spy", "5", "null", "{a: b}", "[pu_spy, 5]", "[pu_spy, null]", "[[x]]"]
)
def test_a_configs_value_that_is_not_a_list_of_names_is_refused(
    tmp_path: Path, value: str
) -> None:
    """A bare string would be iterated letter by letter by a careless reader; a number or a nested
    list is no stem."""
    with pytest.raises(ValueError, match="read.configs must be a list"):
        load_read_rule(write_block(tmp_path, f"  configs: {value}\n" + READ_REST))

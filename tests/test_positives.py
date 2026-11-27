"""Tests for stage 7a, positives, on a hand-written table of standardised reactions.

Rows (acid + amine, condition, dynamic bonds, source):
- r1  A + B, HATU+DIPEA+DMF,       2, orderly, yield 80, 2010  -> P (family and class level)
- r2  A + B, HATU+DIPEA+DMF+DMAP,  2, uspto,   yield 30, 2005  -> same pair as r1 (extra reagent allowed)
- r3  C + D, HATU+DIPEA+DMF,       4, orderly, yield 75         -> rejected: dynamic_bonds
- r4  succinic acid + B, EDC+DMF,  2, orderly, yield 75         -> rejected: multiple_groups (two COOH)
- r5  E + F, EDC+DMF,              2, orderly, yield 75         -> class level only
- r6  E + G, EDC+DMF,              2, pistachio (licensed), yield 75 -> licensed pair

Every row carries a yield well above the production cut-off, so these tests do not depend on it.

Stage 7a at full scale (rule agreed with Luka 2026-11-27, rebuild.md): input rows are stage-6 match
rows x records, one per (stage-6 row, record_id). The element rule reads ``reagent_elements``, the
three-reactant filter is gone, a pair is positive when one of its records passes, and
``build_reported`` lists every pair of the input. All rows below are hand-written.
"""

import dataclasses
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from platepu.classify.engine import load_class
from platepu.io import strictest_licence
from platepu.positives.build import (
    build_positives,
    build_reported,
    load_positives_config,
    reject_reasons,
)
from platepu.standardise.molecule import load_std_config, standardize

ROOT = Path(__file__).parents[1]
CLASS = ROOT / "configs" / "classes" / "amide_coupling.yml"
STD = load_std_config(ROOT / "configs" / "standardise.yml")
RULE = load_class(CLASS)
CONFIG = load_positives_config(CLASS, STD)


def _bp(rows: pd.DataFrame, rule: Any, config: Any, benchmark: pd.DataFrame) -> Any:
    """``build_positives`` with the reasons computed once, as the stage does."""
    return build_positives(rows, reject_reasons(rows, rule, config), config, benchmark)


def _br(rows: pd.DataFrame, rule: Any, config: Any) -> pd.DataFrame:
    """``build_reported`` with the reasons computed once, as the stage does."""
    return build_reported(rows, reject_reasons(rows, rule, config), config)


HATU = ["CCN(C(C)C)C(C)C", "CN(C)C(n1n[n+]([O-])c2ncccc21)=[N+](C)C", "CN(C)C=O"]
EDC = ["CCN=C=NCCCN(C)C", "CN(C)C=O"]
A, B, C, D = "CC(=O)O", "NCc1ccccc1", "OC(=O)c1ccccc1", "CNC"
E, F, G, SUCCINIC = "OC(=O)CC1CC1", "NC1CCCC1", "NCCO", "OC(=O)CCC(=O)O"


def _row(
    rid: str, acid: str, amine: str, cond: list[str], dyn: int, **extra: object
) -> dict[str, object]:
    """One standardised reaction with keys computed like stage 6."""
    a, b = standardize(acid, "substrate", STD), standardize(amine, "substrate", STD)
    return {
        "rsmi_hash": extra.get("rsmi_hash", f"h:{rid}"),
        "record_id": rid,
        "source": extra.get("source", "orderly"),
        "licence": extra.get(
            "licence", "licensed" if extra.get("source") == "pistachio" else "open"
        ),
        "class": extra.get("cls", "amide_coupling"),
        "std_version": STD.std_version,
        "substrate_a": a.smiles,
        "key_a_stereo": a.key_stereo,
        "key_a_flat": a.key_flat,
        "substrate_b": b.smiles,
        "key_b_stereo": b.key_stereo,
        "key_b_flat": b.key_flat,
        "product": "CNC(C)=O",
        "condition_key": cond,
        "reagent_elements": extra.get("reagent_elements", []),
        "n_reactants": extra.get("n_reactants", 2),
        "n_products": extra.get("n_products", 1),
        "n_dynamic_bonds": dyn,
        "graph_status": extra.get("graph_status", "confirmed"),
        "yield_pct": extra.get("yield_pct"),
        "year": extra.get("year"),
        "source_document": extra.get("source_document"),
    }


REACTIONS = pd.DataFrame(
    [
        _row("orderly:1", A, B, HATU, 2, yield_pct=80.0, year=2010),
        _row(
            "uspto:1",
            A,
            B,
            [*HATU, "CN(C)c1ccncc1"],
            2,
            source="uspto",
            yield_pct=30.0,
            year=2005,
        ),
        _row("orderly:3", C, D, HATU, 4, yield_pct=75.0),
        _row("orderly:4", SUCCINIC, B, EDC, 2, yield_pct=75.0),
        _row("orderly:5", E, F, EDC, 2, yield_pct=75.0),
        _row("pistachio:6", E, G, EDC, 2, source="pistachio", yield_pct=75.0),
    ]
)
BENCHMARK = pd.DataFrame(
    {
        "key_a_flat": [standardize(A, "substrate", STD).key_flat],
        "key_b_flat": [standardize(B, "substrate", STD).key_flat],
    }
)


Built = tuple[pd.DataFrame, pd.DataFrame]


@pytest.fixture(scope="module")
def built() -> Built:
    """Positives and rejects of the hand-written table (the leakage counts are tested apart)."""
    return _bp(REACTIONS, RULE, CONFIG, BENCHMARK)[:2]


def test_family_takes_extra_reagents(built: Built) -> None:
    """HATU_DIPEA_DMF holds the A + B pair, reported twice (one report adds DMAP)."""
    positives, _ = built
    family = positives[positives["family"] == "HATU_DIPEA_DMF"]
    assert len(family) == 1
    pair = family.iloc[0]
    assert (
        pair["n_reports"],
        pair["n_sources"],
        pair["first_year"],
        pair["max_yield"],
    ) == (2, 2, 2005, 80.0)


def test_class_level_has_every_kept_pair(
    built: Built,
) -> None:
    """'all' = any condition: A+B, E+F, E+G."""
    positives, _ = built
    assert (positives["family"] == "all").sum() == 3


def test_rejects_have_reasons(built: Built) -> None:
    """Too many dynamic bonds, and a substrate with two groups of its role."""
    _, rejected = built
    assert dict(zip(rejected["record_id"], rejected["reason"], strict=True)) == {
        "orderly:3": "dynamic_bonds",
        "orderly:4": "multiple_groups",
    }


def test_licensed_source_makes_the_pair_licensed(
    built: Built,
) -> None:
    """A pair reported by Pistachio is licensed; open pairs stay open."""
    positives, _ = built
    licence = positives[positives["family"] == "all"].set_index("substrate_b")[
        "licence"
    ]
    assert licence["NCCO"] == "licensed"
    assert licence["NCc1ccccc1"] == "open"


def pair_licence(*licences: str) -> str:
    """Licence of the one A + B pair reported once under each given licence."""
    rows = pd.DataFrame(
        [
            _row(f"orderly:{i}", A, B, HATU, 2, licence=x, yield_pct=75.0)
            for i, x in enumerate(licences)
        ]
    )
    positives = _bp(rows, RULE, CONFIG, BENCHMARK)[0]
    return str(positives[positives["family"] == "all"]["licence"].iloc[0])


def test_noncommercial_report_makes_the_pair_noncommercial() -> None:
    """ADR 009 item 5: an open and a noncommercial report of one pair merge to noncommercial; the
    old rule (licensed or else open) relabelled it open."""
    assert pair_licence("open", "noncommercial") == "noncommercial"


def test_licensed_report_beats_noncommercial() -> None:
    """Strictest wins: Pistachio (licensed) is stricter than Chemlex (noncommercial)."""
    assert pair_licence("noncommercial", "licensed", "open") == "licensed"


def test_internal_report_beats_everything() -> None:
    """The group's own data is the strictest label."""
    assert pair_licence("open", "noncommercial", "internal") == "internal"


def test_unknown_licence_in_a_report_stops_the_build() -> None:
    """A value outside the precedence is an error, not 'open' by default."""
    with pytest.raises(ValueError, match="cc_by"):
        pair_licence("open", "cc_by")


def test_positives_carry_no_benchmark_derived_column() -> None:
    """ADR 009: a per-row flag 'this substrate is in Chemlex' would sit in an open table."""
    result = _bp(REACTIONS, RULE, CONFIG, BENCHMARK)
    assert len(result) == 3
    assert not {"leak_pairs_one_side", "leak_pairs_both_sides"} & set(result[0].columns)
    assert set(result[2]) == LEAK_KEYS


LEAK_KEYS = {
    "leak_substrates_a",
    "leak_substrates_b",
    "leak_pairs_one_side",
    "leak_pairs_both_sides",
}


def _leak_counts(benchmark: pd.DataFrame) -> dict[str, int]:
    """Leakage counts of three class-level pairs A+B, E+F, C+G (no family matches the condition)."""
    rows = pd.DataFrame(
        [
            _row("orderly:1", A, B, ["CCO"], 2, yield_pct=75.0),
            _row("orderly:2", E, F, ["CCO"], 2, yield_pct=75.0),
            _row("orderly:3", C, G, ["CCO"], 2, yield_pct=75.0),
        ]
    )
    return _bp(rows, RULE, CONFIG, benchmark)[2]


def test_leakage_counts_one_pair_and_three_substrates() -> None:
    """A+B is a benchmark pair (both sides); E+F shares only the acid E, C+G only the amine G."""
    key = lambda smiles: standardize(smiles, "substrate", STD).key_flat
    benchmark = pd.DataFrame(
        {
            "key_a_flat": [key(A), key(E), "made_up_acid"],
            "key_b_flat": [key(B), key(D), key(G)],
        }
    )
    assert _leak_counts(benchmark) == {
        "leak_substrates_a": 2,
        "leak_substrates_b": 2,
        "leak_pairs_one_side": 3,
        "leak_pairs_both_sides": 1,
    }


NO_OVERLAP = pd.DataFrame(
    {"key_a_flat": ["made_up_acid"], "key_b_flat": ["made_up_amine"]}
)


def test_empty_benchmark_stops_the_build_instead_of_reporting_zero_leakage() -> None:
    """No --benchmark-labels, or an empty label file, gave {leak_pairs_one_side: 0, leak_pairs_both_sides: 0}: the
    report then said 'no overlap with Chemlex', indistinguishable from 'checked, none found', and
    CLAUDE.md §6 requires that number. (Until 2026-10-22 this case was pinned as returning zeros.)"""
    empty = pd.DataFrame(columns=["key_a_flat", "key_b_flat"])
    with pytest.raises(ValueError, match="benchmark"):
        _bp(REACTIONS, RULE, CONFIG, empty)


def test_benchmark_without_overlap_reports_zero_leakage() -> None:
    """Control: a benchmark that was supplied and shares nothing is a real 'checked, none found'."""
    assert _leak_counts(NO_OVERLAP) == {
        "leak_substrates_a": 0,
        "leak_substrates_b": 0,
        "leak_pairs_one_side": 0,
        "leak_pairs_both_sides": 0,
    }
    positives = _bp(REACTIONS, RULE, CONFIG, NO_OVERLAP)[0]
    assert not {"leak_pairs_one_side", "leak_pairs_both_sides"} & set(positives.columns)


def test_open_positives_keep_licence_open(built: Built) -> None:
    """Regression pin (ADR 009): open reports give an open pair; strictest_licence merges them."""
    positives, _ = built
    open_pair = positives[positives["family"] == "HATU_DIPEA_DMF"]
    assert set(open_pair["licence"]) == {"open"}
    assert strictest_licence(["open", "noncommercial"]) == "noncommercial"


def test_positives_carry_std_version(built: Built) -> None:
    """CLAUDE.md section 6: every row carries std_version; each pair takes its reactions' one value."""
    positives, _ = built
    assert set(positives["std_version"]) == {STD.std_version}


def test_mixed_std_version_fails_loudly() -> None:
    """Reactions standardised with two versions must not be pooled into one positives table."""
    mixed = REACTIONS.copy()
    mixed.loc[0, "std_version"] = "other"
    with pytest.raises(ValueError, match="std_version"):
        _bp(mixed, RULE, CONFIG, BENCHMARK)


def _yield_rows() -> pd.DataFrame:
    """Three class-level pairs: A+B yield 80, E+F yield 5, C+G yield unknown (ORDerly without yield_000)."""
    return pd.DataFrame(
        [
            _row("orderly:1", A, B, ["CCO"], 2, yield_pct=80.0),
            _row("orderly:2", E, F, ["CCO"], 2, yield_pct=5.0),
            _row("orderly:3", C, G, ["CCO"], 2),
        ]
    )


def _cut_at(minimum: float | None) -> tuple[pd.DataFrame, pd.DataFrame]:
    config = dataclasses.replace(CONFIG, min_yield_pct=minimum)
    return _bp(_yield_rows(), RULE, config, NO_OVERLAP)[:2]


def test_unknown_yield_is_rejected_by_a_yield_cutoff() -> None:
    """With a cut-off of 10 % only the 80 % pair may stay. The unknown-yield reaction passed every
    cut-off (notna() & (< minimum)), so 'pairs with yield at least 10 %' counted it: 2, not 1.
    Decision: a reaction that cannot show it reaches the cut-off is rejected as ``no_yield``,
    apart from ``below_min_yield``, so the rejects report says how many were dropped for want of a yield."""
    positives, rejected = _cut_at(10.0)
    assert list(positives["substrate_a"]) == [standardize(A, "substrate", STD).smiles]
    assert dict(zip(rejected["record_id"], rejected["reason"], strict=True)) == {
        "orderly:2": "below_min_yield",
        "orderly:3": "no_yield",
    }


def test_unknown_yield_is_kept_when_there_is_no_cutoff() -> None:
    """Control: min_yield_pct null means no cut-off, so all three pairs stay and nothing is rejected."""
    positives, rejected = _cut_at(None)
    assert len(positives) == 3
    assert rejected.empty


def test_sizes_by_yield_cutoff_count_only_known_yields() -> None:
    """The report's min_yield_10 / min_yield_20 are the numbers that choose the cut-off; each must be
    the pairs with a known yield of at least that much (1 here), min_yield_0 all of them (3)."""
    from platepu.positives.build import pair_sizes

    rows = _yield_rows()
    assert pair_sizes(rows, reject_reasons(rows, RULE, CONFIG), CONFIG) == {
        "min_yield_0": {"all": 3},
        "min_yield_10": {"all": 1},
        "min_yield_20": {"all": 1},
    }


def test_pair_sizes_equal_rerunning_the_filters_at_each_cutoff() -> None:
    """Reasons are computed once at the configured cut-off (20); pair_sizes must give what a rerun
    with cut-off none, 10 and 20 gives: a no-yield row only at none, 15 % at none and 10, 150 % never.
    Two families (class level and HATU_DIPEA_DMF) so the per-family counts are compared too."""
    from platepu.positives.build import pair_sizes

    rows = pd.DataFrame(
        [
            _row("orderly:1", A, B, HATU, 2, yield_pct=80.0),
            _row("orderly:2", E, F, HATU, 2, yield_pct=15.0),
            _row("orderly:3", C, G, ["CCO"], 2),
            _row("orderly:4", A, F, ["CCO"], 2, yield_pct=150.0),
        ]
    )
    sizes = pair_sizes(rows, reject_reasons(rows, RULE, CONFIG), CONFIG)
    for name, cut in (
        ("min_yield_0", None),
        ("min_yield_10", 10.0),
        ("min_yield_20", 20.0),
    ):
        rerun = dataclasses.replace(CONFIG, min_yield_pct=cut)
        pairs = _bp(rows, RULE, rerun, NO_OVERLAP)[0]
        assert sizes[name] == dict(Counter(pairs["family"]))
    assert sizes["min_yield_0"] == {"all": 3, "HATU_DIPEA_DMF": 2}
    assert sizes["min_yield_10"] == {"all": 2, "HATU_DIPEA_DMF": 2}
    assert sizes["min_yield_20"] == {"all": 1, "HATU_DIPEA_DMF": 1}


# --- yield rule (agreed 2026-10-28): usable only in (0, 100] ------------------------------------
# A yield outside the interval is evidence of neither success nor failure. Zero is outside it on
# purpose: 6 rows in the class, and a branch for them would be a branch for a case the data lacks.
# The rows are hand-written; the real-data counts (11,396 / 1,125 / 15,637) belong to the
# end-to-end run, not here.

CUTOFF_20 = dataclasses.replace(CONFIG, min_yield_pct=20.0)
NO_CUTOFF = dataclasses.replace(CONFIG, min_yield_pct=None)


def _reports(pair: tuple[str, str], *yields: float | None) -> list[dict[str, object]]:
    """One reaction per yield of the same acid + amine pair (class level, condition ethanol)."""
    acid, amine = pair
    return [
        _row(f"orderly:{acid[:6]}{amine[:6]}{i}", acid, amine, ["CCO"], 2, yield_pct=y)
        for i, y in enumerate(yields)
    ]


def _reasons(config: object, *yields: float | None) -> list[object]:
    """Reject reasons of A + B reported once per yield, in order."""
    rows = pd.DataFrame(_reports((A, B), *yields))
    rejected = _bp(rows, RULE, config, NO_OVERLAP)[1]  # type: ignore[arg-type]
    by_id = dict(zip(rejected["record_id"], rejected["reason"], strict=True))
    return [by_id.get(record_id, "") for record_id in rows["record_id"]]


def _labels(config: object, *reactions: list[dict[str, object]]) -> dict[str, str]:
    """Label of each pair in ``reported``, keyed by its acid SMILES (one pair per acid here)."""
    rows = pd.DataFrame([row for group in reactions for row in group])
    reported = _br(rows, RULE, config)  # type: ignore[arg-type]
    assert not reported.duplicated(["key_a_stereo", "key_b_stereo"]).any()
    return dict(zip(reported["substrate_a"], reported["label"], strict=True))


def _smiles(acid: str) -> str:
    return standardize(acid, "substrate", STD).smiles  # type: ignore[return-value]


def test_yield_of_exactly_20_is_positive() -> None:
    """The lower boundary is inclusive: 20 % with a cut-off of 20 is kept and labelled positive."""
    assert _reasons(CUTOFF_20, 20.0) == [""]
    assert _labels(CUTOFF_20, _reports((A, B), 20.0)) == {_smiles(A): "positive"}


def test_yield_of_exactly_100_is_usable() -> None:
    """The upper boundary is inclusive: 100 % is a real yield, kept and positive."""
    assert _reasons(CUTOFF_20, 100.0) == [""]
    assert _labels(CUTOFF_20, _reports((A, B), 100.0)) == {_smiles(A): "positive"}


def test_yield_just_above_100_is_out_of_range() -> None:
    """100.1 % cannot be a yield; it is rejected with its own reason, not kept."""
    assert _reasons(CUTOFF_20, 100.1) == ["yield_out_of_range"]


def test_yield_of_zero_is_out_of_range_not_negative() -> None:
    """Luka's decision: a reported 0 % is outside (0, 100], so unusable, and not a negative."""
    assert _reasons(CUTOFF_20, 0.0) == ["yield_out_of_range"]
    assert _labels(CUTOFF_20, _reports((A, B), 0.0)) == {_smiles(A): "unlabeled"}


def test_out_of_range_beats_below_min_yield() -> None:
    """np.select takes the first branch that applies. 150 is not below 20 anyway, but -5 is, and
    the reason must still be yield_out_of_range: the branch goes before below_min_yield."""
    assert _reasons(CUTOFF_20, 150.0, -5.0) == ["yield_out_of_range"] * 2


def test_out_of_range_applies_without_a_cutoff() -> None:
    """An impossible yield is impossible with min_yield_pct = None as well; 56,524,596 is not kept."""
    assert _reasons(NO_CUTOFF, 56524596.0, 0.0, 50.0) == [
        "yield_out_of_range",
        "yield_out_of_range",
        "",
    ]


def test_pair_reported_below_and_above_the_cutoff_is_positive() -> None:
    """15 % and 60 % on one pair: the pair survives on its best report, so it is positive."""
    assert _labels(CUTOFF_20, _reports((A, B), 15.0, 60.0)) == {_smiles(A): "positive"}


def test_pair_rescued_only_by_an_impossible_yield_is_not_positive() -> None:
    """15 % and 150 %: the 150 is unusable, so nothing shows success and the 15 is not 'every
    report usable' -- the pair is unlabeled, neither positive nor negative (447 pairs in the data)."""
    assert _labels(CUTOFF_20, _reports((A, B), 15.0, 150.0)) == {
        _smiles(A): "unlabeled"
    }


def test_pair_with_every_report_below_the_cutoff_is_negative() -> None:
    """Two usable reports, 5 % and 15 %, both below 20: a known negative."""
    assert _labels(CUTOFF_20, _reports((A, B), 5.0, 15.0)) == {_smiles(A): "negative"}


def test_pair_with_no_yield_is_unlabeled() -> None:
    """Nobody recorded a yield: no evidence either way. A single missing report also disqualifies
    a negative (5 % and unknown)."""
    assert _labels(CUTOFF_20, _reports((A, B), None)) == {_smiles(A): "unlabeled"}
    assert _labels(CUTOFF_20, _reports((E, F), 5.0, None)) == {_smiles(E): "unlabeled"}


def test_every_reported_pair_gets_exactly_one_label() -> None:
    """Four pairs -- positive, negative, unlabeled (no yield), unlabeled (only 150) -- each appear
    once with one label: nothing dropped, nothing double-counted, and the labels add up to the pairs."""
    rows = pd.DataFrame(
        [
            *_reports((A, B), 80.0),
            *_reports((E, F), 5.0),
            *_reports((C, G), None),
            *_reports((A, F), 150.0),
        ]
    )
    reported = _br(rows, RULE, CUTOFF_20)
    assert len(reported) == 4
    assert reported["label"].value_counts().to_dict() == {
        "positive": 1,
        "negative": 1,
        "unlabeled": 2,
    }


def test_structurally_rejected_pair_is_in_reported_as_unlabeled() -> None:
    """Succinic acid has two COOH (multiple_groups). Stage 6 holds the pair, so it is a reported
    reaction and must not be drawn as unlabeled later: it is listed, and not as a negative,
    because its failure is not a low yield."""
    labels = _labels(CUTOFF_20, _reports((A, B), 80.0), _reports((SUCCINIC, B), 80.0))
    assert labels == {_smiles(A): "positive", _smiles(SUCCINIC): "unlabeled"}


# ADR 037: a class can require a metal anywhere in the condition and exclude competing metals.
BH_CLASS = ROOT / "configs" / "classes" / "buchwald_hartwig.yml"
PD_RULE = dataclasses.replace(
    CONFIG,
    required_elements=frozenset({"Pd"}),
    excluded_elements=frozenset({"Cu", "Ni"}),
)


def _reason_with(
    elements: list[str] | None,
    yield_pct: float = 80.0,
    condition: list[str] | None = None,
) -> object:
    """Reject reason of A + B reported once with the given ``reagent_elements`` and the Pd rule."""
    row = _row(
        "orderly:pd", A, B, condition, 2, yield_pct=yield_pct, reagent_elements=elements
    )
    rejected = _bp(pd.DataFrame([row]), RULE, PD_RULE, NO_OVERLAP)[1]
    return rejected["reason"].iloc[0] if len(rejected) else ""


def test_condition_without_pd_is_not_a_bh_positive() -> None:
    assert _reason_with(["C", "O"]) == "no_required_element"


def test_pd_in_any_agent_counts() -> None:
    assert _reason_with(["Pd", "C", "O"]) == ""


def test_pd_complex_counts() -> None:
    assert _reason_with(["C", "Cl", "P", "Pd"]) == ""


def test_pd_with_copper_is_excluded() -> None:
    assert _reason_with(["Pd", "Cu"]) == "excluded_element"


def test_pd_with_nickel_is_excluded() -> None:
    assert _reason_with(["Ni", "Pd"]) == "excluded_element"


def test_null_reagent_elements_is_unreadable_not_missing_pd() -> None:
    """Stage 6 sets reagent_elements to null when a reagent cannot be parsed: that is not 'no Pd'."""
    assert _reason_with(None) == "unreadable_reagents"


def test_pd_only_in_reagent_elements_passes_when_condition_key_is_null() -> None:
    """The element rule reads reagent_elements; a null condition_key no longer hides the Pd."""
    assert _reason_with(["Pd"], condition=None) == ""


def test_pd_only_in_condition_key_does_not_count() -> None:
    """The reverse: condition_key names Pd but reagent_elements does not, so the rule says no Pd."""
    assert _reason_with(["C"], condition=["[Pd]"]) == "no_required_element"


def test_missing_pd_is_reported_before_the_yield() -> None:
    assert _reason_with(["C"], yield_pct=5.0) == "no_required_element"


def test_amide_with_null_reagent_elements_passes() -> None:
    """The amide class names no element, so unreadable reagents are not a reason there."""
    rows = pd.DataFrame(
        [_row("orderly:1", A, B, HATU, 2, yield_pct=80.0, reagent_elements=None)]
    )
    positives, rejected, _ = _bp(rows, RULE, CONFIG, NO_OVERLAP)
    assert rejected.empty
    assert len(positives) == 2  # family "all" and HATU_DIPEA_DMF


def test_amide_class_requires_no_element() -> None:
    assert CONFIG.required_elements == frozenset()
    assert CONFIG.excluded_elements == frozenset()


def test_bh_class_requires_pd_and_excludes_cu_ni() -> None:
    config = load_positives_config(BH_CLASS, STD)
    assert config.required_elements == frozenset({"Pd"})
    assert config.excluded_elements == frozenset({"Cu", "Ni"})
    assert config.min_yield_pct == 20.0
    assert config.single_reactive_group is True


NEVES_DOI = "10.1038/s43588-026-01017-6"
BH_EXCLUDED_DOIS = {
    NEVES_DOI,
    "10.1021/jacs.5c00933",
    "10.1126/science.aar5169",
    "10.1126/science.adg2114",
    "10.1038/s41557-023-01393-w",
    "10.1126/science.1259203",
    "10.1039/d2sc06041h",
    "10.1039/c5sc04751j",
}


def test_bh_class_lists_the_eight_bh_hte_ood_papers() -> None:
    """ADR 041 point 5: the eight source papers, stored lower-case."""
    config = load_positives_config(BH_CLASS, STD)
    assert config.excluded_dois == frozenset(BH_EXCLUDED_DOIS)


def test_amide_class_excludes_no_doi() -> None:
    assert CONFIG.excluded_dois == frozenset()


# --- Stage 7a at full scale (2026-11-27): filters per match row x record -------------------------

BH_RULE = load_class(BH_CLASS)
BH_CONFIG = load_positives_config(BH_CLASS, STD)
BROMOBENZENE, METHYLAMINE = "Brc1ccccc1", "CN"
BROMOIODOBENZENE = (
    "Brc1ccc(I)cc1"  # 1-bromo-4-iodobenzene: two aryl halides, two reactive sites
)
FORMAMIDE = "NC=O"


def _bh_reason(electrophile: str = BROMOBENZENE, **extra: object) -> object:
    """Reject reason of one BH row (Pd present unless ``reagent_elements`` says otherwise)."""
    extra.setdefault("reagent_elements", ["Pd"])
    extra.setdefault("yield_pct", 80.0)
    row = _row(
        "orderly:bh",
        electrophile,
        METHYLAMINE,
        None,
        2,
        cls="buchwald_hartwig",
        **extra,
    )
    rejected = _bp(pd.DataFrame([row]), BH_RULE, BH_CONFIG, NO_OVERLAP)[1]
    return rejected["reason"].iloc[0] if len(rejected) else ""


def _amide_reason(**extra: object) -> object:
    """Reject reason of one amide row A + B (yield 80 unless given)."""
    extra.setdefault("yield_pct", 80.0)
    rows = pd.DataFrame([_row("orderly:am", A, B, ["CCO"], 2, **extra)])
    rejected = _bp(rows, RULE, CONFIG, NO_OVERLAP)[1]
    return rejected["reason"].iloc[0] if len(rejected) else ""


def test_rejected_table_names_the_stage6_row() -> None:
    """Rejected rows carry record_id, rsmi_hash and reason, and nothing else."""
    rows = pd.DataFrame([_row("orderly:3", C, D, HATU, 4, yield_pct=75.0)])
    rejected = _bp(rows, RULE, CONFIG, BENCHMARK)[1]
    assert list(rejected.columns) == ["record_id", "rsmi_hash", "reason"]
    assert rejected["rsmi_hash"].iloc[0] == "h:orderly:3"


def test_formamide_row_with_graph_status_not_amide_is_rejected() -> None:
    """Formamide + amine: the graph says the formed bond is not an amide C(=O)-N."""
    rows = pd.DataFrame(
        [
            _row(
                "orderly:f",
                FORMAMIDE,
                B,
                ["CCO"],
                2,
                yield_pct=80.0,
                graph_status="formed_bond_not_amide",
            )
        ]
    )
    rejected = _bp(rows, RULE, CONFIG, NO_OVERLAP)[1]
    assert list(rejected["reason"]) == ["graph_not_confirmed"]


def test_missing_graph_status_fails_closed() -> None:
    """A class that checks the graph cannot take a row whose status is null."""
    assert _amide_reason(graph_status=None) == "graph_not_confirmed"
    assert _bh_reason(graph_status=None) == "graph_not_confirmed"


def test_dynamic_bonds_come_before_n_products() -> None:
    assert _amide_reason(n_products=2) == "n_products"
    rows = pd.DataFrame([_row("orderly:x", A, B, ["CCO"], 4, n_products=2)])
    assert _bp(rows, RULE, CONFIG, NO_OVERLAP)[1]["reason"].iloc[0] == "dynamic_bonds"


def test_n_products_comes_before_graph_status() -> None:
    assert _amide_reason(n_products=2, graph_status="other") == "n_products"


def test_three_reactant_amide_row_is_a_positive() -> None:
    """extra_reactant is gone: a third reactant changes no count in the data, so it is not a reason."""
    assert _amide_reason(n_reactants=3) == ""


def test_bh_row_with_null_reagent_elements_is_unreadable_reagents() -> None:
    assert _bh_reason(reagent_elements=None) == "unreadable_reagents"


def test_bh_row_with_pd_and_copper_is_excluded_element() -> None:
    assert _bh_reason(reagent_elements=["Pd", "Cu"]) == "excluded_element"


def test_bh_row_without_pd_has_no_required_element() -> None:
    assert _bh_reason(reagent_elements=["C", "O"]) == "no_required_element"


def test_bh_pd_in_reagent_elements_passes_with_null_condition_key() -> None:
    assert _bh_reason(reagent_elements=["Pd"]) == ""


def test_bh_aryl_dihalide_fails_multiple_groups() -> None:
    """1-bromo-4-iodobenzene has two aryl halides: BH now keeps single-reactive-group substrates."""
    assert _bh_reason(BROMOIODOBENZENE) == "multiple_groups"


def test_unreadable_reagents_come_before_multiple_groups() -> None:
    assert _bh_reason(BROMOIODOBENZENE, reagent_elements=None) == "unreadable_reagents"


def test_multiple_groups_come_before_the_yield() -> None:
    assert _bh_reason(BROMOIODOBENZENE, yield_pct=5.0) == "multiple_groups"


def test_neves_doi_in_upper_case_is_excluded() -> None:
    """source_document up to the first '|', compared ignoring case."""
    assert (
        _bh_reason(source_document="10.1038/S43588-026-01017-6|stem") == "excluded_doi"
    )


def test_every_listed_doi_is_excluded_without_a_stem() -> None:
    for doi in BH_EXCLUDED_DOIS:
        assert _bh_reason(source_document=doi) == "excluded_doi"


def test_other_doi_is_not_excluded() -> None:
    assert _bh_reason(source_document="10.1021/jacs.9b00001|x") == ""


def test_patent_id_is_not_excluded() -> None:
    assert _bh_reason(source_document="US20010000039A1") == ""


def test_excluded_doi_comes_first() -> None:
    """A record of a test paper is out entirely: its low yield or its dynamic bonds are not reasons."""
    assert _bh_reason(source_document=NEVES_DOI, yield_pct=5.0) == "excluded_doi"
    row = _row("orderly:bh", BROMOBENZENE, METHYLAMINE, None, 4, cls="buchwald_hartwig",
               reagent_elements=["Pd"], yield_pct=80.0, source_document=NEVES_DOI)  # fmt: skip
    rejected = _bp(pd.DataFrame([row]), BH_RULE, BH_CONFIG, NO_OVERLAP)[1]
    assert list(rejected["reason"]) == ["excluded_doi"]


def _bh_records(*records: tuple[float, str | None]) -> pd.DataFrame:
    """One bromobenzene + methylamine BH record per (yield, source_document), Pd present."""
    return pd.DataFrame(
        [
            _row(f"orderly:bh{i}", BROMOBENZENE, METHYLAMINE, None, 2, cls="buchwald_hartwig",
                 reagent_elements=["Pd"], yield_pct=y, source_document=doc)
            for i, (y, doc) in enumerate(records)
        ]
    )  # fmt: skip


def test_excluded_doi_record_does_not_count_in_n_below_min() -> None:
    rows = _bh_records((5.0, NEVES_DOI), (15.0, None), (60.0, None))
    pair = _bp(rows, BH_RULE, BH_CONFIG, NO_OVERLAP)[0].iloc[0]
    assert (pair["n_reports"], pair["n_below_min"]) == (1, 1)


def test_pair_whose_only_record_is_a_listed_doi_at_5_percent_is_unlabeled() -> None:
    """Not negative: the 5 % belongs to a test paper, so it is no evidence about the pair."""
    reported = _br(_bh_records((5.0, NEVES_DOI)), BH_RULE, BH_CONFIG)
    assert list(reported["label"]) == ["unlabeled"]


def test_rejected_is_one_row_per_record_hash_and_reason() -> None:
    """One record on two stage-6 rows of one hash (two pairs), both failing the same way: one row."""
    rows = pd.DataFrame(
        [
            _row("orderly:1", C, D, ["CCO"], 4, yield_pct=75.0, rsmi_hash="h1"),
            _row("orderly:1", A, B, ["CCO"], 4, yield_pct=75.0, rsmi_hash="h1"),
            _row("orderly:1", A, B, ["CCO"], 4, yield_pct=75.0, rsmi_hash="h2"),
        ]
    )
    rejected = _bp(rows, RULE, CONFIG, NO_OVERLAP)[1]
    assert sorted(zip(rejected["record_id"], rejected["rsmi_hash"], strict=True)) == [
        ("orderly:1", "h1"),
        ("orderly:1", "h2"),
    ]
    assert not rejected.duplicated().any()


def test_graph_status_as_nullable_string_with_na_fails_closed() -> None:
    """pandas "string" dtype with pd.NA must give graph_not_confirmed, not a crash."""
    rows = pd.DataFrame(
        [_row("orderly:1", A, B, ["CCO"], 2, yield_pct=80.0, graph_status=None),
         _row("orderly:2", E, F, ["CCO"], 2, yield_pct=80.0)]
    )  # fmt: skip
    rows["graph_status"] = rows["graph_status"].astype("string")
    assert list(reject_reasons(rows, RULE, CONFIG)) == ["graph_not_confirmed", ""]


def test_same_record_joined_to_two_stage6_rows_counts_once() -> None:
    """One rsmi_hash can hold two stage-6 rows of the same pair, and every record of the hash joins
    both: n_reports counts the record once."""
    rows = pd.DataFrame(
        [
            _row("orderly:1", A, B, ["CCO"], 2, yield_pct=80.0, rsmi_hash="h1"),
            _row("orderly:1", A, B, ["CCO"], 2, yield_pct=80.0, rsmi_hash="h1"),
        ]
    )
    pairs = _bp(rows, RULE, CONFIG, NO_OVERLAP)[0]
    assert list(pairs["n_reports"]) == [1]
    assert list(pairs["record_ids"].iloc[0]) == ["orderly:1"]
    assert list(_br(rows, RULE, CONFIG)["n_reports"]) == [1]


def test_pair_with_15_and_60_percent_is_positive_with_one_below_min() -> None:
    rows = pd.DataFrame(_reports((A, B), 15.0, 60.0))
    pairs = _bp(rows, RULE, CONFIG, NO_OVERLAP)[0]
    pair = pairs.iloc[0]
    assert (pair["n_reports"], pair["n_below_min"], pair["max_yield"]) == (1, 1, 60.0)


def test_below_min_count_ignores_other_failures() -> None:
    """Only a record whose reason is exactly below_min_yield counts: 150 % is out of range."""
    rows = pd.DataFrame(_reports((A, B), 15.0, 150.0, 60.0))
    pair = _bp(rows, RULE, CONFIG, NO_OVERLAP)[0].iloc[0]
    assert pair["n_below_min"] == 1


def test_pair_whose_records_all_fail_dynamic_bonds_is_reported_unlabeled() -> None:
    rows = pd.DataFrame([_row("orderly:3", C, D, HATU, 4, yield_pct=75.0)])
    reported = _br(rows, RULE, CONFIG)
    assert list(reported["label"]) == ["unlabeled"]
    assert list(reported["n_reports"]) == [1]


def test_reported_pair_with_only_one_low_yield_record_is_negative() -> None:
    """Every record fails on below_min_yield alone: a known negative, even if a hash repeats."""
    rows = pd.DataFrame(
        [
            _row("orderly:1", A, B, ["CCO"], 2, yield_pct=5.0, rsmi_hash="h1"),
            _row("orderly:1", A, B, ["CCO"], 2, yield_pct=5.0, rsmi_hash="h2"),
        ]
    )
    reported = _br(rows, RULE, CONFIG)
    assert list(reported["label"]) == ["negative"]


def test_reported_pair_with_a_low_yield_and_a_structural_failure_is_unlabeled() -> None:
    rows = pd.DataFrame(
        [
            _row("orderly:1", A, B, ["CCO"], 2, yield_pct=5.0),
            _row("orderly:2", A, B, ["CCO"], 4, yield_pct=5.0),
        ]
    )
    assert list(_br(rows, RULE, CONFIG)["label"]) == ["unlabeled"]


def test_reported_uses_the_element_rule_for_the_positive_label() -> None:
    """BH: a record with no Pd is not a positive, so its pair is unlabeled and still listed."""
    row = _row("orderly:1", BROMOBENZENE, METHYLAMINE, None, 2, cls="buchwald_hartwig",
               yield_pct=80.0, reagent_elements=["C"])  # fmt: skip
    reported = _br(pd.DataFrame([row]), BH_RULE, BH_CONFIG)
    assert list(reported["label"]) == ["unlabeled"]


def test_reported_needs_a_yield_cutoff() -> None:
    with pytest.raises(ValueError, match="min_yield_pct"):
        _br(pd.DataFrame(_reports((A, B), 80.0)), RULE, NO_CUTOFF)


def test_benchmark_membership_drops_nothing() -> None:
    """Leakage is counted, never enforced: the benchmark pair A + B stays in P."""
    pairs = _bp(REACTIONS, RULE, CONFIG, BENCHMARK)[0]
    assert (pairs["family"] == "all").sum() == 3

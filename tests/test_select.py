"""Tests for lab limits on the inventory space (``library/select.py``, ``scripts/select_space.py``).

Rule decided 2026-12-09: a literature positive is never cut by a lab limit; the limits act on the
space U. A campaign file names the class, the space it cuts, the elements the lab cannot use, the
compounds it removes by key with a reason, and the largest product mass a pair may have. The
product of a pair is built (the OH of the acid, the halogen of the electrophile and one H of the
amine leave; the two reacting atoms bond) and weighed with RDKit's ``MolWt``; the built product
must equal the written one. Every molecule is open and hand-written; no Pistachio or inventory row.

The space carries ``source_smiles``, the list of each compound's containers' own SMILES as
``library_table`` writes it: the element rule reads them as well, because the standardisation
strips a mesylate or a bisulfate and the sulfur would otherwise vanish unseen. A compound with no
partner under the cap is rejected too (``no_partner_under_cap``): it could only fill wells that are
not run (added 2026-12-09).

Rule decided 2026-12-09: a compound whose product would keep a COOH, SO3H or P(=O)OH group outside
the reacting group is rejected with the reason ``retained_acid`` (after the element and the excluded
compound, before ``no_partner_under_cap``, which is computed on what is left); it no longer stops the
script. A space without ``source_smiles`` is a ValueError naming the column.

The script is ``scripts/select_space.py``; ``select.py`` would shadow the standard-library module.
"""

import json
from pathlib import Path

import pandas as pd
import pytest
import yaml
from select_space import main as select_main

from platepu.classify.engine import load_class
from platepu.io import sha256, space_path
from platepu.library.pairs import SPACE_COLUMNS, space_grid
from platepu.library.product import product_masses
from platepu.library.select import (
    Campaign,
    load_campaign,
    over_cap,
    retained_acid,
    select_space,
)

ROOT = Path(__file__).parents[1]
# The three groups the campaign files carry (chemistry lives in config).
ACID_SMARTS = (
    "[CX3](=O)[OX2H1,OX1-]",
    "[SX4](=O)(=O)[OX2H1,OX1-]",
    "[PX4](=O)[OX2H1,OX1-]",
)
AMIDE = load_class(ROOT / "configs" / "classes" / "amide_coupling.yml")
CLASS = "amide_coupling"

BENZOIC_ACID = "OC(=O)c1ccccc1"
BENZYLAMINE = "NCc1ccccc1"
ACETIC_ACID = "CC(=O)O"
MORPHOLINE = "C1COCCN1"
BROMOTOLUENE = "Cc1ccc(Br)cc1"
ANILINE = "Nc1ccccc1"
THIOPHENE_ACID = "OC(=O)c1cccs1"
BROMOTHIOPHENE_ACID = "OC(=O)c1ccc(Br)s1"
SILYL_ACID = "C[Si](C)(C)c1ccc(C(=O)O)cc1"
AMMONIA = "N"
AMINOBENZOIC_ACID = "Nc1ccc(C(=O)O)cc1"
SULFANILIC_ACID = "Nc1ccc(S(=O)(=O)O)cc1"
DIBENZYLAMINE = "C(NCc1ccccc1)c1ccccc1"
BROMOBENZOIC_ACID = "OC(=O)c1ccc(Br)cc1"
BROMOPHENYLPHOSPHONIC_ACID = "OP(O)(=O)c1ccc(Br)cc1"
AMINOMETHYLPHOSPHONIC_ACID = "NCP(=O)(O)O"
AMINOETHYLPHOSPHONIC_ACID = "NCCP(=O)(O)O"
TAURINE = "NCCS(=O)(=O)O"
ETHYLAMINE = "CCN"
ETHYLAMINE_MESYLATE = "CCN.CS(=O)(=O)O"
ETHYLAMINE_BISULFATE = "CCN.OS(=O)(=O)O"
ETHYLAMINE_HYDROCHLORIDE = "CCN.Cl"


# --- retained_acid: which groups the product keeps ------------------------------------------------------------------


@pytest.mark.parametrize(
    ("smiles", "role", "keeps_acid"),
    [
        (BENZOIC_ACID, "acid", False),  # the acid group is the one that reacts
        (BENZYLAMINE, "amine", False),
        (AMINOBENZOIC_ACID, "amine", True),  # the COOH is still there in the product
        (SULFANILIC_ACID, "amine", True),  # so is the SO3H
        (AMINOMETHYLPHOSPHONIC_ACID, "amine", True),  # so is the P(=O)(OH)2
    ],
)
def test_the_product_keeps_a_cooh_or_so3h_the_role_does_not_consume(
    smiles: str, role: str, keeps_acid: bool
) -> None:
    assert retained_acid(smiles, role, AMIDE, ACID_SMARTS) is keeps_acid


# --- select_space: elements and compounds are removed from the space ------------------------------


def space_row(
    role: str, key: str, smiles: str, sources: list[str] | None = None
) -> dict[str, object]:
    """A space row; ``sources`` are the containers' own SMILES, the standardised one if omitted."""
    return {
        "role": role,
        "key_stereo": key.upper(),
        "key_flat": key,
        "smiles": smiles,
        "std_version": "std1",
        "licence": "internal",
        "source_smiles": sources or [smiles],
    }


SPACE = pd.DataFrame(
    [
        space_row("acid", "benzoic", BENZOIC_ACID),
        space_row("acid", "thiophene", THIOPHENE_ACID),
        space_row("acid", "silyl", SILYL_ACID),
        space_row("acid", "bromothiophene", BROMOTHIOPHENE_ACID),
        space_row("amine", "benzylamine", BENZYLAMINE),
        space_row("amine", "ammonia", AMMONIA),
    ]
)


def campaign(**changes: object) -> Campaign:
    given: dict[str, object] = {
        "class_name": CLASS,
        "space": "library",
        "excluded_elements": ("S",),
        "excluded_compounds": (("ammonia", "not an amine for the plate"),),
        "max_product_mass": 400.0,
        "acid_groups": ACID_SMARTS,
    }
    return Campaign(**(given | changes))  # type: ignore[arg-type]


def test_thiophene_acid_is_removed_for_sulfur() -> None:
    kept, rejected = select_space(SPACE, campaign(), AMIDE)
    assert "thiophene" not in set(kept["key_flat"])
    reasons = dict(zip(rejected["key_flat"], rejected["reason"], strict=True))
    assert reasons["thiophene"] == "excluded_element:S"


def test_silicon_is_not_sulfur() -> None:
    kept, _ = select_space(SPACE, campaign(), AMIDE)
    assert "silyl" in set(kept["key_flat"])


def test_ammonia_is_removed_by_key_with_its_reason() -> None:
    _, rejected = select_space(SPACE, campaign(), AMIDE)
    reasons = dict(zip(rejected["key_flat"], rejected["reason"], strict=True))
    assert reasons["ammonia"] == "not an amine for the plate"


def test_element_reason_comes_before_the_compound_reason() -> None:
    both = campaign(excluded_compounds=(("thiophene", "a bottle that is empty"),))
    _, rejected = select_space(SPACE, both, AMIDE)
    reasons = dict(zip(rejected["key_flat"], rejected["reason"], strict=True))
    assert reasons["thiophene"] == "excluded_element:S"


@pytest.mark.parametrize(
    ("elements", "symbol"), [(("S", "Br"), "S"), (("Br", "S"), "Br")]
)
def test_the_first_listed_element_found_names_the_reason(
    elements: tuple[str, ...], symbol: str
) -> None:
    _, rejected = select_space(SPACE, campaign(excluded_elements=elements), AMIDE)
    reasons = dict(zip(rejected["key_flat"], rejected["reason"], strict=True))
    assert reasons["bromothiophene"] == f"excluded_element:{symbol}"


def test_the_space_keeps_its_row_order_and_columns() -> None:
    kept, rejected = select_space(SPACE, campaign(), AMIDE)
    assert list(kept.columns) == [*SPACE_COLUMNS, "source_smiles"]
    assert list(kept["key_flat"]) == ["benzoic", "silyl", "benzylamine"]
    assert list(rejected.columns) == [*SPACE_COLUMNS, "source_smiles", "reason"]
    assert len(kept) + len(rejected) == len(SPACE)


def reasons_of(rejected: pd.DataFrame) -> dict[str, str]:
    return dict(zip(rejected["key_flat"], rejected["reason"], strict=True))


def partner_space(*rows: tuple[str, str, str]) -> pd.DataFrame:
    return pd.DataFrame([space_row(*row) for row in rows])


@pytest.mark.parametrize(
    "sources",
    [
        [ETHYLAMINE_MESYLATE],
        [ETHYLAMINE_BISULFATE],
        [
            ETHYLAMINE,
            ETHYLAMINE_MESYLATE,
        ],  # one clean bottle does not save the compound
    ],
    ids=["mesylate", "bisulfate", "one_of_two_bottles"],
)
def test_amine_sold_as_a_sulfur_salt_is_removed_for_sulfur(sources: list[str]) -> None:
    """The standardised SMILES is ``CCN``; the sulfur is only in the bottle's own SMILES."""
    space = pd.DataFrame(
        [
            space_row("acid", "acetic", ACETIC_ACID),
            space_row("amine", "benzylamine", BENZYLAMINE),
            space_row("amine", "ethylamine", ETHYLAMINE, sources),
        ]
    )
    kept, rejected = select_space(space, campaign(excluded_compounds=()), AMIDE)
    assert reasons_of(rejected) == {"ethylamine": "excluded_element:S"}
    assert list(kept["key_flat"]) == ["acetic", "benzylamine"]


def test_amine_sold_as_a_hydrochloride_is_not_removed_for_sulfur() -> None:
    space = pd.DataFrame(
        [
            space_row("acid", "acetic", ACETIC_ACID),
            space_row("amine", "benzylamine", BENZYLAMINE),
            space_row("amine", "ethylamine", ETHYLAMINE, [ETHYLAMINE_HYDROCHLORIDE]),
        ]
    )
    kept, rejected = select_space(space, campaign(excluded_compounds=()), AMIDE)
    assert list(kept["key_flat"]) == ["acetic", "benzylamine", "ethylamine"]
    assert rejected.empty


def test_a_space_without_source_smiles_is_refused() -> None:
    """The element rule needs the bottles' own SMILES; a table without them stops the step."""
    with pytest.raises(ValueError, match="source_smiles"):
        select_space(SPACE.drop(columns="source_smiles"), campaign(), AMIDE)


def test_a_source_smiles_that_does_not_parse_is_refused() -> None:
    space = pd.DataFrame([space_row("acid", "acetic", ACETIC_ACID, ["not a smiles"])])
    with pytest.raises(ValueError, match="unparsable"):
        select_space(space, campaign(), AMIDE)


# --- select_space: a retained acid group is a rejection reason, not a stop (2026-12-09) -------------

NO_LIMITS = {
    "excluded_elements": (),
    "excluded_compounds": (),
    "max_product_mass": 400.0,
}


def acid_space(amine: str, key: str) -> pd.DataFrame:
    """Acetic acid and benzylamine, the fine pair, and one more amine ``key``."""
    return partner_space(
        ("acid", "acetic", ACETIC_ACID),
        ("amine", "benzylamine", BENZYLAMINE),
        ("amine", key, amine),
    )


def test_aminomethylphosphonic_acid_is_rejected_as_retained_acid() -> None:
    """NCP(=O)(O)O couples at its NH2 and keeps both P-OH groups: the GC cannot elute the amide."""
    space = acid_space(AMINOMETHYLPHOSPHONIC_ACID, "aminomethylphosphonic")
    kept, rejected = select_space(space, campaign(**NO_LIMITS), AMIDE)
    assert reasons_of(rejected) == {"aminomethylphosphonic": "retained_acid"}
    assert list(kept["key_flat"]) == ["acetic", "benzylamine"]


def test_aminoethylphosphonic_acid_is_rejected_as_retained_acid() -> None:
    space = acid_space(AMINOETHYLPHOSPHONIC_ACID, "aminoethylphosphonic")
    kept, rejected = select_space(space, campaign(**NO_LIMITS), AMIDE)
    assert reasons_of(rejected) == {"aminoethylphosphonic": "retained_acid"}
    assert list(kept["key_flat"]) == ["acetic", "benzylamine"]


def test_acetic_acid_keeps_no_acid_group() -> None:
    """Its COOH is the reacting group, which the amide consumes: the compound stays."""
    kept, rejected = select_space(
        acid_space(ANILINE, "aniline"), campaign(**NO_LIMITS), AMIDE
    )
    assert "acetic" in set(kept["key_flat"])
    assert rejected.empty


def test_a_sulfur_compound_is_rejected_for_sulfur_before_acid() -> None:
    """Taurine would keep its SO3H, but with S excluded the first reason is the element."""
    space = acid_space(TAURINE, "taurine")
    given = campaign(**NO_LIMITS | {"excluded_elements": ("S",)})
    _, rejected = select_space(space, given, AMIDE)
    assert reasons_of(rejected) == {"taurine": "excluded_element:S"}


def test_the_excluded_compound_reason_comes_before_retained_acid() -> None:
    space = acid_space(AMINOMETHYLPHOSPHONIC_ACID, "aminomethylphosphonic")
    given = campaign(
        **NO_LIMITS
        | {"excluded_compounds": (("aminomethylphosphonic", "a bottle that is empty"),)}
    )
    _, rejected = select_space(space, given, AMIDE)
    assert reasons_of(rejected) == {"aminomethylphosphonic": "a bottle that is empty"}


# --- select_space: a compound whose product is a salt ---------------------------------------------

IMIDAZOLIUM_ACETATE = (
    "C[n+]1ccn(CC(=O)[O-])c1"  # a zwitterion: the carboxylate couples, N+ stays
)
TRIMETHYLAMMONIO_ETHYLAMINE = "C[N+](C)(C)CCN"


@pytest.mark.parametrize(
    ("role", "key", "smiles"),
    [
        ("acid", "imidazolium", IMIDAZOLIUM_ACETATE),
        ("amine", "ammonio", TRIMETHYLAMMONIO_ETHYLAMINE),
    ],
)
def test_a_compound_whose_product_is_charged_is_rejected(
    role: str, key: str, smiles: str
) -> None:
    """The product keeps a cation: a salt does not elute from a GC column."""
    space = partner_space(
        ("acid", "acetic", ACETIC_ACID),
        ("amine", "benzylamine", BENZYLAMINE),
        (role, key, smiles),
    )
    kept, rejected = select_space(space, campaign(**NO_LIMITS), AMIDE)
    assert reasons_of(rejected) == {key: "charged_product"}
    assert list(kept["key_flat"]) == ["acetic", "benzylamine"]


def test_a_nitro_group_is_not_a_charge() -> None:
    """``[N+](=O)[O-]`` is a neutral group drawn with two charges; the product is neutral."""
    space = acid_space("Nc1ccc([N+](=O)[O-])cc1", "nitroaniline")
    kept, rejected = select_space(space, campaign(**NO_LIMITS), AMIDE)
    assert rejected.empty
    assert "nitroaniline" in set(kept["key_flat"])


def test_retained_acid_comes_before_charged_product() -> None:
    """Taurine drawn as its zwitterion keeps an SO3-: the acid is named first."""
    space = acid_space("[NH3+]CCS(=O)(=O)[O-]", "taurine_zwitterion")
    _, rejected = select_space(space, campaign(**NO_LIMITS), AMIDE)
    assert reasons_of(rejected)["taurine_zwitterion"] == "retained_acid"


def test_retained_acid_comes_before_no_partner_under_cap() -> None:
    """Cap 150. Aminoethylphosphonic acid has no partner under it either (with acetic acid,
    the lightest, its product weighs 167.1), but the first reason is the acid."""
    space = acid_space(AMINOETHYLPHOSPHONIC_ACID, "aminoethylphosphonic")
    _, rejected = select_space(space, campaign(**CAP_150), AMIDE)
    assert reasons_of(rejected)["aminoethylphosphonic"] == "retained_acid"


def test_no_partner_under_cap_is_computed_on_what_is_left_after_retained_acid() -> None:
    """Cap 160. Acetic acid has one partner under it, the phosphonic acid amine (product
    153.07); once that amine is rejected for its acid, acetic acid has none. Benzoic acid and
    dibenzylamine had none before."""
    space = partner_space(
        ("acid", "acetic", ACETIC_ACID),
        ("acid", "benzoic", BENZOIC_ACID),
        ("amine", "aminomethylphosphonic", AMINOMETHYLPHOSPHONIC_ACID),
        ("amine", "dibenzylamine", DIBENZYLAMINE),
    )
    kept, rejected = select_space(
        space, campaign(**CAP_150 | {"max_product_mass": 160.0}), AMIDE
    )
    assert kept.empty
    assert reasons_of(rejected) == {
        "aminomethylphosphonic": "retained_acid",
        "acetic": "no_partner_under_cap",
        "benzoic": "no_partner_under_cap",
        "dibenzylamine": "no_partner_under_cap",
    }


# --- select_space: a compound with no partner under the cap --------------------------------------

CAP_150 = {"excluded_elements": (), "excluded_compounds": (), "max_product_mass": 150.0}


def test_heavy_acid_and_heavy_amine_with_no_light_partner_are_rejected_for_it() -> None:
    """Cap 150. Acetic acid + benzylamine is N-benzylacetamide, 149.19, under it. Benzoic acid
    is over it with either amine (N-benzylbenzamide alone is 211.26); dibenzylamine with acetic acid
    is N,N-dibenzylacetamide (239.31), over the cap too."""
    space = partner_space(
        ("acid", "acetic", ACETIC_ACID),
        ("acid", "benzoic", BENZOIC_ACID),
        ("amine", "benzylamine", BENZYLAMINE),
        ("amine", "dibenzylamine", DIBENZYLAMINE),
    )
    kept, rejected = select_space(space, campaign(**CAP_150), AMIDE)
    assert list(kept["key_flat"]) == ["acetic", "benzylamine"]
    assert reasons_of(rejected) == {
        "benzoic": "no_partner_under_cap",
        "dibenzylamine": "no_partner_under_cap",
    }


def test_compounds_whose_only_pair_is_at_the_cap_are_kept() -> None:
    space = partner_space(
        ("acid", "acetic", ACETIC_ACID), ("amine", "benzylamine", BENZYLAMINE)
    )
    cap = product_masses([(ACETIC_ACID, BENZYLAMINE)], AMIDE)[0]
    kept, rejected = select_space(
        space, campaign(**CAP_150 | {"max_product_mass": cap}), AMIDE
    )
    assert list(kept["key_flat"]) == ["acetic", "benzylamine"]
    assert rejected.empty


def test_a_cap_written_as_the_products_weight_keeps_the_pair() -> None:
    """N-benzylacetamide weighs 149.193 g/mol; a cap written as 149.193 keeps it, whatever the last
    bits of the floating-point sum (masses are compared at 1e-6 g/mol)."""
    space = partner_space(
        ("acid", "acetic", ACETIC_ACID), ("amine", "benzylamine", BENZYLAMINE)
    )
    kept, rejected = select_space(
        space, campaign(**CAP_150 | {"max_product_mass": 149.193}), AMIDE
    )
    assert list(kept["key_flat"]) == ["acetic", "benzylamine"]
    assert rejected.empty


def test_compounds_whose_only_pair_is_just_over_the_cap_are_both_rejected() -> None:
    space = partner_space(
        ("acid", "acetic", ACETIC_ACID), ("amine", "benzylamine", BENZYLAMINE)
    )
    cap = product_masses([(ACETIC_ACID, BENZYLAMINE)], AMIDE)[0]
    kept, rejected = select_space(
        space, campaign(**CAP_150 | {"max_product_mass": cap - 0.01}), AMIDE
    )
    assert kept.empty
    assert set(rejected["reason"]) == {"no_partner_under_cap"}


def test_a_space_with_no_amine_left_leaves_no_acid_either() -> None:
    """Without a partner of the other role, every acid is without one."""
    space = partner_space(("acid", "acetic", ACETIC_ACID))
    kept, rejected = select_space(space, campaign(**CAP_150), AMIDE)
    assert kept.empty
    assert reasons_of(rejected) == {"acetic": "no_partner_under_cap"}


def test_the_compound_reason_comes_before_no_partner_under_cap() -> None:
    space = partner_space(
        ("acid", "acetic", ACETIC_ACID),
        ("amine", "benzylamine", BENZYLAMINE),
        ("amine", "dibenzylamine", DIBENZYLAMINE),
    )
    given = campaign(
        **CAP_150
        | {"excluded_compounds": (("dibenzylamine", "a bottle that is empty"),)}
    )
    _, rejected = select_space(space, given, AMIDE)
    assert reasons_of(rejected) == {"dibenzylamine": "a bottle that is empty"}


# --- over_cap: product mass per grid pair --------------------------------------------------------


PAIRS_SPACE = pd.DataFrame(
    [
        space_row("acid", "acetic", ACETIC_ACID),
        space_row("acid", "benzoic", BENZOIC_ACID),
        space_row("amine", "benzylamine", BENZYLAMINE),
        space_row("amine", "morpholine", MORPHOLINE),
    ]
)


def pair_mass(acid: str, amine: str) -> float:
    return float(product_masses([(acid, amine)], AMIDE)[0])


def over(cap: float) -> dict[tuple[str, str], bool]:
    grid = space_grid(PAIRS_SPACE, "acid", "amine")
    flags = over_cap(grid, PAIRS_SPACE, AMIDE, cap)
    return dict(
        zip(
            zip(grid["key_a_flat"], grid["key_b_flat"], strict=True), flags, strict=True
        )
    )


def test_pair_at_the_cap_is_kept() -> None:
    cap = pair_mass(BENZOIC_ACID, BENZYLAMINE)
    assert over(cap)[("benzoic", "benzylamine")] == False


def test_pair_just_over_the_cap_is_flagged() -> None:
    cap = pair_mass(BENZOIC_ACID, BENZYLAMINE) - 0.01
    assert over(cap)[("benzoic", "benzylamine")] == True


def test_the_cap_separates_the_heavy_pairs_from_the_light_ones() -> None:
    """N-benzylbenzamide 211.26 and 4-acetylmorpholine 129.16; cap 150."""
    flagged = over(150.0)
    assert flagged == {
        ("acetic", "benzylamine"): False,  # N-benzylacetamide 149.19
        ("acetic", "morpholine"): False,
        ("benzoic", "benzylamine"): True,
        ("benzoic", "morpholine"): True,  # 4-benzoylmorpholine 191.23
    }


def test_over_cap_gives_one_flag_per_grid_row_in_grid_order() -> None:
    grid = space_grid(PAIRS_SPACE, "acid", "amine")
    flags = over_cap(grid, PAIRS_SPACE, AMIDE, 150.0)
    assert len(flags) == len(grid)
    assert flags.dtype == bool


# --- load_campaign -------------------------------------------------------------------------------


GOOD = {
    "class": CLASS,
    "space": "library",
    "excluded_elements": ["S", "Se"],
    "excluded_compounds": [{"key_flat": "ammonia", "reason": "not an amine"}],
    "max_product_mass": 450,
    "retained_acid_groups": list(ACID_SMARTS),
}


def write_campaign(path: Path, **changes: object) -> Path:
    config = {**GOOD, **changes}
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
    return path


def test_campaign_file_is_read_into_the_campaign(tmp_path: Path) -> None:
    got = load_campaign(write_campaign(tmp_path / "lab_a.yml"))
    assert got == Campaign(
        class_name=CLASS,
        space="library",
        excluded_elements=("S", "Se"),
        excluded_compounds=(("ammonia", "not an amine"),),
        max_product_mass=450.0,
        acid_groups=ACID_SMARTS,
    )


def test_a_campaign_without_retained_acid_groups_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "lab_e.yml"
    config = dict(GOOD)
    del config["retained_acid_groups"]
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises(ValueError, match="retained_acid_groups"):
        load_campaign(path)


def test_an_invalid_acid_smarts_is_refused(tmp_path: Path) -> None:
    path = write_campaign(tmp_path / "lab_f.yml", retained_acid_groups=["[CX3](=O"])
    with pytest.raises(ValueError, match="retained_acid_groups"):
        load_campaign(path)


def test_campaign_with_unknown_key_is_refused(tmp_path: Path) -> None:
    path = write_campaign(tmp_path / "lab_b.yml", max_mass=450)
    with pytest.raises(ValueError, match="lab_b.yml"):
        load_campaign(path)


def test_campaign_with_a_key_missing_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "lab_c.yml"
    config = dict(GOOD)
    del config["max_product_mass"]
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises(ValueError, match="lab_c.yml"):
        load_campaign(path)


@pytest.mark.parametrize(
    "changes",
    [
        {
            "excluded_compounds": [
                {"key_flat": "ammonia", "reason": "a"},
                {"key_flat": "ammonia", "reason": "b"},
            ]
        },
        {"excluded_compounds": [{"key_flat": "ammonia", "reason": ""}]},
        {"excluded_compounds": [{"key_flat": "ammonia", "reason": "a", "note": "x"}]},
        {"max_product_mass": 0},
        {"max_product_mass": -5},
        {"excluded_elements": ["Xx"]},
        {"excluded_elements": "CS"},  # a string would be read as C and S
        {"max_product_mass": float("nan")},
        {"max_product_mass": float("inf")},
        {"max_product_mass": True},
        {"retained_acid_groups": "[CX3](=O)O"},  # a string, not a list
        {"retained_acid_groups": ["[CX3](=O"]},  # not SMARTS
    ],
    ids=[
        "duplicate_key",
        "empty_reason",
        "unknown_compound_key",
        "zero_cap",
        "negative_cap",
        "unknown_element",
        "elements_as_a_string",
        "nan_cap",
        "infinite_cap",
        "boolean_cap",
        "acid_groups_as_a_string",
        "invalid_acid_smarts",
    ],
)
def test_campaign_with_a_wrong_value_is_refused_naming_the_file(
    tmp_path: Path, changes: dict[str, object]
) -> None:
    path = write_campaign(tmp_path / "lab_d.yml", **changes)
    with pytest.raises(ValueError, match="lab_d.yml"):
        load_campaign(path)


# --- scripts/select_space.py on a tiny space -----------------------------------------------------------


def write_space(
    root: Path, space: str, table: pd.DataFrame = SPACE, name: str = CLASS
) -> Path:
    path = space_path(root, name, space)
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_parquet(path)
    return path


def test_select_script_writes_the_cut_space_its_rejected_rows_and_a_report(
    tmp_path: Path,
) -> None:
    root = tmp_path / "derived"
    source = write_space(root, "library")
    campaign_path = write_campaign(
        tmp_path / "lab_x.yml",
        excluded_elements=["S"],
        excluded_compounds=[
            {"key_flat": "ammonia", "reason": "not an amine"},
            {"key_flat": "never_in_the_space", "reason": "a stale entry"},
        ],
    )
    before = sha256(source)
    select_main([CLASS, str(root), "--campaign", str(campaign_path)])
    out = space_path(root, CLASS, "lab_x")
    kept = pd.read_parquet(out)
    rejected = pd.read_parquet(out.with_suffix(".rejected.parquet"))
    assert list(kept["key_flat"]) == ["benzoic", "silyl", "benzylamine"]
    assert dict(zip(rejected["key_flat"], rejected["reason"], strict=True)) == {
        "thiophene": "excluded_element:S",
        "bromothiophene": "excluded_element:S",
        "ammonia": "not an amine",
    }
    assert sha256(source) == before
    report_text = out.with_suffix(".report.json").read_text(encoding="utf-8")
    report = json.loads(report_text)
    assert str(campaign_path) in report["configs"]
    assert before in report_text  # the input space is named by its bytes
    assert "never_in_the_space" in report_text  # the stale entry is reported


def test_select_script_refuses_a_campaign_of_another_class(tmp_path: Path) -> None:
    root = tmp_path / "derived"
    write_space(root, "library")
    campaign_path = write_campaign(
        tmp_path / "lab_y.yml", **{"class": "buchwald_hartwig"}
    )
    with pytest.raises((ValueError, SystemExit)):  # the spec says "error"
        select_main([CLASS, str(root), "--campaign", str(campaign_path)])
    assert not space_path(root, CLASS, "lab_y").exists()


def test_select_report_vouches_for_the_table_and_the_campaign_file(
    tmp_path: Path,
) -> None:
    """Stage S reads ``table_sha256`` and ``campaign_sha256`` to know the space is this cut."""
    root = tmp_path / "derived"
    write_space(root, "library")
    campaign_path = write_campaign(tmp_path / "lab_z.yml")
    select_main([CLASS, str(root), "--campaign", str(campaign_path)])
    out = space_path(root, CLASS, "lab_z")
    report = json.loads(out.with_suffix(".report.json").read_text(encoding="utf-8"))
    assert report["stage"] == "select"
    assert report["table_sha256"] == sha256(out)
    assert report["campaign_sha256"] == sha256(campaign_path)
    assert "retained_acid_per_role" not in report


def test_select_script_refuses_a_campaign_named_like_the_space_it_reads(
    tmp_path: Path,
) -> None:
    """``library.yml`` reading ``library`` would overwrite the inventory's space."""
    root = tmp_path / "derived"
    source = write_space(root, "library")
    before = sha256(source)
    campaign_path = write_campaign(tmp_path / "library.yml")
    with pytest.raises(SystemExit):
        select_main([CLASS, str(root), "--campaign", str(campaign_path)])
    assert sha256(source) == before
    assert not source.with_suffix(".rejected.parquet").exists()


def test_select_script_cuts_a_compound_with_no_partner_under_the_cap(
    tmp_path: Path,
) -> None:
    root = tmp_path / "derived"
    write_space(root, "library")
    campaign_path = write_campaign(
        tmp_path / "lab_cap.yml",
        excluded_elements=[],
        excluded_compounds=[],
        max_product_mass=125,
    )
    select_main([CLASS, str(root), "--campaign", str(campaign_path)])
    rejected = pd.read_parquet(
        space_path(root, CLASS, "lab_cap").with_suffix(".rejected.parquet")
    )
    # Cap 125. Benzoic acid (105.12) with ammonia (16.02) is 121.14: both stay. The thiophene acid
    # (111.14) with ammonia is 127.16, benzylamine with benzoic acid 211.3, and the silyl and
    # bromothiophene acids are heavier still: those four have no partner under the cap.
    assert set(rejected["reason"]) == {"no_partner_under_cap"}
    assert set(rejected["key_flat"]) == {
        "thiophene",
        "silyl",
        "bromothiophene",
        "benzylamine",
    }


# --- the select step rejects a compound that would leave an acid in the product (exit code 0) -----

BH_CLASS = "buchwald_hartwig"
BH_AMINE = "morpholine"


@pytest.mark.parametrize(
    ("cls", "base", "offender"),
    [
        (
            BH_CLASS,
            [
                ("electrophile", "bromotoluene", BROMOTOLUENE),
                ("amine", BH_AMINE, MORPHOLINE),
            ],
            ("electrophile", "bromobenzoic", BROMOBENZOIC_ACID),
        ),
        (
            BH_CLASS,
            [
                ("electrophile", "bromotoluene", BROMOTOLUENE),
                ("amine", BH_AMINE, MORPHOLINE),
            ],
            ("electrophile", "bromophenylphosphonic", BROMOPHENYLPHOSPHONIC_ACID),
        ),
        (
            CLASS,
            [("acid", "benzoic", BENZOIC_ACID), ("amine", "benzylamine", BENZYLAMINE)],
            ("amine", "aminobenzoic", AMINOBENZOIC_ACID),
        ),
        (
            CLASS,
            [("acid", "benzoic", BENZOIC_ACID), ("amine", "benzylamine", BENZYLAMINE)],
            ("amine", "aminomethylphosphonic", AMINOMETHYLPHOSPHONIC_ACID),
        ),
    ],
    ids=[
        "bromobenzoic_acid",
        "bromophenylphosphonic_acid",
        "aminobenzoic_acid",
        "aminomethylphosphonic_acid",
    ],
)
def test_select_writes_the_space_and_rejects_a_compound_that_keeps_an_acid(
    tmp_path: Path,
    cls: str,
    base: list[tuple[str, str, str]],
    offender: tuple[str, str, str],
) -> None:
    root = tmp_path / "derived"
    table = pd.DataFrame([space_row(*row) for row in [*base, offender]])
    write_space(root, "library", table, cls)
    campaign_path = write_campaign(
        tmp_path / "lab_acid.yml", **{"class": cls, "excluded_elements": ["S"]}
    )
    select_main([cls, str(root), "--campaign", str(campaign_path)])  # no SystemExit
    out = space_path(root, cls, "lab_acid")
    kept = pd.read_parquet(out)
    rejected = pd.read_parquet(out.with_suffix(".rejected.parquet"))
    assert reasons_of(rejected) == {offender[1]: "retained_acid"}
    assert list(kept["key_flat"]) == [key for _, key, _ in base]
    report = json.loads(out.with_suffix(".report.json").read_text(encoding="utf-8"))
    assert report["rejected_per_role"] == {f"{offender[0]}:retained_acid": 1}


def test_a_sulfonic_acid_is_removed_for_sulfur_before_the_acid_check(
    tmp_path: Path,
) -> None:
    """Sulfanilic acid would keep its SO3H, but sulfur takes it out first: the step goes on."""
    root = tmp_path / "derived"
    rows = [
        space_row("acid", "benzoic", BENZOIC_ACID),
        space_row("amine", "benzylamine", BENZYLAMINE),
        space_row("amine", "sulfanilic", SULFANILIC_ACID),
    ]
    write_space(root, "library", pd.DataFrame(rows))
    campaign_path = write_campaign(tmp_path / "lab_s.yml", excluded_compounds=[])
    select_main([CLASS, str(root), "--campaign", str(campaign_path)])
    kept = pd.read_parquet(space_path(root, CLASS, "lab_s"))
    assert list(kept["key_flat"]) == ["benzoic", "benzylamine"]

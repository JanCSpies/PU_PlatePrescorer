"""Tests for the lab substrate library (U for the plate), on a made-up inventory with the real layout.

No internal inventory data is in the repo: the rows below are invented, the layout (two rows above the
header, German column names) is the one of the group's inventory export.
"""

from pathlib import Path

import pandas as pd
import pytest

from platepu.classify.engine import load_class
from platepu.library.inventory import library_table, read_inventory
from platepu.standardise.molecule import load_std_config, standardize

ROOT = Path(__file__).parents[1]
RULE = load_class(ROOT / "configs" / "classes" / "amide_coupling.yml")
BH_RULE = load_class(ROOT / "configs" / "classes" / "buchwald_hartwig.yml")
STD = load_std_config(ROOT / "configs" / "standardise.yml")
# No test substrate, for both amide roles (library_table needs both named).
NO_KEYS: dict[str, frozenset[str]] = {"acid": frozenset(), "amine": frozenset()}

ROWS = [
    ("benzylamine HCl", "[Cl-].NCc1ccccc1.[H+]"),  # amine as salt
    ("benzylamine", "NCc1ccccc1"),  # same compound, second container
    ("acetic acid sodium salt", "CC(=O)[O-].[Na+]"),  # acid as salt
    ("glycine", "NCC(=O)O"),  # both roles
    ("succinic acid", "OC(=O)CCC(=O)O"),  # two acid groups
    ("toluene", "Cc1ccccc1"),  # no role
    ("sodium cyclopentadienide", "c1cc[cH-]c1.[Na+]"),  # neutralisation fails
    ("unknown", None),  # no structure
]


def write_inventory(path: Path, rows: list[tuple[str, str | None]]) -> Path:
    """Write (name, SMILES) rows as an .xlsx with the export's layout (two rows above the header)."""
    table = pd.DataFrame(
        {
            "Name": [name for name, _ in rows],
            "stereo-SMILES": [smiles for _, smiles in rows],
            "CAS-Nr.": [None] * len(rows),
            "Barcode": [f"B{i}" for i in range(len(rows))],
            "Menge": ["1 g"] * len(rows),
        }
    )
    with pd.ExcelWriter(path) as writer:
        pd.DataFrame([["x"], ["y"]]).to_excel(writer, index=False, header=False)
        table.to_excel(writer, index=False, startrow=2)
    return path


@pytest.fixture
def inventory(tmp_path: Path) -> pd.DataFrame:
    """Write the made-up rows as an .xlsx with the export's layout and read them back."""
    return read_inventory(write_inventory(tmp_path / "inventory.xlsx", ROWS))


def test_header_is_found_below_two_rows(inventory: pd.DataFrame) -> None:
    """The export has two rows above the header; every container becomes one row."""
    assert len(inventory) == len(ROWS)
    assert list(inventory.columns[:2]) == ["container_id", "smiles"]


def test_compounds_get_one_role_each(inventory: pd.DataFrame) -> None:
    """Salts reduce to the parent; the two benzylamine containers become one compound."""
    compounds, _ = library_table(inventory, RULE, STD, NO_KEYS)
    roles = dict(zip(compounds["smiles"], compounds["role"], strict=True))
    assert roles == {"NCc1ccccc1": "amine", "CC(=O)O": "acid"}
    assert compounds.set_index("smiles").loc["NCc1ccccc1", "n_containers"] == 2


def test_rejected_containers_have_reasons(inventory: pd.DataFrame) -> None:
    """Every container that is not a usable substrate is counted with why."""
    _, rejected = library_table(inventory, RULE, STD, NO_KEYS)
    assert sorted(rejected["reason"]) == [
        "both_roles",
        "multiple_groups",
        "neutralise_failed",
        "no_role",
        "no_smiles",
    ]


def test_library_rows_are_internal(inventory: pd.DataFrame) -> None:
    """ADR 004: compounds and rejected containers carry licence 'internal', so write_table guards them."""
    compounds, rejected = library_table(inventory, RULE, STD, NO_KEYS)
    assert set(compounds["licence"]) == {"internal"}
    assert set(rejected["licence"]) == {"internal"}


def test_library_compounds_carry_std_version(inventory: pd.DataFrame) -> None:
    """Compounds say which standardisation made their keys (CLAUDE.md section 6)."""
    compounds, _ = library_table(inventory, RULE, STD, NO_KEYS)
    assert set(compounds["std_version"]) == {STD.std_version}


# --- Plate frame (rule agreed with Luka 2026-11-27, rebuild.md "Library, the plate frame") ---

BH_ROWS = [
    ("bromobenzene", "Brc1ccccc1"),  # electrophile
    ("morpholine", "C1COCCN1"),  # amine
    ("4-bromoaniline", "Nc1ccc(Br)cc1"),  # both_roles
    ("1,4-dibromobenzene", "Brc1ccc(Br)cc1"),  # multiple_groups
    ("methylamine HCl", "CN.Cl"),  # accepted: Cl is in the class's counter-ion list
    (
        "methylamine ammonium chloride",
        "[NH3+]C.[Cl-]",
    ),  # same compound as the line above
    ("4-bromobenzoic acid", "OC(=O)c1ccc(Br)cc1"),  # accepted, electrophile
    (
        "4-bromobenzoate + H+",
        "[O-]C(=O)c1ccc(Br)cc1.[H+]",
    ),  # bh-mol-v2 refuses a carboxylate
]


def flat_key(smiles: str) -> str:
    """Flat InChIKey of a substrate under the default standardisation (fine for these molecules)."""
    key = standardize(smiles, "substrate", STD).key_flat
    assert key is not None
    return key


def bh_library(
    tmp_path: Path,
    test_keys: dict[str, frozenset[str]] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Library of the made-up BH rows."""
    inventory = read_inventory(write_inventory(tmp_path / "bh.xlsx", BH_ROWS))
    empty = {"electrophile": frozenset(), "amine": frozenset()}
    return library_table(inventory, BH_RULE, STD, empty | (test_keys or {}))


def test_bh_library_roles_and_reasons(tmp_path: Path) -> None:
    """Bromobenzene is an electrophile, morpholine and methylamine are amines; the rest say why not."""
    compounds, rejected = bh_library(tmp_path)
    roles = dict(zip(compounds["smiles"], compounds["role"], strict=True))
    assert roles["Brc1ccccc1"] == "electrophile"
    assert roles["C1COCCN1"] == "amine"
    assert roles["CN"] == "amine"
    reasons = dict(zip(rejected["container_id"], rejected["reason"], strict=True))
    assert reasons["2"] == "both_roles"
    assert reasons["3"] == "multiple_groups"


def test_bh_ammonium_salt_and_hydrochloride_are_one_amine(tmp_path: Path) -> None:
    """bh-mol-v2 strips the allowed counter-ion: CN.Cl and [NH3+]C.[Cl-] are one compound, two containers."""
    compounds, _ = bh_library(tmp_path)
    methylamine = compounds[compounds["smiles"] == "CN"]
    assert len(methylamine) == 1
    assert methylamine["n_containers"].iloc[0] == 2


def test_bh_carboxylate_with_proton_is_fragment_ambiguous(tmp_path: Path) -> None:
    """ADR 045: bh-mol-v2 refuses a charged carboxylate; the free acid next to it is accepted."""
    compounds, rejected = bh_library(tmp_path)
    reasons = dict(zip(rejected["container_id"], rejected["reason"], strict=True))
    assert reasons["7"] == "fragment_ambiguous"
    assert "O=C(O)c1ccc(Br)cc1" in set(compounds["smiles"])


def test_bh_compounds_carry_the_bh_std_version(tmp_path: Path) -> None:
    """BH substrates use the class's own policy, so its version, not the default, is written."""
    compounds, _ = bh_library(tmp_path)
    assert set(compounds["std_version"]) == {"bh-mol-v2"}


def test_amide_compounds_carry_the_default_std_version(tmp_path: Path) -> None:
    rows = [("benzoic acid", "OC(=O)c1ccccc1")]
    inventory = read_inventory(write_inventory(tmp_path / "amide.xlsx", rows))
    compounds, _ = library_table(inventory, RULE, STD, NO_KEYS)
    assert set(compounds["std_version"]) == {STD.std_version}


def test_amide_library_keeps_proton_carboxylate_as_acid(tmp_path: Path) -> None:
    """The default standardisation accepts [O-]C(=O)...[H+] and gives the acid (rebuild.md point 1)."""
    rows = [
        ("benzoic acid", "OC(=O)c1ccccc1"),
        ("benzoate + H+", "[O-]C(=O)c1ccccc1.[H+]"),
    ]
    inventory = read_inventory(write_inventory(tmp_path / "amide.xlsx", rows))
    compounds, rejected = library_table(inventory, RULE, STD, NO_KEYS)
    assert len(rejected) == 0
    assert list(compounds["role"]) == ["acid"]
    assert list(compounds["smiles"]) == ["O=C(O)c1ccccc1"]
    assert compounds["n_containers"].iloc[0] == 2


def test_test_substrate_is_refused_in_its_own_role(tmp_path: Path) -> None:
    """ADR 047 item 2: a compound whose flat key is a test substrate of the same role is rejected."""
    keys = {"electrophile": frozenset({flat_key("Brc1ccccc1")})}
    compounds, rejected = bh_library(tmp_path, test_keys=keys)
    assert "Brc1ccccc1" not in set(compounds["smiles"])
    reasons = dict(zip(rejected["container_id"], rejected["reason"], strict=True))
    assert reasons["0"] == "test_substrate"


def test_test_key_under_the_other_role_does_not_count(tmp_path: Path) -> None:
    """Bromobenzene's key listed as a test *amine* leaves bromobenzene (an electrophile) in."""
    keys = {"amine": frozenset({flat_key("Brc1ccccc1")})}
    compounds, rejected = bh_library(tmp_path, test_keys=keys)
    assert "Brc1ccccc1" in set(compounds["smiles"])
    assert "test_substrate" not in set(rejected["reason"])


def test_keys_that_miss_a_role_stop_the_library(tmp_path: Path) -> None:
    """A role left out of test_keys would let its test substrates into the frame silently."""
    inventory = read_inventory(write_inventory(tmp_path / "bh.xlsx", BH_ROWS))
    only_one = {"electrophile": frozenset()}
    with pytest.raises(ValueError, match="test_keys"):
        library_table(inventory, BH_RULE, STD, only_one)


def test_a_test_key_for_a_role_outside_the_class_stops_the_library(
    tmp_path: Path,
) -> None:
    """test_keys must name exactly the class's roles: an extra one is a wrong class, not a spare."""
    inventory = read_inventory(write_inventory(tmp_path / "bh.xlsx", BH_ROWS))
    too_many = {"electrophile": frozenset(), "amine": frozenset(), "acid": frozenset()}
    with pytest.raises(ValueError, match="test_keys"):
        library_table(inventory, BH_RULE, STD, too_many)


def test_the_compounds_table_has_no_in_validation_column(tmp_path: Path) -> None:
    """The validation sets left the pipeline on 2026-12-05; nothing flags a validation substrate."""
    compounds, _ = bh_library(tmp_path)
    assert "in_validation" not in compounds.columns


# --- metal salts in the amide library (survey 4.4, written 2026-12-04) ------------------------
#
# The default substrate policy keeps the largest organic fragment, so lead(II) acetate became acetic
# acid: 48 inventory bottles (45 acid, 3 amine, counted 2026-12-04) played an amide role under the
# identity of another compound, and 2 compounds of 1,037 lose every container. Stripping Na, K and
# Ca is intended and stays (sodium carboxylate -> the acid), so the allowlist in
# configs/standardise.yml holds them; a dropped fragment with any other metal refuses the container
# with the reason ``metal_salt``, and a single fragment is never judged by this rule. The kept-fragment
# rule ("no carbon left", which would also refuse sodium amide) was measured and dropped: it refuses
# 42 containers but no compound loses its last one, so it changes nothing. All SMILES made up by hand.

LEAD_ACETATE = "CC(=O)[O-].CC(=O)[O-].[Pb+2]"
COPPER_ACETATE = "CC(=O)[O-].CC(=O)[O-].[Cu+2]"
TRIMETHYLTIN_BENZYLAMINE = "NCc1ccc([Sn](C)(C)C)cc1"  # one fragment, tin on carbon
BENZYLAMINE = "NCc1ccccc1"


def amide_library_of(
    tmp_path: Path, rows: list[tuple[str, str]], rule=RULE
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The library of several made-up containers; ``container_id`` is the row number."""
    inventory = read_inventory(write_inventory(tmp_path / "rows.xlsx", rows))
    roles = {rule.role_a: frozenset(), rule.role_b: frozenset()}
    return library_table(inventory, rule, STD, roles)


def test_lead_acetate_is_refused_as_a_metal_salt(tmp_path: Path) -> None:
    """Only the lead bottle goes; the benzylamine bottle next to it stays."""
    compounds, rejected = amide_library_of(
        tmp_path, [("amine", BENZYLAMINE), ("lead acetate", LEAD_ACETATE)]
    )
    assert dict(zip(rejected["container_id"], rejected["reason"], strict=True)) == {
        "1": "metal_salt"
    }
    assert list(compounds["smiles"]) == [BENZYLAMINE]


def test_copper_salt_is_refused_as_a_metal_salt(tmp_path: Path) -> None:
    """Copper(II) acetate would otherwise enter the frame as acetic acid."""
    compounds, rejected = amide_library_of(tmp_path, [("Cu(OAc)2", COPPER_ACETATE)])
    assert list(rejected["reason"]) == ["metal_salt"]
    assert len(compounds) == 0


def test_amine_hydrochloride_is_still_a_library_amine(tmp_path: Path) -> None:
    """Benzylamine hydrochloride drops only Cl and H, both allowed: one amine, nothing refused."""
    compounds, rejected = amide_library_of(tmp_path, [("amine HCl", "NCc1ccccc1.Cl")])
    assert len(rejected) == 0
    assert list(compounds["smiles"]) == [BENZYLAMINE]
    assert list(compounds["role"]) == ["amine"]


def test_sodium_benzoate_still_becomes_benzoic_acid(tmp_path: Path) -> None:
    """The case the rule must not break: an alkali carboxylate is the acid, not a refusal."""
    compounds, rejected = amide_library_of(
        tmp_path, [("sodium benzoate", "[Na+].[O-]C(=O)c1ccccc1")]
    )
    assert len(rejected) == 0
    assert list(compounds["smiles"]) == ["O=C(O)c1ccccc1"]
    assert list(compounds["role"]) == ["acid"]


def test_potassium_trifluoroacetate_still_becomes_the_acid(tmp_path: Path) -> None:
    """Potassium and fluorine are both allowed in a dropped fragment."""
    compounds, rejected = amide_library_of(
        tmp_path, [("potassium TFA", "[K+].[O-]C(=O)C(F)(F)F")]
    )
    assert len(rejected) == 0
    assert list(compounds["smiles"]) == ["O=C(O)C(F)(F)F"]
    assert list(compounds["role"]) == ["acid"]


def test_single_fragment_molecule_is_never_a_metal_salt(tmp_path: Path) -> None:
    """A tin-bearing amine in one piece is not a salt, whatever the rest of the pipeline says."""
    _, rejected = amide_library_of(tmp_path, [("stannane", TRIMETHYLTIN_BENZYLAMINE)])
    assert "metal_salt" not in set(rejected["reason"])


def test_metal_salt_container_is_in_the_rejected_table(tmp_path: Path) -> None:
    """The refused container is listed with its reason and licence; its compound is not in the frame."""
    compounds, rejected = amide_library_of(tmp_path, [("lead acetate", LEAD_ACETATE)])
    assert rejected.to_dict(orient="records") == [
        {"container_id": "0", "reason": "metal_salt", "licence": "internal"}
    ]
    assert "CC(=O)O" not in set(compounds["smiles"])


def test_bh_metal_salt_still_refused_as_fragment_ambiguous(tmp_path: Path) -> None:
    """bh-mol-v2 refuses the salt itself; the library rule must not rename that reason."""
    _, rejected = amide_library_of(
        tmp_path, [("lead acetate", LEAD_ACETATE)], rule=BH_RULE
    )
    assert list(rejected["reason"]) == ["fragment_ambiguous"]


# --- anionic reagents in the amide library (rule agreed 2026-12-05, counted the same day) -----
#
# The inventory holds strong bases and organometallics as ion pairs. The substrate policy strips the
# counter-ion and neutralises the rest, so sodium amide becomes ``N`` (a bottle of ammonia) and
# lithium dimethylamide becomes dimethylamine. They are reagents, not substrates, and the library
# refuses them with the reason ``anionic_substrate``: some fragment of the SOURCE SMILES has a net
# negative formal charge that sits on a carbon or a nitrogen. Counted 2026-12-05 on the real inventory
# (10,212 containers, 9,635 with a SMILES): 89 containers; 15 fed the amide frame with 5 compounds
# (dimethylamine, dicyclohexylamine, HMDS, ammonia, DIPA), and each of the 5 still has an honest
# bottle, so 0 of 1,067 compounds lose the frame. BH is not touched: bh-mol-v2 already refuses these
# bottles as ``fragment_ambiguous``. The rule looks at the fragment's NET charge: "any C or N atom
# with a negative charge" refuses 101 containers, the 12 extra being neutral reagents drawn with
# charge separation (isocyanides, azides, diazo compounds). All SMILES written by hand.

SODIUM_AMIDE = "[NH2-].[Na+]"
LITHIUM_DIMETHYLAMIDE = "[Li+].C[N-]C"
LIHMDS = "[Li+].C[Si](C)(C)[N-][Si](C)(C)C"
LDA = "[Li+].CC(C)[N-]C(C)C"
N_BUTYLLITHIUM = "[Li+].CCC[CH2-]"
VINYL_GRIGNARD = "[Mg++].[Br-].C=[CH-]"
POTASSIUM_CYANIDE = "[K+].[C-]#N"
SODIUM_AZIDE = "[Na+].[N-]=N#N"
SODIUM_CYCLOPENTADIENIDE = "c1cc[cH-]c1.[Na+]"
COPPER_CYANIDE = "[Cu+].[C-]#N"
SODIUM_BENZOATE = "O=C([O-])c1ccccc1.[Na+]"
TERT_BUTYL_ISOCYANIDE = "[C-]#[N+]C(C)(C)C"
TOSMIC = "[C-]#[N+]CS(=O)(=O)c1ccc(C)cc1"
ETHYL_ISOCYANOACETATE = "CCOC(=O)C[N+]#[C-]"
TMS_AZIDE = "N#N=N[Si](C)(C)C"
TMS_DIAZOMETHANE = "N#N=C[Si](C)(C)C"
DIMETHYLAMINE = "CNC"


def reasons_of(rejected: pd.DataFrame) -> dict[str, str]:
    """container_id -> reason of the rejected table."""
    return dict(zip(rejected["container_id"], rejected["reason"], strict=True))


def test_sodium_amide_is_refused_not_turned_into_ammonia(tmp_path: Path) -> None:
    """[NH2-].[Na+] would standardise to N, a bottle of ammonia; it must leave the frame."""
    compounds, rejected = amide_library_of(tmp_path, [("sodium amide", SODIUM_AMIDE)])
    assert list(rejected["reason"]) == ["anionic_substrate"]
    assert len(compounds) == 0


def test_lithium_dimethylamide_is_refused_not_turned_into_dimethylamine(
    tmp_path: Path,
) -> None:
    """The bottle is a base; dimethylamine is a substrate, and the two must not share a row."""
    compounds, rejected = amide_library_of(
        tmp_path, [("LiNMe2", LITHIUM_DIMETHYLAMIDE)]
    )
    assert list(rejected["reason"]) == ["anionic_substrate"]
    assert len(compounds) == 0


@pytest.mark.parametrize(
    "smiles",
    [LIHMDS, LDA, N_BUTYLLITHIUM, VINYL_GRIGNARD, POTASSIUM_CYANIDE, SODIUM_AZIDE],
    ids=["lihmds", "lda", "n_butyllithium", "vinyl_grignard", "kcn", "sodium_azide"],
)
def test_strong_bases_and_organometallic_ion_pairs_are_refused(
    tmp_path: Path, smiles: str
) -> None:
    """Silylamide, dialkylamide, carbanion, Grignard, cyanide and azide ion pairs: one reason each."""
    compounds, rejected = amide_library_of(tmp_path, [("reagent", smiles)])
    assert list(rejected["reason"]) == ["anionic_substrate"]
    assert len(compounds) == 0


def test_sodium_benzoate_is_not_an_anionic_substrate(tmp_path: Path) -> None:
    """The charge of a carboxylate is on oxygen: it stays, as benzoic acid (also tested above)."""
    compounds, rejected = amide_library_of(tmp_path, [("benzoate", SODIUM_BENZOATE)])
    assert "anionic_substrate" not in set(rejected["reason"])
    assert list(compounds["smiles"]) == ["O=C(O)c1ccccc1"]


@pytest.mark.parametrize(
    "smiles",
    [
        TERT_BUTYL_ISOCYANIDE,
        TOSMIC,
        ETHYL_ISOCYANOACETATE,
        TMS_AZIDE,
        TMS_DIAZOMETHANE,
    ],
    ids=[
        "tbu_isocyanide",
        "tosmic",
        "isocyanoacetate",
        "tms_azide",
        "tms_diazomethane",
    ],
)
def test_neutral_reagents_drawn_with_charge_separation_are_not_anionic(
    tmp_path: Path, smiles: str
) -> None:
    """Each fragment is net zero ([C-]#[N+], N=[N+]=[N-]), so the reason must not say anionic.

    They still carry no amide role, so they are rejected, but as ``no_role`` and not as a base.
    """
    _, rejected = amide_library_of(tmp_path, [("neutral reagent", smiles)])
    assert "anionic_substrate" not in set(rejected["reason"])
    assert list(rejected["reason"]) == ["no_role"]


def test_copper_cyanide_stays_a_metal_salt(tmp_path: Path) -> None:
    """Cu is outside the droppable list and C#N is an anion: the metal_salt reason wins.

    It is the older reason (48 containers counted 2026-12-04) and names the part of the bottle
    that is plainly not a substrate; the carbanion check runs after it, so those counts stay.
    """
    _, rejected = amide_library_of(tmp_path, [("CuCN", COPPER_CYANIDE)])
    assert list(rejected["reason"]) == ["metal_salt"]


def test_sodium_cyclopentadienide_keeps_its_neutralise_failed_reason(
    tmp_path: Path,
) -> None:
    """The policy cannot neutralise it; its own reason comes before any rule of the library."""
    _, rejected = amide_library_of(tmp_path, [("NaCp", SODIUM_CYCLOPENTADIENIDE)])
    assert list(rejected["reason"]) == ["neutralise_failed"]


def test_bh_ion_pair_keeps_fragment_ambiguous(tmp_path: Path) -> None:
    """bh-mol-v2 refuses the ion pair itself; the library rule must not rename that reason."""
    _, rejected = amide_library_of(
        tmp_path, [("sodium amide", SODIUM_AMIDE)], rule=BH_RULE
    )
    assert list(rejected["reason"]) == ["fragment_ambiguous"]


def test_compound_with_honest_and_refused_bottles_keeps_its_row(
    tmp_path: Path,
) -> None:
    """Dimethylamine keeps its row; only the honest bottle counts, and the name is not 'LiNMe2'.

    Lithium dimethylamide is listed first, so ``name=("name", "first")`` would show it if the
    refused container were still in the group.
    """
    compounds, rejected = amide_library_of(
        tmp_path,
        [
            ("lithium dimethylamide", LITHIUM_DIMETHYLAMIDE),
            ("dimethylamine solution", DIMETHYLAMINE),
            ("dimethylamine", DIMETHYLAMINE),
        ],
    )
    assert list(compounds["smiles"]) == [DIMETHYLAMINE]
    row = compounds.iloc[0]
    assert row["n_containers"] == 2
    assert row["container_ids"] == ["1", "2"]
    assert row["name"] == "dimethylamine solution"
    assert reasons_of(rejected) == {"0": "anionic_substrate"}

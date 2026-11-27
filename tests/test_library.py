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
# No test or validation substrate, for both amide roles (library_table needs both named).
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
    compounds, _ = library_table(inventory, RULE, STD, NO_KEYS, NO_KEYS)
    roles = dict(zip(compounds["smiles"], compounds["role"], strict=True))
    assert roles == {"NCc1ccccc1": "amine", "CC(=O)O": "acid"}
    assert compounds.set_index("smiles").loc["NCc1ccccc1", "n_containers"] == 2


def test_rejected_containers_have_reasons(inventory: pd.DataFrame) -> None:
    """Every container that is not a usable substrate is counted with why."""
    _, rejected = library_table(inventory, RULE, STD, NO_KEYS, NO_KEYS)
    assert sorted(rejected["reason"]) == [
        "both_roles",
        "multiple_groups",
        "neutralise_failed",
        "no_role",
        "no_smiles",
    ]


def test_library_rows_are_internal(inventory: pd.DataFrame) -> None:
    """ADR 004: compounds and rejected containers carry licence 'internal', so write_table guards them."""
    compounds, rejected = library_table(inventory, RULE, STD, NO_KEYS, NO_KEYS)
    assert set(compounds["licence"]) == {"internal"}
    assert set(rejected["licence"]) == {"internal"}


def test_library_compounds_carry_std_version(inventory: pd.DataFrame) -> None:
    """Compounds say which standardisation made their keys (CLAUDE.md section 6)."""
    compounds, _ = library_table(inventory, RULE, STD, NO_KEYS, NO_KEYS)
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
    validation_keys: dict[str, frozenset[str]] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Library of the made-up BH rows."""
    inventory = read_inventory(write_inventory(tmp_path / "bh.xlsx", BH_ROWS))
    empty = {"electrophile": frozenset(), "amine": frozenset()}
    return library_table(
        inventory,
        BH_RULE,
        STD,
        empty | (test_keys or {}),
        empty | (validation_keys or {}),
    )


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
    compounds, _ = library_table(inventory, RULE, STD, NO_KEYS, NO_KEYS)
    assert set(compounds["std_version"]) == {STD.std_version}


def test_amide_library_keeps_proton_carboxylate_as_acid(tmp_path: Path) -> None:
    """The default standardisation accepts [O-]C(=O)...[H+] and gives the acid (rebuild.md point 1)."""
    rows = [
        ("benzoic acid", "OC(=O)c1ccccc1"),
        ("benzoate + H+", "[O-]C(=O)c1ccccc1.[H+]"),
    ]
    inventory = read_inventory(write_inventory(tmp_path / "amide.xlsx", rows))
    compounds, rejected = library_table(inventory, RULE, STD, NO_KEYS, NO_KEYS)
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


def test_validation_substrate_is_flagged_and_kept(tmp_path: Path) -> None:
    """ADR 047 / rebuild.md point 4: in_validation is True for the role's validation keys, nothing is removed."""
    keys = {"amine": frozenset({flat_key("C1COCCN1")})}
    compounds, _ = bh_library(tmp_path, validation_keys=keys)
    flagged = dict(zip(compounds["smiles"], compounds["in_validation"], strict=True))
    assert flagged["C1COCCN1"]
    assert not flagged["Brc1ccccc1"]
    assert not flagged["CN"]


def test_validation_key_under_the_other_role_does_not_flag(tmp_path: Path) -> None:
    """A validation key in the electrophile list does not flag morpholine (an amine)."""
    keys = {"electrophile": frozenset({flat_key("C1COCCN1")})}
    compounds, _ = bh_library(tmp_path, validation_keys=keys)
    assert not compounds["in_validation"].any()


def test_keys_that_miss_a_role_stop_the_library(tmp_path: Path) -> None:
    """A role left out of test_keys would let its test substrates into the frame silently."""
    inventory = read_inventory(write_inventory(tmp_path / "bh.xlsx", BH_ROWS))
    only_one = {"electrophile": frozenset()}
    both = {"electrophile": frozenset(), "amine": frozenset()}
    with pytest.raises(ValueError, match="test_keys"):
        library_table(inventory, BH_RULE, STD, only_one, both)

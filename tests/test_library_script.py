"""Tests for scripts/library.py on a hand-written inventory (real layout) in a tmp root.

Positives keys come from ``<root>/positives/<class>/positives.parquet``, family ``all``. Outputs go
to ``<root>/private/spaces/<class>/<space>.*``. Molecules are made up: benzoic acids, benzylamine,
bromobenzene.
"""

import json
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from library import main as library
from test_library import write_inventory

from platepu.standardise.molecule import load_std_config, standardize

ROOT = Path(__file__).parents[1]
STD = load_std_config(ROOT / "configs" / "standardise.yml")
ROWS = [
    ("benzoic acid", "OC(=O)c1ccccc1"),
    ("4-methylbenzoic acid", "Cc1ccc(C(=O)O)cc1"),
    ("benzylamine", "NCc1ccccc1"),
    ("cyclohexylamine", "NC1CCCCC1"),
    ("4-aminobenzoic acid", "Nc1ccc(C(=O)O)cc1"),
    ("unknown", None),
]
BH_ROWS = [
    ("bromobenzene", "Brc1ccccc1"),
    ("morpholine", "C1COCCN1"),
]


SPACE = ["--space", "library"]


def key(smiles: str) -> str:
    """Flat InChIKey of a made-up substrate."""
    flat = standardize(smiles, "substrate", STD).key_flat
    assert flat is not None
    return flat


def _positives(root: Path, name: str, a: str, b: str) -> None:
    """Literature P of one pair of ``name``."""
    folder = root / "positives" / name
    folder.mkdir(parents=True)
    pd.DataFrame(
        {"family": ["all"], "key_a_flat": [key(a)], "key_b_flat": [key(b)]}
    ).to_parquet(folder / "positives.parquet")


def _setup(root: Path) -> Path:
    """Amide inventory and positives in ``root``."""
    inventory = write_inventory(root / "inv.xlsx", ROWS)
    _positives(root, "amide_coupling", "Cc1ccc(C(=O)O)cc1", "NCc1ccccc1")
    return inventory


def _run(root: Path) -> None:
    """Run the script for the amide class."""
    library(["amide_coupling", str(root / "inv.xlsx"), str(root)] + SPACE)


@pytest.fixture
def run(tmp_path: Path) -> Path:
    """Run for amides: 4-methylbenzoic acid and benzylamine are also literature P."""
    _setup(tmp_path)
    _run(tmp_path)
    return tmp_path / "private" / "spaces" / "amide_coupling"


def _report(folder: Path, name: str = "library") -> dict[str, Any]:
    return json.loads((folder / f"{name}.report.json").read_text(encoding="utf-8"))


def test_run_writes_three_files(run: Path) -> None:
    for name in ("", ".rejected", ".report"):
        suffix = ".json" if name == ".report" else ".parquet"
        assert (run / f"library{name}{suffix}").exists()


def test_library_has_the_usable_untested_compounds(run: Path) -> None:
    compounds = pd.read_parquet(run / "library.parquet")
    assert dict(zip(compounds["smiles"], compounds["role"], strict=True)) == {
        "O=C(O)c1ccccc1": "acid",
        "Cc1ccc(C(=O)O)cc1": "acid",
        "NCc1ccccc1": "amine",
        "NC1CCCCC1": "amine",
    }


def test_both_roles_and_no_smiles_are_rejected_with_reasons(run: Path) -> None:
    rejected = pd.read_parquet(run / "library.rejected.parquet")
    assert dict(zip(rejected["container_id"], rejected["reason"], strict=True)) == {
        "4": "both_roles",
        "5": "no_smiles",
    }


def test_report_rejected_and_positives(run: Path) -> None:
    report = _report(run)
    assert report["rejected"] == {
        "both_roles": 1,
        "no_smiles": 1,
    }
    assert report["in_positives_per_role"] == {"acid": 1, "amine": 1}
    assert report["compounds_per_role"] == {"acid": 2, "amine": 2}
    assert report["configs"]


def test_report_rows_in_equal_rows_out_plus_rejected(run: Path) -> None:
    report = _report(run)
    compounds = pd.read_parquet(run / "library.parquet")
    assert report["containers"] == compounds["n_containers"].sum() + sum(
        report["rejected"].values()
    )


def test_compounds_carry_the_default_std_version(run: Path) -> None:
    compounds = pd.read_parquet(run / "library.parquet")
    assert set(compounds["std_version"]) == {STD.std_version}


def test_missing_positives_file_leaves_no_library_output(tmp_path: Path) -> None:
    _setup(tmp_path)
    (tmp_path / "positives" / "amide_coupling" / "positives.parquet").unlink()
    with pytest.raises(FileNotFoundError):
        _run(tmp_path)
    assert not (tmp_path / "private" / "spaces").exists()


def test_buchwald_hartwig_builds_its_space(tmp_path: Path) -> None:
    """Bromobenzene and morpholine take their BH roles, standardised with the BH version."""
    write_inventory(tmp_path / "inv.xlsx", BH_ROWS)
    _positives(tmp_path, "buchwald_hartwig", "Brc1ccccc1", "C1COCCN1")
    library(["buchwald_hartwig", str(tmp_path / "inv.xlsx"), str(tmp_path)] + SPACE)
    compounds = pd.read_parquet(
        tmp_path / "private" / "spaces" / "buchwald_hartwig" / "library.parquet"
    )
    assert dict(zip(compounds["smiles"], compounds["role"], strict=True)) == {
        "Brc1ccccc1": "electrophile",
        "C1COCCN1": "amine",
    }
    assert set(compounds["std_version"]) == {"bh-mol-v2"}


def test_rejected_containers_are_counted_by_reason(tmp_path: Path) -> None:
    """The amide library report counts metal salts under ``metal_salt``.

    Lead and copper acetate are refused, both of which would otherwise enter the frame as acetic acid;
    sodium benzoate is kept as benzoic acid, so the count is exactly 2 and ``containers`` still
    equals compounds' containers plus rejected.
    """
    rows = [
        ("lead acetate", "CC(=O)[O-].CC(=O)[O-].[Pb+2]"),
        ("copper acetate", "CC(=O)[O-].CC(=O)[O-].[Cu+2]"),
        ("sodium benzoate", "[Na+].[O-]C(=O)c1ccccc1"),
    ]
    inventory = write_inventory(tmp_path / "inv.xlsx", rows)
    positives = tmp_path / "positives" / "amide_coupling"
    positives.mkdir(parents=True)
    pd.DataFrame(
        {"family": ["all"], "key_a_flat": [key("OC(=O)CC")], "key_b_flat": [key("NCC")]}
    ).to_parquet(positives / "positives.parquet")
    library(["amide_coupling", str(inventory), str(tmp_path)] + SPACE)
    report = json.loads(
        (
            tmp_path / "private" / "spaces" / "amide_coupling" / "library.report.json"
        ).read_text(encoding="utf-8")
    )
    assert report["rejected"] == {"metal_salt": 2}
    assert report["compounds_per_role"] == {"acid": 1}


def test_a_missing_space_argument_is_refused(tmp_path: Path) -> None:
    _setup(tmp_path)
    with pytest.raises(SystemExit):
        library(["amide_coupling", str(tmp_path / "inv.xlsx"), str(tmp_path)])
    assert not (tmp_path / "private" / "spaces").exists()


def test_the_space_name_decides_the_file_and_is_in_the_report(tmp_path: Path) -> None:
    """A second laboratory's shelf is a second file in the same class folder."""
    _setup(tmp_path)
    library(
        ["amide_coupling", str(tmp_path / "inv.xlsx"), str(tmp_path)]
        + ["--space", "shelf_two"]
    )
    folder = tmp_path / "private" / "spaces" / "amide_coupling"
    assert (folder / "shelf_two.parquet").exists()
    assert _report(folder, "shelf_two")["space"] == "shelf_two"


def test_a_path_like_space_name_is_refused(tmp_path: Path) -> None:
    _setup(tmp_path)
    with pytest.raises(ValueError, match="space"):
        library(
            ["amide_coupling", str(tmp_path / "inv.xlsx"), str(tmp_path)]
            + ["--space", "../x"]
        )
    assert not (tmp_path / "private" / "spaces").exists()

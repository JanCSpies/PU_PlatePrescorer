"""Tests for stage 5, classify (configs/classes/amide_coupling.yml).

Hand-written mapped reactions cover the cases counted in the data; the fixture rows mapped for real
check the engine on RXNMapper output.
"""

from dataclasses import fields
from pathlib import Path

import classify as classify_script
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import yaml
from rdkit import Chem

from platepu.classify import groups
from platepu.classify.engine import (
    ClassRule,
    classify_table,
    load_class,
    match_reaction,
)
from platepu.classify.groups import group_counts
from platepu.reactions.clean import clean_table, load_pipeline

ROOT = Path(__file__).parents[1]
AMIDE = load_class(ROOT / "configs" / "classes" / "amide_coupling.yml")

ACID_AMINE = (
    "[CH3:1][C:2](=[O:3])O.[NH2:4][CH3:5]>CN(C)C=O>[CH3:1][C:2](=[O:3])[NH:4][CH3:5]"
)
CARBOXYLATE = (
    "[CH3:1][C:2](=[O:3])[O-].[NH2:4][CH3:5]>>[CH3:1][C:2](=[O:3])[NH:4][CH3:5]"
)
AMMONIUM = "[CH3:1][C:2](=[O:3])O.[NH3+:4][CH3:5]>>[CH3:1][C:2](=[O:3])[NH:4][CH3:5]"
SULFONAMIDE = (
    "[CH3:1][C:2](=[O:3])O.[NH2:4][S:5](=[O:6])(=[O:7])[CH3:8]>>"
    "[CH3:1][C:2](=[O:3])[NH:4][S:5](=[O:6])(=[O:7])[CH3:8]"
)
WEINREB = "[CH3:1][C:2](=[O:3])O.[CH3:4][NH:5][O:6][CH3:7]>>[CH3:1][C:2](=[O:3])[N:5]([CH3:4])[O:6][CH3:7]"
ENAMINONE = (
    "[CH3:1][C:2](=[O:3])O.[NH2:4][C:5]([CH3:6])=[CH:7][C:8](=[O:9])[CH3:10]>>"
    "[CH3:1][C:2](=[O:3])[NH:4][C:5]([CH3:6])=[CH:7][C:8](=[O:9])[CH3:10]"
)
HYDRAZIDE = "[CH3:1][C:2](=[O:3])O.[NH2:4][NH2:5]>>[CH3:1][C:2](=[O:3])[NH:4][NH2:5]"
LACTAM = "[NH2:1][CH2:2][CH2:3][CH2:4][C:5](=[O:6])O>>[NH:1]1[CH2:2][CH2:3][CH2:4][C:5]1=[O:6]"


def test_acid_and_amine_get_their_roles() -> None:
    """Role A is the molecule with the carboxyl C, role B the one with the N, both unmapped."""
    assert match_reaction(ACID_AMINE, [AMIDE]) == [("amide_coupling", "CC(=O)O", "CN")]


@pytest.mark.parametrize("rsmi", [CARBOXYLATE, AMMONIUM])
def test_salts_match_before_standardisation(rsmi: str) -> None:
    """Carboxylates and ammonium salts (ORDerly: 1,181 and 196) are the same class."""
    assert [match[0] for match in match_reaction(rsmi, [AMIDE])] == ["amide_coupling"]


@pytest.mark.parametrize("rsmi", [SULFONAMIDE, WEINREB, HYDRAZIDE])
def test_other_n_nucleophiles_are_not_amines(rsmi: str) -> None:
    """Decided 2026-10-09: sulfonamides, hydroxylamines and hydrazines are not amines here."""
    assert match_reaction(rsmi, [AMIDE]) == []


def test_intramolecular_bond_has_no_two_substrates() -> None:
    """A lactam forms its C-N bond inside one molecule: no pair of substrates."""
    assert match_reaction(LACTAM, [AMIDE]) == []


def test_enaminone_is_an_amine() -> None:
    """Vinylogous amides (enaminones) stay in the class: their N-H is an amine N-H."""
    assert [match[0] for match in match_reaction(ENAMINONE, [AMIDE])] == [
        "amide_coupling"
    ]


# --- an N bound to S, P, Si, B or an aromatic N is not an amine (decided 2026-12-09) -------------
# Sulfinamides, sulfenamides, sulfonamides, phosphoramides, silylamines (HMDS), aminoboranes and
# borane-amines, and N-aminoazoles are not amines of the amide class. Counted on the shelf: 7 amines;
# in P: 173 of 134,123 pairs. The acid is acetic acid throughout.


def is_an_amine(smiles: str) -> bool:
    """The amide class's amine pattern matches the molecule."""
    mol = Chem.MolFromSmiles(smiles)
    return mol is not None and mol.HasSubstructMatch(AMIDE.pattern_b)


def test_tert_butylsulfinamide_is_not_an_amine() -> None:
    assert not is_an_amine("CC(C)(C)S(=O)N")


def test_sulfenamide_is_not_an_amine() -> None:
    assert not is_an_amine("CSN")


def test_diethyl_phosphoramidate_is_not_an_amine() -> None:
    assert not is_an_amine("CCOP(=O)(N)OCC")


def test_hmds_is_not_an_amine() -> None:
    assert not is_an_amine("C[Si](C)(C)N[Si](C)(C)C")


@pytest.mark.parametrize(
    "smiles", ["BN", "[BH3-][NH3+]"], ids=["as_written", "as_charged"]
)
def test_borane_ammonia_is_not_an_amine(smiles: str) -> None:
    assert not is_an_amine(smiles)


def test_methylaminoboronic_acid_is_not_an_amine() -> None:
    assert not is_an_amine("CNB(O)O")


def test_n_aminoimidazole_is_not_an_amine() -> None:
    assert not is_an_amine("Nn1ccnc1")


@pytest.mark.parametrize(
    "smiles",
    ["NCc1ccccc1", "C1COCCN1", "Nc1ccccc1", "Nc1nccs1", "CC(=O)C=C(C)N"],
    ids=["benzylamine", "morpholine", "aniline", "2-aminothiazole", "enaminone"],
)
def test_ordinary_amines_are_still_amines(smiles: str) -> None:
    assert is_an_amine(smiles)


def test_class_file_is_read_with_reacting_atoms() -> None:
    """The :1 in each SMARTS marks the reacting atom; the formed bond names two roles."""
    assert isinstance(AMIDE, ClassRule)
    assert (AMIDE.role_a, AMIDE.role_b) == ("acid", "amine")
    assert AMIDE.allowed_dynamic_bonds == (2,)


def test_table_rows_and_reject_reasons() -> None:
    """RXNMapper output: the hand-written amide couplings match, the Suzuki coupling does not."""
    pipeline = load_pipeline(ROOT / "configs" / "clean.yml")
    mapped = pq.read_table(ROOT / "tests" / "data" / "mapped_12rows.parquet")
    # Stages 4 and 5 know a reaction by its hash only; the fixture's record ids name it.
    hash_of = dict(
        zip(
            mapped["record_id"].to_pylist(),
            mapped["rsmi_hash"].to_pylist(),
            strict=True,
        )
    )
    cleaned, _ = clean_table(mapped, pipeline)
    table, rejected = classify_table(cleaned, [AMIDE])
    rows = {row["rsmi_hash"]: row for row in table.to_pylist()}
    assert rows[hash_of["handwritten:0"]]["substrate_a"] == "O=C(O)CCCc1ccccc1"
    assert rows[hash_of["handwritten:0"]]["class"] == "amide_coupling"
    reasons = dict(
        zip(
            rejected["record_id"].to_pylist(),
            rejected["reason"].to_pylist(),
            strict=True,
        )
    )
    assert reasons[hash_of["orderly:669992"]] == "no_class"  # Suzuki
    # Mis-mapped (N bonded to the ketone, not the carboxyl C): not this class from the mapping.
    assert reasons[hash_of["handwritten:6"]] == "no_class"
    assert isinstance(table, pa.Table)


def _cleaned(*rows: tuple[str, str]) -> pa.Table:
    """A stage-4 table of ``(rsmi_hash, clean_rsmi)`` rows with the other columns filled in."""
    return pa.table(
        {
            "rsmi_hash": [rsmi_hash for rsmi_hash, _ in rows],
            "clean_rsmi": [rsmi for _, rsmi in rows],
            "n_reactants": [2] * len(rows),
            "n_products": [1] * len(rows),
            "n_dynamic_bonds": [2] * len(rows),
        }
    )


def test_lactam_is_rejected_as_no_formed_bond() -> None:
    """A bond formed inside one molecule is no formed bond between two substrates."""
    _, rejected = classify_table(_cleaned(("hash-1", LACTAM)), [AMIDE])
    assert rejected.to_pylist() == [{"record_id": "hash-1", "reason": "no_formed_bond"}]


def test_unparsable_molecule_is_rejected_with_reason() -> None:
    """A molecule RDKit cannot read is a rejected row with a reason, not a crash."""
    broken = "[CH3:1][C:2](=[O:3])O.[NH2:4]c1ccc>>[CH3:1][C:2](=[O:3])[NH:4]c1ccc"
    table, rejected = classify_table(
        _cleaned(("hash-1", broken), ("hash-2", ACID_AMINE)), [AMIDE]
    )
    assert rejected.to_pylist() == [{"record_id": "hash-1", "reason": "unparsable"}]
    assert table["rsmi_hash"].to_pylist() == ["hash-2"]


@pytest.mark.parametrize(
    ("acid_smarts", "message"),
    [("[CX3:1](=O", "unparsable SMARTS"), ("[CX3](=O)[OX2H1]", "exactly one atom")],
)
def test_broken_role_smarts_stops_loading(
    tmp_path: Path, acid_smarts: str, message: str
) -> None:
    """A typo or a missing :1 in a class file stops loading instead of matching nothing."""
    path = tmp_path / "broken.yml"
    path.write_text(
        "name: broken\n"
        f"roles:\n  acid:\n    smarts: '{acid_smarts}'\n    leaving_atom: 2\n"
        "  amine:\n    smarts: '[N;!H0:1]'\n    leaving_atom: H\n"
        "formed_bond: [acid, amine]\nallowed_dynamic_bonds: [2]\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match=message):
        load_class(path)


@pytest.mark.parametrize(
    ("smiles", "counts"),
    [
        ("CC(=O)O", (1, 0)),  # acetic acid: one acid, no amine
        ("NCc1ccccc1", (0, 1)),  # benzylamine
        ("OC(=O)CCC(=O)O", (2, 0)),  # succinic acid: two acid groups
        ("NCCC(=O)O", (1, 1)),  # beta-alanine: both roles
    ],
)
def test_group_counts_per_role(smiles: str, counts: tuple[int, int]) -> None:
    """(groups of role A, groups of role B): the one count positives and the library both use."""
    assert group_counts(smiles, AMIDE) == counts


def test_script_without_class_files_stops(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Run outside the repository, the default class folder is empty: stop, do not reject everything."""
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit):
        classify_script.main(["orderly", str(tmp_path)])


def test_the_amide_class_carries_no_subclass_chemistry() -> None:
    """Neither the class YAML nor the rule it loads into holds a subclass of a role (heteroaryl,
    aniline, aliphatic, ...), so nothing a model could see is hidden in the class file."""
    roles = yaml.safe_load(
        (ROOT / "configs" / "classes" / "amide_coupling.yml").read_text(
            encoding="utf-8"
        )
    )["roles"]
    assert all("subclasses" not in role for role in roles.values())
    assert not [field.name for field in fields(AMIDE) if "subclass" in field.name]
    assert not hasattr(groups, "subclass_of")


# --- single_site_role (2026-11-27, docs/design/methods.md) ----------------------------------------

BH = load_class(ROOT / "configs" / "classes" / "buchwald_hartwig.yml")
BH_SITES = {
    "Brc1ccccc1": "electrophile",  # plain aryl bromide
    "C1COCCN1": "amine",  # morpholine, plain secondary amine
    "CN": "amine",  # plain primary amine
    "Nc1ccc(Br)cc1": None,  # haloaniline: one halide and one NH, both roles
    "Brc1ccc(Br)cc1": None,  # dihalide: two electrophile groups
    "NCCN": None,  # diamine: two amine groups
    "Cc1ccccc1": None,  # no group at all
}


@pytest.mark.parametrize(("smiles", "role"), BH_SITES.items())
def test_single_site_role_bh(smiles: str, role: str | None) -> None:
    """Role A for counts (1, 0), role B for (0, 1), nothing otherwise."""
    assert groups.single_site_role(smiles, BH) == role


def test_single_site_role_amide_diacid_is_none() -> None:
    """Succinic acid has two acid groups, so no single site."""
    assert groups.single_site_role("OC(=O)CCC(=O)O", AMIDE) is None
    assert groups.single_site_role("OC(=O)c1ccccc1", AMIDE) == "acid"


def test_group_fails_agrees_with_single_site_role() -> None:
    """Stage 7a (group_fails) and the library (single_site_role) share one rule, per molecule."""
    import pandas as pd

    from platepu.positives.reasons import group_fails

    for smiles, role in BH_SITES.items():
        as_electrophile = pd.DataFrame(
            {"substrate_a": [smiles], "substrate_b": ["C1COCCN1"]}
        )
        as_amine = pd.DataFrame(
            {"substrate_a": ["Brc1ccccc1"], "substrate_b": [smiles]}
        )
        assert bool(group_fails(as_electrophile, BH)[0]) == (role != "electrophile")
        assert bool(group_fails(as_amine, BH)[0]) == (role != "amine")


# --- the acid SMARTS needs a carbon on the acyl carbon (2026-12-09) -------------------------------


@pytest.mark.parametrize(
    ("smiles", "counts"),
    [
        ("O=C([O-])[O-].[Li+].[Li+]", (0, 0)),  # lithium carbonate
        ("OC(=O)O", (0, 0)),  # carbonic acid
        ("OC=O", (0, 0)),  # formic acid
        ("CC(=O)O", (1, 0)),  # acetic acid
        ("OC(=O)c1ccccc1", (1, 0)),  # benzoic acid
        ("CC(=O)[O-]", (1, 0)),  # acetate
        ("OC(=O)C(=O)O", (2, 0)),  # oxalic acid: two groups, each on a carbon
    ],
)
def test_acid_group_needs_a_carbon_on_the_acyl_carbon(
    smiles: str, counts: tuple[int, int]
) -> None:
    assert group_counts(smiles, AMIDE) == counts


def test_lithium_carbonate_is_not_an_acid() -> None:
    assert group_counts("O=C([O-])[O-].[Li+].[Li+]", AMIDE) == (0, 0)


def test_formic_acid_is_not_an_acid() -> None:
    assert group_counts("OC=O", AMIDE) == (0, 0)


def test_acetate_is_still_an_acid() -> None:
    assert group_counts("CC(=O)[O-]", AMIDE) == (1, 0)


# --- leaving_atom: which atom of a role leaves in the reaction ------------------------------------


def _class_with_leaving(
    tmp_path: Path, source: str, role: str, value: object, name: str = "edited.yml"
) -> Path:
    """A copy of a shipped class file whose ``role`` block says ``leaving_atom: value``.

    ``value`` None removes the key. The other role keeps what the shipped file has, so a copy
    of a file without the key is fixed here for the role not under test.
    """
    config = yaml.safe_load((ROOT / "configs" / "classes" / source).read_text())
    given = {"amide_coupling.yml": {"acid": 2, "amine": "H"}}.get(
        source, {"electrophile": 1, "amine": "H"}
    )
    for each, leaving in given.items():
        config["roles"][each]["leaving_atom"] = leaving
    if value is None:
        del config["roles"][role]["leaving_atom"]
    else:
        config["roles"][role]["leaving_atom"] = value
    path = tmp_path / name
    path.write_text(yaml.safe_dump(config))
    return path


def test_amide_class_says_the_oh_oxygen_leaves_the_acid_and_one_h_the_amine() -> None:
    assert (AMIDE.leaving_a, AMIDE.leaving_b) == (2, None)


def test_bh_class_says_the_halogen_leaves_the_electrophile_and_one_h_the_amine() -> (
    None
):
    bh = load_class(ROOT / "configs" / "classes" / "buchwald_hartwig.yml")
    assert (bh.leaving_a, bh.leaving_b) == (1, None)


@pytest.mark.parametrize(
    ("smiles", "is_electrophile"),
    [
        ("Cc1ccc(Br)cc1", True),
        ("Clc1ccccc1", True),
        ("COc1ccc(I)cc1", True),
        ("CC(=O)OI(OC(C)=O)c1ccccc1", False),  # PIDA, an iodine(III) oxidant
        ("O=C(OI(OC(=O)C(F)(F)F)c1ccccc1)C(F)(F)F", False),  # PIFA
        ("Cc1ccc(S(=O)(=O)OI(O)c2ccccc2)cc1", False),  # Koser's reagent
        (
            "CC(=O)OI1(OC(C)=O)(OC(C)=O)OC(=O)c2ccccc21",
            False,
        ),  # Dess-Martin periodinane
        ("O=C([O-])c1ccccc1[I+]c1ccccc1", False),  # a diaryliodonium
    ],
)
def test_a_bh_electrophile_is_an_aryl_halide_not_an_iodine_iii_reagent(
    smiles: str, is_electrophile: bool
) -> None:
    """An aryl halide's halogen has one bond; a hypervalent iodine carries other ligands, which a
    "halide leaves" product would scatter. The exact-product check asks the same."""
    bh = load_class(ROOT / "configs" / "classes" / "buchwald_hartwig.yml")
    mol = Chem.MolFromSmiles(smiles)
    assert mol.HasSubstructMatch(bh.pattern_a) == is_electrophile


def test_class_without_leaving_atom_is_refused(tmp_path: Path) -> None:
    good = _class_with_leaving(tmp_path, "amide_coupling.yml", "acid", 2, "good.yml")
    assert load_class(good).leaving_a == 2
    path = _class_with_leaving(tmp_path, "amide_coupling.yml", "acid", None)
    with pytest.raises(ValueError, match="leaving_atom"):
        load_class(path)


@pytest.mark.parametrize("value", [9, 3, 1, 0, -1, "O", "h"])
def test_leaving_atom_out_of_range_or_the_reacting_atom_or_another_word_is_refused(
    tmp_path: Path, value: object
) -> None:
    """Acid SMARTS has 3 atoms (C, =O, O) with the reacting C at index 0; only 2 and ``H`` are legal.

    Index 1 is the carbonyl oxygen: it sits on the reacting carbon, but by a double bond.
    """
    good = _class_with_leaving(tmp_path, "amide_coupling.yml", "acid", 2, "good.yml")
    assert load_class(good).leaving_a == 2
    path = _class_with_leaving(tmp_path, "amide_coupling.yml", "acid", value)
    with pytest.raises(ValueError, match="leaving_atom"):
        load_class(path)


def test_the_carbonyl_oxygen_cannot_be_the_leaving_atom_of_the_acid(
    tmp_path: Path,
) -> None:
    """The bond that breaks in an amide coupling is C-OH, a single bond; C=O stays."""
    path = _class_with_leaving(tmp_path, "amide_coupling.yml", "acid", 1)
    with pytest.raises(ValueError, match="single-bonded"):
        load_class(path)


def test_an_atom_two_bonds_from_the_reacting_atom_cannot_be_the_leaving_atom(
    tmp_path: Path,
) -> None:
    """A SMARTS N-C-C with the reacting N: the far carbon is not bonded to N, so it cannot leave."""
    config = yaml.safe_load(
        (ROOT / "configs" / "classes" / "amide_coupling.yml").read_text()
    )
    config["roles"]["amine"] = {"smarts": "[N;!H0:1]-[#6]-[#6]", "leaving_atom": 2}
    path = tmp_path / "remote.yml"
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match="single-bonded"):
        load_class(path)

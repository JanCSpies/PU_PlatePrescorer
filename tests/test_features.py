"""Tests for stage F, substrate features (docs/design/modeling.md, "Stage F - features").

Every SMILES is hand-written. Expected Morgan numbers were checked with RDKit (2026-10-22 and
2026-11-02: radius 2, 2,048 bits); the tautomer pair has one InChIKey, checked with RDKit. R is the
reacting atom of the role SMARTS; the one fingerprint block is `morgan_near`, rooted on every atom
within `distance` bonds of R. The other blocks and the hand-written descriptors left stage F on
2026-12-05 and their tests went with them.
"""

from dataclasses import fields, replace
from itertools import pairwise
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

from platepu.classify.engine import load_class
from platepu.classify.groups import reacting_group
from platepu.features.substrate import (
    MAX_COUNT,
    FeatureConfig,
    _morgan,
    load_feature_config,
    substrate_features,
    substrate_table,
)
from platepu.standardise import molecule

ROOT = Path(__file__).parents[1]
RULE = load_class(ROOT / "configs" / "classes" / "amide_coupling.yml")
FEATURES_YML = ROOT / "configs" / "features.yml"
CONFIG = load_feature_config(FEATURES_YML, "amide_coupling")

FORMIC_ACID = "O=CO"
ACETIC_ACID = "CC(=O)O"
PIVALIC_ACID = "CC(C)(C)C(=O)O"
BENZOIC_ACID = "OC(=O)c1ccccc1"
BOC_PROLINE = "CC(C)(C)OC(=O)N1CCC[C@H]1C(=O)O"
TERT_BUTYLAMINE = "CC(C)(C)N"
MORPHOLINE = "C1COCCN1"
ANILINE = "Nc1ccccc1"
SUCCINIC_ACID = "OC(=O)CCC(=O)O"
ETHANOL = "CCO"
L_ALANINE = "C[C@H](N)C(=O)O"
D_ALANINE = "C[C@@H](N)C(=O)O"
# 2-hydroxypyridine-4-carboxylic acid and its pyridone tautomer: one InChIKey, two SMILES.
HYDROXYPYRIDINE_ACID = "O=C(O)c1ccnc(O)c1"
PYRIDONE_ACID = "O=C(O)c1cc[nH]c(=O)c1"
TAUTOMER_KEY = "BXHCJLRTXPHUGH-UHFFFAOYSA-N"
BENZYLAMINE = "NCc1ccccc1"
AMINOPYRIDINE = "Nc1ccccn1"
CHLOROANILINE = "Nc1ccc(Cl)cc1"
METHYLANILINE = "Nc1ccc(C)cc1"
BUTANOIC_ACID = "CCCC(=O)O"
HEXANOIC_ACID = "CCCCCC(=O)O"
FAR = 100  # larger than the diameter of every molecule below


def near(
    smiles: str, role: str, distance: int, config: FeatureConfig = CONFIG
) -> np.ndarray:
    """The morgan_near vector of one substrate at the given distance."""
    config = replace(config, near_distance=distance)
    return substrate_features(smiles, role, RULE, config)["morgan_near"]  # type: ignore[return-value]


def whole_counts(smiles: str) -> np.ndarray:
    """RDKit's whole-molecule count fingerprint (radius 2, 2,048 bits), the default generator."""
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return generator.GetCountFingerprintAsNumPy(Chem.MolFromSmiles(smiles))


def test_feature_config_reads_a_file_with_only_the_morgan_near_block(
    tmp_path: Path,
) -> None:
    """Stage F writes one fingerprint block: a config holding nothing else is a whole config, and
    the settings object has exactly the three near fields."""
    path = tmp_path / "features.yml"
    path.write_text(
        "morgan_near: {radius: 2, n_bits: 2048, distance: {amide_coupling: 5}}\n",
        encoding="utf-8",
    )
    config = load_feature_config(path, "amide_coupling")
    assert (config.near_radius, config.near_bits, config.near_distance) == (2, 2048, 5)
    assert [field.name for field in fields(FeatureConfig)] == [
        "near_radius",
        "near_bits",
        "near_distance",
    ]


def test_diacid_fails_loudly() -> None:
    """Succinic acid has two acid groups, so there is no single reacting atom."""
    with pytest.raises(ValueError):
        substrate_features(SUCCINIC_ACID, "acid", RULE, CONFIG)


def test_no_reacting_atom_fails_loudly() -> None:
    """Ethanol has no carboxyl group."""
    with pytest.raises(ValueError):
        substrate_features(ETHANOL, "acid", RULE, CONFIG)


def test_unparsable_smiles_fails_loudly() -> None:
    """A SMILES RDKit cannot read stops the run."""
    with pytest.raises(ValueError):
        substrate_features("C(=O)(O)(", "acid", RULE, CONFIG)


# --- distance 0: the Morgan environments of the reacting atom R alone (fromAtoms=[R]) -------------
# RDKit sets one bit per radius 0..r for the single root atom. Every expectation below was checked
# with RDKit on 2026-10-22 (radius 2, 2,048 bits).


def centre_bits(smiles: str, role: str, config: FeatureConfig = CONFIG) -> set[int]:
    """The positions set in morgan_near at distance 0."""
    return set(np.flatnonzero(near(smiles, role, 0, config)).tolist())


def test_near_at_distance_zero_sets_one_bit_per_radius() -> None:
    """Rooted at one atom with radius 2: one environment per radius 0, 1, 2, so at most 3 bits.
    Aniline sets exactly 3 (N alone; N with its ipso c; N out to the ortho c's), each count 1."""
    centre = near(ANILINE, "amine", 0)
    assert np.count_nonzero(centre) == 3
    assert int(centre.sum()) == 3


def test_near_at_distance_zero_separates_aniline_from_benzylamine() -> None:
    """N-c(aromatic) against N-C(aliphatic): the radius-1 environment of N already differs.
    Radius 0 (bare NH2) is shared."""
    radius_1 = replace(CONFIG, near_radius=1)
    aniline = centre_bits(ANILINE, "amine", radius_1)
    benzylamine = centre_bits(BENZYLAMINE, "amine", radius_1)
    assert aniline != benzylamine
    assert len(aniline & benzylamine) == 1


def test_near_at_distance_zero_separates_2_aminopyridine_from_aniline() -> None:
    """Both N sit on an aromatic c, so radius 1 agrees (the ring n is two bonds from N); at radius 2
    the ortho atom is n against c and the vectors differ: 3 bits each, 2 shared."""
    radius_1 = replace(CONFIG, near_radius=1)
    assert centre_bits(ANILINE, "amine", radius_1) == centre_bits(
        AMINOPYRIDINE, "amine", radius_1
    )
    aniline = centre_bits(ANILINE, "amine")
    aminopyridine = centre_bits(AMINOPYRIDINE, "amine")
    assert aniline != aminopyridine
    assert len(aniline & aminopyridine) == 2


def test_near_at_distance_zero_ignores_a_remote_substituent() -> None:
    """4-chloro- and 4-methylaniline: the para substituent is four bonds from N and radius 2 never
    reaches it, so the rooted fingerprints are equal. The whole-molecule fingerprint tells them
    apart."""
    assert centre_bits(CHLOROANILINE, "amine") == centre_bits(METHYLANILINE, "amine")
    assert whole_counts(CHLOROANILINE).tolist() != whole_counts(METHYLANILINE).tolist()


def rooted_and_whole_bits(smiles: str, role: str) -> tuple[set[int], set[int]]:
    """Bits of the rooted fingerprint (d = 0) and of the whole-molecule one (default generator)."""
    return centre_bits(smiles, role), set(np.flatnonzero(whole_counts(smiles)).tolist())


def test_near_at_distance_zero_adds_an_environment_the_whole_fingerprint_drops() -> (
    None
):
    """Aniline: the radius-2 environment of the terminal N covers bonds N-c, c-c, c-c, all inside
    the radius-2 environment of the ipso carbon, so RDKit drops it from the whole-molecule
    fingerprint (default includeRedundantEnvironments=False). Rooted at N nothing contains it, so it
    keeps its own bit."""
    rooted, whole = rooted_and_whole_bits(ANILINE, "amine")
    assert len(rooted) == 3
    assert len(rooted - whole) == 1


def test_near_at_distance_zero_is_a_subset_once_redundant_environments_are_kept() -> (
    None
):
    """With includeRedundantEnvironments=True the whole-molecule fingerprint keeps the dropped
    environment, so every rooted bit is also a whole-molecule bit (aniline). Boc-proline: R is the
    carboxyl carbon, not terminal, nothing swallows its environments, and the same holds."""
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeRedundantEnvironments=True
    )
    for smiles, role in ((ANILINE, "amine"), (BOC_PROLINE, "acid")):
        rooted, _ = rooted_and_whole_bits(smiles, role)
        whole = set(
            np.flatnonzero(
                generator.GetCountFingerprintAsNumPy(Chem.MolFromSmiles(smiles))
            ).tolist()
        )
        assert rooted <= whole


def test_near_at_distance_zero_of_a_non_terminal_centre_is_a_subset_by_default() -> (
    None
):
    """Boc-proline: the carboxyl carbon has three neighbours, so no environment of it is contained
    in a neighbour's and the subset already holds with the default generator."""
    rooted, whole = rooted_and_whole_bits(BOC_PROLINE, "acid")
    assert rooted <= whole


def test_near_at_distance_zero_of_an_acid_is_rooted_at_the_carboxyl_carbon() -> None:
    """Butanoic and hexanoic acid: seen from the carboxyl C out to radius 2 both show C(=O)O, a CH2
    and a second CH2 (degree 2); the chain length beyond is invisible, so the rooted fingerprints
    are equal (3 bits) while the whole-molecule fingerprints differ."""
    assert centre_bits(BUTANOIC_ACID, "acid") == centre_bits(HEXANOIC_ACID, "acid")
    assert len(centre_bits(BUTANOIC_ACID, "acid")) == 3
    assert whole_counts(BUTANOIC_ACID).tolist() != whole_counts(HEXANOIC_ACID).tolist()


def test_enantiomers_get_equal_features() -> None:
    """L- and D-alanine: no chirality in the model features (stereo lives in key_stereo)."""
    l_features = substrate_features(L_ALANINE, "acid", RULE, CONFIG)
    d_features = substrate_features(D_ALANINE, "acid", RULE, CONFIG)
    assert l_features["morgan_near"].tolist() == d_features["morgan_near"].tolist()  # type: ignore[attr-defined]
    assert l_features["n_heavy_atoms"] == d_features["n_heavy_atoms"]


# --- the table: one row per key_stereo ---------------------------------------------------------

STD = "std1"


def positives_row(
    key_a: str, smiles_a: str, key_b: str, smiles_b: str, licence: str = "open"
) -> dict[str, str]:
    """One positive pair; the flat key is the stereo key in lower case (made-up, enough here)."""
    return {
        "key_a_stereo": key_a,
        "key_a_flat": key_a.lower(),
        "substrate_a": smiles_a,
        "key_b_stereo": key_b,
        "key_b_flat": key_b.lower(),
        "substrate_b": smiles_b,
        "licence": licence,
        "std_version": STD,
    }


def library_row(
    key: str, smiles: str, role: str, std_version: str = STD
) -> dict[str, str]:
    """One library substrate (licence internal)."""
    return {
        "key_stereo": key,
        "key_flat": key.lower(),
        "smiles": smiles,
        "role": role,
        "licence": "internal",
        "std_version": std_version,
    }


POSITIVES_COLUMNS = list(positives_row("A", "x", "B", "y"))
LIBRARY_COLUMNS = list(library_row("A", "x", "acid"))


def frames(
    positives: list[dict[str, str]], library: list[dict[str, str]]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The two input tables, with their columns even when a list is empty."""
    return (
        pd.DataFrame(positives, columns=POSITIVES_COLUMNS),
        pd.DataFrame(library, columns=LIBRARY_COLUMNS),
    )


def build(
    positives: list[dict[str, str]], library: list[dict[str, str]]
) -> pd.DataFrame:
    """Run the table builder on small hand-made inputs."""
    return substrate_table(*frames(positives, library), RULE, CONFIG)


def test_same_key_in_positives_and_library_gives_one_internal_row() -> None:
    """Acetic acid (key A1) is a positive substrate and a library acid: one row, licence internal."""
    table = build(
        [positives_row("A1", ACETIC_ACID, "N1", "NCc1ccccc1")],
        [library_row("A1", ACETIC_ACID, "acid")],
    )
    row = table[table["key_stereo"] == "A1"]
    assert len(row) == 1
    assert row.iloc[0]["licence"] == "internal"
    assert bool(row.iloc[0]["in_positives"]) and bool(row.iloc[0]["in_space"])
    assert row.iloc[0]["role"] == "acid"
    assert row.iloc[0]["n_heavy_atoms"] == 4


def test_licensed_positive_without_library_is_licensed() -> None:
    """A licensed positive row that is not in the library keeps its licence on the substrate."""
    table = build(
        [positives_row("A1", ACETIC_ACID, "N1", "NCc1ccccc1", licence="licensed")],
        [],
    )
    assert set(table["licence"]) == {"licensed"}


def test_unknown_licence_fails_loudly() -> None:
    """A licence outside internal / licensed / open must stop the run, not be guessed."""
    with pytest.raises(ValueError, match="unknown licence"):
        build(
            [positives_row("A1", ACETIC_ACID, "N1", "NCc1ccccc1", licence="cc_by")],
            [],
        )


def test_tautomer_key_uses_smallest_smiles() -> None:
    """Two SMILES under the key BXHCJLRTXPHUGH-UHFFFAOYSA-N: the row has the smaller string
    (the [nH] pyridone, since 'c' sorts before 'n'), n_smiles 2, and its features."""
    table = build(
        [
            positives_row(TAUTOMER_KEY, HYDROXYPYRIDINE_ACID, "N1", "NCc1ccccc1"),
            positives_row(TAUTOMER_KEY, PYRIDONE_ACID, "N2", "NCC"),
        ],
        [],
    )
    row = table[table["key_stereo"] == TAUTOMER_KEY].iloc[0]
    assert min(HYDROXYPYRIDINE_ACID, PYRIDONE_ACID) == PYRIDONE_ACID
    assert row["smiles"] == PYRIDONE_ACID
    assert row["n_smiles"] == 2
    expected = substrate_features(PYRIDONE_ACID, "acid", RULE, CONFIG)
    assert row["morgan_near"].tolist() == expected["morgan_near"].tolist()  # type: ignore[attr-defined]
    assert row["n_heavy_atoms"] == expected["n_heavy_atoms"]


def test_key_in_both_roles_fails_loudly() -> None:
    """The same key as an acid and as an amine (glycine-like mix-up) stops the run."""
    with pytest.raises(ValueError):
        build([positives_row("K1", ACETIC_ACID, "K1", "NCc1ccccc1")], [])


def test_library_role_outside_the_class_fails_loudly() -> None:
    """A library row with role 'alcohol' is not acid or amine."""
    with pytest.raises(ValueError):
        build(
            [positives_row("A1", ACETIC_ACID, "N1", "NCc1ccccc1")],
            [library_row("X1", ETHANOL, "alcohol")],
        )


def test_mixed_std_version_fails_loudly() -> None:
    """One library row from another standardisation version stops the run."""
    with pytest.raises(ValueError):
        build(
            [positives_row("A1", ACETIC_ACID, "N1", "NCc1ccccc1")],
            [library_row("A2", BENZOIC_ACID, "acid", std_version="std0")],
        )


def noncommercial_row(licence: str = "noncommercial") -> dict[str, str]:
    """A positive pair whose source is noncommercial, as the Chemlex rows were (ADR 009)."""
    return positives_row("A9", PIVALIC_ACID, "N9", ANILINE, licence=licence)


def test_positive_licence_is_read_not_stamped() -> None:
    """A key seen only in a noncommercial positive row takes that licence from the column; the same
    row labelled "open" stays open: the column decides, not the code (ADR 009 item 5)."""
    noncommercial = build([noncommercial_row()], [])
    labelled_open = build([noncommercial_row(licence="open")], [])
    assert set(noncommercial["licence"]) == {"noncommercial"}
    assert set(labelled_open["licence"]) == {"open"}


def test_key_in_space_and_noncommercial_positive_is_internal() -> None:
    """Strictest wins: an inventory acid (internal) that a noncommercial pair also holds comes out
    internal."""
    table = build([noncommercial_row()], [library_row("A9", PIVALIC_ACID, "acid")])
    assert table.loc[table["key_stereo"] == "A9", "licence"].iloc[0] == "internal"


def test_key_in_open_and_noncommercial_positives_is_noncommercial() -> None:
    """An open pair and a noncommercial pair share the acid A9: the substrate row takes the stricter
    one, so it cannot be published as open."""
    table = build(
        [
            positives_row("A9", PIVALIC_ACID, "N1", "NCc1ccccc1"),
            noncommercial_row(),
        ],
        [],
    )
    assert table.loc[table["key_stereo"] == "A9", "licence"].iloc[0] == "noncommercial"


def test_positives_without_a_licence_column_fail_loudly() -> None:
    """The code never stamps a missing licence open: a table without the column is an error."""
    positives, library = frames([noncommercial_row()], [])
    with pytest.raises((KeyError, ValueError), match="licence"):
        substrate_table(positives.drop(columns=["licence"]), library, RULE, CONFIG)


def test_two_smiles_for_one_stereo_key_take_the_smallest_across_positives_and_library() -> (
    None
):
    """One key, two strings, one from each input: the row keeps the lexicographically smallest.

    Measured 2026-12-05 on the stage F tables: of the validation keys that P or the library also
    holds (amide 123, BH 58), none carried a second distinct SMILES, so removing the validation
    input changed no representative SMILES; the rule stays, and this pins it.
    """
    for positives_smiles, library_smiles in (
        (HYDROXYPYRIDINE_ACID, PYRIDONE_ACID),
        (PYRIDONE_ACID, HYDROXYPYRIDINE_ACID),
    ):
        table = build(
            [positives_row(TAUTOMER_KEY, positives_smiles, "N1", "NCc1ccccc1")],
            [library_row(TAUTOMER_KEY, library_smiles, "acid")],
        )
        row = table[table["key_stereo"] == TAUTOMER_KEY].iloc[0]
        assert row["smiles"] == min(HYDROXYPYRIDINE_ACID, PYRIDONE_ACID)
        assert row["n_smiles"] == 2
        assert bool(row["in_positives"]) and bool(row["in_space"])


def test_the_two_sources_are_positives_and_space() -> None:
    from platepu.features.substrate import SOURCES

    assert SOURCES == ("positives", "space")


def test_the_table_has_no_in_validation_column() -> None:
    """The validation sets left the pipeline on 2026-12-05: the sources are positives and a space."""
    table = build([positives_row("A1", ACETIC_ACID, "N1", "NCc1ccccc1")], [])
    assert "in_validation" not in table.columns


def plain(table: pd.DataFrame) -> pd.DataFrame:
    """Morgan arrays as lists so that two tables can be compared with pandas."""
    return table.assign(
        morgan_near=table["morgan_near"].map(lambda counts: counts.tolist()),
    )


def test_table_is_sorted_and_repeatable() -> None:
    """Rows are sorted by (role, key_stereo), and reversed input rows give the same table."""
    positives = [
        positives_row("A2", BENZOIC_ACID, "N2", ANILINE),
        positives_row("A1", ACETIC_ACID, "N1", "NCc1ccccc1"),
    ]
    first = build(positives, [library_row("N3", MORPHOLINE, "amine")])
    second = build(positives[::-1], [library_row("N3", MORPHOLINE, "amine")])
    assert list(zip(first["role"], first["key_stereo"], strict=True)) == [
        ("acid", "A1"),
        ("acid", "A2"),
        ("amine", "N1"),
        ("amine", "N2"),
        ("amine", "N3"),
    ]
    pd.testing.assert_frame_equal(plain(first), plain(second))


def test_table_columns() -> None:
    """The columns of the design table."""
    table = build([positives_row("A1", ACETIC_ACID, "N1", "NCc1ccccc1")], [])
    assert set(table.columns) == {
        "key_stereo",
        "key_flat",
        "role",
        "smiles",
        "n_smiles",
        "std_version",
        "licence",
        "in_positives",
        "in_space",
        "n_heavy_atoms",
        "morgan_near",
    }


# --- morgan_near: the Morgan environments rooted on every atom within `distance` bonds of R --------
# ADR 030 (2026-11-02). The column name carries no number on purpose: the distance is chosen per
# reaction class by a label-free rule (d = 5 for amide coupling, 4 for
# Buchwald-Hartwig, ADR 050) and lives in configs/features.yml,
# so a name like `morgan_d6` would lie for a class that selects d = 3. `distance: 0` is the
# block of the first section. Expected values were checked with RDKit on 2026-11-02 (radius 2, 2,048 bits);
# that fromAtoms=[every atom] equals the unrestricted call was checked on ten molecules the same day.
ETHYLAMINE = "CCN"
NEAR_FIXTURES = (
    (FORMIC_ACID, "acid"),
    (ACETIC_ACID, "acid"),
    (PIVALIC_ACID, "acid"),
    (BENZOIC_ACID, "acid"),
    (BOC_PROLINE, "acid"),
    (L_ALANINE, "acid"),
    (HEXANOIC_ACID, "acid"),
    (TERT_BUTYLAMINE, "amine"),
    (MORPHOLINE, "amine"),
    (ANILINE, "amine"),
    (BENZYLAMINE, "amine"),
    (AMINOPYRIDINE, "amine"),
    (CHLOROANILINE, "amine"),
    (ETHYLAMINE, "amine"),
)
NEAR_YAML = "morgan_near: {%s}\n"
NEAR_MAP = "radius: 2, n_bits: 2048, distance: %s"


@pytest.mark.parametrize(
    ("class_name", "distance"), [("amide_coupling", 5), ("buchwald_hartwig", 4)]
)
def test_feature_config_reads_the_near_block_per_class(
    class_name: str, distance: int
) -> None:
    """configs/features.yml, morgan_near: radius 2, 2,048 bits; distance 5 for amide coupling and
    4 for Buchwald-Hartwig (ADR 050, the ADR 030 rule on the rebuilt libraries)."""
    config = load_feature_config(FEATURES_YML, class_name)
    assert (config.near_radius, config.near_bits, config.near_distance) == (
        2,
        2048,
        distance,
    )


def test_class_without_a_distance_stops_naming_file_and_class(tmp_path: Path) -> None:
    """No default distance: a class missing from the map stops stage F (ADR 050, item 1)."""
    path = tmp_path / "features.yml"
    path.write_text(NEAR_YAML % NEAR_MAP % "{amide_coupling: 5}", encoding="utf-8")
    with pytest.raises(ValueError, match=r"features\.yml") as error:
        load_feature_config(path, "buchwald_hartwig")
    assert "buchwald_hartwig" in str(error.value)


def test_near_vector_is_a_uint8_array_of_the_configured_width() -> None:
    vector = substrate_features(ANILINE, "amine", RULE, CONFIG)["morgan_near"]
    assert isinstance(vector, np.ndarray)
    assert vector.dtype == np.uint8
    assert vector.shape == (2048,)


@pytest.mark.parametrize(("smiles", "role"), NEAR_FIXTURES)
def test_near_at_distance_zero_is_rdkit_rooted_on_the_reacting_atom(
    smiles: str, role: str
) -> None:
    """The boundary of the ladder: the only root is R, so the vector is RDKit's count fingerprint
    with fromAtoms=[R] (R found by the same class rule)."""
    mol = Chem.MolFromSmiles(smiles)
    _, centre = reacting_group(mol, role, RULE)
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    rooted = generator.GetCountFingerprintAsNumPy(mol, fromAtoms=[centre])
    assert near(smiles, role, 0).tolist() == rooted.tolist()


@pytest.mark.parametrize(("smiles", "role"), NEAR_FIXTURES)
def test_near_beyond_the_diameter_equals_the_whole_molecule_fingerprint(
    smiles: str, role: str
) -> None:
    """With every atom a root the count is the whole-molecule one, redundant-environment rule
    included (RDKit's fromAtoms=[all atoms] and the unrestricted call agree, checked 2026-11-02)."""
    assert near(smiles, role, FAR).tolist() == whole_counts(smiles).tolist()


def test_ethylamine_grows_with_the_distance_atom_by_atom() -> None:
    """CCN, atoms CH3 (0), CH2 (1), N (2); R = N. Distance from R: N 0, CH2 1, CH3 2.
    d = 0, roots {N}: N at radius 0, 1, 2 gives 3 bits. d = 1, roots {N, CH2}: CH2 adds radius 0
    and 1 (two new bits); N's radius-2 environment (all three atoms) is now contained in CH2's
    and RDKit drops it, so 3 + 2 - 1 = 4 bits. d = 2, roots {N, CH2, CH3}: CH3 adds its radius 0
    and 1 and the whole-molecule environments, 6 bits, the whole-molecule count. Bits 3, 4, 6
    (RDKit, 2026-11-02): the number of set bits grows with the distance."""
    sizes = [int(np.count_nonzero(near(ETHYLAMINE, "amine", d))) for d in (0, 1, 2)]
    assert sizes == [3, 4, 6]
    assert sizes[0] <= sizes[1] <= sizes[2] and sizes[0] < sizes[2]


def test_near_loses_the_radius_two_bit_of_a_terminal_centre_at_the_first_step() -> None:
    """FINDING (2026-11-02): containment fails exactly at d = 0 -> 1, because RDKit drops an
    environment whose bonds lie inside another recorded environment, and the neighbour that becomes
    a root at d = 1 swallows the radius-2 environment of R (ethylamine: bit 317 is set at d = 0 and
    gone at d = 1). The docstring of `_morgan` records the same quirk. Exactly one bit is
    lost, and it is the d = 0 bit for R's own radius-2 environment."""
    at_zero = set(np.flatnonzero(near(ETHYLAMINE, "amine", 0)).tolist())
    at_one = set(np.flatnonzero(near(ETHYLAMINE, "amine", 1)).tolist())
    assert len(at_zero - at_one) == 1
    assert len(at_zero & at_one) == 2


@pytest.mark.parametrize(("smiles", "role"), NEAR_FIXTURES)
def test_near_only_gains_bits_and_counts_from_distance_one_on(
    smiles: str, role: str
) -> None:
    """Monotone containment for d1 < d2 with d1 >= 1: a root set that grows cannot lose an
    environment, so every bit set at d1 is set at d2 with a count that is no smaller. d1 = 0 is
    excluded on purpose, see the test above (7 of the 14 fixtures lose the bit, checked 2026-11-02)."""
    ladder = [near(smiles, role, d).astype(int) for d in (1, 2, 3, 4, 6, 8, FAR)]
    for smaller, larger in pairwise(ladder):
        assert (smaller <= larger).all()


def test_long_chain_overflowing_uint8_fails_loudly() -> None:
    """The ceiling stays 255 and the dtype uint8. A C300 chain acid has one Morgan bit counted 299
    times (checked with RDKit), above 255, and fails loudly once the distance reaches all of it;
    the dtype is not widened to make it pass. Since 2026-12-05 `morgan_near` is the only
    fingerprint `substrate_features` computes, so this call can only raise from its own guard."""
    assert MAX_COUNT == 255
    assert near("C" * 20 + "C(=O)O", "acid", 400).dtype == np.uint8
    with pytest.raises(ValueError, match="does not fit uint8"):
        near("C" * 300 + "C(=O)O", "acid", 400)


def test_near_distinct_vectors_never_fall_as_the_distance_grows() -> None:
    """ADR 030's rule counts the share of uniquely resolved substrates per d; that only makes sense
    if the number of distinct count vectors is non-decreasing in d. Seven amines: the three
    n-alkylamines and the two para-substituted anilines are told apart only far from N."""
    amines = [
        "CCN",
        "CCCN",
        "CCCCN",
        ANILINE,
        BENZYLAMINE,
        CHLOROANILINE,
        METHYLANILINE,
    ]
    distinct = [
        len({near(smiles, "amine", d).tobytes() for smiles in amines})
        for d in (0, 1, 2, 3, 4, 5, 6, FAR)
    ]
    assert distinct == sorted(distinct)
    assert distinct[0] < distinct[-1]
    assert distinct[-1] == len(amines)


@pytest.mark.parametrize("distance", [0, 3, 6])
def test_near_config_accepts_a_non_negative_integer_distance(
    tmp_path: Path, distance: int
) -> None:
    path = tmp_path / "features.yml"
    path.write_text(
        NEAR_YAML % NEAR_MAP % f"{{amide_coupling: {distance}}}", encoding="utf-8"
    )
    assert load_feature_config(path, "amide_coupling").near_distance == distance


@pytest.mark.parametrize(
    "entry",
    [
        "radius: 2, n_bits: 2048",
        "radius: 2, n_bits: 2048, distance: {amide_coupling: -1}",
        "radius: 2, n_bits: 2048, distance: {amide_coupling: 2.5}",
        "radius: 2, n_bits: 2048, distance: {amide_coupling: far}",
        "radius: 2, n_bits: 2048, distance: {amide_coupling: true}",
        "radius: 2, n_bits: 2048, distance: 6",
    ],
    ids=["missing", "negative", "fractional", "word", "bool", "old_single_number"],
)
def test_near_config_with_a_bad_distance_names_the_file(
    tmp_path: Path, entry: str
) -> None:
    path = tmp_path / "features.yml"
    path.write_text(NEAR_YAML % entry, encoding="utf-8")
    with pytest.raises(ValueError, match="features.yml"):
        load_feature_config(path, "amide_coupling")


def test_table_carries_the_near_column_and_it_matches_the_substrate_features() -> None:
    table = build([positives_row("A1", ACETIC_ACID, "N1", ANILINE)], [])
    expected = substrate_features(ANILINE, "amine", RULE, CONFIG)["morgan_near"]
    row = table.loc[table["key_stereo"] == "N1", "morgan_near"].iloc[0]
    assert row.tolist() == expected.tolist()  # type: ignore[attr-defined]


def test_morgan_refuses_an_empty_list_of_roots() -> None:
    """``_morgan`` is private and this case is unreachable through the public API (``_within``
    always contains the reaction centre); it is pinned so that it stays unreachable.

    RDKit reads ``fromAtoms=[]`` as the whole molecule: on ethylamine the rooted and the unrooted
    count fingerprints are equal bit for bit (verified 2026-11-02). So ``roots=[]`` would quietly
    return the whole molecule where the docstring promises the environments centred on those atoms.
    The first assert shows RDKit's behaviour, so a future RDKit that changes it is noticed here.
    """
    mol = Chem.MolFromSmiles(ETHYLAMINE)
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    assert (
        generator.GetCountFingerprintAsNumPy(mol, fromAtoms=[]).tolist()
        == generator.GetCountFingerprintAsNumPy(mol).tolist()
    )
    with pytest.raises(ValueError, match="roots"):
        _morgan(mol, ETHYLAMINE, 2, 2048, roots=[])


# Stage U reads sizes from P with the same function stage F uses (docs/design/modeling.md, "Stage U
# at full scale", item 2). Counts are by hand: benzoic acid 6 ring C + C + 2 O = 9, aniline 6 + N = 7.


@pytest.mark.parametrize(
    ("smiles", "n_heavy"),
    [(BENZOIC_ACID, 9), (ANILINE, 7), (ETHANOL, 3), (BOC_PROLINE, 15), ("[H][H]", 0)],
)
def test_heavy_atom_count_counts_atoms_other_than_hydrogen(
    smiles: str, n_heavy: int
) -> None:
    assert molecule.heavy_atom_count(smiles) == n_heavy


def test_heavy_atom_count_refuses_an_unparsable_smiles() -> None:
    with pytest.raises(ValueError):
        molecule.heavy_atom_count("not a smiles")


@pytest.mark.parametrize(
    ("smiles", "role"),
    [
        (BENZOIC_ACID, "acid"),
        (BOC_PROLINE, "acid"),
        (PYRIDONE_ACID, "acid"),
        (ANILINE, "amine"),
        (MORPHOLINE, "amine"),
    ],
)
def test_stage_f_n_heavy_atoms_equals_heavy_atom_count(smiles: str, role: str) -> None:
    features = substrate_features(smiles, role, RULE, CONFIG)
    assert features["n_heavy_atoms"] == molecule.heavy_atom_count(smiles)

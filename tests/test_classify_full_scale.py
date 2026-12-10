"""Tests for stage 5 at full scale, the chemistry side (docs/design/methods.md).

Rule of 2026-11-23: a dative bond (``->``) contains the field
delimiter ``>`` (16,169 rows of the corpus hold one) and must not split the reaction; the BH graph
check lives in ``classify/`` and is recorded as ``graph_status``. All SMILES are hand-written and
were run through RDKit and ``_graph_match`` on 2026-11-23; no corpus data.
"""

from pathlib import Path

import pyarrow as pa
import pytest
import yaml
from rdkit import Chem

from platepu.classify.engine import (
    CLASSIFIED_SCHEMA,
    classify_table,
    load_class,
    match_reaction,
)
from platepu.classify.graph import product_graph_status
from platepu.classify.matching import ClassRule
from platepu.ingest.record import reaction_fields, split_reaction_smiles
from platepu.standardise.molecule import load_std_config
from platepu.standardise.table import standardise_table

ROOT = Path(__file__).parents[1]
AMIDE_YAML = ROOT / "configs" / "classes" / "amide_coupling.yml"
BH_YAML = ROOT / "configs" / "classes" / "buchwald_hartwig.yml"
AMIDE = load_class(AMIDE_YAML)
BH = load_class(BH_YAML)

# Bromobenzene + methylamine -> N-methylaniline.
BH_CLEAN = (
    "[c:1]1([Br:7])[cH:2][cH:3][cH:4][cH:5][cH:6]1.[CH3:8][NH2:9]>>"
    "[c:1]1([NH:9][CH3:8])[cH:2][cH:3][cH:4][cH:5][cH:6]1"
)
# 4-bromoanisole + methylamine -> 4-(methylamino)phenol: the product lost its methyl ("changed
# extra group"), so it is not the aryl bromide with Br replaced by N.
BH_DEMETHYLATED = (
    "[c:1]1([Br:7])[cH:2][cH:3][c:4]([O:10][CH3:11])[cH:5][cH:6]1.[CH3:8][NH2:9]>>"
    "[c:1]1([NH:9][CH3:8])[cH:2][cH:3][c:4]([OH:10])[cH:5][cH:6]1"
)
# 1,3-dibromobenzene + methylamine -> 3-bromo-N-methylaniline: a second bromide stays, which the
# graph check allows (the YAML says the check fixes the site).
BH_SECOND_BROMIDE_KEPT = (
    "[c:1]1([Br:7])[cH:2][cH:3][cH:4][c:5]([Br:10])[cH:6]1.[CH3:8][NH2:9]>>"
    "[c:1]1([NH:9][CH3:8])[cH:2][cH:3][cH:4][c:5]([Br:10])[cH:6]1"
)
# 1,3-dibromobenzene + ethylenediamine closing both C-N bonds: two reacting sites in one product.
BH_TWO_SITES = (
    "[c:1]1([Br:7])[cH:2][cH:3][cH:4][c:5]([Br:10])[cH:6]1.[NH2:8][CH2:9][CH2:11][NH2:12]>>"
    "[c:1]1([NH:8][CH2:9][CH2:11][NH:12]2)[cH:2][cH:3][cH:4][c:5]2[cH:6]1"
)
# 2-bromobenzoic acid + ethylenediamine -> tetrahydro-1,4-benzodiazepin-5-one: an amide bond and
# an aryl C-N bond in one reaction, so both classes match.
BOTH_CLASSES = (
    "[c:1]1([Br:7])[cH:2][cH:3][cH:4][cH:5][c:6]1[C:13](=[O:14])[OH:15]."
    "[NH2:8][CH2:9][CH2:11][NH2:12]>>"
    "[c:1]1([NH:8][CH2:9][CH2:11][NH:12]2)[cH:2][cH:3][cH:4][cH:5][c:6]1[C:13]2=[O:14]"
)
# Acetic acid + methylamine, the amide case of tests/test_classify.py.
AMIDE_ONLY = "[CH3:1][C:2](=[O:3])O.[NH2:4][CH3:5]>>[CH3:1][C:2](=[O:3])[NH:4][CH3:5]"

# Trimethylphosphine -> Pd: a dative bond, written with the character ">" inside the agent field.
DATIVE_AGENT = "CP(C)C->[Pd]"
BH_WITH_PD_COMPLEX = BH_CLEAN.replace(">>", f">{DATIVE_AGENT}>")
# 2-bromopyridine bound to Pd through N: the dative bond sits in the reactant field.
BH_DATIVE_REACTANT = (
    "[c:1]1([Br:7])[cH:2][cH:3][cH:4][cH:5][n:6]1->[Pd].[CH3:8][NH2:9]>>"
    "[c:1]1([NH:9][CH3:8])[cH:2][cH:3][cH:4][cH:5][n:6]1"
)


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


def _bh_yaml(tmp_path: Path, flag: bool | None) -> Path:
    """A copy of the BH class file whose ``exact_product_check`` is set to ``flag``, or absent for None."""
    config = yaml.safe_load(BH_YAML.read_text())
    config.pop("exact_product_check", None)
    if flag is not None:
        config["exact_product_check"] = flag
    path = tmp_path / f"bh_{flag}.yml"
    path.write_text(yaml.safe_dump(config))
    return path


def _bh_with_check(tmp_path: Path) -> Path:
    """The BH class file with the graph check switched on, whatever the real file says."""
    return _bh_yaml(tmp_path, True)


# --- One reaction splitter (ingest/record.py) -------------------------------------------------


def test_reaction_fields_splits_a_plain_reaction() -> None:
    """Three fields; the empty agent field of ``A.B>>C`` stays an empty string."""
    assert reaction_fields("CC(=O)O.CN>>CNC(C)=O") == ("CC(=O)O.CN", "", "CNC(C)=O")


def test_dative_bond_in_a_reagent_does_not_split_the_reaction() -> None:
    """``CP(C)C->[Pd]`` holds a ">" that is not a field delimiter; the agent field stays whole."""
    assert reaction_fields(f"CC(=O)O.CN>{DATIVE_AGENT}>CNC(C)=O") == (
        "CC(=O)O.CN",
        DATIVE_AGENT,
        "CNC(C)=O",
    )


def test_dative_bond_in_a_reactant_does_not_split_the_reaction() -> None:
    """The dative bond may also sit in the reactant field."""
    assert reaction_fields("c1ccccn1->[Pd].CN>>CNc1ccccn1") == (
        "c1ccccn1->[Pd].CN",
        "",
        "CNc1ccccn1",
    )


@pytest.mark.parametrize("rsmi", ["CC>>CC>CC", "CC>CC", "CC"])
def test_reaction_with_four_fields_raises(rsmi: str) -> None:
    """Anything but exactly three fields is a ValueError, never a guess."""
    with pytest.raises(ValueError):
        reaction_fields(rsmi)


def test_split_reaction_smiles_accepts_a_dative_agent() -> None:
    """Stage 1 reads a dative agent as one agent, not as "malformed reaction smiles"."""
    assert split_reaction_smiles(f"CC(=O)O.CN>{DATIVE_AGENT}>CNC(C)=O") == (
        ("CC(=O)O", "CN"),
        (DATIVE_AGENT,),
        ("CNC(C)=O",),
    )


@pytest.mark.parametrize("rsmi", ["CC>>CC>CC", "CC>CC"])
def test_split_reaction_smiles_still_rejects_bad_strings(rsmi: str) -> None:
    """A string that is not three fields gives stage 1's reason, "malformed reaction smiles"."""
    assert split_reaction_smiles(rsmi) == "malformed reaction smiles"


# --- Dative bonds through stage 5 and 6 --------------------------------------------------------


def test_dative_pd_complex_reagent_with_a_valid_bh_reaction_classifies_as_bh() -> None:
    """The 586 dative BH rows of the full run: the Pd complex is a reagent, the chemistry is BH."""
    table, rejected = classify_table(_cleaned(("hash-1", BH_WITH_PD_COMPLEX)), [BH])
    assert rejected.num_rows == 0
    assert table["class"].to_pylist() == ["buchwald_hartwig"]
    assert table["substrate_b"].to_pylist() == ["CN"]


def test_dative_bond_in_a_reactant_is_parsed_by_the_engine() -> None:
    """A reactant with a dative bond is read, not rejected as unparsable, and still matches BH."""
    assert [match[0] for match in match_reaction(BH_DATIVE_REACTANT, [BH])] == [
        "buchwald_hartwig"
    ]


def test_standardise_table_reads_a_dative_row() -> None:
    """Stage 6 splits ``clean_rsmi`` too; a dative reagent must not crash it."""
    classified = pa.table(
        {
            "rsmi_hash": ["hash-1"],
            "class": ["buchwald_hartwig"],
            "substrate_a": ["Brc1ccccc1"],
            "substrate_b": ["CN"],
            "n_reactants": [2],
            "n_products": [1],
            "n_dynamic_bonds": [2],
            "clean_rsmi": [f"Brc1ccccc1.CN>{DATIVE_AGENT}>CNc1ccccc1"],
            "graph_status": ["exact"],
        }
    )
    table, rejected = standardise_table(
        classified,
        load_std_config(ROOT / "configs" / "standardise.yml"),
        {BH.name: BH},
    )
    assert rejected.num_rows == 0
    assert table["substrate_a"].to_pylist() == ["Brc1ccccc1"]
    assert table["product"].to_pylist() == ["CNc1ccccc1"]


def test_classify_four_field_string_raises() -> None:
    """A reaction that is not three fields (e.g. a stray ">") stops the stage with a ValueError."""
    with pytest.raises(ValueError):
        classify_table(_cleaned(("hash-1", "CC>>CC>CC")), [AMIDE])


# --- Identity columns --------------------------------------------------------------------------


def test_stage_5_is_keyed_by_the_hash_alone() -> None:
    """No record_id, no licence column: below stage 3 a reaction is its hash."""
    assert CLASSIFIED_SCHEMA.names == [
        "rsmi_hash",
        "class",
        "substrate_a",
        "substrate_b",
        "n_reactants",
        "n_products",
        "n_dynamic_bonds",
        "clean_rsmi",
        "graph_status",
    ]


def test_hash_only_table_keys_matches_and_rejects_by_the_hash() -> None:
    """A reject's record_id is the hash (as in stage 4)."""
    cleaned = pa.table(
        {
            "rsmi_hash": ["hash-amide", "hash-lactam"],
            "clean_rsmi": [
                AMIDE_ONLY,
                (
                    "[NH2:1][CH2:2][CH2:3][CH2:4][C:5](=[O:6])O>>"
                    "[NH:1]1[CH2:2][CH2:3][CH2:4][C:5]1=[O:6]"
                ),
            ],
            "n_reactants": [2, 1],
            "n_products": [1, 1],
            "n_dynamic_bonds": [2, 2],
        }
    )
    table, rejected = classify_table(cleaned, [AMIDE])
    assert table.schema.names == CLASSIFIED_SCHEMA.names
    assert table["rsmi_hash"].to_pylist() == ["hash-amide"]
    assert rejected.to_pylist() == [
        {"record_id": "hash-lactam", "reason": "no_formed_bond"}
    ]


# --- The BH graph check (classify/graph.py) ----------------------------------------------------


def test_class_file_flag_exact_product_check_defaults_to_off() -> None:
    """The amide YAML does not set it."""
    assert AMIDE.exact_product_check is False


def test_exact_product_check_is_read_from_the_yaml(tmp_path: Path) -> None:
    """``exact_product_check: true`` in a class file reaches the rule."""
    assert load_class(_bh_with_check(tmp_path)).exact_product_check is True


def test_class_file_without_the_key_has_the_check_off(tmp_path: Path) -> None:
    """A YAML that lacks ``exact_product_check`` reads as False, so the helper above really switches it on."""
    assert load_class(_bh_yaml(tmp_path, None)).exact_product_check is False


def test_real_bh_yaml_switches_the_graph_check_on() -> None:
    """The BH class sets ``exact_product_check: true`` (2026-11-23)."""
    assert BH.exact_product_check is True


def test_aryl_bromide_and_amine_with_a_clean_product_is_confirmed() -> None:
    """Br replaced by N, nothing else changed: the expected product equals the given one."""
    assert product_graph_status(BH_CLEAN, BH) == "confirmed"


def test_second_bromide_that_stays_is_still_confirmed() -> None:
    """Dibromobenzene aminated once: the site is fixed by the product, so the check passes."""
    assert product_graph_status(BH_SECOND_BROMIDE_KEPT, BH) == "confirmed"


def test_product_with_a_changed_extra_group_is_not_confirmed() -> None:
    """Anisole lost its methyl in the product: not the expected N-for-Br product."""
    assert (
        product_graph_status(BH_DEMETHYLATED, BH) == "product_inconsistent_or_ambiguous"
    )


def test_diamine_closing_two_bonds_is_not_confirmed() -> None:
    """Two reacting sites in one product: the single-bond expected product does not equal it."""
    assert product_graph_status(BH_TWO_SITES, BH) == "product_inconsistent_or_ambiguous"


def test_amide_reaction_is_outside_bh() -> None:
    """A reaction with no BH match has the reason ``outside_bh_v1``."""
    assert product_graph_status(AMIDE_ONLY, BH) == "outside_bh_v1"


def test_three_reactants_are_an_unsupported_component_count() -> None:
    """The check reads one aryl halide and one amine only."""
    three = (
        "[c:1]1([Br:7])[cH:2][cH:3][cH:4][cH:5][cH:6]1.[CH3:8][NH2:9].[CH3:10][NH2:11]>>"
        "[c:1]1([NH:9][CH3:8])[cH:2][cH:3][cH:4][cH:5][cH:6]1"
    )
    assert product_graph_status(three, BH) == "unsupported_component_count"


def test_repeated_atom_map_number_is_an_invalid_atom_mapping() -> None:
    """Two reactant atoms with the map number 7."""
    repeated = BH_CLEAN.replace("[CH3:8]", "[CH3:7]", 1)
    assert product_graph_status(repeated, BH) == "invalid_atom_mapping"


def test_bh_row_is_confirmed_in_the_table(tmp_path: Path) -> None:
    """The table carries the check's answer for a BH row."""
    bh_checked = load_class(_bh_with_check(tmp_path))
    table, _ = classify_table(_cleaned(("hash-1", BH_CLEAN)), [bh_checked])
    assert table["graph_status"].to_pylist() == ["confirmed"]


def test_bh_row_with_a_changed_extra_group_is_kept_with_its_reason(
    tmp_path: Path,
) -> None:
    """Stage 5 rejects nothing on the graph check (stage 7 decides): the row stays."""
    bh_checked = load_class(_bh_with_check(tmp_path))
    table, rejected = classify_table(
        _cleaned(("hash-1", BH_DEMETHYLATED)), [bh_checked]
    )
    assert rejected.num_rows == 0
    assert table["class"].to_pylist() == ["buchwald_hartwig"]
    assert table["graph_status"].to_pylist() == ["product_inconsistent_or_ambiguous"]


def test_acetamide_row_is_confirmed_at_the_formed_bond() -> None:
    """The amide class checks C-C(=O)-N at the formed bond, so a plain amide is ``confirmed``."""
    table, _ = classify_table(_cleaned(("hash-1", AMIDE_ONLY)), [AMIDE])
    assert table["graph_status"].to_pylist() == ["confirmed"]


def test_reaction_in_both_classes_keeps_both_rows_each_with_its_own_graph_status(
    tmp_path: Path,
) -> None:
    """2-bromobenzoic acid + ethylenediamine: amide row confirmed (lactam C-C(=O)-N), BH row has the BH reason."""
    bh_checked = load_class(_bh_with_check(tmp_path))
    table, rejected = classify_table(
        _cleaned(("hash-1", BOTH_CLASSES)), [AMIDE, bh_checked]
    )
    assert rejected.num_rows == 0
    assert {row["class"]: row["graph_status"] for row in table.to_pylist()} == {
        "amide_coupling": "confirmed",
        "buchwald_hartwig": "product_inconsistent_or_ambiguous",
    }


# --- The amide check at the formed bond (docs/design/methods.md) ----------------------------------
# Hand-written mapped reactions; each parses in RDKit and each is classified as amide_coupling,
# so a failure below is about graph_status only.

AMIDE_PATTERN = "[#6][#6X3:1](=O)[#7:2]"
# Acetic acid + benzylamine -> N-benzylacetamide.
BENZYL_ACETAMIDE = (
    "[CH3:1][C:2](=[O:3])[OH:6].[NH2:4][CH2:5][c:7]1[cH:8][cH:9][cH:10][cH:11][cH:12]1>>"
    "[CH3:1][C:2](=[O:3])[NH:4][CH2:5][c:7]1[cH:8][cH:9][cH:10][cH:11][cH:12]1"
)
# Formic acid + methylamine -> N-methylformamide: the acyl carbon has no carbon neighbour.
FORMAMIDE = "[CH:1](=[O:3])[OH:6].[NH2:4][CH3:5]>>[CH:1](=[O:3])[NH:4][CH3:5]"
# Carbamic acid + methylamine -> N-methylurea: the acyl carbon carries N, not C.
UREA = "[NH2:1][C:2](=[O:3])[OH:6].[NH2:4][CH3:5]>>[NH2:1][C:2](=[O:3])[NH:4][CH3:5]"
# Methyl hydrogen carbonate + methylamine -> methyl N-methylcarbamate: the acyl carbon carries O.
CARBAMATE = (
    "[CH3:1][O:2][C:3](=[O:4])[OH:7].[NH2:5][CH3:6]>>"
    "[CH3:1][O:2][C:3](=[O:4])[NH:5][CH3:6]"
)
# Acetic acid + 2-aminothiazole, product drawn as the imino tautomer CC(=O)N=c1sccn1 (N has two
# neighbours, so it is not X3).
THIAZOLE_IMINO_TAUTOMER = (
    "[CH3:1][C:2](=[O:3])[OH:6].[NH2:4][c:5]1[s:7][cH:8][cH:9][n:10]1>>"
    "[CH3:1][C:2](=[O:3])[N:4]=[c:5]1[s:7][cH:8][cH:9][nH:10]1"
)
# Acetic acid + glycine N-methylamide, wrongly drawn as a hemiaminal: the acyl carbon became sp3,
# but the product still holds a real amide (C7(=O)N9) elsewhere.
HEMIAMINAL_WITH_AMIDE_ELSEWHERE = (
    "[CH3:1][C:2](=[O:3])[OH:6].[NH2:4][CH2:5][C:7](=[O:8])[NH:9][CH3:10]>>"
    "[CH3:1][CH:2]([OH:3])[NH:4][CH2:5][C:7](=[O:8])[NH:9][CH3:10]"
)


def _amide_graph_status(rsmi: str, rule: ClassRule = AMIDE) -> list[str]:
    """``graph_status`` of every row ``classify_table`` writes for one reaction."""
    table, _ = classify_table(_cleaned(("hash-1", rsmi)), [rule])
    return table["graph_status"].to_pylist()


def _amide_yaml(tmp_path: Path, **changes: object) -> Path:
    """A copy of the amide class file with keys set (or removed when the value is None)."""
    config = yaml.safe_load(AMIDE_YAML.read_text())
    for key, value in changes.items():
        if value is None:
            config.pop(key, None)
        else:
            config[key] = value
    path = tmp_path / "amide_changed.yml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_shipped_amide_yaml_has_the_formed_bond_pattern() -> None:
    """Stage 5 reads the required SMARTS from the class YAML."""
    config = yaml.safe_load(AMIDE_YAML.read_text())
    assert config["formed_bond_smarts"] == AMIDE_PATTERN
    assert AMIDE.formed_bond_smarts is not None


def test_acetic_acid_and_benzylamine_give_a_confirmed_amide() -> None:
    """C-C(=O)-N at the formed bond: the pattern matches there."""
    assert _amide_graph_status(BENZYL_ACETAMIDE) == ["confirmed"]


def _classes_of(rsmi: str) -> tuple[list[str], list[str]]:
    """(the classes of the rows written, the reasons of the rows rejected) for one reaction."""
    table, rejected = classify_table(_cleaned(("hash-1", rsmi)), [AMIDE])
    return table["class"].to_pylist(), [row["reason"] for row in rejected.to_pylist()]


def test_formic_acid_and_amine_are_no_amide_class_at_all() -> None:
    """The acyl carbon needs a carbon neighbour, so formic acid has no acid role."""
    assert _classes_of(FORMAMIDE) == ([], ["no_class"])


def test_carbamic_acid_and_amine_are_no_amide_class_at_all() -> None:
    """The acyl carbon carries N, not C: carbamic acid has no acid role."""
    assert _classes_of(UREA) == ([], ["no_class"])


def test_carbonic_monoester_and_amine_are_no_amide_class_at_all() -> None:
    """The acyl carbon carries O, not C: a carbonic monoester has no acid role."""
    assert _classes_of(CARBAMATE) == ([], ["no_class"])


def test_aminothiazole_imino_tautomer_is_still_confirmed() -> None:
    """P2 marks the nitrogen as ``[#7]`` with no X3, so the N=c tautomer of an acylated 2-aminothiazole passes."""
    assert _amide_graph_status(THIAZOLE_IMINO_TAUTOMER) == ["confirmed"]


def test_hemiaminal_with_an_amide_elsewhere_is_anchored_at_the_formed_bond() -> None:
    """The product holds an amide, but not at the formed bond (sp3 acyl carbon): not confirmed."""
    assert _amide_graph_status(HEMIAMINAL_WITH_AMIDE_ELSEWHERE) == [
        "formed_bond_not_amide"
    ]


# --- A C-C bond that changes order is not this reaction (decided 2026-12-09) -------------------
# Mapped by hand. After the formed-bond pattern, every C-C bond present in a reactant and in the
# product whose order differs (and is aromatic on neither side) makes the status
# ``carbon_bond_order_changed``: the drawn acid and the drawn amide disagree about the carbon
# skeleton, which is a wrong record, not a tautomer. Heteroatom bond changes and aromatic
# perception are not counted.

# Propanoic acid + methylamine -> N-methylacrylamide: the C1-C2 single bond became double.
PROPANOIC_TO_ACRYLAMIDE = (
    "[CH3:1][CH2:2][C:3](=[O:4])[OH:5].[NH2:6][CH3:7]>>"
    "[CH2:1]=[CH:2][C:3](=[O:4])[NH:6][CH3:7]"
)
# Cinnamic acid + methylamine -> N-methyl-3-phenylpropanamide: the C7=C8 bond became single.
CINNAMIC_TO_SATURATED = (
    "[cH:1]1[cH:2][cH:3][cH:4][cH:5][c:6]1[CH:7]=[CH:8][C:9](=[O:10])[OH:11]."
    "[NH2:12][CH3:13]>>"
    "[cH:1]1[cH:2][cH:3][cH:4][cH:5][c:6]1[CH2:7][CH2:8][C:9](=[O:10])[NH:12][CH3:13]"
)
# 6-Hydroxynicotinic acid + methylamine, the product drawn as the pyridone: C-O single became
# double and the ring N gained the H (heteroatom changes); the ring carbons stay aromatic.
HYDROXYPYRIDINE_TO_PYRIDONE = (
    "[OH:1][c:2]1[cH:3][cH:4][c:5]([C:6](=[O:7])[OH:8])[cH:9][n:10]1.[NH2:11][CH3:12]>>"
    "[O:1]=[c:2]1[cH:3][cH:4][c:5]([C:6](=[O:7])[NH:11][CH3:12])[cH:9][nH:10]1"
)
# Benzoic acid written as a Kekule structure, product aromatic: the same ring, drawn two ways.
KEKULE_ACID_AROMATIC_AMIDE = (
    "[CH:1]1=[CH:2][CH:3]=[C:4]([C:5](=[O:6])[OH:7])[CH:8]=[CH:9]1.[NH2:10][CH3:11]>>"
    "[cH:1]1[cH:2][cH:3][c:4]([C:5](=[O:6])[NH:10][CH3:11])[cH:8][cH:9]1"
)


# A C-C order change flags the record only when the product's hydrogens do not add up too: the
# mapped atoms of the product carry exactly one hydrogen fewer than in the reactants (the N-H that
# leaves). A tautomer drawn two ways keeps every hydrogen; a wrong record is off by more.
# Propanoic acid -> acrylamide: 3 hydrogens lost; cinnamic acid -> saturated amide: -1 (gained).

# Acetoacetic acid drawn as its enol, product as the keto amide: C2=C4 became C2-C4, but only the
# amine's N-H is lost (the enol OH moves to C4).
ACETOACETIC_ENOL_TO_KETO_AMIDE = (
    "[CH3:1][C:2]([OH:3])=[CH:4][C:5](=[O:6])[OH:7].[NH2:8][CH3:9]>>"
    "[CH3:1][C:2](=[O:3])[CH2:4][C:5](=[O:6])[NH:8][CH3:9]"
)
# 3-Aminocrotonic acid (an enamine) whose product is drawn as the imine: C2=C4 became C2-C4 and the
# hydrogen moved from N3 to C4.
ENAMINE_TO_IMINE_AMIDE = (
    "[CH3:1][C:2]([NH2:3])=[CH:4][C:5](=[O:6])[OH:7].[NH2:8][CH3:9]>>"
    "[CH3:1][C:2](=[NH:3])[CH2:4][C:5](=[O:6])[NH:8][CH3:9]"
)
# 1,4-Cyclohexadiene-1-carboxylic acid whose product is a benzamide (an oxidation, 3 hydrogens more
# lost than the N-H): its ring C-C bonds go from single/double to aromatic.
DIHYDRO_RING_TO_AROMATIC_AMIDE = (
    "[CH2:1]1[CH:2]=[C:3]([C:4](=[O:5])[OH:6])[CH2:7][CH:8]=[CH:9]1.[NH2:10][CH3:11]>>"
    "[cH:1]1[cH:2][c:3]([C:4](=[O:5])[NH:10][CH3:11])[cH:7][cH:8][cH:9]1"
)
# Propanoic acid -> acrylamide with the two alkyl carbons unmapped: their bond is not looked at.
UNMAPPED_CARBONS_CHANGE_ORDER = (
    "[CH3][CH2][C:3](=[O:4])[OH:5].[NH2:6][CH3:7]>>[CH2]=[CH][C:3](=[O:4])[NH:6][CH3:7]"
)


def test_acetoacetic_acid_drawn_as_enol_with_a_keto_amide_is_confirmed() -> None:
    """A C-C order change that is a tautomer, not a wrong record."""
    assert _amide_graph_status(ACETOACETIC_ENOL_TO_KETO_AMIDE) == ["confirmed"]


def test_an_enamine_drawn_as_its_imine_is_confirmed() -> None:
    assert _amide_graph_status(ENAMINE_TO_IMINE_AMIDE) == ["confirmed"]


def test_a_dihydro_ring_drawn_aromatic_in_the_product_is_confirmed() -> None:
    """Needs the aromatic clause: the ring bonds go from single or double to aromatic and 3
    hydrogens are lost, so without skipping aromatic bonds this would flip to
    ``carbon_bond_order_changed``."""
    assert _amide_graph_status(DIHYDRO_RING_TO_AROMATIC_AMIDE) == ["confirmed"]


def test_unmapped_carbons_are_not_judged() -> None:
    assert _amide_graph_status(UNMAPPED_CARBONS_CHANGE_ORDER) == ["confirmed"]


def test_propanoic_acid_giving_an_acrylamide_is_not_confirmed() -> None:
    assert _amide_graph_status(PROPANOIC_TO_ACRYLAMIDE) == ["carbon_bond_order_changed"]


def test_cinnamic_acid_giving_a_saturated_amide_is_not_confirmed() -> None:
    assert _amide_graph_status(CINNAMIC_TO_SATURATED) == ["carbon_bond_order_changed"]


def test_hydroxypyridine_drawn_as_pyridone_in_the_product_is_confirmed() -> None:
    assert _amide_graph_status(HYDROXYPYRIDINE_TO_PYRIDONE) == ["confirmed"]


def test_kekule_vs_aromatic_drawing_is_confirmed() -> None:
    assert _amide_graph_status(KEKULE_ACID_AROMATIC_AMIDE) == ["confirmed"]


def test_amide_row_in_the_table_is_confirmed_with_the_shipped_yaml() -> None:
    """Through ``classify_table`` and the shipped class file, no helper rule involved."""
    table, _ = classify_table(_cleaned(("hash-1", BENZYL_ACETAMIDE)), [AMIDE])
    assert table["graph_status"].to_pylist() == ["confirmed"]


def test_formed_bond_pattern_with_one_marked_atom_stops_the_load(
    tmp_path: Path,
) -> None:
    """Only ``:1`` is marked; the pattern needs both reacting atoms."""
    path = _amide_yaml(tmp_path, formed_bond_smarts="[#6][#6X3:1](=O)[#7]")
    with pytest.raises(ValueError):
        load_class(path)


def test_formed_bond_pattern_with_unbonded_marked_atoms_stops_the_load(
    tmp_path: Path,
) -> None:
    """Both atoms are marked but sit in two fragments, so they are not the formed bond."""
    path = _amide_yaml(tmp_path, formed_bond_smarts="[#6][#6X3:1](=O).[#7:2]")
    with pytest.raises(ValueError):
        load_class(path)


def test_class_with_pattern_and_exact_product_check_stops_the_load(
    tmp_path: Path,
) -> None:
    """Two product checks for one class is ambiguous: the load stops."""
    path = _amide_yaml(tmp_path, exact_product_check=True)
    with pytest.raises(ValueError):
        load_class(path)


def test_class_with_neither_product_check_is_not_checked(tmp_path: Path) -> None:
    """No ``formed_bond_smarts`` and no ``exact_product_check``: ``not_checked``."""
    rule = load_class(_amide_yaml(tmp_path, formed_bond_smarts=None))
    assert _amide_graph_status(BENZYL_ACETAMIDE, rule) == ["not_checked"]


def test_bh_class_keeps_the_exact_product_check_and_no_pattern() -> None:
    """BH has the exact product check and no pattern: its rows go through ``product_graph_status``."""
    assert BH.exact_product_check is True
    assert yaml.safe_load(BH_YAML.read_text()).get("formed_bond_smarts") is None
    table, _ = classify_table(_cleaned(("hash-1", BH_CLEAN)), [BH])
    assert table["graph_status"].to_pylist() == ["confirmed"]


# --- Edge cases of the formed-bond check -------------------------------------------------------

# Acetic acid + methylamine -> N-methylacetamide, the product written once with the new N first and
# once with the acyl group first; the pattern must find the reacting N whichever end comes first.
AMIDE_NEW_N_FIRST = (
    "[CH3:1][C:2](=[O:3])[OH:6].[NH2:4][CH3:5]>>[CH3:5][NH:4][C:2](=[O:3])[CH3:1]"
)
AMIDE_ACYL_FIRST = (
    "[CH3:1][C:2](=[O:3])[OH:6].[NH2:4][CH3:5]>>[CH3:1][C:2](=[O:3])[NH:4][CH3:5]"
)
# The product repeats map number 2 (acetate + methylamine): one atom of the
# reactants cannot be two atoms of the product.
DUPLICATE_MAP_IN_PRODUCT = (
    "[CH3:1][C:2](=[O:3])[OH:6].[NH2:4][CH3:5]>>"
    "[CH3:1][CH:2]([OH:3])[N:4]([CH3:5])[C:2](=O)C"
)
DUPLICATE_MAP_IN_REACTANTS = (
    "[CH3:1][C:2](=[O:3])[OH:6].[NH2:4][CH3:4]>>[CH3:1][C:2](=[O:3])[NH:4][CH3:5]"
)
# Acetic acid + formic acid + ethylenediamine -> N-acetyl-N'-formyl-ethylenediamine. Formic acid
# has no acid role, so only the acetyl bond is a class match.
ACETYL_AND_FORMYL_ON_ONE_DIAMINE = (
    "[CH3:1][C:2](=[O:3])[OH:4].[CH:5](=[O:6])[OH:7].[NH2:8][CH2:9][CH2:10][NH2:11]>>"
    "[CH3:1][C:2](=[O:3])[NH:8][CH2:9][CH2:10][NH:11][CH:5]=[O:6]"
)
# 1,024 unrelated amide-like fragments in the product, all before the real amide.
MANY_MATCHES_BEFORE_THE_TARGET = (
    "[CH3:1][C:2](=[O:3])[OH:6].[NH2:4][CH3:5]>>"
    + "CC(=O)N=C." * 1024
    + "[CH3:1][C:2](=[O:3])[NH:4][CH3:5]"
)


@pytest.mark.parametrize("product_order", [AMIDE_NEW_N_FIRST, AMIDE_ACYL_FIRST])
def test_amide_is_confirmed_whichever_end_the_product_writes_first(
    product_order: str,
) -> None:
    """The reacting N is found whether the product SMILES starts at the amine or at the acyl group."""
    assert _amide_graph_status(product_order) == ["confirmed"]


# A formed-bond pattern that fits N-methylacetamide two ways round: C-N-C reads the acyl carbon
# then the N-methyl carbon, or the reverse. Test-only (the shipped pattern is not symmetric); it
# stands in for the urea case N-C(=O)-N, which was removed from the class (carbamic acid is
# no acid). Checked 2026-12-09: RDKit finds 2 embeddings with uniquify=False, 1 by default.
SYMMETRIC_C_N_C = "[#6:1][#7:2][#6]"


def test_the_symmetric_pattern_has_two_embeddings_in_n_methylacetamide() -> None:
    """The premise: a default (uniquified) search would keep one of them, which may be the wrong one."""
    pattern = Chem.MolFromSmarts(SYMMETRIC_C_N_C)
    product = Chem.MolFromSmiles("CNC(C)=O")
    assert len(product.GetSubstructMatches(pattern, uniquify=False)) == 2
    assert len(product.GetSubstructMatches(pattern)) == 1


@pytest.mark.parametrize("product_order", [AMIDE_NEW_N_FIRST, AMIDE_ACYL_FIRST])
def test_symmetric_pattern_is_confirmed_whichever_end_the_product_writes_first(
    tmp_path: Path, product_order: str
) -> None:
    """With the N-methyl written first the one uniquified embedding would start at the methyl C,
    not the acyl C; only the competing embeddings let the acyl C be ``:1`` in both orders."""
    rule = load_class(_amide_yaml(tmp_path, formed_bond_smarts=SYMMETRIC_C_N_C))
    assert _amide_graph_status(product_order, rule) == ["confirmed"]


@pytest.mark.parametrize("rsmi", [DUPLICATE_MAP_IN_PRODUCT, DUPLICATE_MAP_IN_REACTANTS])
def test_repeated_atom_map_number_gives_invalid_atom_mapping_for_amide(
    rsmi: str,
) -> None:
    """The name BH uses; a repeated map is never read as a confirmed amide."""
    assert _amide_graph_status(rsmi) == ["invalid_atom_mapping"]


def test_acetyl_and_formyl_on_one_diamine_give_one_confirmed_row() -> None:
    """Per (reaction, class): the acetyl bond is the one real amide; the formyl is no acid."""
    table, _ = classify_table(
        _cleaned(("hash-1", ACETYL_AND_FORMYL_ON_ONE_DIAMINE)), [AMIDE]
    )
    assert table["graph_status"].to_pylist() == ["confirmed"]


def test_target_after_a_thousand_other_matches_is_still_confirmed() -> None:
    """The real amide sits behind 1,024 other matches of the pattern; a match cap must not hide it."""
    assert _amide_graph_status(MANY_MATCHES_BEFORE_THE_TARGET) == ["confirmed"]


def test_formed_bond_pattern_null_in_the_yaml_stops_the_load(tmp_path: Path) -> None:
    """``formed_bond_smarts: null`` is a mistake, not "no check"; leave the key out for that."""
    path = tmp_path / "amide_null.yml"
    config = yaml.safe_load(AMIDE_YAML.read_text())
    config["formed_bond_smarts"] = None
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError):
        load_class(path)


def test_formed_bond_pattern_with_a_third_marked_atom_stops_the_load(
    tmp_path: Path,
) -> None:
    """Exactly ``:1`` and ``:2`` may be marked."""
    path = _amide_yaml(tmp_path, formed_bond_smarts="[#6:3][#6X3:1](=O)[#7:2]")
    with pytest.raises(ValueError):
        load_class(path)

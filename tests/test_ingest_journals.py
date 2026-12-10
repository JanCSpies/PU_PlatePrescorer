"""Tests for ingest/journals.py, the SI-gma reader (decided 2026-12-09).

Cases are hand-written resolved.json files in the SI-gma layout (reactions -> steps ->
participants / products); no real SI-gma row is used. The rule is the 2026-11-18 step gate with
one change: every SMILES is split on '.' into fragments, as the other adapters do
(record.split_reaction_smiles), and the shared stages handle salts; a '.' in the product no
longer rejects the step (stage 7a refuses n_products != 1 for positives). A participant labelled
reagent, catalyst or additive is never a second substrate. Malformed structure raises TypeError.
"""

import hashlib
import json
import logging
from pathlib import Path

import pandas as pd
import pytest

from platepu.ingest import journals
from platepu.ingest.journals import (
    FILES_PER_PART,
    SOURCE,
    document_id,
    iter_journals,
    manifest_rows,
    numeric_percent,
)
from platepu.ingest.record import RejectedRow, fragments

SPRINGER_PATH = Path(
    "/x/springer/nature_chemistry_since_2000/10.1038_s41557-020-0001-2/si/"
    "foo_u001.pathway_x_split.resolved.json"
)
ACS_PATH = Path(
    "/x/acs/org_lett_since_2000/out/ol400542b_usi_u001/"
    "ol400542b_usi_u001.pathway_x_split.resolved.json"
)
ACS_SOURCE_PDF = "/data/acs/10.1021_ol400542b/ol400542b_si_001.pdf"

BROMOBENZENE_SMILES = "Brc1ccccc1"
METHYLAMINE_SMILES = "CN"
METHYLAMINE_HCL_SMILES = "CN.Cl"
N_METHYLANILINE_SMILES = "CNc1ccccc1"
N_METHYLANILINE_HCL_SMILES = "CNc1ccccc1.Cl"
PD_ACETATE_SMILES = "CC(=O)O[Pd]OC(C)=O"
TRIETHYLAMINE_SMILES = "CCN(CC)CC"
TOLUENE_SMILES = "Cc1ccccc1"
FORMIC_ACID_SMILES = "OC=O"
DOC = "10.1/abc|doc_u001"


def step(
    reactants=(BROMOBENZENE_SMILES, METHYLAMINE_SMILES),
    extras=(),
    product_smiles=N_METHYLANILINE_SMILES,
    yield_value=70,
    yield_unit="%",
):
    """A step; `extras` are (role, smiles) pairs after the reactants."""
    participants = [{"role": "reactant", "smiles": smiles} for smiles in reactants]
    participants += [{"role": role, "smiles": smiles} for role, smiles in extras]
    product = {
        "smiles": product_smiles,
        "yield_value": yield_value,
        "yield_unit": yield_unit,
    }
    return {"participants": participants, "products": [product]}


def write_resolved(folder: Path, name: str, steps: list[dict]) -> Path:
    path = folder / f"{name}.pathway_x.resolved.json"
    path.write_text(json.dumps({"reactions": [{"id": "1", "steps": steps}]}))
    return path


def write_manifest(tmp_path: Path, rows: list[dict]) -> Path:
    manifest = tmp_path / "manifest.parquet"
    pd.DataFrame(rows).to_parquet(manifest)
    return manifest


def manifest_row(path: Path, document: str, has_reactions: bool = True) -> dict:
    digest = (
        hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "0" * 64
    )
    return {
        "document_id": document,
        "path": str(path),
        "artifact_sha256": digest,
        "has_reactions": has_reactions,
    }


def read_one_step(tmp_path: Path, one_step: dict):
    """Read a file holding one step; return its (records, rejected)."""
    path = write_resolved(tmp_path, "doc_u001", [one_step])
    manifest = write_manifest(tmp_path, [manifest_row(path, DOC)])
    (part,) = list(iter_journals(manifest))
    return part


def test_journals_source_name() -> None:
    assert SOURCE == "journals"


def test_springer_doi_comes_from_the_folder_name() -> None:
    assert document_id(SPRINGER_PATH, None) == "10.1038/s41557-020-0001-2|foo_u001"


def test_acs_doi_comes_from_the_source_pdf_parent() -> None:
    assert (
        document_id(ACS_PATH, ACS_SOURCE_PDF) == "10.1021/ol400542b|ol400542b_usi_u001"
    )


def test_path_without_doi_fails_loudly() -> None:
    with pytest.raises(ValueError):
        document_id(ACS_PATH, "/data/acs/no_doi_here/si.pdf")


def test_manifest_skips_superseded_copies(tmp_path: Path) -> None:
    kept = tmp_path / "10.1038_s41557-020-0001-2"
    old = tmp_path / "superseded" / "10.1038_s41557-020-0002-3"
    kept.mkdir()
    old.mkdir(parents=True)
    kept_path = write_resolved(kept, "foo_u001", [step()])
    old_path = write_resolved(old, "bar_u001", [step()])
    rows = manifest_rows([kept_path, old_path])
    assert [row["path"] for row in rows] == [str(kept_path)]


def test_manifest_row_describes_the_file(tmp_path: Path) -> None:
    folder = tmp_path / "10.1038_s41557-020-0001-2"
    folder.mkdir()
    path = write_resolved(folder, "foo_u001", [step()])
    (row,) = manifest_rows([path])
    assert row == {
        "document_id": "10.1038/s41557-020-0001-2|foo_u001",
        "path": str(path),
        "artifact_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "has_reactions": True,
    }


def test_file_without_reactions_list_has_reactions_false(tmp_path: Path) -> None:
    folder = tmp_path / "10.1021_ol400542b"
    folder.mkdir()
    path = folder / "ol400542b_usi_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"error": "extraction failed"}))
    (row,) = manifest_rows([path])
    assert row["has_reactions"] is False


def test_journal_record_is_licensed_and_isolated(tmp_path: Path) -> None:
    records, rejected = read_one_step(tmp_path, step())
    assert rejected == []
    (record,) = records
    assert record.record_id.startswith("journals:")
    assert (record.source, record.licence) == ("journals", "licensed")
    assert (record.yield_pct, record.yield_kind) == (70.0, "isolated")
    assert record.source_document == DOC
    assert record.reactants == (BROMOBENZENE_SMILES, METHYLAMINE_SMILES)
    assert record.products == (N_METHYLANILINE_SMILES,)


def test_source_id_names_document_file_hash_entry_and_step(tmp_path: Path) -> None:
    path = write_resolved(tmp_path, "doc_u001", [step()])
    row = manifest_row(path, DOC)
    manifest = write_manifest(tmp_path, [row])
    ((records, _),) = list(iter_journals(manifest))
    assert records[0].source_id == f"{DOC}:{path.name}:{row['artifact_sha256']}:0:0"


def test_amine_hydrochloride_reactant_is_read(tmp_path: Path) -> None:
    records, rejected = read_one_step(
        tmp_path, step(reactants=(BROMOBENZENE_SMILES, METHYLAMINE_HCL_SMILES))
    )
    assert rejected == []
    (record,) = records
    assert record.reactants == (BROMOBENZENE_SMILES, "CN", "Cl")


def test_salt_product_is_split_into_fragments(tmp_path: Path) -> None:
    records, rejected = read_one_step(
        tmp_path, step(product_smiles=N_METHYLANILINE_HCL_SMILES)
    )
    assert rejected == []
    assert records[0].products == (N_METHYLANILINE_SMILES, "Cl")


def test_agent_and_solvent_salts_are_split_into_fragments(tmp_path: Path) -> None:
    extras = [("base", "CCN(CC)CC.Cl"), ("solvent", "Cc1ccccc1.O")]
    records, _ = read_one_step(tmp_path, step(extras=extras))
    assert records[0].agents == (TRIETHYLAMINE_SMILES, "Cl")
    assert records[0].solvents == (TOLUENE_SMILES, "O")


def test_surrounding_whitespace_is_stripped_before_splitting(tmp_path: Path) -> None:
    records, _ = read_one_step(
        tmp_path,
        step(
            reactants=(f" {BROMOBENZENE_SMILES} ", f"{METHYLAMINE_SMILES}.Cl\n"),
            product_smiles=f"  {N_METHYLANILINE_SMILES}\t",
        ),
    )
    assert records[0].reactants == (BROMOBENZENE_SMILES, METHYLAMINE_SMILES, "Cl")
    assert records[0].products == (N_METHYLANILINE_SMILES,)


def test_empty_fragments_are_dropped(tmp_path: Path) -> None:
    records, _ = read_one_step(
        tmp_path, step(reactants=(BROMOBENZENE_SMILES, "CN..Cl."))
    )
    assert records[0].reactants == (BROMOBENZENE_SMILES, "CN", "Cl")


def test_whitespace_only_agent_and_solvent_are_dropped(tmp_path: Path) -> None:
    extras = [("ligand", "   "), ("base", TRIETHYLAMINE_SMILES), ("solvent", " \t")]
    records, rejected = read_one_step(tmp_path, step(extras=extras))
    assert rejected == []
    assert records[0].agents == (TRIETHYLAMINE_SMILES,)
    assert records[0].solvents == ()


def test_whitespace_only_substrate_is_missing_structure(tmp_path: Path) -> None:
    one_step = step()
    one_step["participants"][1]["smiles"] = "  "
    records, rejected = read_one_step(tmp_path, one_step)
    assert records == []
    assert [row.reason for row in rejected] == ["missing_structure"]


def test_whitespace_only_product_is_missing_structure(tmp_path: Path) -> None:
    _, rejected = read_one_step(tmp_path, step(product_smiles=" "))
    assert [row.reason for row in rejected] == ["missing_structure"]


@pytest.mark.parametrize("bad_steps", [{"a": 1}, {}, "", 0, "step"])
def test_steps_that_is_not_a_list_fails_loudly(tmp_path: Path, bad_steps) -> None:
    path = tmp_path / "doc_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"reactions": [{"id": "1", "steps": bad_steps}]}))
    manifest = write_manifest(tmp_path, [manifest_row(path, DOC)])
    with pytest.raises(TypeError):
        list(iter_journals(manifest))


def test_null_steps_is_an_entry_without_steps(tmp_path: Path) -> None:
    path = tmp_path / "doc_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"reactions": [{"id": "1", "steps": None}]}))
    manifest = write_manifest(tmp_path, [manifest_row(path, DOC)])
    ((_, rejected),) = list(iter_journals(manifest))
    assert [row.reason for row in rejected] == ["entry_without_steps"]


def test_list_valued_catalyst_smiles_fails_loudly(tmp_path: Path) -> None:
    one_step = step(extras=[("catalyst", PD_ACETATE_SMILES)])
    one_step["participants"][2]["smiles"] = [PD_ACETATE_SMILES, "CCCC"]
    with pytest.raises(TypeError):
        read_one_step(tmp_path, one_step)


def test_list_valued_product_smiles_fails_loudly(tmp_path: Path) -> None:
    with pytest.raises(TypeError):
        read_one_step(tmp_path, step(product_smiles=[N_METHYLANILINE_SMILES]))


def test_huge_integer_yield_is_none_not_an_overflow(tmp_path: Path) -> None:
    records, _ = read_one_step(tmp_path, step(yield_value=10**400))
    assert (records[0].yield_pct, records[0].yield_kind) == (None, None)
    assert numeric_percent({"yield_value": 10**400, "yield_unit": "%"}) is None


def test_reagent_labelled_partner_is_not_a_second_substrate(tmp_path: Path) -> None:
    records, rejected = read_one_step(
        tmp_path,
        step(
            reactants=(BROMOBENZENE_SMILES,), extras=[("reagent", FORMIC_ACID_SMILES)]
        ),
    )
    assert records == []
    assert [row.reason for row in rejected] == ["missing_substrates"]


def test_substrate_role_counts_as_a_substrate(tmp_path: Path) -> None:
    one_step = step(reactants=(BROMOBENZENE_SMILES,))
    one_step["participants"].append({"role": "substrate", "smiles": METHYLAMINE_SMILES})
    records, rejected = read_one_step(tmp_path, one_step)
    assert rejected == []
    assert records[0].reactants == (BROMOBENZENE_SMILES, METHYLAMINE_SMILES)


def test_reagent_catalyst_additive_go_to_agents_and_solvent_to_solvents(
    tmp_path: Path,
) -> None:
    extras = [
        ("reagent", FORMIC_ACID_SMILES),
        ("catalyst", PD_ACETATE_SMILES),
        ("additive", TRIETHYLAMINE_SMILES),
        ("solvent", TOLUENE_SMILES),
    ]
    records, _ = read_one_step(tmp_path, step(extras=extras))
    (record,) = records
    assert record.reactants == (BROMOBENZENE_SMILES, METHYLAMINE_SMILES)
    assert record.agents == (
        FORMIC_ACID_SMILES,
        PD_ACETATE_SMILES,
        TRIETHYLAMINE_SMILES,
    )
    assert record.solvents == (TOLUENE_SMILES,)


def test_base_and_ligand_go_to_agents(tmp_path: Path) -> None:
    extras = [("base", TRIETHYLAMINE_SMILES), ("ligand", "c1ccccc1P(c1ccccc1)c1ccccc1")]
    records, _ = read_one_step(tmp_path, step(extras=extras))
    assert records[0].agents == (TRIETHYLAMINE_SMILES, "c1ccccc1P(c1ccccc1)c1ccccc1")


def test_text_yield_is_none(tmp_path: Path) -> None:
    records, _ = read_one_step(tmp_path, step(yield_value="quantitative"))
    assert (records[0].yield_pct, records[0].yield_kind) == (None, None)


def test_yield_in_equiv_is_none(tmp_path: Path) -> None:
    records, _ = read_one_step(tmp_path, step(yield_value=1.2, yield_unit="equiv"))
    assert (records[0].yield_pct, records[0].yield_kind) == (None, None)


def test_boolean_yield_is_none(tmp_path: Path) -> None:
    records, _ = read_one_step(tmp_path, step(yield_value=True))
    assert (records[0].yield_pct, records[0].yield_kind) == (None, None)


def test_percent_word_unit_is_a_yield(tmp_path: Path) -> None:
    records, _ = read_one_step(tmp_path, step(yield_value=55.5, yield_unit="percent"))
    assert (records[0].yield_pct, records[0].yield_kind) == (55.5, "isolated")


def test_numeric_percent_reads_the_product_number() -> None:
    assert numeric_percent({"yield_value": 70, "yield_unit": "%"}) == 70.0
    assert numeric_percent({"yield_value": 0.5, "yield_unit": "percent"}) == 0.5
    assert numeric_percent({"yield_value": float("nan"), "yield_unit": "%"}) is None
    assert numeric_percent({"yield_value": float("inf"), "yield_unit": "%"}) is None
    assert numeric_percent({"yield_value": False, "yield_unit": "%"}) is None
    assert numeric_percent({"yield_value": "70", "yield_unit": "%"}) is None
    assert numeric_percent({"yield_value": 70, "yield_unit": "mol"}) is None
    assert numeric_percent({"smiles": "CC"}) is None


def test_two_products_are_rejected(tmp_path: Path) -> None:
    one_step = step()
    one_step["products"].append({"smiles": "CCO", "yield_value": 5, "yield_unit": "%"})
    records, rejected = read_one_step(tmp_path, one_step)
    assert records == []
    assert [row.reason for row in rejected] == ["ambiguous_or_missing_product"]


def test_step_without_product_is_rejected(tmp_path: Path) -> None:
    one_step = step()
    one_step["products"] = []
    _, rejected = read_one_step(tmp_path, one_step)
    assert [row.reason for row in rejected] == ["ambiguous_or_missing_product"]


def test_step_without_participants_is_rejected(tmp_path: Path) -> None:
    _, rejected = read_one_step(tmp_path, {"products": [{"smiles": "CC"}]})
    assert [row.reason for row in rejected] == ["missing_participants_or_products"]


def test_unknown_role_rejects_the_step_with_its_reason(tmp_path: Path) -> None:
    records, rejected = read_one_step(
        tmp_path, step(extras=[("quencher", FORMIC_ACID_SMILES)])
    )
    assert records == []
    assert [row.reason for row in rejected] == ["unknown_participant_role"]


# --- an unresolved catalyst is refused (decided 2026-12-09) --------------------------------------
# A step with a participant of role "catalyst" that has no SMILES must not pass the Buchwald-Hartwig
# metal gate as if it were a step without catalyst: the reason is ``catalyst_without_structure``, after
# the checks for unknown roles, products and substrates and before ``missing_structure``. Counted:
# 51,186 of 1,017,643 records; 16 Buchwald-Hartwig and 35 amide pairs leave P.


def test_journals_step_with_unresolved_catalyst_is_refused(tmp_path: Path) -> None:
    records, rejected = read_one_step(tmp_path, step(extras=[("catalyst", None)]))
    assert records == []
    assert [row.reason for row in rejected] == ["catalyst_without_structure"]


def test_journals_step_with_resolved_catalyst_and_unresolved_ligand_is_kept(
    tmp_path: Path,
) -> None:
    extras = [("catalyst", PD_ACETATE_SMILES), ("ligand", None)]
    records, rejected = read_one_step(tmp_path, step(extras=extras))
    assert rejected == []
    assert records[0].agents == (PD_ACETATE_SMILES,)


def test_journals_step_with_one_resolved_and_one_unresolved_catalyst_is_refused(
    tmp_path: Path,
) -> None:
    extras = [("catalyst", PD_ACETATE_SMILES), ("catalyst", "")]
    records, rejected = read_one_step(tmp_path, step(extras=extras))
    assert records == []
    assert [row.reason for row in rejected] == ["catalyst_without_structure"]


def test_journals_step_without_any_catalyst_is_kept(tmp_path: Path) -> None:
    records, rejected = read_one_step(tmp_path, step())
    assert rejected == []
    assert len(records) == 1


def test_journals_unresolved_catalyst_is_named_before_missing_structure(
    tmp_path: Path,
) -> None:
    one_step = step(extras=[("catalyst", None)])
    one_step["participants"][1]["smiles"] = ""
    _, rejected = read_one_step(tmp_path, one_step)
    assert [row.reason for row in rejected] == ["catalyst_without_structure"]


def test_journals_unknown_role_is_named_before_an_unresolved_catalyst(
    tmp_path: Path,
) -> None:
    extras = [("catalyst", None), ("quencher", FORMIC_ACID_SMILES)]
    _, rejected = read_one_step(tmp_path, step(extras=extras))
    assert [row.reason for row in rejected] == ["unknown_participant_role"]


def test_substrate_without_smiles_is_missing_structure(tmp_path: Path) -> None:
    one_step = step()
    one_step["participants"][1]["smiles"] = ""
    records, rejected = read_one_step(tmp_path, one_step)
    assert records == []
    assert [row.reason for row in rejected] == ["missing_structure"]


def test_product_without_smiles_is_missing_structure(tmp_path: Path) -> None:
    _, rejected = read_one_step(tmp_path, step(product_smiles=None))
    assert [row.reason for row in rejected] == ["missing_structure"]


def test_one_substrate_step_is_rejected_with_its_reason(tmp_path: Path) -> None:
    path = write_resolved(tmp_path, "doc_u001", [step(reactants=(METHYLAMINE_SMILES,))])
    row = manifest_row(path, DOC)
    ((records, rejected),) = list(iter_journals(write_manifest(tmp_path, [row])))
    source_id = f"{DOC}:{path.name}:{row['artifact_sha256']}:0:0"
    assert records == []
    assert rejected == [RejectedRow("journals", source_id, "missing_substrates")]


def test_entry_without_steps_gives_one_rejected_row(tmp_path: Path) -> None:
    path = tmp_path / "doc_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"reactions": [{"id": "1"}, {"id": "2", "steps": []}]}))
    manifest = write_manifest(tmp_path, [manifest_row(path, DOC)])
    ((records, rejected),) = list(iter_journals(manifest))
    assert records == []
    assert [row.reason for row in rejected] == ["entry_without_steps"] * 2


def test_file_without_reactions_list_is_rejected_by_document_and_file(
    tmp_path: Path,
) -> None:
    """The source_id names the file too: one DOI can have several SI files."""
    path = tmp_path / "doc_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"error": "extraction failed"}))
    manifest = write_manifest(tmp_path, [manifest_row(path, DOC, has_reactions=False)])
    ((records, rejected),) = list(iter_journals(manifest))
    assert records == []
    assert rejected == [
        RejectedRow("journals", f"{DOC}:{path.name}", "no reactions list")
    ]


def test_file_with_an_empty_reactions_list_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "doc_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"reactions": []}))
    manifest = write_manifest(tmp_path, [manifest_row(path, DOC)])
    ((records, rejected),) = list(iter_journals(manifest))
    assert records == []
    assert rejected == [
        RejectedRow("journals", f"{DOC}:{path.name}", "empty reactions list")
    ]


def test_changed_file_without_reactions_still_fails_the_pin(tmp_path: Path) -> None:
    """has_reactions False does not excuse a file from the sha256 check."""
    path = tmp_path / "doc_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"error": "extraction failed"}))
    row = manifest_row(path, DOC, has_reactions=False)
    path.write_text(json.dumps({"reactions": [{"id": "1", "steps": [step()]}]}))
    manifest = write_manifest(tmp_path, [row])
    with pytest.raises(ValueError, match="changed"):
        list(iter_journals(manifest))


def test_changed_file_fails_before_parsing(tmp_path: Path) -> None:
    path = write_resolved(tmp_path, "doc_u001", [step()])
    row = manifest_row(path, DOC)
    path.write_text("this is not json and is never parsed")
    manifest = write_manifest(tmp_path, [row])
    with pytest.raises(ValueError, match="changed"):
        list(iter_journals(manifest))


def test_duplicate_json_key_fails(tmp_path: Path) -> None:
    path = tmp_path / "doc_u001.pathway_x.resolved.json"
    path.write_text('{"reactions": [], "reactions": [{"id": "1", "steps": []}]}')
    manifest = write_manifest(tmp_path, [manifest_row(path, DOC)])
    with pytest.raises(ValueError):
        list(iter_journals(manifest))


def test_parts_follow_manifest_order(tmp_path: Path) -> None:
    first = write_resolved(tmp_path, "a_u001", [step()])
    second = write_resolved(tmp_path, "b_u001", [step(reactants=(METHYLAMINE_SMILES,))])
    manifest = write_manifest(
        tmp_path,
        [manifest_row(first, "10.1/a|a_u001"), manifest_row(second, "10.1/b|b_u001")],
    )
    ((records, rejected),) = list(iter_journals(manifest))
    assert [record.source_document for record in records] == ["10.1/a|a_u001"]
    assert [row.source_id.split(":")[0] for row in rejected] == ["10.1/b|b_u001"]


def test_manifest_has_the_four_pinned_columns(tmp_path: Path) -> None:
    folder = tmp_path / "10.1038_s41557-020-0001-2"
    folder.mkdir()
    (row,) = manifest_rows([write_resolved(folder, "foo_u001", [step()])])
    assert list(row) == ["document_id", "path", "artifact_sha256", "has_reactions"]


@pytest.mark.parametrize(
    "missing", ["document_id", "path", "artifact_sha256", "has_reactions"]
)
def test_manifest_lacking_a_column_is_refused(tmp_path: Path, missing: str) -> None:
    path = write_resolved(tmp_path, "doc_u001", [step()])
    row = manifest_row(path, DOC)
    del row[missing]
    with pytest.raises(ValueError, match=missing):
        list(iter_journals(write_manifest(tmp_path, [row])))


def test_manifest_without_any_column_is_refused(tmp_path: Path) -> None:
    manifest = tmp_path / "manifest.parquet"
    pd.DataFrame().to_parquet(manifest)
    with pytest.raises(ValueError):
        list(iter_journals(manifest))


def test_manifest_refuses_the_same_path_twice(tmp_path: Path) -> None:
    folder = tmp_path / "10.1038_s41557-020-0001-2"
    folder.mkdir()
    path = write_resolved(folder, "foo_u001", [step()])
    with pytest.raises(ValueError):
        manifest_rows([path, path])


def test_manifest_refuses_two_spellings_of_one_path(tmp_path: Path) -> None:
    folder = tmp_path / "10.1038_s41557-020-0001-2"
    folder.mkdir()
    path = write_resolved(folder, "foo_u001", [step()])
    other_spelling = folder / ".." / folder.name / path.name
    with pytest.raises(ValueError):
        manifest_rows([path, other_spelling])


def test_manifest_refuses_a_copy_of_the_same_document_file_and_bytes(
    tmp_path: Path,
) -> None:
    """Two folders hold the same SI file of the same DOI: its reactions would count twice."""
    first = tmp_path / "acs" / "10.1038_s41557-020-0001-2"
    second = tmp_path / "springer" / "10.1038_s41557-020-0001-2"
    first.mkdir(parents=True)
    second.mkdir(parents=True)
    paths = [write_resolved(folder, "foo_u001", [step()]) for folder in (first, second)]
    with pytest.raises(ValueError):
        manifest_rows(paths)


def test_same_file_name_with_other_bytes_is_not_a_duplicate(tmp_path: Path) -> None:
    first = tmp_path / "acs" / "10.1038_s41557-020-0001-2"
    second = tmp_path / "springer" / "10.1038_s41557-020-0001-2"
    first.mkdir(parents=True)
    second.mkdir(parents=True)
    paths = [
        write_resolved(first, "foo_u001", [step()]),
        write_resolved(second, "foo_u001", [step(yield_value=1)]),
    ]
    assert len(manifest_rows(paths)) == 2


@pytest.mark.parametrize("dots", [".", " . ", ".."])
def test_substrate_of_only_dots_is_missing_structure(tmp_path: Path, dots: str) -> None:
    one_step = step()
    one_step["participants"][1]["smiles"] = dots
    records, rejected = read_one_step(tmp_path, one_step)
    assert records == []
    assert [row.reason for row in rejected] == ["missing_structure"]


@pytest.mark.parametrize("dots", [".", " . ", ".."])
def test_product_of_only_dots_is_missing_structure(tmp_path: Path, dots: str) -> None:
    records, rejected = read_one_step(tmp_path, step(product_smiles=dots))
    assert records == []
    assert [row.reason for row in rejected] == ["missing_structure"]


def test_journals_uses_the_one_fragment_splitter_of_record() -> None:
    assert journals.fragments is fragments


def test_null_inside_a_steps_list_fails_loudly(tmp_path: Path) -> None:
    """Only a missing, null or empty `steps` is an entry without steps; a null step is bad data."""
    path = tmp_path / "doc_u001.pathway_x.resolved.json"
    path.write_text(json.dumps({"reactions": [{"id": "1", "steps": [step(), None]}]}))
    manifest = write_manifest(tmp_path, [manifest_row(path, DOC)])
    with pytest.raises(TypeError):
        list(iter_journals(manifest))


@pytest.mark.parametrize("unit", [["%"], {"unit": "%"}])
def test_unhashable_yield_unit_is_none_not_a_crash(tmp_path: Path, unit) -> None:
    records, _ = read_one_step(tmp_path, step(yield_unit=unit))
    assert (records[0].yield_pct, records[0].yield_kind) == (None, None)
    assert numeric_percent({"yield_value": 70, "yield_unit": unit}) is None


def test_journal_record_has_no_year(tmp_path: Path) -> None:
    records, _ = read_one_step(tmp_path, step())
    assert records[0].year is None


def test_files_per_part_is_one_thousand() -> None:
    assert FILES_PER_PART == 1000


def test_files_are_batched_into_parts_in_manifest_order(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Three files with FILES_PER_PART = 2 give two parts: files 1 and 2, then file 3."""
    monkeypatch.setattr(journals, "FILES_PER_PART", 2)
    rows = []
    for name, yield_value in [("a", 10), ("b", 20), ("c", 30)]:
        path = write_resolved(tmp_path, f"{name}_u001", [step(yield_value=yield_value)])
        rows.append(manifest_row(path, f"10.1/{name}|{name}_u001"))
    parts = list(iter_journals(write_manifest(tmp_path, rows)))
    assert [[record.yield_pct for record in records] for records, _ in parts] == [
        [10.0, 20.0],
        [30.0],
    ]


def structureless_agent_messages(caplog: pytest.LogCaptureFixture) -> list[str]:
    return [
        record.getMessage()
        for record in caplog.records
        if record.name == "platepu.ingest.journals"
        and record.levelno == logging.INFO
        and "=" in record.getMessage()
    ]


def test_agents_without_a_structure_are_counted_once_per_role(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """Two read files: 3 ligands and 1 solvent have no SMILES; one INFO line says `role=count`."""
    first = write_resolved(
        tmp_path,
        "a_u001",
        [
            step(
                extras=[
                    ("ligand", None),
                    ("ligand", "  "),
                    ("solvent", None),
                    ("base", TRIETHYLAMINE_SMILES),
                ]
            )
        ],
    )
    second = write_resolved(tmp_path, "b_u001", [step(extras=[("ligand", None)])])
    manifest = write_manifest(
        tmp_path,
        [manifest_row(first, "10.1/a|a_u001"), manifest_row(second, "10.1/b|b_u001")],
    )
    with caplog.at_level(logging.INFO, logger="platepu.ingest.journals"):
        list(iter_journals(manifest))
    (message,) = structureless_agent_messages(caplog)
    assert "ligand=3" in message
    assert "solvent=1" in message
    assert "base" not in message


def test_a_refused_step_with_a_structureless_catalyst_is_not_counted(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """The step is refused (``catalyst_without_structure``), so its catalyst is not an agent
    without a structure of a kept record: nothing is counted for it."""
    path = write_resolved(tmp_path, "a_u001", [step(extras=[("catalyst", None)])])
    manifest = write_manifest(tmp_path, [manifest_row(path, "10.1/a|a_u001")])
    with caplog.at_level(logging.INFO, logger="platepu.ingest.journals"):
        ((records, rejected),) = list(iter_journals(manifest))
    assert records == []
    assert [row.reason for row in rejected] == ["catalyst_without_structure"]
    assert not any("catalyst=" in m for m in structureless_agent_messages(caplog))

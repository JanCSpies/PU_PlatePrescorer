"""Tests for ingest/pistachio.py: hand-written records in Pistachio's JSON-lines layout.

No real Pistachio row is used (ADR 040 frees the data, but fixtures stay hand-written). The rule
was counted and agreed with Luka on 2026-11-18 (docs/design/rebuild.md, bullet "pistachio").
Each tar member is one part; each line is one reaction.
"""

import io
import json
import tarfile
from pathlib import Path

from platepu.ingest.pistachio import iter_pistachio
from platepu.ingest.record import ReactionRecord, RejectedRow

ESTER_SMILES = "CCO.CC(=O)O>[H+]>CC(=O)OCC"
SUZUKI_SMILES = "Brc1ccccc1.OB(O)c1ccccc1>C1CCOC1>c1ccccc1-c1ccccc1"
PD_SMILES = "[Pd]"


def component(role: str, smiles: str, *yields: tuple[float, bool]) -> dict:
    """A Pistachio component; each yield is (value, derived)."""
    quantities = [
        {"type": "Yield", "value": value, "derived": derived}
        for value, derived in yields
    ]
    return {"role": role, "smiles": smiles, "quantities": quantities}


def reaction(
    smiles: str = ESTER_SMILES,
    components: list[dict] | None = None,
    date: str | None = "20010215",
    title: str = "US20010012345A1_3",
) -> dict:
    """One Pistachio reaction as the JSON object on one line."""
    data: dict = {"smiles": smiles, "id": 3}
    if date is not None:
        data["date"] = date
    return {"title": title, "data": data, "components": components or []}


def write_tar(path: Path, members: dict[str, list[str]]) -> Path:
    """A tar whose members are JSON-lines files; the lines are written as given."""
    with tarfile.open(path, "w") as tar:
        for name, lines in members.items():
            payload = "".join(line + "\n" for line in lines).encode("utf-8")
            info = tarfile.TarInfo(name)
            info.size = len(payload)
            tar.addfile(info, io.BytesIO(payload))
    return path


def read_one(tmp_path: Path, *reactions: dict) -> ReactionRecord:
    """Write the reactions into one member and return the first record read back."""
    lines = [json.dumps(item) for item in reactions]
    tar_path = write_tar(tmp_path / "p.tar", {"a.json": lines})
    parts = list(iter_pistachio(tar_path))
    assert len(parts) == 1
    records, rejected = parts[0]
    assert rejected == []
    return records[0]


def read_rejected(tmp_path: Path, line: str) -> list[RejectedRow]:
    """Read one raw line and return the rejected rows."""
    tar_path = write_tar(tmp_path / "p.tar", {"a.json": [line]})
    ((records, rejected),) = list(iter_pistachio(tar_path))
    assert records == []
    return rejected


def test_reaction_is_split_into_reactants_agents_products(tmp_path: Path) -> None:
    record = read_one(tmp_path, reaction())
    assert record.reactants == ("CCO", "CC(=O)O")
    assert record.agents == ("[H+]",)
    assert record.products == ("CC(=O)OCC",)
    assert record.solvents == ()


def test_source_and_licence(tmp_path: Path) -> None:
    record = read_one(tmp_path, reaction())
    assert record.source == "pistachio"
    assert record.licence == "licensed"
    assert record.temperature_c is None
    assert record.reaction_time_h is None


def test_source_id_is_member_and_line(tmp_path: Path) -> None:
    tar_path = write_tar(
        tmp_path / "p.tar",
        {"x/2001.json": [json.dumps(reaction()), json.dumps(reaction(SUZUKI_SMILES))]},
    )
    ((records, _),) = list(iter_pistachio(tar_path))
    assert [r.source_id for r in records] == ["x/2001.json:0", "x/2001.json:1"]


def test_cxsmiles_extension_is_cut(tmp_path: Path) -> None:
    given = ESTER_SMILES + " |f:0.1|"
    record = read_one(tmp_path, reaction(given))
    assert record.products == ("CC(=O)OCC",)
    assert record.source_rxn == given


def test_catalyst_pd_is_added_to_agents(tmp_path: Path) -> None:
    components = [component("Catalyst", PD_SMILES)]
    record = read_one(tmp_path, reaction(SUZUKI_SMILES, components))
    assert record.agents == ("C1CCOC1", PD_SMILES)


def test_catalyst_already_in_agents_is_not_repeated(tmp_path: Path) -> None:
    components = [component("Catalyst", "C1CCOC1"), component("Catalyst", PD_SMILES)]
    record = read_one(tmp_path, reaction(SUZUKI_SMILES, components))
    assert record.agents == ("C1CCOC1", PD_SMILES)


def test_repeated_catalyst_component_is_added_once(tmp_path: Path) -> None:
    components = [component("Catalyst", PD_SMILES), component("Catalyst", PD_SMILES)]
    record = read_one(tmp_path, reaction(SUZUKI_SMILES, components))
    assert record.agents == ("C1CCOC1", PD_SMILES)


def test_dotted_catalyst_is_split_into_fragments(tmp_path: Path) -> None:
    pdcl2_smiles = "Cl[Pd]Cl"
    phosphine_smiles = "c1ccc(P(c2ccccc2)c2ccccc2)cc1"
    given = "Brc1ccccc1.OB(O)c1ccccc1>Cl[Pd]Cl>c1ccccc1-c1ccccc1"
    components = [component("Catalyst", f"{pdcl2_smiles}.{phosphine_smiles}")]
    record = read_one(tmp_path, reaction(given, components))
    assert record.agents == (pdcl2_smiles, phosphine_smiles)


def test_solvent_component_is_not_added_to_agents(tmp_path: Path) -> None:
    components = [component("Solvent", "CCO")]
    record = read_one(tmp_path, reaction(ESTER_SMILES, components))
    assert record.agents == ("[H+]",)
    assert record.solvents == ()


def test_non_derived_yield_wins(tmp_path: Path) -> None:
    components = [
        component("Product", "CC(=O)OCC", (70.0, True), (85.0, False)),
    ]
    record = read_one(tmp_path, reaction(components=components))
    assert record.yield_pct == 85.0
    assert record.yield_kind == "isolated"


def test_derived_yield_used_when_no_plain_one(tmp_path: Path) -> None:
    components = [component("Product", "CC(=O)OCC", (70.0, True))]
    record = read_one(tmp_path, reaction(components=components))
    assert record.yield_pct == 70.0
    assert record.yield_kind == "isolated_calculated"


def test_no_yield_gives_none(tmp_path: Path) -> None:
    record = read_one(
        tmp_path, reaction(components=[component("Product", "CC(=O)OCC")])
    )
    assert record.yield_pct is None
    assert record.yield_kind is None


def test_yield_on_agent_is_ignored(tmp_path: Path) -> None:
    components = [component("Agent", "[H+]", (90.0, False))]
    record = read_one(tmp_path, reaction(components=components))
    assert record.yield_pct is None
    assert record.yield_kind is None


def test_yield_on_reactant_is_ignored(tmp_path: Path) -> None:
    components = [component("Reactant", "CCO", (90.0, False))]
    record = read_one(tmp_path, reaction(components=components))
    assert record.yield_pct is None


def test_first_product_yield_is_taken(tmp_path: Path) -> None:
    components = [
        component("Product", "CC(=O)OCC", (40.0, False)),
        component("Product", "O", (95.0, False)),
    ]
    record = read_one(tmp_path, reaction(components=components))
    assert record.yield_pct == 40.0


def test_out_of_range_yields_are_kept_as_given(tmp_path: Path) -> None:
    for value in (0.5, 120.0, -3.0):
        components = [component("Product", "CC(=O)OCC", (value, False))]
        record = read_one(tmp_path, reaction(components=components))
        assert record.yield_pct == value


def test_title_suffix_is_cut_for_source_document(tmp_path: Path) -> None:
    record = read_one(tmp_path, reaction(title="US20010012345A1_3"))
    assert record.source_document == "US20010012345A1"


def test_title_without_underscore_is_whole_source_document(tmp_path: Path) -> None:
    record = read_one(tmp_path, reaction(title="US20010012345A1"))
    assert record.source_document == "US20010012345A1"


def test_year_is_first_four_digits_of_date(tmp_path: Path) -> None:
    assert read_one(tmp_path, reaction(date="20010215")).year == 2001


def test_empty_date_gives_no_year(tmp_path: Path) -> None:
    assert read_one(tmp_path, reaction(date="")).year is None


def test_missing_date_gives_no_year(tmp_path: Path) -> None:
    assert read_one(tmp_path, reaction(date=None)).year is None


def test_one_part_per_non_empty_member_in_tar_order(tmp_path: Path) -> None:
    tar_path = write_tar(
        tmp_path / "p.tar",
        {
            "a.json": [json.dumps(reaction())],
            "empty.json": [],
            "b.json": [json.dumps(reaction()), json.dumps(reaction(SUZUKI_SMILES))],
        },
    )
    parts = list(iter_pistachio(tar_path))
    assert [len(records) for records, _ in parts] == [1, 2]
    assert parts[1][0][0].source_id == "b.json:0"


def test_empty_member_gives_no_part(tmp_path: Path) -> None:
    tar_path = write_tar(tmp_path / "p.tar", {"empty.json": []})
    assert list(iter_pistachio(tar_path)) == []


def test_malformed_json_line_is_rejected(tmp_path: Path) -> None:
    (row,) = read_rejected(tmp_path, "{not json")
    assert row.reason == "malformed json"
    assert row.source == "pistachio"
    assert row.source_id == "a.json:0"


def test_reaction_smiles_without_three_fields_is_rejected(tmp_path: Path) -> None:
    (row,) = read_rejected(tmp_path, json.dumps(reaction("CCO>CC")))
    assert row.reason == "malformed reaction smiles"


def test_empty_reactants_is_rejected(tmp_path: Path) -> None:
    (row,) = read_rejected(tmp_path, json.dumps(reaction(">[H+]>CC(=O)OCC")))
    assert row.reason == "no reactants"


def test_empty_products_is_rejected(tmp_path: Path) -> None:
    (row,) = read_rejected(tmp_path, json.dumps(reaction("CCO.CC(=O)O>[H+]>")))
    assert row.reason == "no products"


def test_bad_line_does_not_stop_the_member(tmp_path: Path) -> None:
    tar_path = write_tar(
        tmp_path / "p.tar", {"a.json": ["{oops", json.dumps(reaction())]}
    )
    ((records, rejected),) = list(iter_pistachio(tar_path))
    assert [r.source_id for r in records] == ["a.json:1"]
    assert [r.source_id for r in rejected] == ["a.json:0"]

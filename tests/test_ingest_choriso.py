"""Tests for the CHORISO adapter, on eight rows of a CHORISO-layout CSV written by the test.

The rows are Python constants, not a data file, because ``*.csv`` is git-ignored (CLAUDE.md §4).
CHORISO is open. Rows 0 to 2 are real ``canonic_rxn`` and ``yield`` cells cut unchanged from
``samples_2k/choriso_extracted.csv``, data rows 0, 1 and 809, on 2026-11-18. Rows 3 to 7 are
hand-written (ethanol + acetic acid, not real reactions). The columns ``rxnmapper_aam``, ``reagent``,
``solvent``, ``catalyst``, ``reactants`` and ``products`` are ``"not read"`` everywhere, because the
adapter must not read them.

The expected records follow docs/design/rebuild.md ("choriso"). ``source_id`` is the 0-based data-row
index, so it is the position below. Row 0 was checked by eye against its source row.
"""

import csv
from pathlib import Path

import pytest

from platepu.ingest.choriso import read_choriso
from platepu.ingest.record import ReactionRecord, RejectedRow

HEADER = [
    "canonic_rxn",
    "rxnmapper_aam",
    "reagent",
    "solvent",
    "catalyst",
    "yield",
    "reactants",
    "products",
]

ETHANOL_ACETIC_ACID = "CCO.CC(=O)O>>CC(=O)OCC"
BENZYLIC_BROMINATION_RXN = "BrBr.COC(=O)c1cccc(C)c1.ClC(Cl)(Cl)Cl>>COC(=O)c1cccc(CBr)c1"
IMINE_REDUCTION_RXN = "CC1=CCC=C(C)C1.COc1ccc(/N=C(\\C)c2ccccc2)cc1.Cc1ccccc1.Fc1c(F)c(F)c(B(c2c(F)c(F)c(F)c(F)c2F)c2c(F)c(F)c(F)c(F)c2F)c(F)c1F>>COc1ccc(NC(C)c2ccccc2)cc1"
NITRILE_HYDROGENATION_RXN = (
    "CCOC(=O)C(C#N)CC#N.CO.Cl.O=[Pt]=O.[H][H]>>CCOC(=O)C(CN)CCN.Cl"
)

# (canonic_rxn, yield)
ROWS = [
    (BENZYLIC_BROMINATION_RXN, "0.0"),  # 0: real, yield 0.0
    (IMINE_REDUCTION_RXN, "99.0"),  # 1: real, typical yield
    (NITRILE_HYDROGENATION_RXN, "77.0"),  # 2: real, two products
    ("CCO.CC(=O)O>", "50.0"),  # 3: two fields
    (">>CC(=O)OCC", "50.0"),  # 4: empty reactants
    ("CCO.CC(=O)O>>", "50.0"),  # 5: empty products
    (ETHANOL_ACETIC_ACID, "33.3333333333333"),  # 6: long decimal yield
    ("CCO.CC(=O)O>[H+]>CC(=O)OCC", "50.0"),  # 7: non-empty middle field
]

EXPECTED_ROW_0 = ReactionRecord(
    source="choriso",
    source_id="0",
    licence="open",
    reactants=("BrBr", "COC(=O)c1cccc(C)c1", "ClC(Cl)(Cl)Cl"),
    agents=(),
    solvents=(),
    products=("COC(=O)c1cccc(CBr)c1",),
    source_rxn=BENZYLIC_BROMINATION_RXN,
    temperature_c=None,
    reaction_time_h=None,
    yield_pct=0.0,  # kept as given; it means "not reported", never "failed"
    yield_kind="isolated",
    year=None,
    source_document=None,
)


@pytest.fixture(scope="module")
def choriso_csv(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Write ROWS as a CSV in the CHORISO layout."""
    path = tmp_path_factory.mktemp("choriso") / "choriso_like_rows.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(HEADER)
        for canonic_rxn, yield_text in ROWS:
            writer.writerow(
                [
                    canonic_rxn,
                    "not read",
                    "not read",
                    "not read",
                    "not read",
                    yield_text,
                ]
                + ["not read", "not read"]
            )
    return path


@pytest.fixture(scope="module")
def read(
    choriso_csv: Path,
) -> tuple[dict[str, ReactionRecord], list[RejectedRow]]:
    """Records by source_id, and the rejected rows."""
    records, rejected = read_choriso(choriso_csv)
    return {record.source_id: record for record in records}, rejected


def test_benzylic_bromination_row_is_read_in_full(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Row 0: three reactants, one product, no agents, yield 0.0, no year or patent."""
    assert read[0]["0"] == EXPECTED_ROW_0


def test_three_bad_rows_are_rejected_and_the_rest_read(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Rows 3, 4, 5 are rejected; the other five give records, in file order."""
    records, rejected = read
    assert list(records) == ["0", "1", "2", "6", "7"]
    assert len(rejected) == 3


def test_row_index_is_source_id(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """CHORISO has no ID column: the 0-based data-row index is the ID, gaps included."""
    assert read[0]["6"].record_id == "choriso:6"


def test_two_fields_is_malformed(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    assert RejectedRow("choriso", "3", "malformed reaction smiles") in read[1]


def test_empty_reactant_field_is_rejected(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    assert RejectedRow("choriso", "4", "no reactants") in read[1]


def test_empty_product_field_is_rejected(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    assert RejectedRow("choriso", "5", "no products") in read[1]


def test_zero_yield_is_kept_as_given(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """0.0 is a number, labelled isolated; later stages never read it as a failure."""
    record = read[0]["0"]
    assert (record.yield_pct, record.yield_kind) == (0.0, "isolated")


def test_typical_yield_is_isolated(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    record = read[0]["1"]
    assert (record.yield_pct, record.yield_kind) == (99.0, "isolated")


def test_long_decimal_yield_is_read(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    record = read[0]["6"]
    assert record.yield_pct == 33.3333333333333


def test_multiple_products_split_on_dot(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Row 809 of the sample: the diamine and its HCl are two products."""
    assert read[0]["2"].products == ("CCOC(=O)C(CN)CCN", "Cl")
    assert read[0]["2"].reactants == (
        "CCOC(=O)C(C#N)CC#N",
        "CO",
        "Cl",
        "O=[Pt]=O",
        "[H][H]",
    )


def test_agents_are_empty(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """The middle field is empty in the data, and solvents are always empty."""
    record = read[0]["1"]
    assert record.agents == ()
    assert record.solvents == ()


def test_non_empty_middle_field_is_read_as_agents(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Never seen in the data; handled the same way as USPTO, not dropped."""
    assert read[0]["7"].agents == ("[H+]",)


def test_condition_name_columns_are_not_read(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """reagent, solvent, catalyst hold names ("not read" here), never SMILES or agents."""
    for record in read[0].values():
        assert "not read" not in (*record.reactants, *record.agents, *record.products)
        assert record.solvents == ()


def test_source_licence_and_missing_fields(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    record = read[0]["2"]
    assert (record.source, record.licence) == ("choriso", "open")
    assert (record.temperature_c, record.reaction_time_h) == (None, None)
    assert (record.year, record.source_document) == (None, None)
    assert record.source_rxn == NITRILE_HYDROGENATION_RXN

"""Tests for the USPTO adapter, on eleven rows of a Lowe-layout CSV written by the test.

The rows are Python constants, not a data file, because ``*.csv`` is git-ignored (CLAUDE.md §4).
USPTO is open (CC0). Rows 0 to 4 are real rows cut unchanged (``ReactionSmiles``,
``PatentNumber``, ``Year``, ``TextMinedYield``, ``CalculatedYield``) from
``samples_2k/uspto_76_16.csv`` (grants), data rows 1505, 1079, 469, 250 and 1514, on 2026-11-18.
Rows 5 to 10 are hand-written (patent numbers US0900000x, ethanol + acetic acid, not real
patents); row 9 repeats row 1 exactly. The ``reactants`` and ``products`` columns are replaced
by ``"not read"`` everywhere, because the adapter must not read them.

The expected records follow docs/design/rebuild.md ("uspto"). ``source_id`` is the 0-based data-row
index, so it is the position below. Each real record was checked by eye against its row.
"""

import csv
from dataclasses import replace
from pathlib import Path

import pytest

from platepu.ingest.record import ReactionRecord, RejectedRow
from platepu.ingest.uspto import read_uspto

HEADER = [
    "ReactionSmiles",
    "PatentNumber",
    "ParagraphNum",
    "Year",
    "TextMinedYield",
    "CalculatedYield",
    "reactants",
    "products",
]

ETHANOL_ACETIC_ACID = "CCO.CC(=O)O>[H+]>CC(=O)OCC"

BROMINATION_RXN = "[CH3:1][C:2]1[NH:3][CH:4]=[C:5]([C:7](=[O:9])[CH3:8])[N:6]=1.[Br:10]Br>Br>[BrH:10].[CH3:1][C:2]1[NH:3][CH:4]=[C:5]([C:7](=[O:9])[CH2:8][Br:10])[N:6]=1 |f:3.4|"
ACETYL_IMIDAZOLE_RXN = "C([N:4]1[CH:8]=[C:7]([CH3:9])[N:6]=[CH:5]1)(=O)C.[O:10]1CC[CH2:12][CH2:11]1>>[C:11]([C:8]1[NH:4][CH:5]=[N:6][C:7]=1[CH3:9])(=[O:10])[CH3:12]"
FORMYLATION_RXN = "[NH2:1][C:2]1[CH:6]=[C:5]([CH3:7])[O:4][N:3]=1.[CH:8](O)=[O:9]>>[CH:8]([NH:1][C:2]1[CH:6]=[C:5]([CH3:7])[O:4][N:3]=1)=[O:9]"
ACID_REDUCTION_RXN = "[OH:1][C:2]1[C:3]([C:8](O)=[O:9])=[N:4][CH:5]=[CH:6][N:7]=1.[Al].[Li]>O1CCCC1>[OH:1][C:2]1[C:3]([CH2:8][OH:9])=[N:4][CH:5]=[CH:6][N:7]=1 |f:1.2,^1:11|"
SULFONYL_CHLORIDE_RXN = "[Cl:1][C:2]1[CH:7]=[CH:6][C:5]([N+:8]([O-])=O)=[CH:4][C:3]=1[S:11](Cl)(=O)=O>Cl>[Cl:1][C:2]1[CH:7]=[CH:6][C:5]([NH2:8])=[CH:4][C:3]=1[SH:11]"

# (ReactionSmiles, PatentNumber, Year, TextMinedYield, CalculatedYield)
ROWS = [
    (
        BROMINATION_RXN,
        "US04590299",
        "1986",
        "51%",
        "93.9%",
    ),  # 0: both differ, extension
    (ACETYL_IMIDAZOLE_RXN, "US04374843", "1983", "38%", ""),  # 1: text only, no agent
    (FORMYLATION_RXN, "US04111680", "1978", "", "93.8%"),  # 2: calculated only
    (ACID_REDUCTION_RXN, "US04022797", "1977", "", ""),  # 3: no yield, extension
    (SULFONYL_CHLORIDE_RXN, "US04595409", "1986", "", "116.9%"),  # 4: calculated > 100
    (ETHANOL_ACETIC_ACID, "US09000001", "2013", "~85%", "70.0%"),  # 5: unparsed text
    ("CCO.CC(=O)O>[H+]", "US09000002", "2013", "50%", ""),  # 6: two fields
    (">[H+]>CC(=O)OCC", "US09000003", "2013", "50%", ""),  # 7: empty reactants
    ("CCO.CC(=O)O>[H+]>", "US09000004", "2013", "50%", ""),  # 8: empty products
    (ACETYL_IMIDAZOLE_RXN, "US04374843", "1983", "38%", ""),  # 9: exact copy of 1
    (ETHANOL_ACETIC_ACID, "US09000005", "2013", "0%", "50.0%"),  # 10: text yield 0
]

EXPECTED_ROW_0 = ReactionRecord(
    source="uspto_grants",
    source_id="0",
    licence="open",
    reactants=(
        "[CH3:1][C:2]1[NH:3][CH:4]=[C:5]([C:7](=[O:9])[CH3:8])[N:6]=1",
        "[Br:10]Br",
    ),
    agents=("Br",),
    solvents=(),
    products=(
        "[BrH:10]",
        "[CH3:1][C:2]1[NH:3][CH:4]=[C:5]([C:7](=[O:9])[CH2:8][Br:10])[N:6]=1",
    ),
    source_rxn=BROMINATION_RXN,  # kept with its " |f:3.4|" extension
    temperature_c=None,
    reaction_time_h=None,
    yield_pct=51.0,  # the author's text, not the calculated 93.9
    yield_kind="isolated",
    year=1986,
    source_document="US04590299",
)


@pytest.fixture(scope="module")
def uspto_csv(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Write ROWS as a CSV in the Lowe layout."""
    path = tmp_path_factory.mktemp("uspto") / "uspto_like_rows.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(HEADER)
        for rxn, patent, year, text_yield, calculated_yield in ROWS:
            writer.writerow(
                [
                    rxn,
                    patent,
                    "",
                    year,
                    text_yield,
                    calculated_yield,
                    "not read",
                    "not read",
                ]
            )
    return path


@pytest.fixture(scope="module")
def read(
    uspto_csv: Path,
) -> tuple[dict[str, ReactionRecord], list[RejectedRow]]:
    """Records by source_id, and the rejected rows."""
    records, rejected = read_uspto(uspto_csv, "uspto_grants")
    return {record.source_id: record for record in records}, rejected


def test_bromination_row_is_read_in_full(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Row 0 (US04590299): three fields, extension cut, products split on '.'."""
    assert read[0]["0"] == EXPECTED_ROW_0


def test_three_bad_rows_are_rejected_and_the_rest_read(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Rows 6, 7, 8 are rejected; the other eight give records, in file order."""
    records, rejected = read
    assert list(records) == ["0", "1", "2", "3", "4", "5", "9", "10"]
    assert len(rejected) == 3


def test_two_fields_is_malformed(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """'reactants>agents' without a product field is not a reaction string."""
    assert RejectedRow("uspto_grants", "6", "malformed reaction smiles") in read[1]


def test_empty_reactant_field_is_rejected(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    assert RejectedRow("uspto_grants", "7", "no reactants") in read[1]


def test_empty_product_field_is_rejected(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    assert RejectedRow("uspto_grants", "8", "no products") in read[1]


def test_text_mined_yield_wins_over_calculated(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Row 0 has text 51% and calculated 93.9%: the text is kept, labelled isolated."""
    record = read[0]["0"]
    assert (record.yield_pct, record.yield_kind) == (51.0, "isolated")


def test_text_yield_without_calculated_is_isolated(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    record = read[0]["1"]
    assert (record.yield_pct, record.yield_kind) == (38.0, "isolated")


def test_calculated_yield_used_when_text_missing(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    record = read[0]["2"]
    assert (record.yield_pct, record.yield_kind) == (93.8, "isolated_calculated")


def test_unparsed_text_yield_falls_back_to_calculated(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """'~85%' is not a plain number, so the calculated 70.0% is used instead."""
    record = read[0]["5"]
    assert (record.yield_pct, record.yield_kind) == (70.0, "isolated_calculated")


def test_row_without_any_yield_has_no_yield_and_no_kind(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    record = read[0]["3"]
    assert (record.yield_pct, record.yield_kind) == (None, None)


def test_zero_text_yield_is_kept_and_not_replaced(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """0% is a number: it wins over the calculated 50.0%, not treated as missing."""
    record = read[0]["10"]
    assert (record.yield_pct, record.yield_kind) == (0.0, "isolated")


def test_yield_over_100_is_kept(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Row 4 (US04595409) has a calculated 116.9%; later stages filter, the adapter does not."""
    record = read[0]["4"]
    assert (record.yield_pct, record.yield_kind) == (116.9, "isolated_calculated")


def test_extension_is_cut_before_split(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Row 3 ends in ' |f:1.2,^1:11|': it must not leak into the last product."""
    record = read[0]["3"]
    assert record.products == (
        "[OH:1][C:2]1[C:3]([CH2:8][OH:9])=[N:4][CH:5]=[CH:6][N:7]=1",
    )
    assert record.reactants[1:] == ("[Al]", "[Li]")
    assert record.source_rxn == ACID_REDUCTION_RXN


def test_empty_agent_field_gives_no_agents(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Row 1 has '>>': no agents, and solvents are always empty for USPTO."""
    record = read[0]["1"]
    assert record.agents == ()
    assert record.solvents == ()
    assert len(record.reactants) == 2


def test_exact_duplicate_row_is_kept(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    """Row 9 repeats row 1; deduplication is a later stage, so both records exist."""
    records = read[0]
    assert records["9"] == replace(records["1"], source_id="9")


def test_year_patent_and_missing_times(
    read: tuple[dict[str, ReactionRecord], list[RejectedRow]],
) -> None:
    record = read[0]["2"]
    assert (record.year, record.source_document) == (1978, "US04111680")
    assert (record.temperature_c, record.reaction_time_h) == (None, None)


def test_applications_source_key_is_used_for_source_and_ids(uspto_csv: Path) -> None:
    records, rejected = read_uspto(uspto_csv, "uspto_applications")
    assert {record.source for record in records} == {"uspto_applications"}
    assert records[0].record_id == "uspto_applications:0"
    assert {row.source for row in rejected} == {"uspto_applications"}


def test_unknown_source_key_raises(uspto_csv: Path) -> None:
    with pytest.raises(ValueError):
        read_uspto(uspto_csv, "uspto")

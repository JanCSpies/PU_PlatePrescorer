"""Tests for the library cross product of stage S (docs/design/modeling.md, ADR 051 item 8),
written before ``platepu.library.pairs`` exists (2026-12-01).

``library_pairs`` is the library's whole cross product and subtracts nothing: a pair that is in P
stays in the grid. Setting the known pairs aside is stage S's step (``score.pairs.split_grid``, tested
in ``test_score_pairs.py``); which pairs go on a plate is a plate rule, applied later. (The October ``unlabeled_pairs``, which subtracted P, is retired,
ADR 051 item 6, and kept at ``dccab9c``.) The library is made up: 2 acids and 3 amines.
"""

from pathlib import Path

import pandas as pd
import pytest

from platepu.classify.engine import load_class
from platepu.library.pairs import SPACE_COLUMNS, pair_substrates, space_of_pairs

RULE = load_class(Path("configs/classes/amide_coupling.yml"))
BENZOIC_ACID = "OC(=O)c1ccccc1"
BENZYLAMINE = "NCc1ccccc1"
TEREPHTHALIC_ACID = "OC(=O)c1ccc(C(=O)O)cc1"
GLYCINE = "NCC(=O)O"

LIBRARY = pd.DataFrame(
    {
        "key_stereo": ["A1", "A2", "N1", "N2", "N3"],
        "key_flat": ["a1", "a2", "n1", "n2", "n3"],
        "smiles": ["CC(=O)O", "OC(=O)c1ccccc1", "NC", "NCC", "NCCC"],
        "role": ["acid", "acid", "amine", "amine", "amine"],
    }
)
COLUMNS = [
    "key_a_stereo",
    "key_a_flat",
    "substrate_a",
    "key_b_stereo",
    "key_b_flat",
    "substrate_b",
]


def test_library_pairs_is_every_acid_times_every_amine() -> None:
    from platepu.library.pairs import library_pairs

    pairs = library_pairs(LIBRARY, "acid", "amine")
    assert len(pairs) == 2 * 3
    assert not pairs.duplicated(["key_a_stereo", "key_b_stereo"]).any()


def test_library_pairs_columns_are_the_six_pair_columns_and_no_licence() -> None:
    """The score stage takes the licence from the space table, so the pairs carry none."""
    from platepu.library.pairs import library_pairs

    pairs = library_pairs(LIBRARY, "acid", "amine")
    assert list(pairs.columns) == COLUMNS


def test_library_pairs_keeps_a_pair_that_is_in_p() -> None:
    """A1 + N2 is in P and stays in the grid: ``library_pairs`` subtracts nothing.

    Stage S's ``split_grid`` is what sets a pair of P aside as known (``pair_in_p``).
    """
    from platepu.library.pairs import library_pairs

    pairs = library_pairs(LIBRARY, "acid", "amine")
    assert ("A1", "N2") in set(
        zip(pairs["key_a_stereo"], pairs["key_b_stereo"], strict=True)
    )


def test_library_row_with_a_third_role_raises_naming_it() -> None:
    from platepu.library.pairs import library_pairs

    odd = pd.concat(
        [
            LIBRARY,
            pd.DataFrame(
                {
                    "key_stereo": ["S1"],
                    "key_flat": ["s1"],
                    "smiles": ["CCO"],
                    "role": ["solvent"],
                }
            ),
        ],
        ignore_index=True,
    )
    with pytest.raises(ValueError, match="solvent"):
        library_pairs(odd, "acid", "amine")


def test_library_with_the_same_key_twice_in_one_role_raises_naming_the_key() -> None:
    from platepu.library.pairs import library_pairs

    twice = pd.concat([LIBRARY, LIBRARY.iloc[[2]]], ignore_index=True)
    with pytest.raises(ValueError, match="N1"):
        library_pairs(twice, "acid", "amine")


def pair_table(*pairs: tuple[str, str]) -> pd.DataFrame:
    """Pairs (acid smiles, amine smiles); the key is the SMILES itself, the flat key its lower case."""
    return pd.DataFrame(
        {
            "key_a_stereo": [a for a, _ in pairs],
            "key_a_flat": [a.lower() for a, _ in pairs],
            "substrate_a": [a for a, _ in pairs],
            "key_b_stereo": [b for _, b in pairs],
            "key_b_flat": [b.lower() for _, b in pairs],
            "substrate_b": [b for _, b in pairs],
            "std_version": "std1",
            "licence": "noncommercial",
        }
    )


def test_pair_substrates_gives_one_row_per_pair_side_with_its_role() -> None:
    sides = pair_substrates(pair_table((BENZOIC_ACID, BENZYLAMINE)), RULE)
    assert list(sides.columns) == SPACE_COLUMNS
    assert dict(zip(sides["smiles"], sides["role"], strict=True)) == {
        BENZOIC_ACID: RULE.role_a,
        BENZYLAMINE: RULE.role_b,
    }


def test_an_acid_and_an_amine_each_get_their_role_in_the_space() -> None:
    space, rejected = space_of_pairs(pair_table((BENZOIC_ACID, BENZYLAMINE)), RULE)
    assert dict(zip(space["smiles"], space["role"], strict=True)) == {
        BENZOIC_ACID: "acid",
        BENZYLAMINE: "amine",
    }
    assert rejected.empty
    assert list(space.columns) == SPACE_COLUMNS


def test_a_substrate_seen_in_two_pairs_appears_once() -> None:
    pairs = pair_table((BENZOIC_ACID, BENZYLAMINE), (BENZOIC_ACID, "NCC"))
    space, _ = space_of_pairs(pairs, RULE)
    assert list(space["role"]).count("acid") == 1
    assert len(space) == 3


def test_a_diacid_is_not_single_site() -> None:
    space, rejected = space_of_pairs(pair_table((TEREPHTHALIC_ACID, BENZYLAMINE)), RULE)
    assert list(space["smiles"]) == [BENZYLAMINE]
    assert list(rejected["smiles"]) == [TEREPHTHALIC_ACID]
    assert list(rejected["reason"]) == ["not_single_site"]
    assert list(rejected.index) == [0] and list(space.index) == [0]


@pytest.mark.parametrize("side", ["acid", "amine"])
def test_an_amino_acid_is_rejected_under_either_role(side: str) -> None:
    """Glycine has an acid group and an amine group, so it fits neither role."""
    pair = (GLYCINE, BENZYLAMINE) if side == "acid" else (BENZOIC_ACID, GLYCINE)
    space, rejected = space_of_pairs(pair_table(pair), RULE)
    assert GLYCINE not in set(space["smiles"])
    assert set(rejected["smiles"]) == {GLYCINE}


def test_an_empty_pair_table_gives_two_empty_frames_that_keep_their_columns() -> None:
    """No pair, no substrate: the callers index ``space['role']`` and ``rejected['reason']``."""
    space, rejected = space_of_pairs(pair_table(), RULE)
    assert space.empty
    assert rejected.empty
    assert list(space.columns) == SPACE_COLUMNS
    assert list(rejected.columns) == [*SPACE_COLUMNS, "reason"]

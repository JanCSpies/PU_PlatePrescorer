"""Tests for the library cross product of stage S (docs/design/modeling.md, ADR 051 item 8),
written before ``platepu.library.pairs`` exists (2026-12-01).

``library_pairs`` is the library's whole cross product: exclusion is a plate rule and not a scoring
rule, so a pair that is in P stays. (The October ``unlabeled_pairs``, which subtracted P, is retired,
ADR 051 item 6, and kept at ``dccab9c``.) The library is made up: 2 acids and 3 amines.
"""

import pandas as pd
import pytest

from platepu.library.inventory import INTERNAL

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
    "licence",
]


def test_library_pairs_is_every_acid_times_every_amine() -> None:
    from platepu.library.pairs import library_pairs

    pairs = library_pairs(LIBRARY, "acid", "amine")
    assert len(pairs) == 2 * 3
    assert not pairs.duplicated(["key_a_stereo", "key_b_stereo"]).any()


def test_library_pairs_columns_are_the_six_pair_columns_and_licence() -> None:
    from platepu.library.pairs import library_pairs

    pairs = library_pairs(LIBRARY, "acid", "amine")
    assert list(pairs.columns) == COLUMNS
    assert set(pairs["licence"]) == {INTERNAL}


def test_library_pairs_keeps_a_pair_that_is_in_p() -> None:
    """A1 + N2 is in P and stays: exclusion is a plate rule, not a scoring rule."""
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

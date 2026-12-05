"""The set stage S scores: the library (modeling.md "Stage S at full scale", item 8).

``library`` is the full cross product of the class's library, nothing subtracted, because exclusion
is a plate rule and not a scoring rule. The validation set was the second scored set until
2026-12-05; with the model comparisons gone nothing read its scores, so S2b scores the plate frame
alone and the ``score_set`` column has one value.
"""

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from platepu.classify.engine import load_class
from platepu.io import read_table
from platepu.library.pairs import library_pairs

LIBRARY_COLUMNS = ["role", "key_stereo", "key_flat", "smiles", "std_version"]
# Every set this code scores, and the only values `score_set` may take. A draw scored under an older
# generation carries a second name -- `validation` until 2026-12-05 -- and the mean rank would then
# average a plate score with a benchmark score; `scripts/score_mean_rank.py::check_current` refuses
# that by this tuple.
SCORED_SET_NAMES = ("library",)


@dataclass(frozen=True)
class ScoredSets:
    """The scored set, and the full table behind it that the std_version check reads."""

    sets: dict[str, pd.DataFrame]
    checked: dict[str, pd.DataFrame]
    configs: list[Path]


def read_library_pairs(root: Path, name: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The library's full cross product, nothing subtracted, and the library table itself.

    Raises:
        ValueError: the cross product is empty (a role has no compound).
    """
    rule = load_class(Path(f"configs/classes/{name}.yml"))
    library = read_table(
        root / "private" / "library" / f"{name}.parquet", LIBRARY_COLUMNS, "the library"
    )
    pairs = library_pairs(library, rule.role_a, rule.role_b)
    if pairs.empty:
        raise ValueError("scored set(s) ['library'] have no rows: nothing to score")
    return pairs, library


def read_scored_sets(root: Path, name: str) -> ScoredSets:
    """The library cross product, the one set S2b scores."""
    library_rows, library = read_library_pairs(root, name)
    return ScoredSets(
        sets={"library": library_rows},
        checked={"library": library},
        configs=[Path(f"configs/classes/{name}.yml")],
    )


def pairs_found(pairs: pd.DataFrame, known: pd.DataFrame) -> dict[str, int]:
    """How many rows of ``pairs`` have their ordered key pair in ``known``, on stereo and flat keys."""
    found = {}
    for kind in ("stereo", "flat"):
        keys = [f"key_a_{kind}", f"key_b_{kind}"]
        index = pd.MultiIndex.from_frame(known[keys].drop_duplicates())
        found[kind] = int(pd.MultiIndex.from_frame(pairs[keys]).isin(index).sum())
    return found


def overlap(
    sets: dict[str, pd.DataFrame], positives: pd.DataFrame, draws: list[pd.DataFrame]
) -> dict[str, object]:
    """Per scored set, its pairs in P and in each U draw: reported, never removed (item 13)."""
    return {
        name: {
            "in_p": pairs_found(pairs, positives),
            "in_u": [
                {"draw": draw, **pairs_found(pairs, unlabeled)}
                for draw, unlabeled in enumerate(draws)
            ],
        }
        for name, pairs in sets.items()
    }

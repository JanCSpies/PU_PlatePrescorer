"""The two sets stage S scores, read once for S1 and S2b alike (modeling.md "Stage S at full scale").

``validation`` is the scored rows of the class's named validation set, one row per ordered stereo
pair; ``library`` is the full cross product of the class's library, nothing subtracted (item 8).
Both stages score exactly these rows, so they are read by one function.
"""

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from platepu.classify.engine import load_class
from platepu.io import benchmark_labels, read_table, read_validation, strictest_licence
from platepu.library.pairs import library_pairs

PAIR_COLUMNS = ["key_a_stereo", "key_b_stereo", "key_a_flat", "key_b_flat", "licence"]
# The validation table's structure columns; `read_validation` adds `scored`. No label is listed.
VALIDATION_COLUMNS = [*PAIR_COLUMNS, "std_version"]
LIBRARY_COLUMNS = ["role", "key_stereo", "key_flat", "smiles", "std_version"]


@dataclass(frozen=True)
class ScoredSets:
    """The two scored sets, and the full tables behind them that the std_version check reads."""

    sets: dict[str, pd.DataFrame]
    checked: dict[str, pd.DataFrame]
    labels: Path
    configs: list[Path]


@dataclass(frozen=True)
class ValidationPairs:
    """The scored pairs of a validation set, read without its label.

    ``pairs`` holds one row per ordered stereo pair with the set's licence (the strictest of all its
    scored rows); ``rows`` every scored row with its ``condition``, for the checks that need them.
    """

    pairs: pd.DataFrame
    rows: pd.DataFrame
    labels: Path
    configs: list[Path]


def read_validation_pairs(
    root: Path, name: str, validation: str, snapshot: bytes | None = None
) -> ValidationPairs:
    """The scored validation pairs, resolved by name first, so a test set never opens.

    ``snapshot``: the labels file's bytes, when the caller parses its labels from them too (E).

    Raises:
        ValueError: from ``io.benchmark_labels`` (not this class's validation set), or no row is
            scored.
    """
    labels_path = benchmark_labels(root, validation, name, "validation")
    labels = read_validation(
        labels_path,
        [*VALIDATION_COLUMNS, "condition"],
        f"{validation} labels",
        snapshot,
    )
    rows = labels[labels["scored"].to_numpy()]
    if rows.empty:
        raise ValueError("scored set(s) ['validation'] have no rows: nothing to score")
    pairs = rows.drop_duplicates(["key_a_stereo", "key_b_stereo"])[VALIDATION_COLUMNS]
    pairs = pairs.assign(licence=strictest_licence(list(rows["licence"])))
    configs = [
        Path(f"configs/classes/{name}.yml"),
        Path(f"configs/benchmarks/{validation}.yml"),
    ]
    return ValidationPairs(pairs.reset_index(drop=True), rows, labels_path, configs)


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


def read_scored_sets(root: Path, name: str, validation: str) -> ScoredSets:
    """The scored validation pairs and the library cross product, as S1 and S2b score them."""
    scored = read_validation_pairs(root, name, validation)
    library_rows, library = read_library_pairs(root, name)
    return ScoredSets(
        sets={"validation": scored.pairs, "library": library_rows},
        checked={"validation": scored.rows, "library": library},
        labels=scored.labels,
        configs=scored.configs,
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


def mean_heavy_atoms(
    sets: dict[str, pd.DataFrame], substrates: pd.DataFrame
) -> dict[str, float]:
    """The mean heavy-atom count of each scored set's pairs (ADR 008 item 7.3), beside B7."""
    size = substrates.set_index("key_stereo")["n_heavy_atoms"]
    return {
        name: float(
            (pairs["key_a_stereo"].map(size) + pairs["key_b_stereo"].map(size)).mean()
        )
        for name, pairs in sets.items()
    }

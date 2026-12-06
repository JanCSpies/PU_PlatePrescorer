"""Substrates and pairs of a space (docs/design/modeling.md, "A space").

A space is a table of substrates, one row per ``(role, key_stereo)``. ``space_grid`` turns it
into the grid every pair model ranks; ``space_of_pairs`` goes the other way and reads a space off
a table of pairs, which is how an HTE data set becomes one.

A pair is named by four columns, defined here once for every later stage. The **stereo** keys tell
two stereoisomers apart and identify a row; the **flat** keys do not, and are what "the same pair"
means wherever stereochemistry is invisible (the fingerprints, the leakage rule, the statistics).
"""

import numpy as np
import pandas as pd

from platepu.classify.engine import ClassRule
from platepu.classify.groups import single_site_role

STEREO_KEYS = ["key_a_stereo", "key_b_stereo"]
FLAT_KEYS = ["key_a_flat", "key_b_flat"]
PAIR_KEYS = [*STEREO_KEYS, *FLAT_KEYS]
SPACE_COLUMNS = ["role", "key_stereo", "key_flat", "smiles", "std_version", "licence"]
# What `pair_substrates` reads off a pair table: keys and structures, nothing that was measured.
# A reader that asks for exactly these can never open an outcome column (ADR 061).
PAIR_STRUCTURE_COLUMNS = [
    "key_a_stereo",
    "key_a_flat",
    "substrate_a",
    "key_b_stereo",
    "key_b_flat",
    "substrate_b",
    "std_version",
    "licence",
]
SIDE = ["key_stereo", "key_flat", "smiles"]
RENAMED = {
    "key_stereo_a": "key_a_stereo",
    "key_flat_a": "key_a_flat",
    "smiles_a": "substrate_a",
    "key_stereo_b": "key_b_stereo",
    "key_flat_b": "key_b_flat",
    "smiles_b": "substrate_b",
}


def space_grid(space: pd.DataFrame, role_a: str, role_b: str) -> pd.DataFrame:
    """The grid of a space: all its role-A x role-B pairs, once each, in the table's own order.

    Nothing is subtracted here. Which pairs are already known is stage S's question
    (``score.pairs.split_grid``), and which pairs go on a plate is a plate rule.

    Raises:
        ValueError: a row has a role other than the class's two, naming it; such a row would
            silently fall out of the cross product. Or a ``key_stereo`` repeats within a role,
            which would repeat every pair it is in.
    """
    other = sorted(set(space["role"]) - {role_a, role_b})
    if other:
        raise ValueError(f"library roles {other} are not {role_a!r} or {role_b!r}")
    repeated = space.loc[space.duplicated(["role", "key_stereo"]), "key_stereo"]
    if not repeated.empty:
        raise ValueError(
            f"library key_stereo repeated within a role: {sorted(set(repeated))[:5]}; "
            f"each pair must appear once"
        )
    a = space.loc[space["role"] == role_a, SIDE].add_suffix("_a")
    b = space.loc[space["role"] == role_b, SIDE].add_suffix("_b")
    return a.merge(b, how="cross").rename(columns=RENAMED).reset_index(drop=True)


def pair_substrates(pairs: pd.DataFrame, rule: ClassRule) -> pd.DataFrame:
    """The substrates of a pair table, one row per pair side, with the role of that side.

    Args:
        pairs: A table with ``key_{a,b}_stereo``, ``key_{a,b}_flat``, ``substrate_{a,b}``,
            ``std_version`` and ``licence``.
        rule: The class; side A plays ``rule.role_a`` and side B ``rule.role_b``.
    """
    sides = []
    for side, role in (("a", rule.role_a), ("b", rule.role_b)):
        names = {
            f"key_{side}_stereo": "key_stereo",
            f"key_{side}_flat": "key_flat",
            f"substrate_{side}": "smiles",
        }
        sides.append(pairs.rename(columns=names).assign(role=role)[SPACE_COLUMNS])
    return pd.concat(sides, ignore_index=True)


def space_of_pairs(
    pairs: pd.DataFrame, rule: ClassRule
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """``(space, rejected)``: the distinct substrates of a pair table that the class can use.

    A substrate enters the space only with exactly one reactive group of its role and none of
    the other (``single_site_role``), the rule the positives and the inventory library follow, so
    the model ranks the kind of molecule it was trained on. The others are returned with the
    reason ``not_single_site``.
    """
    substrates = pair_substrates(pairs, rule).drop_duplicates(["role", "key_stereo"])
    # A boolean array, not a list: an empty list would select no columns instead of no rows.
    fits = np.array(
        [
            single_site_role(smiles, rule) == role
            for smiles, role in zip(
                substrates["smiles"], substrates["role"], strict=True
            )
        ],
        dtype=bool,
    )
    kept = substrates[fits].reset_index(drop=True)
    rejected = substrates[~fits].assign(reason="not_single_site")
    return kept, rejected.reset_index(drop=True)

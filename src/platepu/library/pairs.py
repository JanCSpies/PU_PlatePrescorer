"""The plate frame as pairs: every role-A compound of the library with every role-B one (ADR 051).

Stage S scores this cross product whole. Nothing is subtracted, not even a pair that is in P:
which pairs go on a plate is a plate rule, not a scoring rule, and the reports count the known
pairs instead (modeling.md, "Stage S at full scale", item 8). Every pair is internal data (ADR 004).
"""

import pandas as pd

from platepu.library.inventory import INTERNAL

SIDE = ["key_stereo", "key_flat", "smiles"]
RENAMED = {
    "key_stereo_a": "key_a_stereo",
    "key_flat_a": "key_a_flat",
    "smiles_a": "substrate_a",
    "key_stereo_b": "key_b_stereo",
    "key_flat_b": "key_b_flat",
    "smiles_b": "substrate_b",
}


def library_pairs(library: pd.DataFrame, role_a: str, role_b: str) -> pd.DataFrame:
    """All role-A x role-B pairs of ``library``, once each, in library order.

    Raises:
        ValueError: a library row has a role other than the class's two, naming it; such a row
            would silently fall out of the cross product. Or a ``key_stereo`` repeats within a
            role, which would repeat every pair it is in.
    """
    other = sorted(set(library["role"]) - {role_a, role_b})
    if other:
        raise ValueError(f"library roles {other} are not {role_a!r} or {role_b!r}")
    repeated = library.loc[library.duplicated(["role", "key_stereo"]), "key_stereo"]
    if not repeated.empty:
        raise ValueError(
            f"library key_stereo repeated within a role: {sorted(set(repeated))[:5]}; "
            f"each pair must appear once"
        )
    a = library.loc[library["role"] == role_a, SIDE].add_suffix("_a")
    b = library.loc[library["role"] == role_b, SIDE].add_suffix("_b")
    pairs = a.merge(b, how="cross").rename(columns=RENAMED)
    return pairs.reset_index(drop=True).assign(licence=INTERNAL)

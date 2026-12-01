"""The flat substrate keys of a benchmark label table, per role.

Two stages compare substrates against a test set by these keys: stage L refuses test substrates from
the library, and stage 7b flags validation rows that share one (ADR 049, ADR 052). Both read only the
key columns and ``std_version``, never a label, so the test side stays shut.
"""

from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

from platepu.classify.engine import ClassRule

KEY_COLUMNS = ["key_a_flat", "key_b_flat"]


def role_keys(
    path: Path, rule: ClassRule, std_version: str
) -> dict[str, frozenset[str]]:
    """Flat InChIKeys per role of a benchmark label table (key columns and std_version only).

    Raises:
        ValueError: The table is empty, a key is missing, or its keys come from another
            standardisation; any of these would let substrates through without a word.
    """
    table = pq.read_table(path, columns=[*KEY_COLUMNS, "std_version"]).to_pandas()
    if table.empty or table[KEY_COLUMNS].isna().any().any():
        raise ValueError(f"{path}: empty or missing substrate keys")
    versions = set(table["std_version"])
    if versions != {std_version}:
        raise ValueError(f"{path}: keys of {sorted(versions)}, not {std_version}")
    return role_keys_from(table, rule)


def role_keys_from(table: pd.DataFrame, rule: ClassRule) -> dict[str, frozenset[str]]:
    """Per-role flat key sets of a table with ``key_a_flat`` and ``key_b_flat``."""
    return {
        rule.role_a: frozenset(table["key_a_flat"]),
        rule.role_b: frozenset(table["key_b_flat"]),
    }

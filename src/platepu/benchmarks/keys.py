"""The flat substrate keys of a benchmark label table.

Two stages compare against a test set by these keys: the library refuses test substrates from an
inventory space, and stage 7a counts the positives' overlap with the test pairs. Both read only
the key columns and ``std_version``, never an outcome column (ADR 061).
"""

from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

from platepu.classify.engine import ClassRule

# The same two columns as `library.pairs.FLAT_KEYS`; this package may not import the library.
FLAT_KEYS = ["key_a_flat", "key_b_flat"]


def pair_keys(path: Path, std_version: str) -> pd.DataFrame:
    """The two flat key columns of a benchmark label table (keys and std_version are all it reads).

    Raises:
        ValueError: The table is empty, a key is missing, or its keys come from another
            standardisation; any of these would let substrates through without a word.
    """
    # Read with pyarrow, not `io.read_table`: that one turns a missing file into a ValueError, and
    # stage 7a and the library are tested to stop on a missing label table with FileNotFoundError.
    table = pq.read_table(path, columns=[*FLAT_KEYS, "std_version"]).to_pandas()
    if table.empty or table[FLAT_KEYS].isna().any().any():
        raise ValueError(f"{path}: empty or missing substrate keys")
    versions = set(table["std_version"])
    if versions != {std_version}:
        raise ValueError(f"{path}: keys of {sorted(versions)}, not {std_version}")
    return table[FLAT_KEYS]


def role_keys(
    path: Path, rule: ClassRule, std_version: str
) -> dict[str, frozenset[str]]:
    """Flat InChIKeys per role of a benchmark label table; refusals as in ``pair_keys``."""
    return role_keys_from(pair_keys(path, std_version), rule)


def role_keys_from(table: pd.DataFrame, rule: ClassRule) -> dict[str, frozenset[str]]:
    """Per-role flat key sets of a table with ``key_a_flat`` and ``key_b_flat``."""
    return {
        rule.role_a: frozenset(table["key_a_flat"]),
        rule.role_b: frozenset(table["key_b_flat"]),
    }

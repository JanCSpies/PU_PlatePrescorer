"""Stage 4, clean: rxnutils actions from ``configs/clean.yml`` on the mapped reactions.

Roles come from here for every source (ADR 002): after ``reactants2reagents`` every molecule that
gives no atom to the product is a reagent. The CGR dynamic-bond count is recorded, never filtered on;
the positives stage filters it (benchmarks never are).
"""

from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa

# Importing these modules registers rxnutils' actions by name, as its own runner does.
import rxnutils.pipeline.actions.reaction_mod
import rxnutils.pipeline.actions.reaction_props  # noqa: F401
import yaml
from rxnutils.pipeline.base import create_action

from platepu.io import REJECTED_SCHEMA

# Columns the actions compute, with their types, so an empty input still gives a typed table.
COMPUTED = pa.schema(
    [
        ("clean_rsmi", pa.string()),
        ("n_reactants", pa.int64()),
        ("n_reagents", pa.int64()),
        ("n_products", pa.int64()),
        ("n_unmapped_product_atoms", pa.int64()),
        ("n_widow_product_atoms", pa.int64()),
        ("n_dynamic_bonds", pa.int64()),
    ]
)


# Stage 4's output: the reaction's hash, which is its only identity below stage 3 (ADR 043), then
# the computed columns.
CLEAN_SCHEMA = pa.schema([("rsmi_hash", pa.string()), *COMPUTED])


def load_pipeline(path: Path) -> dict[str, dict[str, Any]]:
    """The ordered rxnutils actions and their options from a YAML file."""
    pipeline: dict[str, dict[str, Any]] = yaml.safe_load(
        path.read_text(encoding="utf-8")
    )
    return pipeline


def clean_table(
    mapped: pa.Table,
    pipeline: Mapping[str, Mapping[str, Any]],
) -> tuple[pa.Table, pa.Table]:
    """Run the actions on stage 3's table; reject reactions with nothing left to classify.

    Reasons, first that applies: ``no_product``, ``no_reactant``, ``no_cgr``. A rejected row is
    named by its ``rsmi_hash``, written in the ``record_id`` column every rejected table has.

    Args:
        mapped: Stage 3 rows with ``rsmi_hash`` and ``mapped_rsmi``.
        pipeline: The rxnutils actions, from ``load_pipeline``.

    Raises:
        ValueError: if a ``mapped_rsmi`` is null. Stage 3 rejects failed mappings, so a null here
            means a broken input, and rxnutils would stop on it with a TypeError deep inside.
    """
    if mapped["mapped_rsmi"].null_count:
        raise ValueError(
            f"{mapped['mapped_rsmi'].null_count:,} rows have no mapped_rsmi; "
            "stage 3 should have rejected them"
        )
    data = mapped.to_pandas()
    for name, options in pipeline.items():
        data = create_action(name, **options)(data)
    reason = np.select(
        [
            data["n_products"].eq(0),
            data["n_reactants"].eq(0),
            data["n_dynamic_bonds"].isna(),
        ],
        ["no_product", "no_reactant", "no_cgr"],
        default="",
    )
    ok = reason == ""
    kept = data.loc[ok, CLEAN_SCHEMA.names].astype({"n_dynamic_bonds": "int64"})
    rejected = pd.DataFrame(
        {"record_id": data.loc[~ok, "rsmi_hash"], "reason": reason[~ok]}
    )
    return (
        pa.Table.from_pandas(kept, schema=CLEAN_SCHEMA, preserve_index=False),
        pa.Table.from_pandas(rejected, schema=REJECTED_SCHEMA, preserve_index=False),
    )

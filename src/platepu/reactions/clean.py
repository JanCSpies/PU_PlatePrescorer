"""Stage 4, clean: rxnutils actions from ``configs/clean.yml`` on the mapped reactions.

Roles come from here for every source (ADR 002): after ``reactants2reagents`` every molecule that
gives no atom to the product is a reagent. The CGR dynamic-bond count is recorded, never filtered on;
the positives stage filters it (benchmarks never are).
"""

from collections.abc import Mapping, Sequence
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

# Identity columns of the per-source (benchmark) layout; the literature keeps only rsmi_hash (ADR 043).
RECORD_IDS = ("record_id", "licence", "rsmi_hash")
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


def clean_schema(ids: Sequence[str]) -> pa.Schema:
    """The schema of ``clean_table``'s output: the identity columns (strings), then ``COMPUTED``."""
    return pa.schema([(name, pa.string()) for name in ids] + list(COMPUTED))


def load_pipeline(path: Path) -> dict[str, dict[str, Any]]:
    """The ordered rxnutils actions and their options from a YAML file."""
    pipeline: dict[str, dict[str, Any]] = yaml.safe_load(
        path.read_text(encoding="utf-8")
    )
    return pipeline


def clean_table(
    mapped: pa.Table,
    pipeline: Mapping[str, Mapping[str, Any]],
    ids: Sequence[str] = RECORD_IDS,
) -> tuple[pa.Table, pa.Table]:
    """Run the actions on stage 3's table; reject reactions with nothing left to classify.

    Reasons, first that applies: ``no_product``, ``no_reactant``, ``no_cgr``.

    Args:
        mapped: Stage 3 rows with ``mapped_rsmi`` and the ``ids`` columns.
        pipeline: The rxnutils actions, from ``load_pipeline``.
        ids: Identity columns kept, in this order; the first is the reject key.

    Raises:
        ValueError: if a ``mapped_rsmi`` is null. Stage 3 rejects failed mappings, so a null here
            means a broken input, and rxnutils would stop on it with a TypeError deep inside.
    """
    if mapped["mapped_rsmi"].null_count:
        raise ValueError(
            f"{mapped['mapped_rsmi'].null_count:,} rows have no mapped_rsmi; "
            "stage 3 should have rejected them"
        )
    schema = clean_schema(ids)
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
    kept = data.loc[ok, schema.names].astype({"n_dynamic_bonds": "int64"})
    rejected = pd.DataFrame({"record_id": data.loc[~ok, ids[0]], "reason": reason[~ok]})
    return (
        pa.Table.from_pandas(kept, schema=schema, preserve_index=False),
        pa.Table.from_pandas(rejected, schema=REJECTED_SCHEMA, preserve_index=False),
    )

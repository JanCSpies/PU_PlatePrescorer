"""The guard on the stage F table: stage S fits only on features built for its run.

A feature table leaves no trace of what it was built from, so the report beside it must vouch for
its bytes and agree with the run field by field. The check lives with the features: it is their
contract, read by stage S.
"""

from collections.abc import Mapping
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from platepu.features.substrate import TABLE_COLUMNS
from platepu.io import report_path, vouched_report


def check_feature_table(path: Path, wanted: Mapping[str, Any]) -> None:
    """Check the stage F table and report against this run.

    The schema must be exactly ``TABLE_COLUMNS`` and the fingerprint a fixed-size list of uint8
    counts of the configured width. What the table was built from leaves no trace in it, so the
    report beside it must vouch for the table's bytes and agree with ``wanted`` field by field: the class, the space, the feature
    settings, the hashes of the positives and of the space table, and the digest of the class config's content.
    Fit only on a table that matches the positives, space and class rule.

    Raises:
        ValueError: any of the above fails, or the table or its report is missing or unreadable.
            Every message names the path and ends in the stage to re-run.
    """
    if not path.exists():
        raise ValueError(
            f"the feature table is missing: no file at {path}; run stage F"
        )
    schema = pq.read_schema(path)
    missing = [name for name in TABLE_COLUMNS if name not in schema.names]
    unexpected = [name for name in schema.names if name not in TABLE_COLUMNS]
    if missing or unexpected:
        raise ValueError(
            f"{path} is not a stage F table of this code: missing column(s) {missing}, "
            f"unexpected column(s) {unexpected}; re-run stage F"
        )
    near_bits = wanted["features"]["near_bits"]
    if schema.field("morgan_near").type != pa.list_(pa.uint8(), near_bits):
        raise ValueError(
            f"{path} holds morgan_near as {schema.field('morgan_near').type}, not as {near_bits} "
            "uint8 counts; re-run stage F"
        )
    report = vouched_report(path, "stage F")
    try:
        written = {key: report[key] for key in wanted}
    except KeyError as error:
        raise ValueError(
            f"{report_path(path)} does not record {sorted(wanted)} ({error}); re-run stage F"
        ) from error
    differing = sorted(key for key in wanted if written[key] != wanted[key])
    if differing:
        raise ValueError(
            f"{path} was not built for this run; {differing} differ: it records "
            f"{ {key: written[key] for key in differing}!r}, the run has "
            f"{ {key: wanted[key] for key in differing}!r}; re-run stage F"
        )

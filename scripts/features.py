"""Stage F: one row of features per substrate (docs/design/modeling.md, "Stage F — features").

Reads the positives (``<root>/positives/<class>/positives.parquet``, every family) and the library
(``<root>/private/library/<class>.parquet``). The scored rows of a validation set were a third input
until 2026-12-05; they were dropped with the model comparisons, after measuring that no key the
validation set shares with P or the library carries a second SMILES, so no kept substrate's
representative -- and no kept fingerprint -- changes. Writes ``<root>/private/features/<class>/substrates.parquet`` (under
private/: it holds internal library rows) and ``.report.json`` with the size range per input, the
domain-shift record ("Stage F at full scale", ADR 050).

Usage:
    uv run python scripts/features.py amide_coupling ROOT
    uv run python scripts/features.py buchwald_hartwig ROOT
"""

import argparse
from collections.abc import Sequence
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa

from platepu.classify.engine import load_class
from platepu.features.substrate import (
    SIZE,
    SOURCES,
    FeatureConfig,
    load_feature_config,
    substrate_table,
)
from platepu.io import (
    write_report,
    write_table,
)


def to_arrow(table: pd.DataFrame, widths: dict[str, int]) -> pa.Table:
    """The table with each fingerprint column as a fixed-size list of uint8."""
    arrow = pa.Table.from_pandas(table.drop(columns=list(widths)), preserve_index=False)
    for column, n_bits in widths.items():
        counts = np.concatenate(table[column].to_list())
        arrow = arrow.append_column(
            column,
            pa.FixedSizeListArray.from_arrays(
                pa.array(counts, type=pa.uint8()), n_bits
            ),
        )
    return arrow


def by_input(table: pd.DataFrame) -> dict[str, object]:
    """Per input and role: how many keys, and min / median / max of the substrate's size.

    The nine hand-written descriptors and the amine subclass counts stood here too until
    2026-12-05; they left stage F with the baselines that read them.
    """
    report: dict[str, object] = {}
    for source in SOURCES:
        for role, rows in table[table[f"in_{source}"]].groupby("role"):
            stats = rows[SIZE].agg(["min", "median", "max"])
            report[f"{source}_{role}"] = {
                "keys": len(rows),
                SIZE: [float(value) for value in stats],
            }
    return report


def overlaps(table: pd.DataFrame) -> dict[str, dict[str, int]]:
    """Per role: keys seen in two inputs."""
    report = {}
    for role, rows in table.groupby("role"):
        report[str(role)] = {
            f"{first}_{second}": int((rows[f"in_{first}"] & rows[f"in_{second}"]).sum())
            for first, second in (("positives", "library"),)
        }
    return report


def morgan_summary(table: pd.DataFrame, column: str) -> dict[str, float | int]:
    """Largest count, mean number of set bits per substrate, bits never set, of one Morgan block."""
    counts = np.stack(table[column].to_list())
    return {
        "max_count": int(counts.max()),
        "mean_nonzero_bits": round(float((counts > 0).sum(axis=1).mean()), 2),
        "bits_never_set": int((counts.sum(axis=0) == 0).sum()),
    }


def features_report(
    args: argparse.Namespace,
    config: FeatureConfig,
    rows_in: dict[str, int],
    table: pd.DataFrame,
) -> dict[str, object]:
    """The stage report: inputs, the feature settings, overlaps and the domain-shift record.

    ``features`` is the whole ``FeatureConfig``, not only the distance. None of its three fields is
    recoverable from the table -- the radius and the distance leave no trace in the schema at all --
    so this block is the only record of what the fingerprints mean, and ``score/bound.py::
    check_feature_table`` refuses a table whose block differs from the run's own config.
    """
    return {
        "stage": "features",
        "class": args.name,
        "features": asdict(config),
        "rows_in": rows_in,
        "rows_out": table["role"].value_counts().to_dict(),
        "std_version": sorted(set(table["std_version"])),
        "keys_with_several_smiles": sorted(
            table.loc[table["n_smiles"] > 1, "key_stereo"]
        ),
        "overlaps": overlaps(table),
        "by_input": by_input(table),
        "morgan_near": morgan_summary(table, "morgan_near"),
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Build the feature table of one class and its report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    args = parser.parse_args(argv)

    class_path = Path(f"configs/classes/{args.name}.yml")
    config_path = Path("configs/features.yml")
    rule = load_class(class_path)
    config = load_feature_config(config_path, args.name)
    positives = pd.read_parquet(
        args.root / "positives" / args.name / "positives.parquet"
    )
    library = pd.read_parquet(
        args.root / "private" / "library" / f"{args.name}.parquet"
    )
    table = substrate_table(positives, library, rule, config)
    out = args.root / "private" / "features" / args.name / "substrates.parquet"
    # Named explicitly: a fingerprint column left out here is written as a variable-length list and
    # its configured width is never enforced (this happened to `morgan_near` until 2026-11-03).
    widths = {"morgan_near": config.near_bits}
    write_table(to_arrow(table, widths), out, root=args.root)

    rows_in = {
        "positives": len(positives),
        "library": len(library),
    }
    report = features_report(args, config, rows_in, table)
    write_report(out.with_suffix(".report.json"), report, [class_path, config_path])
    print(f"{args.name}: {len(table):,} substrates -> {out}")


if __name__ == "__main__":
    main()

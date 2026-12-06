"""Stage F: one row of features per substrate (docs/design/modeling.md, "Stage F — features of a space").

Reads the positives (``<root>/positives/<class>/positives.parquet``, every family) and the
substrate table of the space to be ranked (``io.space_path``). Writes
``<root>/private/features/<class>/<space>.parquet`` and its report, which records the space, the
feature settings and the size range per input.

Usage:
    uv run python scripts/features.py amide_coupling ROOT --space library
    uv run python scripts/features.py buchwald_hartwig ROOT --space library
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
    features_path,
    positives_path,
    read_table,
    sha256,
    space_path,
    write_report,
    write_table,
)
from platepu.library.pairs import PAIR_STRUCTURE_COLUMNS, SPACE_COLUMNS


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
    """Per input and role: how many keys, and min / median / max of the substrate's size."""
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
    """Per role: how many substrates of the space the literature's positives also hold."""
    report = {}
    for role, rows in table.groupby("role"):
        in_both = rows["in_positives"] & rows["in_space"]
        report[str(role)] = {"positives_space": int(in_both.sum())}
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
    """The stage report: inputs, the feature settings, overlaps and the size range per input.

    ``features`` is the whole ``FeatureConfig``. The radius and the distance leave no trace in the
    table, so this block is the only record of what the fingerprints mean, and stage S refuses a
    table whose block, class or space differs from its own run's (``scripts/score.py``). ``main``
    adds the hashes of the two input tables and of the class config, which stage S checks too.
    """
    return {
        "stage": "features",
        "class": args.name,
        "space": args.space,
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
    parser.add_argument("--space", required=True)
    args = parser.parse_args(argv)

    class_path = Path(f"configs/classes/{args.name}.yml")
    config_path = Path("configs/features.yml")
    rule = load_class(class_path)
    config = load_feature_config(config_path, args.name)
    paths = {
        "positives": positives_path(args.root, args.name),
        "space": space_path(args.root, args.name, args.space),
    }
    # Structure columns only, by name: a table put in the positives' place by mistake cannot hand
    # this stage a column it did not ask for (ADR 061).
    positives = read_table(paths["positives"], PAIR_STRUCTURE_COLUMNS, "the positives")
    space = read_table(paths["space"], SPACE_COLUMNS, f"the space {args.space!r}")
    table = substrate_table(positives, space, rule, config)
    out = features_path(args.root, args.name, args.space)
    # Named explicitly: a fingerprint column left out here is written as a variable-length list and
    # its configured width is never enforced (this happened to `morgan_near` until 2026-11-03).
    widths = {"morgan_near": config.near_bits}
    write_table(to_arrow(table, widths), out, root=args.root)

    rows_in = {"positives": len(positives), "space": len(space)}
    report = features_report(args, config, rows_in, table)
    # What the fingerprints were computed from. Stage S compares these with its own inputs, so a
    # table left over from another positives table, another space or another class rule is refused
    # instead of being fitted on (ADR 056).
    report["inputs_sha256"] = {name: sha256(path) for name, path in paths.items()}
    report["class_config_sha256"] = sha256(class_path)
    report["table_sha256"] = sha256(out)
    write_report(out.with_suffix(".report.json"), report, [class_path, config_path])
    print(f"{args.name} {args.space}: {len(table):,} substrates -> {out}")


if __name__ == "__main__":
    main()

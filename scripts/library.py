"""An inventory as a space: the compounds one laboratory can use in one reaction class.

Writes the space table (``io.space_path``: one row per usable compound), ``.rejected.parquet``
(containers with a reason) and ``.report.json``. ``--space`` names the inventory, so a second
laboratory's shelf is a second space and nothing else changes.

Usage:
    uv run python scripts/library.py amide_coupling INVENTORY.xlsx ROOT --space library
"""

import argparse
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from platepu.classify.engine import ClassRule, load_class
from platepu.io import (
    rejected_path,
    report_path,
    space_path,
    write_report,
    write_table,
)
from platepu.library.inventory import library_table, read_inventory
from platepu.library.pairs import FLAT_KEYS
from platepu.standardise.molecule import load_std_config


def positives_per_role(
    root: Path, name: str, compounds: pd.DataFrame, rule: ClassRule
) -> dict[str, int]:
    """Library compounds per role that literature P (family ``all``) also holds; counted only."""
    positives = pq.read_table(
        root / "positives" / name / "positives.parquet",
        columns=["family", *FLAT_KEYS],
        filters=[("family", "==", "all")],
    ).to_pandas()
    seen = {
        rule.role_a: set(positives["key_a_flat"]),
        rule.role_b: set(positives["key_b_flat"]),
    }
    return dict(
        Counter(
            role
            for role, key in zip(compounds["role"], compounds["key_flat"], strict=True)
            if key in seen[role]
        )
    )


def report(
    args: argparse.Namespace,
    tables: tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame],
    rule: ClassRule,
) -> dict[str, object]:
    """The report, built before anything is written so a failure leaves no half-updated output."""
    inventory, compounds, rejected = tables
    return {
        "stage": "library",
        "class": args.name,
        "space": args.space,
        "containers": len(inventory),
        "compounds_per_role": dict(Counter(compounds["role"])),
        "containers_per_role": {
            r: int(n)
            for r, n in compounds.groupby("role")["n_containers"].sum().items()
        },
        "rejected": dict(Counter(rejected["reason"])),
        "in_positives_per_role": positives_per_role(
            args.root, args.name, compounds, rule
        ),
    }


def read_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    """The command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="class name, e.g. amide_coupling")
    parser.add_argument("inventory", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--space", required=True, help="the name of this inventory's space"
    )
    parser.add_argument(
        "--standardise", type=Path, default=Path("configs/standardise.yml")
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> None:
    """Read the inventory, keep compounds that fit one role of the class, write the library."""
    args = read_arguments(argv)
    start = time.perf_counter()
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule, std = load_class(class_path), load_std_config(args.standardise)

    inventory = read_inventory(args.inventory)
    compounds, rejected = library_table(inventory, rule, std)

    counts = report(args, (inventory, compounds, rejected), rule)
    out = space_path(args.root, args.name, args.space)
    for table, path in ((compounds, out), (rejected, rejected_path(out))):
        write_table(
            pa.Table.from_pandas(table, preserve_index=False), path, root=args.root
        )
    counts["seconds"] = round(time.perf_counter() - start, 1)
    write_report(report_path(out), counts, configs=[class_path, args.standardise])
    print(
        f"{args.name} {args.space}: {counts['compounds_per_role']} compounds, "
        f"{len(rejected):,} rejected -> {out}"
    )


if __name__ == "__main__":
    main()

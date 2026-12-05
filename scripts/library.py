"""Lab substrate library for one reaction class, from the group's inventory export (private).

Writes ``<root>/private/library/<class>.parquet`` (one row per usable compound), ``.rejected.parquet``
(containers with a reason) and ``.report.json``. The class's test substrates are refused
(docs/design/rebuild.md, "Library, the plate frame"); a validation set was flagged beside them until
2026-12-05, when the validation sets left the pipeline. The test set is named, not given as a path:
``configs/benchmarks/<name>.yml`` must say this class and ``split: test``, and its label table is
read for its key columns and ``std_version`` only -- never for a label. Whether the class has a test
set at all is read from those configs (``io.class_test_benchmarks``), so ``--test`` is
required where one exists and refused where none does.

Usage:
    uv run python scripts/library.py amide_coupling INVENTORY.xlsx ROOT --test chemlex
"""

import argparse
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from platepu.benchmarks.keys import KEY_COLUMNS, role_keys, role_keys_from
from platepu.classify.engine import ClassRule, load_class
from platepu.io import (
    benchmark_labels,
    class_test_benchmarks,
    sha256,
    write_report,
    write_table,
)
from platepu.library.inventory import library_table, read_inventory
from platepu.standardise.molecule import StdConfig, load_std_config


def positives_per_role(
    root: Path, name: str, compounds: pd.DataFrame, rule: ClassRule
) -> dict[str, int]:
    """Library compounds per role that literature P (family ``all``) also holds; counted only."""
    positives = pq.read_table(
        root / "positives" / name / "positives.parquet",
        columns=["family", *KEY_COLUMNS],
        filters=[("family", "==", "all")],
    ).to_pandas()
    seen = role_keys_from(positives, rule)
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
    labels: dict[str, Path],
) -> dict[str, object]:
    """The report, built before anything is written so a failure leaves no half-updated output."""
    inventory, compounds, rejected = tables
    return {
        "stage": "library",
        "class": args.name,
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
        # Named explicitly, so "this class has no test set" is a statement in the report and not
        # the absence of one (data-guardian, 2026-12-05).
        "test_benchmarks": class_test_benchmarks(args.name),
        "labels": {
            split: {"path": str(path), "sha256": sha256(path)}
            for split, path in labels.items()
        },
    }


def expected_version(rule: ClassRule, std: StdConfig) -> str:
    """The ``std_version`` the class's substrate policy writes (``substrate_policy``)."""
    return rule.std_version or std.std_version


def main(argv: Sequence[str] | None = None) -> None:
    """Read the inventory, keep compounds that fit one role of the class, write the library."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="class name, e.g. amide_coupling")
    parser.add_argument("inventory", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--standardise", type=Path, default=Path("configs/standardise.yml")
    )
    parser.add_argument(
        "--test",
        help="the class's test benchmark; required for a class that has one and refused for a "
        "class that has none, which since 2026-12-05 is Buchwald-Hartwig (ADR 055)",
    )
    args = parser.parse_args(argv)

    # From the benchmark configs, never from the operator's word. `--test` was merely optional for
    # one day, and an amide run that omitted it put the Chemlex test substrates into the plate frame
    # with no `test_substrate` rejection and no error (data-guardian BLOCK, 2026-12-05).
    expected = class_test_benchmarks(args.name)
    if expected and not args.test:
        parser.error(
            f"class {args.name} has the test benchmark(s) {expected}; name one with --test so its "
            "substrates are refused from the plate frame (ADR 047 item 2)"
        )
    if args.test and not expected:
        parser.error(
            f"class {args.name} has no test benchmark in configs/benchmarks/, so there are no test "
            f"substrates to refuse; drop --test {args.test}"
        )

    start = time.perf_counter()
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule, std = load_class(class_path), load_std_config(args.standardise)
    # No test set means no substrate to refuse, and the report's empty `labels` says so rather
    # than showing a count of 0 that a reader could mistake for "checked and none found".
    labels = (
        {"test": benchmark_labels(args.root, args.test, rule.name, "test")}
        if args.test
        else {}
    )
    version = expected_version(rule, std)
    inventory = read_inventory(args.inventory)
    compounds, rejected = library_table(
        inventory,
        rule,
        std,
        role_keys(labels["test"], rule, version)
        if labels
        else dict.fromkeys((rule.role_a, rule.role_b), frozenset()),
    )
    counts = report(args, (inventory, compounds, rejected), rule, labels)
    out = args.root / "private" / "library" / args.name
    for table, suffix in ((compounds, ".parquet"), (rejected, ".rejected.parquet")):
        write_table(
            pa.Table.from_pandas(table, preserve_index=False),
            out.with_suffix(suffix),
            root=args.root,
        )
    counts["seconds"] = round(time.perf_counter() - start, 1)
    write_report(
        out.with_suffix(".report.json"), counts, configs=[class_path, args.standardise]
    )
    print(
        f"{args.name}: {counts['compounds_per_role']} compounds, {len(rejected):,} rejected"
    )


if __name__ == "__main__":
    main()

"""An inventory as a space: the compounds one laboratory can use in one reaction class.

Writes the space table (``io.space_path``: one row per usable compound), ``.rejected.parquet``
(containers with a reason) and ``.report.json``. ``--space`` names the inventory, so a second
laboratory's shelf is a second space and nothing else changes (docs/design/modeling.md, "A space").

The class's test substrates are refused (docs/design/rebuild.md, "Library, the plate frame"). The
test set is named, not given as a path: ``configs/benchmarks/<name>.yml`` must say this class and
``split: test``, and its label table is read for its key columns and ``std_version`` only, never
for a label. Whether the class has a test set at all is read from those configs
(``io.class_test_benchmarks``), so ``--test`` is required where one exists and refused where none
does.

Usage:
    uv run python scripts/library.py amide_coupling INVENTORY.xlsx ROOT --space library --test chemlex
"""

import argparse
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from platepu.benchmarks.keys import role_keys, role_keys_from
from platepu.classify.engine import ClassRule, load_class
from platepu.io import (
    benchmark_labels,
    class_test_benchmarks,
    rejected_path,
    report_path,
    sha256,
    space_path,
    write_report,
    write_table,
)
from platepu.library.inventory import library_table, read_inventory
from platepu.library.pairs import FLAT_KEYS
from platepu.standardise.molecule import StdConfig, load_std_config


def positives_per_role(
    root: Path, name: str, compounds: pd.DataFrame, rule: ClassRule
) -> dict[str, int]:
    """Library compounds per role that literature P (family ``all``) also holds; counted only."""
    positives = pq.read_table(
        root / "positives" / name / "positives.parquet",
        columns=["family", *FLAT_KEYS],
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
    labels_path: Path | None,
) -> dict[str, object]:
    """The report, built before anything is written so a failure leaves no half-updated output.

    ``labels`` names the test set's label table by path and hash, and is empty for a class without
    a test set: no substrate was refused, which is not the same as "checked and none found".
    """
    inventory, compounds, rejected = tables
    labels = {}
    if labels_path is not None:
        labels["test"] = {"path": str(labels_path), "sha256": sha256(labels_path)}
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
        # Named explicitly, so "this class has no test set" is a statement in the report and not
        # the absence of one (data-guardian, 2026-12-05).
        "test_benchmarks": class_test_benchmarks(args.name),
        "labels": labels,
    }


def read_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    """The arguments, once ``--test`` agrees with the benchmark configs of the class.

    Whether a class has a test set is read from ``configs/benchmarks/``, never taken from the
    operator's word. ``--test`` was merely optional for one day, and an amide run that omitted it
    put the Chemlex test substrates into the plate frame with no ``test_substrate`` rejection and
    no error (data-guardian BLOCK, 2026-12-05).
    """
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
    parser.add_argument(
        "--test",
        help="the class's test benchmark; required for a class that has one and refused for a "
        "class that has none, which since 2026-12-05 is Buchwald-Hartwig (ADR 055)",
    )
    args = parser.parse_args(argv)
    expected = class_test_benchmarks(args.name)
    if expected and not args.test:
        parser.error(
            f"class {args.name} has the test benchmark(s) {expected}; name one with --test so its "
            "substrates are refused from the plate frame (ADR 047 item 2)"
        )
    if len(expected) > 1:
        parser.error(
            f"class {args.name} has the test benchmarks {expected}; the library refuses the "
            "substrates of one test benchmark, and refusing several is not built because no "
            "class has several. Naming one would let the substrates of the others into the frame"
        )
    if args.test and not expected:
        parser.error(
            f"class {args.name} has no test benchmark in configs/benchmarks/, so there are no test "
            f"substrates to refuse; drop --test {args.test}"
        )
    return args


def refused_substrates(
    labels_path: Path | None, rule: ClassRule, std: StdConfig
) -> dict[str, frozenset[str]]:
    """The flat keys the space must refuse, per role; none for a class without a test set.

    The keys must come from the standardisation this class's substrates are written under
    (``substrate_policy``); ``role_keys`` refuses a label table of another one.
    """
    if labels_path is None:
        return dict.fromkeys((rule.role_a, rule.role_b), frozenset())
    return role_keys(labels_path, rule, rule.std_version or std.std_version)


def main(argv: Sequence[str] | None = None) -> None:
    """Read the inventory, keep compounds that fit one role of the class, write the library."""
    args = read_arguments(argv)
    start = time.perf_counter()
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule, std = load_class(class_path), load_std_config(args.standardise)
    labels_path = (
        benchmark_labels(args.root, args.test, rule.name) if args.test else None
    )

    inventory = read_inventory(args.inventory)
    compounds, rejected = library_table(
        inventory, rule, std, refused_substrates(labels_path, rule, std)
    )

    counts = report(args, (inventory, compounds, rejected), rule, labels_path)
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

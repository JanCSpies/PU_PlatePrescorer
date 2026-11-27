"""Lab substrate library for one reaction class, from the group's inventory export (private).

Writes ``<root>/private/library/<class>.parquet`` (one row per usable compound), ``.rejected.parquet``
(containers with a reason) and ``.report.json``. The class's test substrates are refused and its
validation substrates flagged (docs/design/rebuild.md, "Library, the plate frame"). Both sets are
named, not given as paths: each name's ``configs/benchmarks/<name>.yml`` must say this class and the
expected ``split``, so a test set cannot be passed as the validation set, and its label table is
read for its key columns and ``std_version`` only.

Usage:
    uv run python scripts/library.py buchwald_hartwig INVENTORY.xlsx ROOT --test bh_hte --validation jacs25
    uv run python scripts/library.py amide_coupling INVENTORY.xlsx ROOT --test chemlex --validation aichemeco
"""

import argparse
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

from platepu.classify.engine import ClassRule, load_class
from platepu.io import sha256, write_report, write_table
from platepu.library.inventory import library_table, read_inventory
from platepu.standardise.molecule import StdConfig, load_std_config

KEY_COLUMNS = ["key_a_flat", "key_b_flat"]


def labels_path(root: Path, benchmark: str, rule: ClassRule, split: str) -> Path:
    """The label table of ``benchmark``, once its YAML says this class and ``split``.

    Raises:
        ValueError: The benchmark belongs to another class or is not a ``split`` set.
    """
    config = yaml.safe_load(
        Path(f"configs/benchmarks/{benchmark}.yml").read_text(encoding="utf-8")
    )
    if config["class"] != rule.name or config.get("split") != split:
        raise ValueError(
            f"{benchmark} is a {config.get('split')!r} set of {config['class']}, "
            f"not the {split} set of {rule.name}"
        )
    return root / "private" / "benchmarks" / benchmark / "labels.parquet"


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
        "in_validation_per_role": dict(
            Counter(compounds.loc[compounds["in_validation"], "role"])
        ),
        "in_positives_per_role": positives_per_role(
            args.root, args.name, compounds, rule
        ),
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
    parser.add_argument("--test", required=True, help="the class's test benchmark")
    parser.add_argument("--validation", required=True, help="its validation benchmark")
    args = parser.parse_args(argv)

    start = time.perf_counter()
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule, std = load_class(class_path), load_std_config(args.standardise)
    labels = {
        split: labels_path(args.root, getattr(args, split), rule, split)
        for split in ("test", "validation")
    }
    version = expected_version(rule, std)
    inventory = read_inventory(args.inventory)
    compounds, rejected = library_table(
        inventory,
        rule,
        std,
        role_keys(labels["test"], rule, version),
        role_keys(labels["validation"], rule, version),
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

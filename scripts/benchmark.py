"""Stage 7b, benchmark: reaction-level test labels for one HTE benchmark (docs/design/rebuild.md).

Reads the benchmark's ``1_records.parquet`` (roles from its own columns), its ``5_classified.parquet``
(mapping check only) and the raw file (splits); writes ``<root>/private/benchmarks/<name>/labels.parquet`` and
``labels.report.json``.

A benchmark whose YAML says ``label_source: authors`` (JnJ25 of bh-hte-ood, ADR 041) takes the
authors' published label instead, from the pinned raw file, and needs no mapping; its report holds
structure counts only, because all of it is test (docs/design/rebuild.md, "JnJ25 of bh-hte-ood").

Usage:
    uv run python scripts/benchmark.py chemlex ROOT RAW_FILE [--config configs/benchmarks/chemlex.yml]
    uv run python scripts/benchmark.py bh_hte ROOT BH_HTE_Curated_Dataset_v20260219.csv
"""

import argparse
import hashlib
import io
import time
from collections import Counter
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

from platepu.benchmarks.labels import load_label_rule
from platepu.benchmarks.measurements import (
    authors_reaction_labels,
    measurements,
    reaction_labels,
)
from platepu.classify.engine import ClassRule, load_class
from platepu.ingest.bh_hte import authors_labels, read_bh_hte
from platepu.ingest.chemlex import load_chemlex, splits_from_table
from platepu.ingest.record import records_to_table
from platepu.io import source_dir, write_report, write_table
from platepu.positives.build import group_fails
from platepu.standardise.molecule import load_std_config

# Benchmark-specific split readers, like the adapters in ingest.py: raw file -> splits with record_id.
SPLITS: dict[str, Callable[[Path], pd.DataFrame]] = {
    "chemlex": lambda path: splits_from_table(load_chemlex(path)).assign(
        record_id=lambda t: "chemlex:" + t["source_id"]
    ),
}


def summary(labels: pd.DataFrame, measured: pd.DataFrame) -> dict[str, object]:
    """Counts for the report: rows, class fit, statuses, positives, both-unseen test, mapping check."""
    labelled = labels[labels["label"].notna()]
    test = (
        labelled[labelled.get("both_unseen") == "test"]
        if "both_unseen" in labels
        else labelled[:0]
    )
    # Every share below averages over the rows **outside** the test side. Removing the test-only
    # mean on 2026-10-22 was not enough: `positive_share` and `top_conditions` still averaged over
    # every labelled row, so a test-side outcome was published per condition and overall. This is a
    # counting path, not the final evaluation (CLAUDE.md §6: never tune on TEST).
    outside = labelled.drop(test.index)
    top = outside.groupby("condition").agg(
        n=("label", "size"), positive=("label", "mean")
    )
    return {
        "rows": len(measured),
        "rows_in_class": int(measured["in_class"].sum()),
        "reactions": len(labels),
        "status": dict(Counter(labels["status"])),
        "labelled": len(labelled),
        "labelled_outside_test": len(outside),
        "positive_share_outside_test": round(float(outside["label"].mean()), 4)
        if len(outside)
        else None,
        "both_unseen_test": len(test),
        "top_conditions_outside_test": {
            cond: {"reactions": int(r.n), "positive_share": round(float(r.positive), 4)}
            for cond, r in top.sort_values("n", ascending=False).head(5).iterrows()
        },
        "split_conflicts": int(labels["split_conflict"].sum()),
        "reactions_not_all_mapped_in_class": int(
            (labels["n_mapped_in_class"] < labels["n_measurements"]).sum()
        ),
    }


def structure_summary(
    labels: pd.DataFrame, measured: pd.DataFrame, rule: ClassRule
) -> dict[str, object]:
    """Structure counts of a test-only benchmark: no label count or share (ADR 041 point 6)."""
    pairs = labels.groupby(["key_a_stereo", "key_b_stereo"]).size()
    return {
        "rows": len(measured),
        "rows_in_class": int(measured["in_class"].sum()),
        "reactions": len(labels),
        "pairs": len(pairs),
        "conditions_per_pair": {
            str(n): int(count) for n, count in pairs.value_counts().sort_index().items()
        },
        "reactions_outside_single_site": int(group_fails(labels, rule).sum()),
    }


def pinned_bytes(raw: Path, expected: str) -> bytes:
    """The raw file's bytes, read once, when they are the pinned ones (ADR 041 point 4).

    Hashing and parsing the same bytes means the checked file is the parsed file.

    Raises:
        ValueError: The sha256 differs from the pinned one; nothing is read from the file.
    """
    data = raw.read_bytes()
    found = hashlib.sha256(data).hexdigest()
    if found != expected:
        raise ValueError(f"{raw}: sha256 {found} is not the pinned {expected}")
    return data


def check_records(records: pa.Table, data: bytes) -> None:
    """The stage-1 records are the pinned file's, so labels by record id land on the right rows.

    Raises:
        ValueError: The records differ from those rebuilt from the pinned bytes.
    """
    rebuilt = records_to_table(read_bh_hte(io.BytesIO(data))[0])
    columns = ["record_id", "reactants", "agents", "solvents", "products"]
    given = records.select(columns).sort_by("record_id")
    if not given.equals(rebuilt.select(columns).sort_by("record_id")):
        raise ValueError(
            "1_records was not ingested from the pinned raw file; re-run ingest"
        )


def build(
    args: argparse.Namespace, config: dict[str, Any], rule: ClassRule
) -> tuple[pd.DataFrame, dict[str, object]]:
    """The labels and the report counts, by the benchmark's ``label_source``."""
    folder = source_dir(args.root, args.name)
    records = pq.read_table(folder / "1_records.parquet")
    std = load_std_config(args.standardise)
    if config["label_source"] == "authors":
        data = pinned_bytes(args.raw, config["raw_sha256"])
        check_records(records, data)
        measured = measurements(records, rule, std)
        labels = authors_reaction_labels(measured, authors_labels(io.BytesIO(data)))
        return labels, structure_summary(labels, measured, rule)
    measured = measurements(records, rule, std)
    classified = pq.read_table(folder / "5_classified.parquet").to_pandas()
    mapped = classified.loc[classified["class"] == config["class"], "record_id"]
    labels = reaction_labels(
        measured,
        SPLITS[args.name](args.raw),
        config["reaction_splits"],
        load_label_rule(args.config),
        set(mapped),
    )
    return labels, summary(labels, measured)


def main(argv: Sequence[str] | None = None) -> None:
    """Build the benchmark's labels and write them with a report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", choices=["bh_hte", *sorted(SPLITS)])
    parser.add_argument("root", type=Path, help="output root, e.g. Datasets/derived")
    parser.add_argument("raw", type=Path, help="the benchmark's raw file")
    parser.add_argument("--config", type=Path)
    parser.add_argument(
        "--standardise", type=Path, default=Path("configs/standardise.yml")
    )
    args = parser.parse_args(argv)

    start = time.perf_counter()
    args.config = args.config or Path(f"configs/benchmarks/{args.name}.yml")
    config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    class_path = Path(f"configs/classes/{config['class']}.yml")
    labels, counts = build(args, config, load_class(class_path))
    labels = labels.assign(licence=config["licence"])
    out = args.root / "private" / "benchmarks" / args.name
    table = pa.Table.from_pandas(labels, preserve_index=False)
    write_table(table, out / "labels.parquet", root=args.root)
    report = {"stage": "benchmark", "benchmark": args.name, "class": config["class"]}
    report |= counts | {"seconds": round(time.perf_counter() - start, 1)}
    configs = [args.config, class_path, args.standardise]
    write_report(out / "labels.report.json", report, configs=configs)
    if config["label_source"] == "authors":  # all test: no share may be printed
        print(
            f"{args.name}: {report['reactions']:,} test reactions, {report['pairs']:,} pairs"
        )
    else:
        share = report["positive_share_outside_test"]
        print(
            f"{args.name}: {report['labelled']:,} labelled reactions, {share:.1%} positive"
        )


if __name__ == "__main__":
    main()

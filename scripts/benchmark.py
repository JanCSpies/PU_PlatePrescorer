"""Stage 7b, benchmark: reaction-level test labels for one HTE benchmark (docs/design/rebuild.md).

Reads the benchmark's ``1_records.parquet`` (roles from its own columns), its ``5_classified.parquet``
(mapping check only) and the raw file (splits); writes ``<root>/private/benchmarks/<name>/labels.parquet`` and
``labels.report.json``.

A benchmark whose YAML says ``label_source: authors`` (the bh-hte-ood sets) takes the authors'
published label instead, from the pinned raw file, and needs no mapping. With ``split: test``
(JnJ25, ADR 041) its report holds structure counts only; with ``split: validation`` (JACS.25,
ADR 046) rows sharing a JnJ25 substrate are flagged and the scored rows marked (ADR 049).

A benchmark whose YAML says ``label_source: any_well`` (AIChemEco, the amide validation set of
ADR 046) is also checked against its pinned raw file, yields included; a reaction is positive when
any of its wells reaches the cut-off, and its report may show shares (docs/design/rebuild.md,
"AIChemEco").

Usage:
    uv run python scripts/benchmark.py chemlex ROOT RAW_FILE [--config configs/benchmarks/chemlex.yml]
    uv run python scripts/benchmark.py bh_hte ROOT BH_HTE_Curated_Dataset_v20260219.csv
    uv run python scripts/benchmark.py jacs25 ROOT BH_HTE_Curated_Dataset_v20260219.csv
    uv run python scripts/benchmark.py aichemeco ROOT all_HTE_with_condition.csv
"""

import argparse
import functools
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

from platepu.benchmarks.keys import role_keys
from platepu.benchmarks.labels import load_label_rule
from platepu.benchmarks.measurements import (
    any_well_labels,
    authors_reaction_labels,
    measurements,
    reaction_labels,
)
from platepu.classify.engine import ClassRule, load_class
from platepu.ingest.aichemeco import condition_ids, read_aichemeco
from platepu.ingest.bh_hte import authors_labels, read_bh_hte
from platepu.ingest.chemlex import load_chemlex, splits_from_table
from platepu.ingest.record import records_to_table
from platepu.io import benchmark_labels, sha256, source_dir, write_report, write_table
from platepu.positives.build import group_fails
from platepu.standardise.molecule import StdConfig, load_std_config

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


def validation_summary(
    labels: pd.DataFrame, measured: pd.DataFrame
) -> dict[str, object]:
    """Counts of a validation set (AIChemEco); shares may be shown, every read is journalled.

    A pair is positive when any of its in-class reactions is (docs/design/rebuild.md, AIChemEco).
    """
    in_class = labels[labels["in_class"]]
    pair_label = in_class.groupby(["key_a_stereo", "key_b_stereo"])["label"].any()
    return {
        "rows": len(measured),
        "rows_in_class": int(measured["in_class"].sum()),
        "reactions": len(labels),
        "pairs": int(labels.groupby(["key_a_stereo", "key_b_stereo"]).ngroups),
        "conditions": int(labels["condition"].nunique()),
        "reactions_with_replicates": int((labels["n_measurements"] > 1).sum()),
        "positive_share_reactions_in_class": round(float(in_class["label"].mean()), 4),
        "positive_share_pairs_in_class": round(float(pair_label.mean()), 4),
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


# The adapters of the benchmarks read from pinned bytes, to rebuild their stage-1 records.
PINNED_READERS: dict[str, Callable[[io.BytesIO], Any]] = {
    "bh_hte": read_bh_hte,
    "jacs25": functools.partial(read_bh_hte, name="jacs25"),
    "aichemeco": read_aichemeco,
}
# What each set with the authors' labels is (docs/design/rebuild.md, "JACS.25 of bh-hte-ood"). Fixed
# here and checked against the YAML, so a config cannot turn JACS.25 into a test and skip ADR 049.
AUTHOR_SPLITS = {"bh_hte": "test", "jacs25": "validation"}


def check_records(records: pa.Table, data: bytes, name: str) -> None:
    """The stage-1 records are the pinned file's, so labels by record id land on the right rows.

    Raises:
        ValueError: The records differ from those rebuilt from the pinned bytes.
    """
    rebuilt = records_to_table(PINNED_READERS[name](io.BytesIO(data))[0])
    # The yields too: AIChemEco's labels come from the stage-1 yields, not from the raw bytes.
    columns = [
        "record_id", "reactants", "agents", "solvents", "products", "yield_pct", "yield_kind",
    ]  # fmt: skip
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
        return authors_build(args, config, rule, records, std)
    if config["label_source"] == "any_well":
        data = pinned_bytes(args.raw, config["raw_sha256"])
        check_records(records, data, args.name)
        measured = measurements(records, rule, std)
        min_pct = float(config["label_rule"]["positive_min_pct"])
        labels = any_well_labels(measured, condition_ids(io.BytesIO(data)), min_pct)
        shared = shares_named_test_substrate(args, config, rule, labels)
        labels = labels.assign(
            shares_test_substrate=shared, scored=scored_rows(labels, rule, shared)
        )
        scored = {
            "rows_scored": int(labels["scored"].sum()),
            "rows_sharing_test_substrate": int(shared.sum()),
            "rows_left_out_for_test_substrate": left_out(labels, rule, shared),
        }
        return labels, validation_summary(labels, measured) | scored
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


def authors_build(
    args: argparse.Namespace,
    config: dict[str, Any],
    rule: ClassRule,
    records: pa.Table,
    std: StdConfig,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Labels of a bh-hte-ood set from the authors' column: JnJ25 (test) or JACS.25 (validation).

    Raises:
        ValueError: ``split`` is missing or is not this set's (``AUTHOR_SPLITS``), the raw file
            is not the pinned one, or the stage-1 records are not the pinned file's.
    """
    split = config.get("split")
    if split != AUTHOR_SPLITS[args.name]:
        raise ValueError(
            f"{args.config}: split must be one of {sorted(set(AUTHOR_SPLITS.values()))} and "
            f"{AUTHOR_SPLITS[args.name]!r} for {args.name}, not {split!r}"
        )
    data = pinned_bytes(args.raw, config["raw_sha256"])
    check_records(records, data, args.name)
    measured = measurements(records, rule, std)
    labels = authors_reaction_labels(
        measured, authors_labels(io.BytesIO(data), args.name)
    )
    counts = structure_summary(labels, measured, rule)
    if split == "test":
        return labels, counts
    shared = shares_test_substrate(labels, data, rule, std)
    scored = scored_rows(labels, rule, shared)
    labels = labels.assign(shares_test_substrate=shared, scored=scored)
    lost = {"rows_left_out_for_test_substrate": left_out(labels, rule, shared)}
    return labels, counts | scored_summary(labels) | lost


def scored_rows(labels: pd.DataFrame, rule: ClassRule, shared: pd.Series) -> pd.Series:
    """Rows in class, inside the single-group rule, and sharing no test substrate (ADR 049, 052).

    The one place the scored rows of a validation set are decided; evaluation and stage F read
    the column (rebuild.md point 4, modeling.md "Stage F at full scale").
    """
    return labels["in_class"] & ~group_fails(labels, rule) & ~shared


def shares_test_substrate(
    labels: pd.DataFrame, data: bytes, rule: ClassRule, std: StdConfig
) -> pd.Series:
    """Rows whose aryl halide or amine has the flat key of a JnJ25 substrate of that role (ADR 049).

    The JnJ25 keys come from the JnJ25 rows of the same pinned bytes, through the same policy;
    their labels are never read.
    """
    test_records = records_to_table(read_bh_hte(io.BytesIO(data))[0])
    test = measurements(test_records, rule, std)
    return labels["key_a_flat"].isin(set(test["key_a_flat"])) | labels[
        "key_b_flat"
    ].isin(set(test["key_b_flat"]))


def left_out(labels: pd.DataFrame, rule: ClassRule, shared: pd.Series) -> int:
    """Rows the test-substrate flag alone keeps out of scoring: scorable without it, flagged."""
    scorable = scored_rows(labels, rule, pd.Series(False, index=labels.index))
    return int((scorable & shared).sum())


def shares_named_test_substrate(
    args: argparse.Namespace,
    config: dict[str, Any],
    rule: ClassRule,
    labels: pd.DataFrame,
) -> pd.Series:
    """Rows whose role-A or role-B flat key is a substrate of that role in the named test (ADR 052).

    The test is the one the validation config names; its label table is read for its key columns
    and ``std_version`` only, through the same reader stage L uses.

    Raises:
        ValueError: The config names no test, the name is not the class's test set, or the test's
            keys come from another standardisation than these labels.
    """
    if "test" not in config:
        raise ValueError(
            f"{args.config}: a validation set names its class's test (`test:`), whose "
            f"substrates its scored rows must not share (ADR 052)"
        )
    versions = set(labels["std_version"])
    if len(versions) != 1:
        raise ValueError(
            f"{args.name}: labels of {sorted(versions)}; the test keys are compared under one "
            f"standardisation (ADR 052)"
        )
    (version,) = versions
    path = benchmark_labels(args.root, config["test"], config["class"], "test")
    keys = role_keys(path, rule, version)
    return labels["key_a_flat"].isin(keys[rule.role_a]) | labels["key_b_flat"].isin(
        keys[rule.role_b]
    )


def scored_summary(labels: pd.DataFrame) -> dict[str, object]:
    """What a validation set scores: in class, inside the single-site rule, no test substrate."""
    scored = labels["scored"]
    share = labels.loc[scored, "label"].mean() if scored.any() else None
    return {
        "rows_sharing_test_substrate": int(labels["shares_test_substrate"].sum()),
        "rows_scored": int(scored.sum()),
        # None when nothing is scored: no share exists, and the counts are still written.
        "positive_share_scored": None if share is None else round(float(share), 4),
    }


def console_line(name: str, config: dict[str, Any], report: dict[str, Any]) -> str:
    """The one printed line; a test set's line holds structure counts only (ADR 041 point 6)."""
    if config["label_source"] == "authors" and config["split"] == "test":
        return (
            f"{name}: {report['reactions']:,} test reactions, {report['pairs']:,} pairs"
        )
    if config["label_source"] == "authors":
        share = report["positive_share_scored"]
        shown = "n/a" if share is None else f"{share:.1%}"
        return (
            f"{name}: {report['reactions']:,} reactions, {report['rows_scored']:,} scored "
            f"({report['rows_left_out_for_test_substrate']:,} left out for a test substrate), "
            f"{shown} of them positive"
        )
    if config["label_source"] == "any_well":
        share = report["positive_share_pairs_in_class"]
        return (
            f"{name}: {report['reactions']:,} reactions, {report['pairs']:,} pairs, "
            f"{report['rows_scored']:,} scored ({report['rows_left_out_for_test_substrate']:,} "
            f"left out for a test substrate), {share:.1%} of in-class pairs positive"
        )
    share = report["positive_share_outside_test"]
    return f"{name}: {report['labelled']:,} labelled reactions, {share:.1%} positive"


def main(argv: Sequence[str] | None = None) -> None:
    """Build the benchmark's labels and write them with a report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", choices=[*PINNED_READERS, *sorted(SPLITS)])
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
    # The bytes just written, so a later reader can tell this report's table from another.
    counts["table_sha256"] = sha256(out / "labels.parquet")
    report = {"stage": "benchmark", "benchmark": args.name, "class": config["class"]}
    report |= counts | {"seconds": round(time.perf_counter() - start, 1)}
    configs = [args.config, class_path, args.standardise]
    write_report(out / "labels.report.json", report, configs=configs)
    print(console_line(args.name, config, report))


if __name__ == "__main__":
    main()

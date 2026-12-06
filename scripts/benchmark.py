"""Stage 7b, benchmark: reaction-level test labels for one HTE benchmark (docs/design/rebuild.md).

Reads the benchmark's ``1_records.parquet`` (roles from its own columns) and the raw file (splits);
writes ``<root>/private/benchmarks/<name>/labels.parquet`` and ``labels.report.json``. Its settings
are ``configs/benchmarks/<name>.yml``, found by name like every other reader of that file finds it.

Until 2026-12-06 it also read the benchmark's own ``5_classified.parquet`` to count how many
measurements the atom mapping put in the class too (``n_mapped_in_class``). That count was the only
consumer of a second, per-source way of running stages 3 to 6, and nobody acted on it, so the count
and that mode are gone; the benchmark now needs stage 1 (ingest) only.

It also writes the benchmark's substrates as a **space** (``io.space_path``, named after the
benchmark; docs/design/modeling.md, "A space"): structures and keys only, no outcome column, so the
stages that rank that space cannot open a label.

**Chemlex is the only benchmark left since 2026-12-05.** The ``authors`` label source (the
bh-hte-ood sets JnJ25 and JACS.25) and the ``any_well`` source (AIChemEco) went with the validation
layer: both bh-hte-ood sets were measured to sit in a different chemical space from our literature
positives, and AIChemEco was already 96 % inside P. ``build`` refuses any other ``label_source``,
naming the config. Chemlex stays because it is the one-time held-out test of CLAUDE.md §1 and
because a reader must be able to rebuild its table from this repository (§8).

Usage:
    uv run python scripts/benchmark.py chemlex ROOT RAW_FILE
"""

import argparse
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
from platepu.benchmarks.measurements import measurements, reaction_labels
from platepu.classify.engine import ClassRule, load_class
from platepu.ingest.chemlex import load_chemlex, splits_from_table
from platepu.io import (
    check_known_keys,
    rejected_path,
    report_path,
    sha256,
    source_dir,
    space_path,
    write_report,
    write_table,
)
from platepu.library.pairs import PAIR_STRUCTURE_COLUMNS, space_of_pairs
from platepu.standardise.molecule import load_std_config

# The two `label_reactions` statuses that say the replicates agree. They differ in the direction of
# the outcome (all zero against all above the minimum), so the report merges them (``summary``).
REPLICATES_AGREE = frozenset({"all_zero", "all_above_min"})

# Benchmark-specific split readers, like the adapters in ingest.py: raw file -> splits with record_id.
SPLITS: dict[str, Callable[[Path], pd.DataFrame]] = {
    "chemlex": lambda path: splits_from_table(load_chemlex(path)).assign(
        record_id=lambda t: "chemlex:" + t["source_id"]
    ),
}


def summary(labels: pd.DataFrame, measured: pd.DataFrame) -> dict[str, object]:
    """Counts for the report: how many rows, reactions and labels there are, and nothing about them.

    This stage is the one place allowed to open a benchmark's outcome columns, because its whole job
    is to turn them into the label table (ADR 061 item 4). What it may **not** do is write a
    statistic of them, and until 2026-12-05 it did: ``positive_share_outside_test`` and a
    ``positive_share`` per condition for the top five conditions, both means of the ``label`` column.
    They covered only the rows Chemlex's own ``both_unseen`` leaves out of its test split, which was
    the fix of 2026-10-22 and is not enough -- since ADR 055 the **whole** Chemlex table is our one
    test set, read once under the pre-registration of ADR 059, so a mean of any of its labels is a
    test-side outcome published early. data-guardian blocked the commit over it; both fields are gone.

    ``status`` is reported with the two replicate-agreement values merged into ``replicates_agree``,
    for the same reason: ``all_zero`` against ``all_above_min`` is the direction of the outcome, and
    what this stage has to report is how many reactions are usable and why the rest are not.
    """
    labelled = labels[labels["label"].notna()]
    test = (
        labelled[labelled.get("both_unseen") == "test"]
        if "both_unseen" in labels
        else labelled[:0]
    )
    statuses = [
        "replicates_agree" if status in REPLICATES_AGREE else str(status)
        for status in labels["status"]
    ]
    return {
        "rows": len(measured),
        "rows_in_class": int(measured["in_class"].sum()),
        "reactions": len(labels),
        "status": dict(Counter(statuses)),
        "labelled": len(labelled),
        "labelled_outside_test": len(labelled) - len(test),
        "both_unseen_test": len(test),
        "split_conflicts": int(labels["split_conflict"].sum()),
    }


def build(
    args: argparse.Namespace, config_path: Path, config: dict[str, Any], rule: ClassRule
) -> tuple[pd.DataFrame, dict[str, object]]:
    """The labels and the report counts of the one remaining benchmark, Chemlex (the test set).

    The validation sets (AIChemEco, JACS.25) and the JnJ25 test set left the pipeline on
    2026-12-05: both bh-hte-ood sets sit in a different chemical space from our literature
    positives (measured that day: median nearest-neighbour Tanimoto 0.46 against 0.64 within P,
    and 6-12 % of their substrates in P at all), and AIChemEco was already 96 % inside P. The
    ``authors`` and ``any_well`` label sources went with them, so one source is left.
    """
    folder = source_dir(args.root, args.name)
    records = pq.read_table(folder / "1_records.parquet")
    std = load_std_config(args.standardise)
    if config["label_source"] != "conversions":
        raise ValueError(
            f"{config_path}: label_source must be 'conversions', not "
            f"{config['label_source']!r}; the authors' and any-well sources were removed with "
            f"the validation sets on 2026-12-05"
        )
    measured = measurements(records, rule, std)
    labels = reaction_labels(
        measured,
        SPLITS[args.name](args.raw),
        config["reaction_splits"],
        load_label_rule(config_path),
    )
    return labels, summary(labels, measured)


def console_line(name: str, report: dict[str, Any]) -> str:
    """The one printed line of a Chemlex run: how much was built, with no outcome in it.

    It printed the positive share until 2026-12-05 (ADR 061): a share of the one test set's labels,
    on the terminal of whoever built the table.
    """
    return (
        f"{name}: {report['reactions']:,} reactions, {report['labelled']:,} labelled, "
        f"{report['both_unseen_test']:,} on the both-unseen test side"
    )


def write_space(
    labels: pd.DataFrame, rule: ClassRule, out: Path, root: Path, configs: list[Path]
) -> None:
    """Write the benchmark's substrates as a space: the table, the rejected substrates, the report.

    The space is read off the structure columns of the label table and off nothing that depends on
    an outcome (ADR 061).
    """
    space, rejected = space_of_pairs(labels[PAIR_STRUCTURE_COLUMNS], rule)
    for table, path in ((space, out), (rejected, rejected_path(out))):
        write_table(pa.Table.from_pandas(table, preserve_index=False), path, root=root)
    report = {
        "stage": "benchmark_space",
        "class": rule.name,
        "space": out.stem,
        "substrates_per_role": dict(Counter(space["role"])),
        "rejected": dict(Counter(rejected["reason"])),
    }
    write_report(report_path(out), report, configs=configs)


def main(argv: Sequence[str] | None = None) -> None:
    """Build the benchmark's labels and its space, and write them with their reports."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", choices=sorted(SPLITS))
    parser.add_argument("root", type=Path, help="output root, e.g. Datasets/derived")
    parser.add_argument("raw", type=Path, help="the benchmark's raw file")
    parser.add_argument(
        "--standardise", type=Path, default=Path("configs/standardise.yml")
    )
    args = parser.parse_args(argv)

    start = time.perf_counter()
    config_path = Path(f"configs/benchmarks/{args.name}.yml")
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    # Stage B owns this file; a stale key here would sit unread until some later stage happened to
    # look at the same config (ADR 060).
    check_known_keys(config_path, config, "benchmark")
    if config["name"] != args.name:
        # Every other reader finds this file by its name; a copy under another name would be
        # read here as one benchmark and there as another.
        raise ValueError(
            f"{config_path} says name: {config['name']!r}; it must be {args.name!r}"
        )
    class_path = Path(f"configs/classes/{config['class']}.yml")
    rule = load_class(class_path)
    labels, counts = build(args, config_path, config, rule)
    labels = labels.assign(licence=config["licence"])
    out = args.root / "private" / "benchmarks" / args.name
    table = pa.Table.from_pandas(labels, preserve_index=False)
    write_table(table, out / "labels.parquet", root=args.root)
    # The bytes just written, so a later reader can tell this report's table from another.
    counts["table_sha256"] = sha256(out / "labels.parquet")
    report = {"stage": "benchmark", "benchmark": args.name, "class": config["class"]}
    report |= counts | {"seconds": round(time.perf_counter() - start, 1)}
    configs = [config_path, class_path, args.standardise]
    write_report(out / "labels.report.json", report, configs=configs)
    write_space(
        labels, rule, space_path(args.root, rule.name, args.name), args.root, configs
    )
    print(console_line(args.name, report))


if __name__ == "__main__":
    main()

"""Stage 6, standardise: standardised substrates, product, condition key and reagent elements.

One SLURM array task standardises ``reactions/5_classified/part-IIIII`` into
``reactions/6_standardised/part-IIIII.*``; ``--check`` then confirms every part accounts
for its own ``5_classified`` part and sums them into ``reactions/6_standardised.report.json``.
Stage 7a refuses to start without that report.

A row whose substrate or product cannot be standardised goes to the part's rejected table with its
reason, allowing the rest of the part to be processed.

Usage:
    uv run python scripts/standardise.py --reactions ROOT --task I [--classes configs/classes/*.yml]
    uv run python scripts/standardise.py --reactions ROOT --check
"""

import argparse
import json
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from platepu.classify.engine import load_class
from platepu.io import (
    PART_GLOB,
    checked_parts,
    common_configs,
    discard_unfinished,
    file_identity,
    input_state,
    one_writer,
    rejected_path,
    report_path,
    sum_counts,
    write_parts,
    write_report,
)
from platepu.standardise.molecule import load_std_config
from platepu.standardise.table import (
    STANDARDISED_REJECTED_SCHEMA,
    STANDARDISED_SCHEMA,
    standardise_table,
)

FOLDER = "6_standardised"
SOURCE_FOLDER = "5_classified"


def main(argv: Sequence[str] | None = None) -> None:
    """Run one array task, or the check that follows all of them."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reactions", type=Path, required=True, help="output root")
    parser.add_argument(
        "--task", type=int, help="array task: which part to standardise"
    )
    parser.add_argument("--check", action="store_true", help="sum the parts")
    parser.add_argument("--config", type=Path, default=Path("configs/standardise.yml"))
    parser.add_argument(
        "--classes",
        type=Path,
        nargs="+",
        # Not "*.yml": it also matches macOS "._name.yml" metadata files copied to the cluster.
        default=sorted(Path("configs/classes").glob("[!.]*.yml")),
    )
    args = parser.parse_args(argv)

    if args.check:
        _check(args.reactions)
    elif args.task is None or args.task < 0:
        parser.error("--reactions needs --task I (I >= 0) or --check")
    elif not args.classes:
        # Without a class file no row would have a substrate policy.
        parser.error(
            "no class files found; run from the repository root or pass --classes"
        )
    else:
        with one_writer(args.reactions / "reactions" / FOLDER, args.task):
            _task(args.reactions, args.task, args.config, args.classes)


def _rules(class_paths: Sequence[Path]) -> dict[str, Any]:
    """Class name → rule, so a row picks the policy its own class names."""
    rules = [load_class(path) for path in class_paths]
    return {rule.name: rule for rule in rules}


def _task(
    root: Path, task: int, config_path: Path, class_paths: Sequence[Path]
) -> None:
    """Standardise ``5_classified/part-IIIII`` into ``6_standardised/part-IIIII``.

    Raises:
        ValueError: if the input part or a config changed while the task ran, because the report
            would then name inputs the results did not come from.
    """
    start = time.perf_counter()
    name = f"part-{task:05d}.parquet"
    part = root / "reactions" / FOLDER / name
    discard_unfinished(part)
    source = root / "reactions" / SOURCE_FOLDER / name
    configs = [config_path, *class_paths]
    inputs = input_state(source, configs)
    classified = pq.read_table(source)
    # Before any file is written: an unknown std_version must leave no part behind.
    rules = _rules(class_paths)
    table, rejected = standardise_table(classified, load_std_config(config_path), rules)
    if input_state(source, configs) != inputs:
        raise ValueError(f"{name}: 5_classified or a config changed during the task")
    write_parts([table], part, STANDARDISED_SCHEMA)
    write_parts([rejected], rejected_path(part), STANDARDISED_REJECTED_SCHEMA)
    # Written last: the report is the mark of a finished task (see discard_unfinished).
    write_report(
        report_path(part),
        {
            "stage": "standardise",
            "task": task,
            "rows_in": classified.num_rows,
            **_summary(table, rejected),
            "stage5": inputs[0],
            "outputs": _output_identity(part),
            "seconds": round(time.perf_counter() - start, 1),
        },
        configs=configs,
    )
    print(f"{name}: {table.num_rows:,} standardised, {rejected.num_rows:,} rejected")


def _summary(table: Any, rejected: Any) -> dict[str, Any]:
    """The counts every stage-6 report carries."""
    return {
        "rows_out": table.num_rows,
        "per_class": dict(sorted(Counter(table["class"].to_pylist()).items())),
        "no_condition_key": table["condition_key"].null_count,
        "no_reagent_elements": table["reagent_elements"].null_count,
        "rejected": dict(sorted(Counter(rejected["reason"].to_pylist()).items())),
    }


def _output_identity(part: Path) -> dict[str, dict[str, int]]:
    """Identity of a part's two tables, so ``--check`` can trust the counts in its report."""
    return {
        "standardised": file_identity(part),
        "rejected": file_identity(rejected_path(part)),
    }


def _check_part(part: Path, source: Path) -> dict[str, Any]:
    """One part matches its report and accounts for every row of its own stage-5 part.

    Stage 5 writes one row per (reaction, class match), so a hash can appear twice there and the
    hash-*set* check of stage 5 does not transfer. The invariant that does transfer is the
    multiset: every hash of the stage-5 part appears, as often as it appears there, either in the
    standardised rows or in the rejected ones. Arithmetic on the report alone is not enough — a
    task that dropped one reaction and wrote another twice keeps every count intact.

    Raises:
        ValueError: if a file differs from the report, if the report's counts differ from the
            files, or if the hashes do not match the stage-5 part.
    """
    report = json.loads(report_path(part).read_text(encoding="utf-8"))
    if report.get("outputs") != _output_identity(part):
        raise ValueError(f"{part.name} differs from what its report recorded")
    rejected = sum(report["rejected"].values())
    on_disk = report["outputs"]
    if (report["rows_out"], rejected) != (
        on_disk["standardised"]["rows"],
        on_disk["rejected"]["rows"],
    ):
        raise ValueError(f"{part.name}'s report counts differ from its own tables")
    if report["rows_in"] != report["rows_out"] + rejected:
        raise ValueError(
            f"{part.name}: {report['rows_in']:,} rows in, but {report['rows_out']:,} out "
            f"and {rejected:,} rejected"
        )
    _same_multiset(part, source)
    return dict(report)


def _same_multiset(part: Path, source: Path) -> None:
    """The part's (hash, class) rows, kept plus rejected, are exactly its stage-5 part's.

    The class is part of the key: stage 5 writes one row per class match, and a row written under
    the other class would leave the hashes alone counted right.

    Raises:
        ValueError: if any (hash, class) is missing, extra, or written a different number of times.
    """
    found = [_keys(part), _keys(rejected_path(part))]
    joined = pa.chunked_array(
        [chunk for keys in found for chunk in keys.chunks], type=pa.string()
    )
    if _counts(joined) != _counts(_keys(source)):
        raise ValueError(
            f"{part.name} does not hold the same reactions as its {SOURCE_FOLDER} part"
        )


def _keys(path: Path) -> pa.ChunkedArray:
    """``rsmi_hash`` and ``class`` of every row of one table, joined into one string per row.

    Raises:
        ValueError: a row has no hash or no class; two such rows would join to the same null.
    """
    table = pq.read_table(path, columns=["rsmi_hash", "class"])
    if table["rsmi_hash"].null_count or table["class"].null_count:
        raise ValueError(f"{path.name} has a row without rsmi_hash or class")
    return pc.binary_join_element_wise(table["rsmi_hash"], table["class"], "\t")


def _counts(hashes: pa.ChunkedArray) -> dict[str, int]:
    """How often each hash occurs, as a plain dictionary."""
    counted = pc.value_counts(hashes)
    return {
        entry["values"]: entry["counts"]
        for entry in counted.to_pylist()  # type: ignore[union-attr]
    }


def _check(root: Path) -> None:
    """Every part is finished, matches its report and covers its stage-5 part; one config."""
    folder = root / "reactions" / FOLDER
    summary_path = root / "reactions" / f"{FOLDER}.report.json"
    summary_path.unlink(missing_ok=True)
    sources = checked_parts(root / "reactions" / SOURCE_FOLDER, "classify.py --check")
    parts = [folder / source.name for source in sources]
    if {path.name for path in folder.glob(PART_GLOB)} != {p.name for p in parts}:
        raise ValueError(f"the {FOLDER} parts are not the {SOURCE_FOLDER} parts")
    configs = common_configs(
        parts,
        "stage5",
        SOURCE_FOLDER,
        lambda part: file_identity(sources[0].parent / part.name),
    )
    reports = [
        _check_part(part, source) for part, source in zip(parts, sources, strict=True)
    ]
    summary = {
        "stage": "standardise",
        "rows_in": sum(report["rows_in"] for report in reports),
        "rows_out": sum(report["rows_out"] for report in reports),
        "n_parts": len(parts),
        # Stage 7a reads this list and refuses a folder that holds other parts.
        "parts": [part.name for part in parts],
        "per_class": sum_counts(report["per_class"] for report in reports),
        "no_condition_key": sum(report["no_condition_key"] for report in reports),
        "no_reagent_elements": sum(report["no_reagent_elements"] for report in reports),
        "rejected": sum_counts(report["rejected"] for report in reports),
        "part_configs": configs,
    }
    write_report(summary_path, summary)
    print(f"{FOLDER}: {summary['per_class']}, rejected {summary['rejected']}")


if __name__ == "__main__":
    main()

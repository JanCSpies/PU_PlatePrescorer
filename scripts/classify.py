"""Stage 5, classify: match cleaned reactions against the class YAMLs.

One SLURM array task classifies ``reactions/4_clean/part-IIIII`` into
``reactions/5_classified/part-IIIII.*`` (ADR 043); ``--check`` then confirms every part covers its
own ``4_clean`` part and sums them into ``reactions/5_classified.report.json``.

Usage:
    uv run python scripts/classify.py --reactions ROOT --task I [--classes configs/classes/*.yml]
    uv run python scripts/classify.py --reactions ROOT --check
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

from platepu.classify.engine import CLASSIFIED_SCHEMA, classify_table, load_class
from platepu.io import (
    PART_GLOB,
    REJECTED_SCHEMA,
    checked_parts,
    common_configs,
    discard_unfinished,
    file_identity,
    input_state,
    one_writer,
    rejected_path,
    report_path,
    same_hashes,
    sum_counts,
    write_parts,
    write_report,
)


def dynamic_bonds_per_class(table: pa.Table) -> dict[str, dict[str, int]]:
    """For each class, how many matched reactions have each dynamic-bond count."""
    return _per_class(table, "n_dynamic_bonds")


def _per_class(table: pa.Table, column: str) -> dict[str, dict[str, int]]:
    """For each class, how many rows have each value of ``column``."""
    counts: dict[str, Counter[str]] = {}
    for name, value in zip(
        table["class"].to_pylist(), table[column].to_pylist(), strict=True
    ):
        counts.setdefault(name, Counter())[str(value)] += 1
    return {name: dict(sorted(by_value.items())) for name, by_value in counts.items()}


def _summary(table: pa.Table, rejected: pa.Table) -> dict[str, Any]:
    """The counts every part report carries."""
    return {
        "rows_out": table.num_rows,  # one row per (reaction, class match)
        "reactions_matched": pc.count_distinct(table["rsmi_hash"]).as_py(),
        "per_class": dict(Counter(table["class"].to_pylist())),
        "dynamic_bonds_per_class": dynamic_bonds_per_class(table),
        "graph_status_per_class": _per_class(table, "graph_status"),
        "rejected": dict(Counter(rejected["reason"].to_pylist())),
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Run one array task, or the check that follows all of them."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reactions", type=Path, required=True, help="output root")
    parser.add_argument("--task", type=int, help="array task: which part to classify")
    parser.add_argument("--check", action="store_true", help="sum the parts")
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
        # Without a class file every row would silently become ``no_class``.
        parser.error(
            "no class files found; run from the repository root or pass --classes"
        )
    else:
        with one_writer(args.reactions / "reactions" / "5_classified", args.task):
            _task(args.reactions, args.task, args.classes)


def _task(root: Path, task: int, class_paths: Sequence[Path]) -> None:
    """Classify ``4_clean/part-IIIII`` into ``5_classified/part-IIIII``.

    Raises:
        ValueError: if the input part or a class file changed while the task ran, because the
            report would then name inputs the results did not come from.
    """
    start = time.perf_counter()
    name = f"part-{task:05d}.parquet"
    part = root / "reactions" / "5_classified" / name
    discard_unfinished(part)
    source = root / "reactions" / "4_clean" / name
    inputs = input_state(source, class_paths)
    cleaned = pq.read_table(source)
    table, rejected = classify_table(
        cleaned, [load_class(path) for path in class_paths]
    )
    if input_state(source, class_paths) != inputs:
        raise ValueError(f"{name}: 4_clean or a class file changed during the task")
    write_parts([table], part, CLASSIFIED_SCHEMA)
    write_parts([rejected], rejected_path(part), REJECTED_SCHEMA)
    # Written last: the report is the mark of a finished task (see discard_unfinished).
    write_report(
        report_path(part),
        {
            "stage": "classify",
            "task": task,
            "rows_in": cleaned.num_rows,
            **_summary(table, rejected),
            "stage4": inputs[0],
            "outputs": _output_identity(part),
            "seconds": round(time.perf_counter() - start, 1),
        },
        configs=list(class_paths),
    )
    print(f"{name}: {table.num_rows:,} matches, {rejected.num_rows:,} rejected")


def _output_identity(part: Path) -> dict[str, dict[str, int]]:
    """Identity of a part's two tables, so ``--check`` can trust the counts in its report."""
    return {
        "matched": file_identity(part),
        "rejected": file_identity(rejected_path(part)),
    }


def _check_part(part: Path, source: Path) -> dict[str, Any]:
    """One part's files match its report and cover exactly its own ``4_clean`` part.

    Per part, so the check needs memory for one part and a hash in the wrong part is found.

    Raises:
        ValueError: if a file differs from the report or the hashes differ.
    """
    report = json.loads(report_path(part).read_text(encoding="utf-8"))
    if report.get("outputs") != _output_identity(part):
        raise ValueError(f"{part.name} differs from what its report recorded")
    matched = pc.unique(pq.read_table(part, columns=["rsmi_hash"])["rsmi_hash"])
    rejected = pq.read_table(rejected_path(part), columns=["record_id"])["record_id"]
    found = pa.chunked_array([matched, *rejected.chunks], type=pa.string())
    expected = pq.read_table(source, columns=["rsmi_hash"])["rsmi_hash"]
    same_hashes(found, expected, 1, "4_clean")
    return dict(report)


def _check(root: Path) -> None:
    """Every part is finished, matches its report and covers its ``4_clean`` part; one config."""
    folder = root / "reactions" / "5_classified"
    summary_path = root / "reactions" / "5_classified.report.json"
    summary_path.unlink(missing_ok=True)
    sources = checked_parts(root / "reactions" / "4_clean", "clean.py --check")
    parts = [folder / source.name for source in sources]
    if {path.name for path in folder.glob(PART_GLOB)} != {p.name for p in parts}:
        raise ValueError("the 5_classified parts are not the 4_clean parts")
    configs = common_configs(
        parts,
        "stage4",
        "4_clean",
        lambda part: file_identity(sources[0].parent / part.name),
    )
    reports = [
        _check_part(part, source) for part, source in zip(parts, sources, strict=True)
    ]
    summary = {
        "stage": "classify",
        "rows_in": sum(report["rows_in"] for report in reports),
        "rows_out": sum(report["rows_out"] for report in reports),
        "reactions_matched": sum(report["reactions_matched"] for report in reports),
        "n_parts": len(parts),
        "per_class": sum_counts(report["per_class"] for report in reports),
        "dynamic_bonds_per_class": _sum_nested(reports, "dynamic_bonds_per_class"),
        "graph_status_per_class": _sum_nested(reports, "graph_status_per_class"),
        "rejected": sum_counts(report["rejected"] for report in reports),
        "part_configs": configs,
    }
    write_report(summary_path, summary)
    print(f"5_classified: {summary['per_class']}, rejected {summary['rejected']}")


def _sum_nested(
    reports: Sequence[dict[str, Any]], key: str
) -> dict[str, dict[str, int]]:
    """Sum ``{class: {value: count}}`` across the part reports."""
    names = sorted({name for report in reports for name in report[key]})
    return {
        name: sum_counts(report[key].get(name, {}) for report in reports)
        for name in names
    }


if __name__ == "__main__":
    main()

"""Stage 6, standardise: standardised substrates, product, condition key and reagent elements.

Two layouts, the same two as stage 5 (ADR 043):
- ``--reactions ROOT --task I`` (literature): one SLURM array task standardises
  ``reactions/5_classified/part-IIIII`` into ``reactions/6_standardised/part-IIIII.*``;
  ``--reactions ROOT --check`` then sums the parts into ``reactions/6_standardised.report.json``.
- ``SOURCE ROOT`` (benchmarks): one source's ``5_classified.parquet`` into ``6_standardised.parquet``.

A row whose substrate or product cannot be standardised goes to the part's rejected table with its
reason and the stage continues (rebuild.md, "Stage 6 at full scale", agreed 2026-11-24).

Usage:
    uv run python scripts/standardise.py --reactions ROOT --task I [--classes configs/classes/*.yml]
    uv run python scripts/standardise.py --reactions ROOT --check
    uv run python scripts/standardise.py SOURCE ROOT [--config configs/standardise.yml]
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
    common_configs,
    discard_unfinished,
    file_identity,
    one_writer,
    rejected_path,
    report_path,
    sha256,
    source_dir,
    write_parts,
    write_report,
    write_table,
)
from platepu.standardise.molecule import condition_text, load_std_config
from platepu.standardise.table import (
    rejected_schema,
    standardise_table,
    standardised_schema,
)

LITERATURE_IDS = ("rsmi_hash",)
FOLDER = "6_standardised"
SOURCE_FOLDER = "5_classified"


def main(argv: Sequence[str] | None = None) -> None:
    """Dispatch to one literature task, the literature check, or one benchmark source."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", nargs="?", help="benchmark source, e.g. chemlex")
    parser.add_argument("root", nargs="?", type=Path, help="output root")
    parser.add_argument("--reactions", type=Path, help="literature layout: output root")
    parser.add_argument(
        "--task", type=int, help="array task: which part to standardise"
    )
    parser.add_argument("--check", action="store_true", help="sum the literature parts")
    parser.add_argument("--config", type=Path, default=Path("configs/standardise.yml"))
    parser.add_argument(
        "--classes",
        type=Path,
        nargs="+",
        # Not "*.yml": it also matches macOS "._name.yml" metadata files copied to the cluster.
        default=sorted(Path("configs/classes").glob("[!.]*.yml")),
    )
    args = parser.parse_args(argv)
    if args.reactions is None:
        _source_mode(parser, args)
    elif args.check:
        _check(args.reactions)
    elif args.task is None or args.task < 0:
        parser.error("--reactions needs --task I (I >= 0) or --check")
    else:
        _require_classes(parser, args.classes)
        with one_writer(args.reactions / "reactions" / FOLDER, args.task):
            _task(args.reactions, args.task, args.config, args.classes)


def _source_mode(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    """Run the benchmark layout; the literature flags have no meaning there."""
    if args.source is None or args.root is None or args.check or args.task is not None:
        parser.error("give SOURCE ROOT, or --reactions ROOT with --task or --check")
    _require_classes(parser, args.classes)
    _one_source(args.source, args.root, args.config, args.classes)


def _require_classes(
    parser: argparse.ArgumentParser, class_paths: Sequence[Path]
) -> None:
    """Stop when no class file was found: no row would have a substrate policy."""
    if not class_paths:
        parser.error(
            "no class files found; run from the repository root or pass --classes"
        )


def _rules(class_paths: Sequence[Path]) -> dict[str, Any]:
    """Class name → rule, so a row picks the policy its own class names."""
    rules = [load_class(path) for path in class_paths]
    return {rule.name: rule for rule in rules}


def _input_state(
    source: Path, config_paths: Sequence[Path]
) -> tuple[dict[str, int], dict[str, str]]:
    """Identity of the stage-5 part and the configs, to detect a change during a task."""
    return file_identity(source), {str(path): sha256(path) for path in config_paths}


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
    inputs = _input_state(source, configs)
    classified = pq.read_table(source)
    # Before any file is written: an unknown std_version must leave no part behind.
    rules = _rules(class_paths)
    table, rejected = standardise_table(
        classified, load_std_config(config_path), rules, ids=LITERATURE_IDS
    )
    if _input_state(source, configs) != inputs:
        raise ValueError(f"{name}: 5_classified or a config changed during the task")
    write_parts([table], part, standardised_schema(LITERATURE_IDS))
    write_parts([rejected], rejected_path(part), rejected_schema(LITERATURE_IDS[0]))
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


def _stage5_parts(root: Path) -> list[Path]:
    """The ``5_classified`` parts, after checking them against stage 5's own check report.

    Raises:
        ValueError: if that report is missing or its part or row count differs.
    """
    report = root / "reactions" / f"{SOURCE_FOLDER}.report.json"
    if not report.exists():
        raise ValueError(
            f"{SOURCE_FOLDER}.report.json is missing; run classify.py --check first"
        )
    counts = json.loads(report.read_text(encoding="utf-8"))
    sources = sorted((root / "reactions" / SOURCE_FOLDER).glob(PART_GLOB))
    rows = sum(file_identity(source)["rows"] for source in sources)
    if (len(sources), rows) != (counts["n_parts"], counts["rows_out"]):
        raise ValueError(
            f"{SOURCE_FOLDER} holds {len(sources)} parts and {rows:,} rows; its report says "
            f"{counts['n_parts']} and {counts['rows_out']:,}"
        )
    return sources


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
    """The part's hashes, kept plus rejected, are exactly its stage-5 part's hashes.

    Raises:
        ValueError: if any hash is missing, extra, or written a different number of times.
    """
    key = LITERATURE_IDS[0]
    kept = pq.read_table(part, columns=[key])[key]
    thrown = pq.read_table(rejected_path(part), columns=[key])[key]
    found = pa.chunked_array([*kept.chunks, *thrown.chunks], type=pa.string())
    if _counts(found) != _counts(pq.read_table(source, columns=[key])[key]):
        raise ValueError(
            f"{part.name} does not hold the same reactions as its {SOURCE_FOLDER} part"
        )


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
    sources = _stage5_parts(root)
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
        "per_class": _sum_flat(report["per_class"] for report in reports),
        "no_condition_key": sum(report["no_condition_key"] for report in reports),
        "no_reagent_elements": sum(report["no_reagent_elements"] for report in reports),
        "rejected": _sum_flat(report["rejected"] for report in reports),
        "part_configs": configs,
    }
    write_report(summary_path, summary)
    print(f"{FOLDER}: {summary['per_class']}, rejected {summary['rejected']}")


def _sum_flat(counts: Any) -> dict[str, int]:
    """Sum ``{key: count}`` dictionaries."""
    total: Counter[str] = Counter()
    for one in counts:
        total.update(one)
    return dict(sorted(total.items()))


def _one_source(
    source: str, root: Path, config_path: Path, class_paths: Sequence[Path]
) -> None:
    """The benchmark layout: one source's whole table, keyed by record."""
    start = time.perf_counter()
    folder = source_dir(root, source)
    classified = pq.read_table(folder / f"{SOURCE_FOLDER}.parquet")
    table, rejected = standardise_table(
        classified, load_std_config(config_path), _rules(class_paths)
    )
    write_table(table, folder / f"{FOLDER}.parquet", root=root)
    write_table(rejected, folder / f"{FOLDER}.rejected.parquet", root=root)
    conditions = Counter(map(condition_text, table["condition_key"].to_pylist()))
    write_report(
        folder / f"{FOLDER}.report.json",
        {
            "stage": "standardise",
            "source": source,
            "rows_in": classified.num_rows,
            **_summary(table, rejected),
            "top_conditions": dict(conditions.most_common(10)),
            "seconds": round(time.perf_counter() - start, 1),
        },
        configs=[config_path, *class_paths],
    )
    print(f"{source}: {table.num_rows:,} standardised, {rejected.num_rows:,} rejected")


if __name__ == "__main__":
    main()

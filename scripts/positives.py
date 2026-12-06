"""Stage 7a, positives: literature pairs of one class from every source (docs/design/rebuild.md).

Reads the class's rows of ``<root>/reactions/6_standardised/part-*.parquet`` (ADR 043: one row per
reaction, keyed by ``rsmi_hash``), joins them back to records through each source's ``2_rsmi`` and
``1_records`` (``positives/join.py``), and writes ``<root>/positives/<class>/``. Stage 6 must be
complete: the parts on disk have to be the ones ``standardise.py --check`` approved. The key table of the class's test benchmark,
found by name (``configs/benchmarks/``), is read only to count the overlap (ADR 010): flat keys and
``std_version``, never an outcome. All sources go in one call (ADR 040), and every source stage 3 mapped must be
among them (``reactions/3_mapped.report.json``) or named as retired with ``--retired`` (ADR 058).

Usage:
    uv run python scripts/positives.py buchwald_hartwig ROOT \
        --sources orderly uspto_grants uspto_applications choriso pistachio \
        --retired journals
"""

import argparse
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa

from platepu.benchmarks.keys import pair_keys
from platepu.classify.engine import ClassRule, load_class
from platepu.io import (
    benchmark_labels,
    class_test_benchmarks,
    positives_path,
    reported_path,
    sha256,
    write_report,
    write_table,
)
from platepu.positives.build import (
    STEREO_PAIR,
    PositivesConfig,
    build_positives,
    build_reported,
    load_positives_config,
    pair_sizes,
    pairs_per_family,
    reject_reasons,
    substrates_removed_by_groups,
)
from platepu.positives.join import joined
from platepu.standardise.molecule import load_std_config


def per_reason(
    rows: pd.DataFrame, reason: np.ndarray, columns: list[str]
) -> dict[str, int]:
    """Reason → distinct values of ``columns`` among the rejected rows."""
    failed = rows.loc[reason != "", columns].assign(reason=reason[reason != ""])
    sizes = failed.drop_duplicates().groupby("reason").size()
    return {str(name): int(n) for name, n in sizes.items()}


def counts(
    rows: pd.DataFrame, reason: np.ndarray, config: PositivesConfig, rule: ClassRule
) -> dict[str, Any]:
    """The report's counts that read the rows and reasons (rebuild.md, Stage 7a point 8)."""
    return {
        "rows_in": len(rows),
        "records_in": int(rows["record_id"].nunique()),
        "p_records": int(rows.loc[reason == "", "record_id"].nunique()),
        "rejected": per_reason(rows, reason, ["record_id"]),
        "rejected_pairs": per_reason(rows, reason, STEREO_PAIR),
        "sizes_by_yield_cutoff": pair_sizes(rows, reason, config),
        "substrates_removed_by_groups": substrates_removed_by_groups(
            rows, reason, rule
        ),
    }


def one_version(rows: pd.DataFrame) -> str:
    """The single ``std_version`` of the joined rows; keys of two versions do not compare."""
    versions = sorted(set(rows["std_version"]))
    if len(versions) != 1:
        raise ValueError(f"reactions mix std_version values {versions}")
    return str(versions[0])


def benchmark_pairs(root: Path, name: str, rows: pd.DataFrame) -> pd.DataFrame | None:
    """The flat pairs of the class's test benchmarks, or ``None`` for a class that has none.

    Which benchmarks, and where their tables are, comes from ``configs/benchmarks/`` and never
    from the operator: a table passed by hand could be any table, and an overlap counted against
    the wrong one reads as "checked" (CLAUDE.md §6). Only the two flat keys and ``std_version``
    are read; the outcome columns stay shut (ADR 061).

    Args:
        root: The output root.
        name: The class.
        rows: The joined stage 6 rows, for the one ``std_version`` the keys must share.

    Raises:
        ValueError: a benchmark's table is empty, lacks a key or has keys of another
            standardisation, or the rows mix standardisations.
    """
    names = class_test_benchmarks(name)
    if not names:
        return None
    std_version = one_version(rows)
    return pd.concat(
        [
            pair_keys(benchmark_labels(root, bench, name), std_version)
            for bench in names
        ],
        ignore_index=True,
    )


def what_was_run(
    args: argparse.Namespace, n_stage6: int, n_retired_only: int
) -> dict[str, Any]:
    """The report's opening: the class, the sources read and retired, and the stage-6 rows in."""
    return {
        "stage": "positives",
        "class": args.name,
        "sources": args.sources,
        # Named explicitly for the same reason as the test benchmarks below: a retired lane that
        # left no trace in the report would be indistinguishable from one that was never there.
        "retired_sources": args.retired,
        # Named explicitly, so "this class has no test set" is a statement in the report and not
        # the absence of one (data-guardian, 2026-12-05). The leakage keys are absent for such a
        # class, because a 0 would read as "checked, none found".
        "test_benchmarks": class_test_benchmarks(args.name),
        "stage6_rows": n_stage6,
        "stage6_rows_only_from_retired": n_retired_only,
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Build and write one class's positives, known pairs and report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="class name, e.g. amide_coupling")
    parser.add_argument("root", type=Path)
    parser.add_argument("--sources", nargs="+", required=True)
    parser.add_argument(
        "--retired",
        nargs="+",
        default=[],
        help="sources stage 3 mapped whose lane has left the code (ADR 058): their records are "
        "not read, and the reactions only they brought are dropped with a counted reason. On a "
        "root mapped before 2026-12-05 this is `journals`",
    )
    parser.add_argument(
        "--standardise", type=Path, default=Path("configs/standardise.yml")
    )
    args = parser.parse_args(argv)

    # Load: the class's rules, its stage-6 rows joined to their records, the test benchmark's keys.
    start = time.perf_counter()
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule = load_class(class_path)
    config = load_positives_config(class_path, load_std_config(args.standardise))
    rows, n_stage6, n_retired_only = joined(
        args.root, args.sources, args.name, args.retired
    )
    bench = benchmark_pairs(args.root, args.name, rows)

    # Compute: why each row is kept or not, then the pairs.
    reason = reject_reasons(rows, rule, config)
    pairs, rejected, leakage = build_positives(rows, reason, config, bench)
    reported = build_reported(rows, reason, config)

    # Write the three tables, then the report that describes them.
    out = args.root / "positives" / args.name
    tables = {"positives": pairs, "positives.rejected": rejected, "reported": reported}
    for file_stem, frame in tables.items():
        table = pa.Table.from_pandas(frame, preserve_index=False)
        write_table(table, out / f"{file_stem}.parquet", root=args.root)
    report = what_was_run(args, n_stage6, n_retired_only)
    report |= counts(rows, reason, config, rule)
    report["pairs_per_family"] = pairs_per_family(pairs, config)
    report["reported_per_label"] = dict(Counter(reported["label"]))
    report |= leakage
    report["seconds"] = round(time.perf_counter() - start, 1)
    # Stage S reads both tables; the two hashes are how it knows they are one run's.
    report["table_sha256"] = sha256(positives_path(args.root, args.name))
    report["reported_sha256"] = sha256(reported_path(args.root, args.name))
    configs = [class_path, args.standardise]
    write_report(out / "positives.report.json", report, configs=configs)
    print(f"{args.name}: {report['pairs_per_family']}")


if __name__ == "__main__":
    main()

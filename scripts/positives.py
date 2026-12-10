"""Stage 7a, positives: literature pairs of one class from every source.

Read the class's standardised reactions from ``<root>/reactions/6_standardised/part-*.parquet``
and join them by ``rsmi_hash`` to each source's ``2_rsmi`` and ``1_records``. Stage 6 must be
complete: the parts on disk have to be the ones ``standardise.py --check`` approved.
Pass all sources to one call and account for every source in
``reactions/3_mapped.report.json``. Name excluded sources with ``--retired`` so the report counts
the reactions only those sources supplied. The output is ``<root>/positives/<class>/``.

Usage:
    uv run python scripts/positives.py buchwald_hartwig ROOT \
        --sources orderly uspto_grants uspto_applications choriso pistachio journals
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

from platepu.classify.engine import ClassRule, load_class
from platepu.io import (
    config_digest,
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
)
from platepu.positives.join import check_stage6_configs, joined
from platepu.positives.reasons import reject_reasons, substrates_removed_by_groups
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
    """The report's counts that read the rows and reasons."""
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


def what_was_run(
    args: argparse.Namespace, n_stage6: int, n_retired_only: int
) -> dict[str, Any]:
    """The report's opening: the class, the sources read and not read, and the stage-6 rows in."""
    return {
        "stage": "positives",
        "class": args.name,
        "sources": args.sources,
        # Named explicitly: a mapped source this run does not read must leave a trace in the
        # report, or it would be indistinguishable from one that was never there.
        "retired_sources": args.retired,
        "stage6_rows": n_stage6,
        "stage6_rows_only_from_retired": n_retired_only,
    }


def fingerprints(root: Path, name: str, class_path: Path) -> dict[str, str]:
    """What stage S checks before it trusts these tables.

    The two table hashes tell it both tables come from one run; the class config digest makes it
    refuse positives built under another class rule (families, recipes).
    """
    return {
        "table_sha256": sha256(positives_path(root, name)),
        "reported_sha256": sha256(reported_path(root, name)),
        "class_config_digest": config_digest(class_path),
    }


def read_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    """The class, the data root, the sources read and the sources retired."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="class name, e.g. amide_coupling")
    parser.add_argument("root", type=Path)
    parser.add_argument("--sources", nargs="+", required=True)
    parser.add_argument(
        "--retired",
        nargs="+",
        default=[],
        help="sources present in the mapped table that this run does not read: their "
        "records are not read, and the reactions only they brought are dropped with a counted "
        "reason",
    )
    parser.add_argument(
        "--standardise", type=Path, default=Path("configs/standardise.yml")
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> None:
    """Build and write one class's positives, known pairs and report."""
    args = read_arguments(argv)

    # Load: the class's rules and its stage-6 rows joined to their records.
    start = time.perf_counter()
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule = load_class(class_path)
    config = load_positives_config(class_path, load_std_config(args.standardise))
    # Before the large read: refusing a stale stage 6 needs only its reports.
    check_stage6_configs(args.root, class_path, args.standardise)
    rows, n_stage6, n_retired_only = joined(
        args.root, args.sources, args.name, args.retired
    )

    # Compute: why each row is kept or not, then the pairs.
    reason = reject_reasons(rows, rule, config)
    pairs, rejected = build_positives(rows, reason, config)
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
    report["seconds"] = round(time.perf_counter() - start, 1)
    report |= fingerprints(args.root, args.name, class_path)
    configs = [class_path, args.standardise]
    write_report(out / "positives.report.json", report, configs=configs)
    print(f"{args.name}: {report['pairs_per_family']}")


if __name__ == "__main__":
    main()

"""Stage 7a, positives: literature pairs of one class from every source (docs/design/rebuild.md).

Reads the class's rows of ``<root>/reactions/6_standardised/part-*.parquet`` (ADR 043: one row per
reaction, keyed by ``rsmi_hash``), joins them back to records through each source's ``2_rsmi`` and
``1_records``, and writes ``<root>/positives/<class>/``. The benchmark labels are read only to count
the overlap (ADR 010). All sources go in one call (ADR 040), and every source stage 3 mapped must be
among them (``reactions/3_mapped.report.json``) or named as retired with ``--retired`` (ADR 058).

Usage:
    uv run python scripts/positives.py buchwald_hartwig ROOT \
        --sources orderly uspto_grants uspto_applications choriso pistachio \
        --retired journals \
        --benchmark-labels PAIRS.parquet   # omitted for a class with no test set
"""

import argparse
import json
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.parquet as pq

from platepu.classify.engine import ClassRule, load_class
from platepu.io import (
    class_test_benchmarks,
    source_dir,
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
from platepu.standardise.molecule import load_std_config

# What stage 7a reads of stage 6: ``clean_rsmi`` is the widest column and nothing here needs it.
STAGE6_COLUMNS = [
    "rsmi_hash", "class", "substrate_a", "key_a_stereo", "key_a_flat", "substrate_b",
    "key_b_stereo", "key_b_flat", "condition_key", "reagent_elements", "n_products",
    "n_dynamic_bonds", "graph_status", "std_version",
]  # fmt: skip
RECORD_COLUMNS = ["record_id", "source", "yield_pct", "year", "source_document"]


def check_roster(
    root: Path, sources: Sequence[str], retired: Sequence[str] = ()
) -> None:
    """Every source stage 3 mapped is either read or named as retired, never simply left out.

    Stage 3 ran once, on the roster its report names, and stages 4 to 6 are keyed by ``rsmi_hash``
    alone: no row below stage 3 says which source it came from. A source silently dropped here would
    therefore take its records out of P without a word, which is why leaving one out raises.

    A lane removed from the code is the other case. ADR 054 deleted the journals adapter, but the
    roster of a root mapped before that still names ``journals``, so demanding the full roster made
    the honest run -- the one without it -- impossible, and the only run that started was the one
    that pulled the removed lane back into training. An independent review found that on 2026-12-05.
    A retired source is now **named**, not omitted: it is refused as a reader of records, the
    reactions only it brought are dropped with a counted reason (``joined``), and both facts go in
    the report.

    Args:
        root: Output root, holding ``reactions/3_mapped.report.json``.
        sources: The sources whose records stage 7a reads.
        retired: Sources stage 3 mapped whose lane has since left the code. Their records are not
            read at all.

    Raises:
        ValueError: A mapped source is neither read nor retired; a source is both; a retired name
            is not on stage 3's roster at all, which is a typo rather than a retirement; or a read
            source is a benchmark, whose folder has the same two files as a source (``chemlex``
            has a ``1_records.parquet`` too) and would hand its measurements to P as yields.
        FileNotFoundError: Stage 3 has no report, so the roster is unknown.
    """
    report = json.loads((root / "reactions" / "3_mapped.report.json").read_text())
    roster = set(report["sources"])
    both = sorted(set(sources) & set(retired))
    if both:
        raise ValueError(f"{both} are given as both read and retired sources")
    benchmarks = sorted(
        set(sources) & {path.stem for path in Path("configs/benchmarks").glob("*.yml")}
    )
    if benchmarks:
        raise ValueError(
            f"--sources names {benchmarks}, which are benchmarks (configs/benchmarks/): a "
            "benchmark is never a source, its measured outcomes would enter P as yields"
        )
    unknown = sorted(set(retired) - roster)
    if unknown:
        raise ValueError(
            f"--retired names {unknown}, which stage 3 never mapped; its roster is "
            f"{sorted(roster)}"
        )
    missing = sorted(roster - set(sources) - set(retired))
    if missing:
        raise ValueError(
            f"stage 3 mapped sources {missing}, which --sources leaves out; read them, or name "
            "each retired lane with --retired so its reactions are dropped with a reason"
        )


def stage6(root: Path, name: str) -> pd.DataFrame:
    """The class's stage-6 rows from every part (rejected tables are not parts)."""
    folder = root / "reactions" / "6_standardised"
    parts = sorted(p for p in folder.glob("part-*.parquet") if p.name.count(".") == 1)
    tables = [
        pq.read_table(p, columns=STAGE6_COLUMNS, filters=[("class", "=", name)])
        for p in parts
    ]
    return pa.concat_tables(tables, promote_options="default").to_pandas()


def records(root: Path, source: str, hashes: pa.Array) -> pd.DataFrame:
    """One source's records of the given reactions: ``2_rsmi`` link plus ``1_records`` fields.

    Raises:
        ValueError: A linked record has no ``1_records`` row; dropping it would lower counts.
    """
    folder = source_dir(root, source)
    link = pq.read_table(
        folder / "2_rsmi.parquet",
        columns=["record_id", "rsmi_hash", "licence"],
        filters=ds.field("rsmi_hash").cast(pa.string()).isin(hashes),
    ).to_pandas()
    ids = pa.array(link["record_id"].tolist(), type=pa.string())
    found = pq.read_table(
        folder / "1_records.parquet",
        columns=RECORD_COLUMNS,
        filters=ds.field("record_id").cast(pa.string()).isin(ids),
    ).to_pandas()
    if len(found) != len(link):
        raise ValueError(
            f"{source}: {len(link) - len(found)} records of 2_rsmi have no 1_records row"
        )
    return link.merge(found, on="record_id", validate="one_to_one")


def mapped_hashes(root: Path, source: str, hashes: pa.Array) -> set[str]:
    """Which of ``hashes`` one source's ``2_rsmi`` holds; the hash column alone, no record read."""
    column = pq.read_table(
        source_dir(root, source) / "2_rsmi.parquet",
        columns=["rsmi_hash"],
        filters=ds.field("rsmi_hash").cast(pa.string()).isin(hashes),
    )["rsmi_hash"]
    return set(column.to_pylist())


def joined(
    root: Path, sources: Sequence[str], name: str, retired: Sequence[str] = ()
) -> tuple[pd.DataFrame, int, int]:
    """Stage-6 rows × records, the stage-6 rows kept, and the stage-6 rows a retired lane alone brought.

    A stage-6 reaction that no read source holds is either a missing source -- which stops the run,
    because every stage-6 row came from some source -- or a reaction only a retired lane brought,
    which is dropped and counted. The two are told apart by reading the retired sources' hash
    columns, never their records.

    Both counts are **rows**, not reactions: one ``rsmi_hash`` can carry several substrate pairs of
    one class (2,901 amide and 2,231 BH keys do, rebuild.md "Stage 7a at full scale"), so counting
    dropped hashes would leave ``stage6_rows + stage6_rows_only_from_retired`` short of the class's
    stage-6 row count, and ADR 058's measured 13,150 and 5,182 are row counts.

    Raises:
        ValueError: A stage-6 reaction has no record in the read sources and none in the retired
            ones either, so a source is missing rather than the reaction being spare.
    """
    check_roster(root, sources, retired)
    matches = stage6(root, name)
    rows_in = len(matches)
    hashes = pa.array(matches["rsmi_hash"].unique(), type=pa.string())
    links = pd.concat([records(root, s, hashes) for s in sources], ignore_index=True)
    orphans = set(matches["rsmi_hash"]) - set(links["rsmi_hash"])
    if orphans:
        from_retired: set[str] = set()
        for source in retired:
            from_retired |= mapped_hashes(root, source, hashes) & orphans
        unexplained = sorted(orphans - from_retired)
        if unexplained:
            raise ValueError(
                f"{len(unexplained)} stage-6 rsmi_hash values have no record in sources "
                f"{list(sources)} and none in the retired {list(retired)}, e.g. "
                f"{unexplained[:3]}"
            )
        matches = matches[~matches["rsmi_hash"].isin(from_retired)]
    return (
        matches.merge(links, on="rsmi_hash", validate="many_to_many"),
        len(matches),
        rows_in - len(matches),
    )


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


def check_labels_flag(
    parser: argparse.ArgumentParser, name: str, given: Sequence[Path] | None
) -> list[str]:
    """The class's test benchmarks, with ``--benchmark-labels`` required or refused to match them.

    Required for a class that has a test set and refused for one that has none, decided by
    ``io.class_test_benchmarks`` from the benchmark configs and never from the operator's word.
    A class with no test set then carries an empty ``benchmark_labels`` and no leakage count at all,
    rather than a 0/0 that reads as "no overlap" and is indistinguishable from "never checked"
    (CLAUDE.md §6, ADR 054 item 4).

    Returns:
        The names of the class's test benchmarks, for the report.
    """
    expected = class_test_benchmarks(name)
    if expected and not given:
        parser.error(
            f"class {name} has the test benchmark(s) {expected}; pass their label tables "
            "as --benchmark-labels so the overlap is counted (CLAUDE.md §6)"
        )
    if given and not expected:
        parser.error(
            f"class {name} has no test benchmark in configs/benchmarks/, so there is "
            "nothing to count the overlap against; drop --benchmark-labels"
        )
    return expected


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
    # Required or refused by the class's own test benchmarks; see `check_labels_flag`.
    parser.add_argument("--benchmark-labels", type=Path, nargs="+")
    parser.add_argument(
        "--standardise", type=Path, default=Path("configs/standardise.yml")
    )
    args = parser.parse_args(argv)

    start = time.perf_counter()
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule = load_class(class_path)
    config = load_positives_config(class_path, load_std_config(args.standardise))
    expected = check_labels_flag(parser, args.name, args.benchmark_labels)
    columns = ["key_a_flat", "key_b_flat"]
    bench = (
        pd.concat([pd.read_parquet(p, columns=columns) for p in args.benchmark_labels])
        if args.benchmark_labels
        else None
    )
    rows, n_stage6, n_retired_only = joined(
        args.root, args.sources, args.name, args.retired
    )
    reason = reject_reasons(rows, rule, config)
    pairs, rejected, leakage = build_positives(rows, reason, config, bench)
    reported = build_reported(rows, reason, config)
    out = args.root / "positives" / args.name
    tables = {"positives": pairs, "positives.rejected": rejected, "reported": reported}
    for file_stem, frame in tables.items():
        table = pa.Table.from_pandas(frame, preserve_index=False)
        write_table(table, out / f"{file_stem}.parquet", root=args.root)
    report = {
        "stage": "positives",
        "class": args.name,
        "sources": args.sources,
        # Named explicitly for the same reason as the test benchmarks below: a retired lane that
        # left no trace in the report would be indistinguishable from one that was never there.
        "retired_sources": args.retired,
        # Named explicitly, so "this class has no test set" is a statement in the report and not
        # the absence of one (data-guardian, 2026-12-05). The leakage keys below are absent for such
        # a class, because a 0 would read as "checked, none found".
        "test_benchmarks": expected,
        "benchmark_labels": [str(p) for p in args.benchmark_labels or []],
        "stage6_rows": n_stage6,
        "stage6_rows_only_from_retired": n_retired_only,
        **counts(rows, reason, config, rule),
        "pairs_per_family": pairs_per_family(pairs, config),
        "reported_per_label": dict(Counter(reported["label"])),
        **leakage,
        "seconds": round(time.perf_counter() - start, 1),
    }
    write_report(
        out / "positives.report.json", report, configs=[class_path, args.standardise]
    )
    print(f"{args.name}: {report['pairs_per_family']}")


if __name__ == "__main__":
    main()

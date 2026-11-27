"""Stage 7a, positives: literature pairs of one class from every source (docs/design/rebuild.md).

Reads the class's rows of ``<root>/reactions/6_standardised/part-*.parquet`` (ADR 043: one row per
reaction, keyed by ``rsmi_hash``), joins them back to records through each source's ``2_rsmi`` and
``1_records``, and writes ``<root>/positives/<class>/``. The benchmark labels are read only to count
the overlap (ADR 010). All sources go in one call (ADR 040), and every source stage 3 mapped must be
among them (``reactions/3_mapped.report.json``).

Usage:
    uv run python scripts/positives.py buchwald_hartwig ROOT \
        --sources orderly uspto_grants uspto_applications choriso journals pistachio \
        --benchmark-labels PAIRS.parquet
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
from platepu.io import source_dir, write_report, write_table
from platepu.positives.build import (
    STEREO_PAIR,
    PositivesConfig,
    build_positives,
    build_reported,
    load_positives_config,
    pair_sizes,
    record_doi,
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


def check_roster(root: Path, sources: Sequence[str]) -> None:
    """Every source stage 3 mapped is given; otherwise its records would be missing silently.

    Raises:
        ValueError: A mapped source is not among ``sources``.
        FileNotFoundError: Stage 3 has no report, so the roster is unknown.
    """
    report = json.loads((root / "reactions" / "3_mapped.report.json").read_text())
    missing = sorted(set(report["sources"]) - set(sources))
    if missing:
        raise ValueError(
            f"stage 3 mapped sources {missing}, which --sources leaves out"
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


def joined(root: Path, sources: Sequence[str], name: str) -> tuple[pd.DataFrame, int]:
    """Stage-6 rows × records, and the number of stage-6 rows.

    Raises:
        ValueError: A stage-6 reaction has no record in the given sources. Every stage-6 row came
            from some source, so this means a source is missing, not that the reaction is spare.
    """
    check_roster(root, sources)
    matches = stage6(root, name)
    hashes = pa.array(matches["rsmi_hash"].unique(), type=pa.string())
    links = pd.concat([records(root, s, hashes) for s in sources], ignore_index=True)
    orphans = set(matches["rsmi_hash"]) - set(links["rsmi_hash"])
    if orphans:
        raise ValueError(
            f"{len(orphans)} stage-6 rsmi_hash values have no record in sources "
            f"{list(sources)}, e.g. {sorted(orphans)[:3]}"
        )
    return matches.merge(links, on="rsmi_hash", validate="many_to_many"), len(matches)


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
    excluded = rows.loc[reason == "excluded_doi", ["record_id"]]
    doi = excluded.assign(doi=record_doi(rows.loc[reason == "excluded_doi"]))
    return {
        "rows_in": len(rows),
        "records_in": int(rows["record_id"].nunique()),
        "p_records": int(rows.loc[reason == "", "record_id"].nunique()),
        "rejected": per_reason(rows, reason, ["record_id"]),
        "rejected_pairs": per_reason(rows, reason, STEREO_PAIR),
        "sizes_by_yield_cutoff": pair_sizes(rows, reason, config),
        "doi_removed": {
            str(name): int(n)
            for name, n in doi.groupby("doi")["record_id"].nunique().items()
        },
        "substrates_removed_by_groups": substrates_removed_by_groups(
            rows, reason, rule
        ),
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Build and write one class's positives, known pairs and report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="class name, e.g. amide_coupling")
    parser.add_argument("root", type=Path)
    parser.add_argument("--sources", nargs="+", required=True)
    # Required, not optional. With no labels the leakage count came out 0/0, which reads as
    # "no overlap" and is indistinguishable from "never checked" (CLAUDE.md §6).
    parser.add_argument("--benchmark-labels", type=Path, nargs="+", required=True)
    parser.add_argument(
        "--standardise", type=Path, default=Path("configs/standardise.yml")
    )
    args = parser.parse_args(argv)

    start = time.perf_counter()
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule = load_class(class_path)
    config = load_positives_config(class_path, load_std_config(args.standardise))
    columns = ["key_a_flat", "key_b_flat"]
    bench = pd.concat(
        [pd.read_parquet(p, columns=columns) for p in args.benchmark_labels]
    )
    rows, n_stage6 = joined(args.root, args.sources, args.name)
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
        "benchmark_labels": [str(p) for p in args.benchmark_labels],
        "stage6_rows": n_stage6,
        **counts(rows, reason, config, rule),
        "pairs_per_family": dict(Counter(pairs["family"])),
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

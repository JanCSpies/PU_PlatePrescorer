"""Stage 7a's input: the class's stage-6 rows joined back to the records that reported them.

Stages 3 to 6 identify reactions by ``rsmi_hash``. A positive needs the source, yield, year and
document from a literature record, so the hash is followed back through each source's
``2_rsmi`` (hash to record) and ``1_records`` (the record's fields). Two things can go wrong
without a sound, and both are refused here: a source left out of the run (``check_roster``) and a
stage-6 part that is not on disk (``stage6_parts``). A third is refused too: stage-6 parts made
under another class or standardise file than today's (``check_stage6_configs``).
"""

import json
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.parquet as pq

from platepu.ingest import LITERATURE_SOURCES
from platepu.io import PART_GLOB, sha256, source_dir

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
    """Account for every stage 3 source by reading it or naming it in ``retired``.

    Stage 3 maps one roster and records it in the report. Stages 4 to 6 key rows by ``rsmi_hash``
    alone. Rows below stage 3 have no source. The check fails if a source is unnamed, since
    its records would silently leave P.

    The ``retired`` list explicitly names mapped sources whose records this run excludes.
    The report names those sources and counts rows supported only by them (``joined``).

    Args:
        root: Output root, holding ``reactions/3_mapped.report.json``.
        sources: The sources whose records stage 7a reads.
        retired: Sources present in the mapped table that this run does not read. Their records
            are not read at all.

    Raises:
        ValueError: A mapped source is neither read nor named in ``retired``; a source is both; a
            ``retired`` name is not on stage 3's roster at all, which is a typo; or a read source
            is not in ``ingest.LITERATURE_SOURCES``. Excluded source records may exist on disk.
        FileNotFoundError: Stage 3 has no report, so the roster is unknown.
    """
    report = json.loads((root / "reactions" / "3_mapped.report.json").read_text())
    roster = set(report["sources"])
    both = sorted(set(sources) & set(retired))
    if both:
        raise ValueError(f"{both} are given as both read and retired sources")
    not_literature = sorted(set(sources) - LITERATURE_SOURCES)
    if not_literature:
        raise ValueError(
            f"--sources names {not_literature}, which are not literature sources "
            f"({sorted(LITERATURE_SOURCES)})"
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


def stage6_parts(root: Path) -> list[Path]:
    """The stage-6 parts, which must be exactly those ``standardise.py --check`` approved.

    Stage 6 runs as one task per part, and a task that never ran leaves no trace in the folder:
    reading "whatever is there" would turn a missing part into fewer positives, silently. The
    check's report lists the parts it saw, so the folder is compared with that list by name.

    Raises:
        ValueError: The check never ran, its report lists no parts, a listed part is missing, or
            the folder holds a part the check never saw.
    """
    folder = root / "reactions" / "6_standardised"
    report = folder.with_name("6_standardised.report.json")
    if not report.exists():
        raise ValueError(f"{report.name} is missing; run standardise.py --check first")
    approved = json.loads(report.read_text(encoding="utf-8")).get("parts")
    if approved is None:
        raise ValueError(
            f"{report.name} lists no parts; run standardise.py --check again"
        )
    found = {part.name for part in folder.glob(PART_GLOB)}
    missing = sorted(set(approved) - found)
    unchecked = sorted(found - set(approved))
    if missing or unchecked:
        raise ValueError(
            f"6_standardised is not what its check approved: missing parts {missing}, "
            f"parts the check never saw {unchecked}"
        )
    return [folder / name for name in approved]


def check_stage6_configs(root: Path, class_path: Path, standardise_path: Path) -> None:
    """Stages 5 and 6 ran under these very files (byte hashes in their check reports).

    Without this, parts classified or standardised under an older class rule would be stamped
    with today's class digest by stage 7a, and stage S would trust them. The class file drives
    both stages, so both reports are read; paths are compared resolved, so ``./configs/x.yml``
    and ``configs/x.yml`` are one file.

    Raises:
        ValueError: a report does not name a file, or its hash differs from today's file.
    """
    expected = {
        "5_classified": [class_path],
        "6_standardised": [class_path, standardise_path],
    }
    for folder, paths in expected.items():
        report = root / "reactions" / f"{folder}.report.json"
        if not report.exists():
            raise ValueError(
                f"{report.name} is missing; run that stage's --check first"
            )
        recorded = {
            Path(path).resolve(): digest
            for path, digest in (
                json.loads(report.read_text(encoding="utf-8")).get("part_configs") or {}
            ).items()
        }
        for path in paths:
            if recorded.get(path.resolve()) != sha256(path):
                raise ValueError(
                    f"stage {folder[0]} ran under another {path} than today's (or does not "
                    "name it); run stages 5 and 6 again"
                )


def stage6(root: Path, name: str) -> pd.DataFrame:
    """The class's stage-6 rows from every approved part (rejected tables are not parts)."""
    tables = [
        pq.read_table(part, columns=STAGE6_COLUMNS, filters=[("class", "=", name)])
        for part in stage6_parts(root)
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
    """Stage-6 rows × records, the stage-6 rows kept, and those only a ``retired`` source brought.

    Every stage-6 row needs a source. For each unmatched reaction, check the hash columns of
    sources in ``retired``. Count and exclude their matches. Stop if a reaction has no source.

    Both counts use stage-6 rows because one ``rsmi_hash`` can carry several substrate pairs of
    one class. Counting hashes would leave ``stage6_rows + stage6_rows_only_from_retired`` short
    of the class's stage-6 row count.

    Raises:
        ValueError: A stage-6 reaction has no record in the read sources and none in the
            ``retired`` ones either, so a source is missing rather than the reaction being spare.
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

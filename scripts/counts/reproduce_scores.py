"""If I refit everything from the frozen inputs, do I get the same tables? (ADR 032).

Copies the input tables into a new empty dev root, reruns stage F, the three S2a and the six S2b
configs there, and compares each table with its frozen counterpart by ``table_digest``. A difference
is a finding: it goes into ``<dev root>/reproduce_scores.json`` as aggregates, never a row, key or
SMILES. The exit is nonzero only if the check could not be carried out.

**No stage can read a benchmark label.** ``scripts/features.py`` reads its validation file whole, so
the stages get a copy holding only ``VALIDATION_COLUMNS``: an allow-list, which also keeps out a
label under another name. ``test_no_stage_is_handed_a_label`` records every read of such a file.

Usage, from the repository root:
    uv run python scripts/counts/reproduce_scores.py FROZEN_ROOT DEV_ROOT VALIDATION.parquet
"""

import argparse
import importlib
import json
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from platepu.io import git_commit, table_digest, write_table

CLASS, FAMILY = "amide_coupling", "HATU_DIPEA_DMF"
BLOCKS = ("morgan", "morgan_centre", "morgan_near")
SPY_STEMS = [f"pu_spy_{block}" for block in BLOCKS]
SCORE_STEMS = [
    f"pu_score_{arm}_{block}" for arm in ("spy", "naive") for block in BLOCKS
]
INPUTS = [
    f"positives/{CLASS}/positives.parquet",
    f"private/library/{CLASS}.parquet",
    # Named by every config's `unlabeled` key; a config naming another stops its stage loudly.
    f"unlabeled/{CLASS}/unlabeled_literature_k10.parquet",
    f"private/unlabeled/{CLASS}/{FAMILY}.parquet",
]
PAIR = ["key_a_stereo", "key_b_stereo"]
SIDES = ["key_a_flat", "key_b_flat", "substrate_a", "substrate_b"]
VALIDATION_COLUMNS = [*PAIR, *SIDES, "std_version", "licence"]
# Table -> what identifies a row. S2a holds one row per unlabeled pair and per spy, told apart by in_p.
KEYS = {
    f"private/features/{CLASS}/substrates.parquet": ["key_stereo"],
    **{f"pu/{CLASS}/{stem}.negatives.parquet": [*PAIR, "in_p"] for stem in SPY_STEMS},
    **{
        f"private/scores/{CLASS}/{FAMILY}/{stem}.parquet": ["score_set", *PAIR]
        for stem in SCORE_STEMS
    },
}


def copy_inputs(frozen_root: Path, dev_root: Path, validation: Path) -> Path:
    """Copy the inputs through the licence guard; return the label-free validation."""
    for name in INPUTS:
        write_table(pq.read_table(frozen_root / name), dev_root / name, root=dev_root)
    copy = dev_root / "private" / "validation" / "validation.parquet"
    table = pq.read_table(validation, columns=VALIDATION_COLUMNS)
    write_table(table, copy, root=dev_root)
    return copy


def refit(root: Path, validation: Path) -> None:
    """Stage F, S2a and S2b under ``root``, each by its own ``main``; a failure stops the check."""
    # Run by path, sys.path holds scripts/counts; the stages live one folder up.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    where = [str(root), "--validation", str(validation)]
    importlib.import_module("features").main([CLASS, *where])
    for stem in SPY_STEMS:
        config = ["--config", f"configs/models/{stem}.yml"]
        importlib.import_module("score_pu").main([CLASS, str(root), *config])
    for stem in SCORE_STEMS:
        config = ["--config", f"configs/models/{stem}.yml"]
        importlib.import_module("score_pu_scores").main(
            [CLASS, FAMILY, *where, *config]
        )


def _score_column(frozen: pa.Table, rebuilt: pa.Table) -> str | None:
    """The score column, if both sides hold it as floats; else there is nothing to subtract."""
    for name in ("score", "spy_score"):
        tables = (frozen, rebuilt)
        if all(
            name in table.column_names
            and pa.types.is_floating(table.schema.field(name).type)
            for table in tables
        ):
            return name
    return None


def _score_differences(
    frozen: pa.Table, rebuilt: pa.Table, key: list[str], column: str
) -> dict[str, dict[str, Any]]:
    """Per score set, how many rows differ and the largest difference; NaN has no size.

    The digest is the verdict. This only sizes it: -0.0 against 0.0 and null against NaN differ by
    digest and are not counted here, so such a table reads DIFFERS, ``score`` and ``rows_differ: 0``.
    """
    before, after = (
        table.select([*key, column]).to_pandas() for table in (frozen, rebuilt)
    )
    rows = before.merge(after, on=key, validate="one_to_one")
    rows["set"] = rows["score_set"] if "score_set" in key else "all"
    left, right = rows[f"{column}_x"], rows[f"{column}_y"]
    rows["differs"] = (left != right) & ~(left.isna() & right.isna())
    rows["size"] = (left - right).abs()
    per_set = {}
    for name, part in rows.groupby("set"):
        sizes = part.loc[part["differs"], "size"].dropna()
        per_set[str(name)] = {
            "rows_differ": int(part["differs"].sum()),
            "max_abs_difference": float(sizes.max()) if len(sizes) else None,
        }
    return per_set


def _difference(frozen: pa.Table, rebuilt: pa.Table, key: list[str]) -> dict[str, Any]:
    """Aggregates of a differing table, compared on the rows both sides hold."""
    keys_frozen = pd.MultiIndex.from_frame(frozen.select(key).to_pandas())
    keys_rebuilt = pd.MultiIndex.from_frame(rebuilt.select(key).to_pandas())
    in_rebuilt, in_frozen = (
        keys_frozen.isin(keys_rebuilt),
        keys_rebuilt.isin(keys_frozen),
    )
    frozen, rebuilt = (
        frozen.filter(pa.array(in_rebuilt)),
        rebuilt.filter(pa.array(in_frozen)),
    )
    names = set(frozen.column_names) | set(rebuilt.column_names)
    columns_differ = [
        name
        for name in sorted(names - set(key))
        if name not in frozen.column_names
        or name not in rebuilt.column_names
        or table_digest(frozen.select([*key, name]), key)
        != table_digest(rebuilt.select([*key, name]), key)
    ]
    column = _score_column(frozen, rebuilt)
    return {
        "rows_only_frozen": int((~in_rebuilt).sum()),
        "rows_only_rebuilt": int((~in_frozen).sum()),
        "columns_differ": columns_differ,
        "score": _score_differences(frozen, rebuilt, key, column) if column else None,
    }


def _compare(
    frozen_root: Path, dev_root: Path, path: str, digest: str
) -> dict[str, Any]:
    """One line of the result, printed; aggregates only for a table that differs."""
    key = KEYS[path]
    rebuilt = pq.read_table(dev_root / path)
    row: dict[str, Any] = {
        "path": path,
        "key": key,
        "rows_frozen": pq.read_metadata(frozen_root / path).num_rows,
        "rows_rebuilt": rebuilt.num_rows,
        "digest_frozen": digest,
    }
    try:
        row["digest_rebuilt"] = table_digest(rebuilt, key)
    except ValueError:
        # A finding like any other, and the refit must not be lost to it. Not the message: it can quote a cell.
        row |= {"digest_rebuilt": None, "key_refused": True, "same": False}
    else:
        row["same"] = row["digest_rebuilt"] == digest
        if not row["same"]:
            row |= _difference(pq.read_table(frozen_root / path), rebuilt, key)
    print(
        f"{'same' if row['same'] else 'DIFFERS':8}{row['rows_frozen']:>10,}"
        f"{row['rows_rebuilt']:>10,}  {path}  {row.get('columns_differ', '')}"
        f"  {row.get('score') or ''}"
    )
    return row


def main(argv: Sequence[str] | None = None) -> None:
    """Refuse, digest the frozen tables, copy, refit, compare, then write and print the result."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("frozen_root", type=Path)
    parser.add_argument("dev_root", type=Path)
    parser.add_argument("validation", type=Path)
    args = parser.parse_args(argv)
    frozen_root, dev_root = args.frozen_root, args.dev_root
    commit = git_commit()
    if commit is None or commit.endswith("-dirty"):
        raise SystemExit(
            f"this check needs a clean git commit; this tree has: {commit}"
        )
    if args.validation.name != "validation.parquet":
        raise SystemExit(f"not a validation.parquet: {args.validation}")
    if dev_root.resolve().is_relative_to(frozen_root.resolve()):
        raise SystemExit(f"the dev root is inside the frozen root: {dev_root}")
    if dev_root.exists() and any(dev_root.iterdir()):
        raise SystemExit(f"the dev root is not empty: {dev_root}")

    # First, so a missing table or an unproved key costs seconds and not a refit.
    digests = {
        path: table_digest(pq.read_table(frozen_root / path), key)
        for path, key in KEYS.items()
    }
    dev_root.mkdir(parents=True, exist_ok=True)
    refit(dev_root, copy_inputs(frozen_root, dev_root, args.validation))

    rows = [_compare(frozen_root, dev_root, path, digests[path]) for path in KEYS]
    with (dev_root / "reproduce_scores.json").open("x", encoding="utf-8") as stream:
        json.dump({"git_commit": commit, "tables": rows}, stream, indent=2)
    print(f"{sum(row['same'] for row in rows)} of {len(rows)} tables the same")


if __name__ == "__main__":
    main()

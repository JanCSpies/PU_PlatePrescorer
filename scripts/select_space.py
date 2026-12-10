"""Select: a campaign's limits on one space (docs/design/methods.md).

Reads the space the campaign names (``io.space_path``) and writes a new space named after the
campaign file's stem, with ``.rejected.parquet`` (compounds with a reason) and ``.report.json``.
Stages F, S and the plate then run with ``--space <stem>``; stage S also takes ``--campaign`` for
the pair limit (the product's mass), which needs two compounds.

Usage:
    uv run python scripts/select_space.py amide_coupling ROOT --campaign configs/campaigns/amide_gc.yml
"""

import argparse
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from platepu.classify.engine import load_class
from platepu.io import (
    rejected_path,
    report_path,
    sha256,
    space_path,
    write_report,
    write_table,
)
from platepu.library.select import Campaign, load_campaign, select_space


def report(
    paths: tuple[Path, Path],
    campaign: Campaign,
    tables: tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame],
) -> dict[str, object]:
    """Compounds in and out per role, rejections per reason and role, and what was not found."""
    source, campaign_path = paths
    space, kept, rejected = tables
    absent = sorted(
        key
        for key, _ in campaign.excluded_compounds
        if key not in set(space["key_flat"])
    )
    return {
        "stage": "select",
        "class": campaign.class_name,
        "space_in": campaign.space,
        "space_out": campaign_path.stem,
        "inputs_sha256": {"space": sha256(source)},
        "compounds_in_per_role": dict(Counter(space["role"])),
        "compounds_out_per_role": dict(Counter(kept["role"])),
        "rejected_per_role": {
            f"{role}:{reason}": int(n)
            for (role, reason), n in rejected.groupby(["role", "reason"]).size().items()
        },
        "excluded_compounds_absent": absent,
        "max_product_mass": campaign.max_product_mass,
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Narrow one space by one campaign file and write the campaign's space."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="class name, e.g. amide_coupling")
    parser.add_argument("root", type=Path)
    parser.add_argument("--campaign", type=Path, required=True)
    args = parser.parse_args(argv)
    start = time.perf_counter()
    campaign = load_campaign(args.campaign)
    if campaign.class_name != args.name:
        parser.error(
            f"{args.campaign} is a campaign of {campaign.class_name}, not {args.name}"
        )
    if args.campaign.stem == campaign.space:
        parser.error(f"{args.campaign} would overwrite the space it reads")
    class_path = Path(f"configs/classes/{args.name}.yml")
    rule = load_class(class_path)

    source = space_path(args.root, args.name, campaign.space)
    space = pq.read_table(source).to_pandas()
    kept, rejected = select_space(space, campaign, rule)
    counts = report((source, args.campaign), campaign, (space, kept, rejected))
    out = space_path(args.root, args.name, args.campaign.stem)
    for table, path in ((kept, out), (rejected, rejected_path(out))):
        write_table(
            pa.Table.from_pandas(table, preserve_index=False), path, root=args.root
        )
    counts["seconds"] = round(time.perf_counter() - start, 1)
    # Stage S checks that the space it ranks is this table, written under this campaign file.
    counts["table_sha256"] = sha256(out)
    counts["campaign_sha256"] = sha256(args.campaign)
    write_report(report_path(out), counts, configs=[args.campaign, class_path])
    print(
        f"{args.name} {campaign.space} -> {args.campaign.stem}: "
        f"{counts['compounds_out_per_role']} kept, {len(rejected):,} rejected -> {out}"
    )


if __name__ == "__main__":
    main()

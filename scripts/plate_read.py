"""The plate read: hit rates of the two arms of a frozen, measured plate.

Reads the plate table the plate step wrote (vouched by its report) and one table of measured
outcomes, one row per pair run; writes a report: per arm the hit rate and its missing bounds, the
interval and the outcome of the one pre-registered step.

The read runs once, on what was frozen: the freeze file, committed before any well is run, holds
the sha256 of each plate table and the digest of ``configs/plate_read.yml``. A plate re-picked or a
cut-off changed after the freeze is refused, and an existing result is never overwritten.

Usage:
    uv run python scripts/plate_read.py amide_coupling ROOT --space library \\
        --config configs/models/pu_hgb_hatu.yml --outcomes OUTCOMES.parquet \\
        --freeze FREEZE.yml
"""

import argparse
import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import yaml

from platepu.io import (
    code_sha256,
    config_digest,
    plate_results_path,
    plates_path,
    read_table,
    sha256,
    vouched_report,
    write_report,
)
from platepu.library.pairs import STEREO_KEYS
from platepu.score.plate_stats import ArmVariance
from platepu.score.readout import (
    OUTCOME_COLUMNS,
    arm_rates,
    load_readout_config,
    well_hits,
)
from platepu.score.verdict import arm_variances, verdict

READOUT_CONFIG = Path("configs/plate_read.yml")
FREEZE_KEYS = {"readout_config_digest", "code_sha256", "plates"}


def read_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    """The class, the data root, the space, the plated model config and the outcomes file."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--space", required=True)
    parser.add_argument(
        "--config", type=Path, required=True, help="the plated model config"
    )
    parser.add_argument("--outcomes", type=Path, required=True)
    parser.add_argument(
        "--freeze", type=Path, required=True, help="the committed freeze file"
    )
    return parser.parse_args(argv)


def variance_terms(arm: ArmVariance) -> dict[str, float]:
    """The row, column and well terms, the unbiased variance, its floor and what was used."""
    row, column, well = arm.parts
    return {"row": row, "column": column, "well": well, "unbiased": arm.variance,
            "floor": arm.floor, "used": arm.used, "df": arm.df}  # fmt: skip


def check_plate_run(plate_report: dict[str, Any], args: argparse.Namespace) -> None:
    """Refuse a plate the plate step wrote for another class, space or model config.

    Raises:
        ValueError: naming what differs.
    """
    if (plate_report.get("class"), plate_report.get("space")) != (
        args.name,
        args.space,
    ):
        raise ValueError(f"the plate was not picked for {args.name} {args.space}")
    # Compared by resolved path: "configs/x.yml" and "./configs/x.yml" are one file.
    recorded = {
        Path(path).resolve(): digest
        for path, digest in plate_report.get("configs", {}).items()
    }
    if recorded.get(args.config.resolve()) != sha256(args.config):
        raise ValueError(
            f"{args.config} is not the model config the plate was picked under"
        )


def check_freeze(freeze: Path, plate: Path, plate_key: str) -> None:
    """Refuse a read of anything but the frozen plate under the frozen readout config.

    The freeze file holds exactly ``readout_config_digest``, ``code_sha256`` (the code that will
    read, ``io.code_sha256``) and ``plates``, a mapping of ``<class>/<space>/<stem>`` to the
    sha256 of that plate table. The read is therefore run from the frozen commit.

    Raises:
        ValueError: the freeze file has other keys, does not name this plate, or names another
            table, readout config or code than the ones on disk.
    """
    raw = yaml.safe_load(freeze.read_text(encoding="utf-8"))
    if not isinstance(raw, dict) or set(raw) != FREEZE_KEYS:
        raise ValueError(f"{freeze} must hold exactly {sorted(FREEZE_KEYS)}")
    if raw["readout_config_digest"] != config_digest(READOUT_CONFIG):
        raise ValueError(f"{READOUT_CONFIG} is not the readout config that was frozen")
    if raw["code_sha256"] != code_sha256():
        raise ValueError(
            "the code is not the code that was frozen; read from that commit"
        )
    if not isinstance(raw["plates"], dict) or plate_key not in raw["plates"]:
        raise ValueError(f"{freeze} froze no plate {plate_key}")
    if raw["plates"][plate_key] != sha256(plate):
        raise ValueError(f"{plate} is not the plate that was frozen")


def main(argv: Sequence[str] | None = None) -> None:
    """Read the measured plate and write its report."""
    args = read_arguments(argv)
    config = load_readout_config(READOUT_CONFIG)
    plate = plates_path(args.root, args.name, args.space, args.config.stem)
    check_plate_run(vouched_report(plate, "the plate step"), args)
    check_freeze(args.freeze, plate, f"{args.name}/{args.space}/{args.config.stem}")
    out = plate_results_path(args.root, args.name, args.space, args.config.stem)
    if out.exists():
        raise ValueError(f"{out} exists: the plate is read once")
    wells = read_table(plate, ["arm", *STEREO_KEYS, "known_reason"], "the plate")
    outcomes = read_table(args.outcomes, OUTCOME_COLUMNS, "the outcomes")

    hits = well_hits(wells, outcomes, config)
    rates = arm_rates(hits)
    result = verdict(hits)
    report = {
        "stage": "plate_read",
        "class": args.name,
        "space": args.space,
        "config": str(args.config),
        "readout": {"hit_min_yield_pct": config.hit_min_yield_pct},
        "inputs_sha256": {
            "plate": sha256(plate),
            "outcomes": sha256(args.outcomes),
            "freeze": sha256(args.freeze),
        },
        "arms": rates,
        # What the next plate is sized on: the row, column and well terms of each arm's variance.
        "variance_terms": {
            arm: None if v is None else variance_terms(v)
            for arm, v in arm_variances(hits).items()
        },
        **result,
    }
    write_report(out, report, [READOUT_CONFIG, args.config])
    print(f"{args.name} {args.space}: {result['outcome']} -> {out}")
    print(json.dumps({arm: r["hit_rate"] for arm, r in rates.items()}))


if __name__ == "__main__":
    main()

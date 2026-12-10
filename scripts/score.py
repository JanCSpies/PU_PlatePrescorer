"""Stage S: rank pairs by scoring P against all of U out of fold.

Read the positives, every reported pair of the class, the space's substrates and its stage F
features. Write scores for the unlabeled pairs, the known pairs as rejected rows, and the report.
See ``docs/design/methods.md``.

With ``--campaign`` (a space written by ``select_space.py``), a pair whose product is heavier than
the campaign's ``max_product_mass`` is a known pair with the reason ``product_over_cap``:
the laboratory cannot measure it, so it is neither fitted as unlabeled nor ranked, and on a plate
it is a well that is not counted.

Usage:
    uv run python scripts/score.py amide_coupling ROOT --space amide_gc \
        --config configs/models/pu_hgb_hatu.yml --campaign configs/campaigns/amide_gc.yml
"""

import argparse
import json
from collections.abc import Sequence
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa

from platepu.classify.engine import load_class
from platepu.features.check import check_feature_table
from platepu.features.substrate import SIZE, load_feature_config
from platepu.io import (
    config_digest,
    features_path,
    positives_path,
    read_table,
    rejected_path,
    report_path,
    reported_path,
    scores_path,
    sha256,
    space_path,
    vouched_report,
    write_report,
    write_table,
)
from platepu.library.pairs import FLAT_KEYS, PAIR_KEYS, SPACE_COLUMNS, space_grid
from platepu.library.select import Campaign, load_campaign
from platepu.positives.width import check_p_width, declared_families
from platepu.score.config import ScoreConfig, load_score_config
from platepu.score.fit import out_of_fold_scores
from platepu.score.pairs import (
    KNOWN_REASONS,
    check_reported,
    cut_over_cap,
    pair_heavy_atoms,
    pair_matrix,
    positives_in_grid,
    positives_to_fit,
    split_grid,
)
from platepu.score.summary import score_report

FEATURES_CONFIG = Path("configs/features.yml")
PAIR_COLUMNS = [*PAIR_KEYS, "substrate_a", "substrate_b"]
SCORE_COLUMNS = [
    *PAIR_COLUMNS,
    "score",
    "fold",
    "std_version",
    "licence",
]


def input_paths(root: Path, name: str, space: str) -> dict[str, Path]:
    """The four files one run reads."""
    return {
        "positives": positives_path(root, name),
        "reported": reported_path(root, name),
        "space": space_path(root, name, space),
        "features": features_path(root, name, space),
    }


def check_inputs(
    paths: dict[str, Path], args: argparse.Namespace, class_path: Path
) -> dict[str, str]:
    """Refuse files that do not belong to one run; return the sha256 of each of the four.

    Raises:
        ValueError: the reported table is not the one stage 7a wrote with the positives, the
            positives were built under another class rule, or the stage F table was not built for
            this run (``check_feature_table``).
    """
    hashes = {name: sha256(paths[name]) for name in ("positives", "reported", "space")}
    # The two stage 7a tables must be one run's: a reported table from another run would let a
    # pair that somebody reported into U as if nobody had.
    vouched = vouched_report(paths["positives"], "stage 7a")
    if vouched.get("reported_sha256") != hashes["reported"]:
        raise ValueError(
            f"{paths['reported']} is not the table stage 7a wrote with {paths['positives']}; "
            "re-run stage 7a"
        )
    if vouched.get("class_config_digest") != config_digest(class_path):
        raise ValueError(
            f"{paths['positives']} was built under another {class_path}; re-run stage 7a"
        )
    check_feature_table(
        paths["features"],
        {
            "class": args.name,
            "space": args.space,
            "features": asdict(load_feature_config(FEATURES_CONFIG, args.name)),
            "inputs_sha256": {name: hashes[name] for name in ("positives", "space")},
            "class_config_digest": config_digest(class_path),
        },
    )
    hashes["features"] = sha256(paths["features"])
    return hashes


def read_inputs(paths: dict[str, Path]) -> dict[str, pd.DataFrame]:
    """The four tables, each with an explicit column list; the positives of every family."""
    return {
        "positives": read_table(
            paths["positives"],
            [*PAIR_KEYS, "family", "std_version", "licence"],
            "the positives",
        ),
        "reported": read_table(
            paths["reported"], [*FLAT_KEYS, "std_version"], "the reported pairs"
        ),
        "space": read_table(
            paths["space"], SPACE_COLUMNS, "the space's substrate table"
        ),
        "features": read_table(
            paths["features"],
            ["key_stereo", "morgan_near", SIZE, "std_version"],
            "the stage F table",
        ),
    }


def score_table(
    unlabeled: pd.DataFrame, flat_scores: pd.DataFrame, stamp: dict[str, str]
) -> pd.DataFrame:
    """Every unlabeled pair, in grid order, with the score and fold of its flat pair.

    The fingerprints do not see stereochemistry, so the stereoisomers of a pair are one row of the
    fit and share its score.
    """
    scored = unlabeled.merge(
        flat_scores[[*FLAT_KEYS, "score", "fold"]],
        on=FLAT_KEYS,
        how="left",
        validate="many_to_one",
    )
    return scored.assign(**stamp)[SCORE_COLUMNS]


def run_report(
    args: argparse.Namespace,
    tables: dict[str, pd.DataFrame],
    grid: pd.DataFrame,
    known: pd.DataFrame,
) -> dict[str, object]:
    """Who ran, on what, and how the grid split; the numbers of the fit are added by the caller."""
    return {
        "stage": "score",
        "class": args.name,
        "space": args.space,
        "config": str(args.config),
        "rows_in": {
            # The rows of the file, every family; the report's n_positives is what was fitted.
            "positives": len(tables["positives"]),
            "reported": len(tables["reported"]),
            "space_a": int(grid["key_a_stereo"].nunique()),
            "space_b": int(grid["key_b_stereo"].nunique()),
            "substrates": len(tables["features"]),
        },
        "grid_pairs": len(grid),
        "known": {
            reason: int((known["reason"] == reason).sum()) for reason in KNOWN_REASONS
        },
    }


def write_outputs(
    out: Path, tables: dict[str, pd.DataFrame], report: dict[str, object], root: Path
) -> None:
    """The scores, the known pairs, then the report, which names the score table by its bytes.

    The report is written last and carries ``table_sha256``. A run that dies between the tables
    leaves an older report beside a newer table, and the hash is how a reader tells.
    """
    write_table(
        pa.Table.from_pandas(tables["scores"], preserve_index=False), out, root=root
    )
    write_table(
        pa.Table.from_pandas(tables["known"], preserve_index=False),
        rejected_path(out),
        root=root,
    )
    # The plate step reads both tables and the model config again; these three hashes are how it
    # knows they are the ones of this run.
    report["table_sha256"] = sha256(out)
    report["known_sha256"] = sha256(rejected_path(out))
    report["config_sha256"] = sha256(Path(str(report["config"])))
    configs = [
        Path(str(report["config"])),
        Path(str(report["class_config"])),
        FEATURES_CONFIG,
    ]
    if report["campaign"] is not None:
        configs.append(Path(str(report["campaign"])))
    write_report(report_path(out), report, configs)


def read_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    """The class, the data root, the space to rank and the model config."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--space", required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--campaign", type=Path, help="the campaign that wrote --space")
    args = parser.parse_args(argv)
    if args.campaign is not None and args.campaign.stem != args.space:
        parser.error(
            f"--campaign {args.campaign} did not write the space {args.space!r}"
        )
    return args


def read_campaign(path: Path | None, name: str, space: Path) -> Campaign | None:
    """The campaign of the space, or None for a space no campaign narrowed.

    A space the select step wrote is ranked only with the campaign file that wrote it, unchanged:
    its pair limit (the product's mass) is applied here, and leaving it out would rank pairs the
    laboratory cannot measure.

    Raises:
        ValueError: the campaign is another class's; ``--campaign`` is given for a space that the
            select step did not write, or under another version of the file, or not given for one
            that it did write.
    """
    written = space.with_suffix(".report.json")
    by_select = (
        written.exists()
        and json.loads(written.read_text(encoding="utf-8")).get("stage") == "select"
    )
    if path is None:
        if by_select:
            raise ValueError(
                f"{space} was written by the select step; give its --campaign"
            )
        return None
    campaign = load_campaign(path)
    if campaign.class_name != name:
        raise ValueError(f"{path} is a campaign of {campaign.class_name}, not {name}")
    if not by_select or vouched_report(space, "select_space.py").get(
        "campaign_sha256"
    ) != sha256(path):
        raise ValueError(f"{space} was not written by select_space.py under {path}")
    return campaign


def fit_out_of_fold(
    rows: pd.DataFrame, n_p: int, features: pd.DataFrame, config: ScoreConfig
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit P (the first ``n_p`` rows, 1) against all of U (0); score each row out of fold.

    Every row is scored by the fold model that did not see it. Returns the scores, the fold of
    each row and each pair's heavy-atom count (the size weights use it, and the report).
    """
    target = (np.arange(len(rows)) < n_p).astype(int)
    sizes = pair_heavy_atoms(rows, features)
    matrix = pair_matrix(rows, features)
    oof, fold = out_of_fold_scores(matrix, target, config, sizes)
    return oof, fold, sizes


def main(argv: Sequence[str] | None = None) -> None:
    """Rank one space under one config; write the scores, the known pairs and the report."""
    args = read_arguments(argv)
    config = load_score_config(args.config)
    class_path = Path(f"configs/classes/{args.name}.yml")
    check_p_width(config.p_width, declared_families(class_path))
    rule = load_class(class_path)
    campaign = read_campaign(
        args.campaign, args.name, space_path(args.root, args.name, args.space)
    )

    # Check the inputs, then read them.
    paths = input_paths(args.root, args.name, args.space)
    hashes = check_inputs(paths, args, class_path)
    tables = read_inputs(paths)
    check_reported(tables["positives"], tables["reported"])

    # Build the pairs: P, the grid of the space, and U, the grid without the known pairs.
    positives, stamp = positives_to_fit(tables, config.p_width)
    grid = space_grid(tables["space"], rule.role_a, rule.role_b)
    unlabeled, known = cut_over_cap(
        split_grid(grid, positives, tables["reported"]),
        tables["space"],
        rule,
        campaign,
    )
    flat = unlabeled.drop_duplicates(FLAT_KEYS).reset_index(drop=True)
    rows = pd.concat([positives[PAIR_KEYS], flat[PAIR_KEYS]], ignore_index=True)
    print(
        f"{args.name} {args.space}: fitting on {len(rows):,} pairs ({len(flat):,} unlabeled)",
        flush=True,
    )

    n_p = len(positives)
    oof, fold, sizes = fit_out_of_fold(rows, n_p, tables["features"], config)
    flat_scores = flat.assign(score=oof[n_p:], fold=fold[n_p:])
    scores = score_table(unlabeled, flat_scores, stamp)

    # Write the scores, the known pairs and the report.
    in_grid = positives_in_grid(positives, grid)
    report = run_report(args, tables, grid, known) | {
        "class_config": str(class_path),
        "p_width": config.p_width,
        "std_version": stamp["std_version"],
        "inputs_sha256": hashes,
        "rows_out": len(scores),
        "size_bin_min_positives": config.size_bin_min_positives,
        "campaign": None if args.campaign is None else str(args.campaign),
        "max_product_mass": None if campaign is None else campaign.max_product_mass,
        **score_report(oof, fold, in_grid, sizes, config.size_bin_min_positives),
    }
    out = scores_path(args.root, args.name, args.space, args.config.stem)
    write_outputs(
        out, {"scores": scores, "known": known.assign(**stamp)}, report, args.root
    )
    print(
        f"{len(scores):,} pairs ranked, in-grid positive AUC {report['in_grid_positive_auc']} -> {out}"
    )


if __name__ == "__main__":
    main()

"""The one read of a benchmark's outcomes (ADR 059, ADR 064; docs/design/modeling.md, "The read").

Run once per benchmark and model config, after the ranking is frozen. It builds the panel of
measured pairs from keys and the condition column, writes it, and only then opens the ``label``
column: the one place outside ``scripts/benchmark.py`` that does (ADR 061). It refuses to run a
second time: a report that exists is the read that was made.

Usage:
    uv run python scripts/benchmark_read.py chemlex ROOT --config configs/models/pu_spy_hatu.yml
"""

import argparse
import json
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import yaml

from platepu.benchmarks.statistic import (
    STEREO,
    A,
    B,
    ReadRule,
    attach_labels,
    blind_panel,
    load_read_rule,
    random_hits,
    same_stratum,
    top_k_hits,
    within_amine,
)
from platepu.classify.engine import load_class
from platepu.features.substrate import SIZE
from platepu.io import (
    benchmark_labels,
    read_table,
    report_path,
    sha256,
    write_report,
    write_table,
)
from platepu.positives.build import load_positives_config
from platepu.standardise.molecule import (
    condition_from_text,
    in_family,
    load_std_config,
)

KEYS = [*STEREO, A, B]
STANDARDISE = Path("configs/standardise.yml")


def frozen_scores(root: Path, class_name: str, space: str, stem: str) -> Path:
    """The stage S table of the benchmark's space, once its report vouches for these bytes."""
    path = root / "private" / "scores" / class_name / space / f"{stem}.parquet"
    report = json.loads(report_path(path).read_text(encoding="utf-8"))
    if report.get("table_sha256") != sha256(path):
        raise ValueError(
            f"{path} is not the table its report describes; re-run stage S before the read"
        )
    return path


def with_references(
    panel: pd.DataFrame, sizes: pd.Series, seed: int
) -> tuple[pd.DataFrame, pd.Series]:
    """The panel with its two reference rankings, and the size decile of every role-A substrate.

    ``random`` is the model's own scores shuffled over the panel. ``size_only`` ranks the smaller
    pair first; within one amine that is the smaller acid first, and the opposite convention is
    one minus the value.
    """
    shuffled = panel["score"].sample(frac=1.0, random_state=seed).to_numpy()
    size_a, size_b = panel[A].map(sizes), panel[B].map(sizes)
    if size_a.isna().any() or size_b.isna().any():
        raise ValueError("a panel substrate has no size in the stage F table")
    acids = panel.drop_duplicates(A).set_index(A)[[]].join(sizes.rename(SIZE))
    decile = pd.qcut(acids[SIZE], 10, labels=False, duplicates="drop")
    return panel.assign(random=shuffled, size_only=-(size_a + size_b)), decile


def statistics(
    panel: pd.DataFrame, decile: pd.Series, rule: ReadRule
) -> dict[str, object]:
    """Both questions for the model and the two references, on the labelled panel."""
    out: dict[str, object] = {}
    for column in ("score", "random", "size_only"):
        auc, comparisons = same_stratum(panel, decile, column)
        hits = top_k_hits(panel, column, rule.k)
        out[column] = {
            "within_amine": within_amine(panel, column, rule.n_draws, rule.seed),
            "same_size_decile": {"auc": auc, "comparisons": comparisons},
            "top_k_hits": hits,
        }
    drawn = random_hits(
        panel, rule.k, top_k_hits(panel, "score", rule.k), rule.n_draws, rule.seed
    )
    return out | {
        "k": rule.k,
        "evaluable_pairs": len(panel),
        "positives": int(panel["label"].sum()),
        "random_draw_of_k": drawn,
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Build the blind panel, write it, read the labels once, write the report."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="the benchmark; its space has the same name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--config", type=Path, required=True, help="the model config")
    args = parser.parse_args(argv)

    config_path = Path(f"configs/benchmarks/{args.name}.yml")
    rule = load_read_rule(config_path)
    class_name = yaml.safe_load(config_path.read_text(encoding="utf-8"))["class"]
    class_path = Path(f"configs/classes/{class_name}.yml")
    load_class(class_path)
    families = load_positives_config(class_path, load_std_config(STANDARDISE)).families
    members = families[rule.condition_family]
    out = (
        args.root / "private" / "evaluation" / args.name / f"{args.config.stem}.parquet"
    )
    # The panel counts as the read: it is written just before the labels are opened, so a run that
    # died between the two must not be able to open them a second time unnoticed.
    if out.exists() or report_path(out).exists():
        raise ValueError(
            f"{out} or its report exists: this benchmark was read for this model already, and "
            "it is read once (ADR 059). A run that died after the panel was written is a read too"
        )
    labels_path = benchmark_labels(args.root, args.name, class_name, "test")
    scores_path = frozen_scores(args.root, class_name, args.name, args.config.stem)
    scores = read_table(scores_path, [*KEYS, "score"], "the stage S table")
    features = args.root / "private" / "features" / class_name / f"{args.name}.parquet"
    substrates = read_table(features, ["key_flat", SIZE], "the stage F table")
    sizes = substrates.drop_duplicates("key_flat").set_index("key_flat")[SIZE]

    rows = read_table(labels_path, [*KEYS, "condition"], "the benchmark's keys")
    in_condition = [
        in_family(condition_from_text(text), members) for text in rows["condition"]
    ]
    measured = rows[in_condition]
    panel, funnel = blind_panel(measured, scores)
    panel, decile = with_references(panel, sizes, rule.seed)
    write_table(pa.Table.from_pandas(panel, preserve_index=False), out, root=args.root)

    # The one read. Everything above was fixed without it, and the panel is already on disk.
    labelled = read_table(labels_path, [*KEYS, "condition", "label"], "the labels")
    labelled, usable = attach_labels(panel, labelled[in_condition])
    report = {
        "stage": "benchmark_read",
        "benchmark": args.name,
        "class": class_name,
        "config": str(args.config),
        "condition_family": rule.condition_family,
        "inputs_sha256": {
            "labels": sha256(labels_path),
            "scores": sha256(scores_path),
            "panel": sha256(out),
        },
        "funnel": funnel | usable,
        **statistics(labelled, decile, rule),
    }
    write_report(report_path(out), report, [config_path, class_path, args.config])
    print(f"{args.name}: read once; report at {report_path(out)}")


if __name__ == "__main__":
    main()

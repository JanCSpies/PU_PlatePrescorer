"""The one read of a benchmark's outcomes (ADR 059, ADR 064; docs/design/modeling.md, "The read").

Run once per benchmark and model config, after the ranking is frozen. It builds the panel of
measured pairs from keys and the condition column, writes it, and only then opens the ``label``
column: the one place outside ``scripts/benchmark.py`` that does (ADR 061). It refuses to run a
second time: a report that exists is the read that was made.

Usage:
    uv run python scripts/benchmark_read.py chemlex ROOT --config configs/models/pu_spy_hatu.yml
"""

import argparse
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

from platepu.benchmarks.config import ReadRule, load_read_rule
from platepu.benchmarks.statistic import (
    A_FLAT,
    B_FLAT,
    attach_labels,
    blind_panel,
    random_hits,
    same_stratum,
    top_k_hits,
    within_amine,
)
from platepu.classify.engine import load_class
from platepu.features.substrate import SIZE
from platepu.io import (
    benchmark_labels,
    evaluation_path,
    features_path,
    read_table,
    report_path,
    scores_path,
    sha256,
    vouched_report,
    write_report,
    write_table,
)
from platepu.library.pairs import PAIR_KEYS
from platepu.positives.build import load_positives_config
from platepu.standardise.molecule import (
    condition_from_text,
    in_family,
    load_std_config,
)

STANDARDISE = Path("configs/standardise.yml")


def read_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    """The benchmark, the data root and the model config whose ranking is read."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", help="the benchmark; its space has the same name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--config", type=Path, required=True, help="the model config")
    return parser.parse_args(argv)


def first_read_path(
    args: argparse.Namespace, rule: ReadRule, config_path: Path
) -> Path:
    """Where this read's panel goes, once this is the first read for a model config it names.

    Raises:
        ValueError: the model config is not one the benchmark is read for, or the panel or the
            report of this read exists.
    """
    if args.config.stem not in rule.configs:
        raise ValueError(
            f"{args.config.stem} is not one of the model configs this benchmark is read for "
            f"({list(rule.configs)}, {config_path}): any other read is a second look"
        )
    out = evaluation_path(args.root, args.name, args.config.stem)
    # The panel counts as the read: it is written just before the labels are opened, so a run that
    # died between the two must not be able to open them a second time unnoticed.
    if out.exists() or report_path(out).exists():
        raise ValueError(
            f"{out} or its report exists: this benchmark was read for this model already, and "
            "it is read once (ADR 059). A run that died after the panel was written is a read too"
        )
    return out


def frozen_scores(root: Path, class_name: str, space: str, config: Path) -> Path:
    """The stage S table of the benchmark's space, once it is the one this model config wrote.

    Raises:
        ValueError: the table is not the one its report describes, or the report is of another
            class, space or model config.
    """
    path = scores_path(root, class_name, space, config.stem)
    report = vouched_report(path, "stage S")
    wanted = {"class": class_name, "space": space, "config_sha256": sha256(config)}
    differing = sorted(key for key in wanted if report.get(key) != wanted[key])
    if differing:
        raise ValueError(
            f"{path} was not written by this run: {differing} differ; re-run stage S"
        )
    return path


def substrate_sizes(root: Path, class_name: str, space: str) -> pd.Series:
    """The heavy-atom count of every substrate of the space, by flat key, from the stage F table."""
    features = features_path(root, class_name, space)
    substrates = read_table(features, ["key_flat", SIZE], "the stage F table")
    return substrates.drop_duplicates("key_flat").set_index("key_flat")[SIZE]


def measured_rows(labels_path: Path, members: frozenset[str]) -> pd.DataFrame:
    """The benchmark's rows measured under the registered condition family: keys only, no label."""
    rows = read_table(labels_path, [*PAIR_KEYS, "condition"], "the benchmark's keys")
    in_condition = [
        in_family(condition_from_text(text), members) for text in rows["condition"]
    ]
    return rows[in_condition]


def read_labels(labels_path: Path, measured: pd.DataFrame) -> pd.DataFrame:
    """The one read: the ``label`` column, opened here and nowhere else in this script.

    Only the rows of the registered condition family are loaded. The filter is handed to the
    reader, so the outcomes measured under any other condition are never opened.
    """
    return pq.read_table(
        labels_path,
        columns=[*PAIR_KEYS, "condition", "label"],
        filters=[("condition", "in", sorted(set(measured["condition"])))],
    ).to_pandas()


def with_references(
    panel: pd.DataFrame, sizes: pd.Series, seed: int
) -> tuple[pd.DataFrame, pd.Series]:
    """The panel with its two reference rankings, and the size decile of every role-A substrate.

    ``random`` is the model's own scores shuffled over the panel. ``size_only`` ranks the smaller
    pair first; within one amine that is the smaller acid first, and the opposite convention is
    one minus the value.
    """
    shuffled = panel["score"].sample(frac=1.0, random_state=seed).to_numpy()
    size_a, size_b = panel[A_FLAT].map(sizes), panel[B_FLAT].map(sizes)
    if size_a.isna().any() or size_b.isna().any():
        raise ValueError("a panel substrate has no size in the stage F table")
    acids = panel.drop_duplicates(A_FLAT).set_index(A_FLAT)[[]].join(sizes.rename(SIZE))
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
    args = read_arguments(argv)
    config_path = Path(f"configs/benchmarks/{args.name}.yml")
    rule = load_read_rule(config_path)
    class_name = yaml.safe_load(config_path.read_text(encoding="utf-8"))["class"]
    class_path = Path(f"configs/classes/{class_name}.yml")
    # Read for its checks only: a faulty class config stops the read before anything is opened.
    load_class(class_path)
    families = load_positives_config(class_path, load_std_config(STANDARDISE)).families
    members = families[rule.condition_family]
    out = first_read_path(args, rule, config_path)

    # Everything the panel needs, read without a label: the frozen scores, the sizes, the keys.
    labels_path = benchmark_labels(args.root, args.name, class_name)
    scored = frozen_scores(args.root, class_name, args.name, args.config)
    scores = read_table(scored, [*PAIR_KEYS, "score"], "the stage S table")
    sizes = substrate_sizes(args.root, class_name, args.name)
    measured = measured_rows(labels_path, members)

    # The panel is fixed and on disk before any outcome is opened.
    panel, funnel = blind_panel(measured, scores)
    panel, decile = with_references(panel, sizes, rule.seed)
    write_table(pa.Table.from_pandas(panel, preserve_index=False), out, root=args.root)

    # The one read: only now is an outcome opened.
    labelled, usable = attach_labels(panel, read_labels(labels_path, measured))
    report = {
        "stage": "benchmark_read",
        "benchmark": args.name,
        "class": class_name,
        "config": str(args.config),
        "condition_family": rule.condition_family,
        "inputs_sha256": {
            "labels": sha256(labels_path),
            "scores": sha256(scored),
            "panel": sha256(out),
        },
        "funnel": funnel | usable,
        **statistics(labelled, decile, rule),
    }
    write_report(report_path(out), report, [config_path, class_path, args.config])
    print(f"{args.name}: read once; report at {report_path(out)}")


if __name__ == "__main__":
    main()

"""Stage E's refusals, label-free first (modeling.md "Stage S at full scale", item 11).

Everything here that runs before the label is read takes no label: the score tables, the inputs
behind them, and the scored rows' structure. ``check_labels`` runs after, on the rows the label read
gave, and refuses a malformed outcome or rows that are not the ones the structure read promised.
"""

from collections.abc import Collection, Mapping

import numpy as np
import pandas as pd

STEREO = ["key_a_stereo", "key_b_stereo"]
# The input hashes every S2c report and the S1 report carry.
INPUTS = ("positives_sha256", "features_sha256", "unlabeled_sha256")


def check_scores(
    table: pd.DataFrame, name: str, pairs: set[tuple[str, str]], config_sha256: str
) -> pd.Series:
    """One model's validation scores by ordered stereo pair, after the label-free checks.

    Raises:
        ValueError: naming the model, when a row's ``config_sha256`` is not the config's now, or the
            validation scores are not exactly one finite number per scored pair.
    """
    hashes = table["config_sha256"]
    if hashes.isna().any() or set(hashes) != {config_sha256}:
        raise ValueError(f"{name}: config_sha256 is not {config_sha256!r} on every row")
    rows = table[table["score_set"] == "validation"]
    keys = list(rows[STEREO].itertuples(index=False, name=None))
    if len(keys) != len(set(keys)) or set(keys) != pairs:
        raise ValueError(f"{name}: its validation scores are not one per scored pair")
    scores = pd.to_numeric(rows["score"], errors="coerce").to_numpy(dtype=np.float64)
    if not np.isfinite(scores).all():
        raise ValueError(
            f"{name}: a validation score is missing or not a finite number"
        )
    return pd.Series(scores, index=pd.MultiIndex.from_frame(rows[STEREO]))


def check_models(found: Collection[str], expected: Collection[str]) -> None:
    """S1 must hold exactly the baselines its config lists, no fewer and no more."""
    missing, extra = (
        sorted(set(expected) - set(found)),
        sorted(set(found) - set(expected)),
    )
    if missing or extra:
        raise ValueError(f"baselines: missing {missing}, not listed {extra}")


def check_inputs(
    s2c: Mapping[str, Mapping[str, object]], s1: Mapping[str, object]
) -> dict[str, object]:
    """The one P, F and U generation behind every compared model; returns its hashes.

    Raises:
        ValueError: naming the stem and the hash, when an S2c report differs from the first one,
            or the S1 report's P, F or U-draw hashes differ from theirs.
    """
    first_stem = next(iter(s2c))
    common = {key: s2c[first_stem][key] for key in INPUTS}
    for stem, report in s2c.items():
        for key in INPUTS:
            if report[key] != common[key]:
                raise ValueError(f"{stem}: {key} {report[key]} is not {common[key]}")
    for key in INPUTS:
        if s1[key] != common[key]:
            raise ValueError(f"baselines: {key} {s1[key]} is not {common[key]}")
    return common


def check_rows(rows: pd.DataFrame, within_condition: bool) -> None:
    """One scored row per pair and condition (within) or per pair (pooled); label-free."""
    keys = [*STEREO, "condition"] if within_condition else STEREO
    repeated = rows[rows.duplicated(keys, keep=False)]
    if not repeated.empty:
        shown = sorted(
            {str(value) for value in repeated[keys].astype(str).agg(" ".join, axis=1)}
        )
        unit = "pair and condition" if within_condition else "pair"
        raise ValueError(f"scored rows repeat a {unit}, {keys}: {shown[:5]}")


def check_labels(labelled: pd.DataFrame, structure: pd.DataFrame) -> None:
    """The label read must give the structure read's rows, each with a bool outcome.

    Raises:
        ValueError: a scored row's ``label`` is null or not bool; or the scored rows differ in keys,
            conditions or count from the ones checked before the label was read.
    """
    label = labelled["label"]
    if label.isna().any() or not (
        pd.api.types.is_bool_dtype(label) or str(label.dtype) == "boolean"
    ):
        raise ValueError("a scored row's label is null or not bool")
    columns = [*STEREO, "key_a_flat", "key_b_flat", "condition"]
    mine = sorted(labelled[columns].astype(str).itertuples(index=False, name=None))
    theirs = sorted(structure[columns].astype(str).itertuples(index=False, name=None))
    if mine != theirs:
        raise ValueError(
            "the label read gave other scored rows than the structure read"
        )


def check_label_generation(
    labels_report: Mapping[str, object],
    s1: Mapping[str, object],
    digest: str,
    name: str,
) -> None:
    """The benchmark's report and S1 must both name the labels snapshot E is about to parse.

    Raises:
        ValueError: the benchmark report's ``table_sha256`` or S1's ``labels.sha256`` is missing
            or is not ``digest``.
    """
    if labels_report.get("table_sha256") != digest:
        raise ValueError(
            f"{name}: its report's table_sha256 is not the labels read now"
        )
    labels = s1.get("labels")
    if not isinstance(labels, Mapping) or labels.get("sha256") != digest:
        raise ValueError("baselines: S1 scored other labels than the ones read now")

"""Benchmark measurements and their reaction-level labels (docs/design/rebuild.md, Stage 7b).

Roles come from the benchmark's own columns (``reactants[0]``, ``reactants[1]``), the class is checked
with the role SMARTS on those molecules, and molecules are standardised exactly like the positives,
so keys match. The mapping is used only as a check (``n_mapped_in_class``); it never removes a row.
"""

from collections.abc import Collection, Sequence

import numpy as np
import pandas as pd
import pyarrow as pa

from platepu.benchmarks.labels import LabelRule, label_reactions
from platepu.classify.engine import ClassRule, fits_roles
from platepu.ingest.record import table_to_records
from platepu.standardise.molecule import (
    UNREADABLE,
    StdConfig,
    condition_key,
    condition_text,
    required,
)
from platepu.standardise.table import substrate_policy

REACTION = ["key_a_stereo", "key_b_stereo", "condition"]


def measurements(records: pa.Table, rule: ClassRule, config: StdConfig) -> pd.DataFrame:
    """One row per measured record: standardised roles, condition, conversion and class fit."""
    # The class's own policy, as stage 6 uses it: bh-mol-v2 for BH, so test keys match P's keys.
    policy = substrate_policy(rule, config)
    rows = []
    for record in table_to_records(records):
        if len(record.reactants) != 2:
            raise ValueError(
                f"{record.record_id}: a benchmark record needs exactly two reactants"
            )
        a = required(policy(record.reactants[0]), record.record_id)
        b = required(policy(record.reactants[1]), record.record_id)
        key = condition_key(record.agents, record.solvents, config)
        rows.append(
            {
                "record_id": record.record_id,
                "substrate_a": a.smiles,
                "key_a_stereo": a.key_stereo,
                "key_a_flat": a.key_flat,
                "substrate_b": b.smiles,
                "key_b_stereo": b.key_stereo,
                "key_b_flat": b.key_flat,
                "condition": condition_text(key),  # unreadable: kept, never matched
                "conversion": record.yield_pct,
                "in_class": fits_roles(*record.reactants, rule),
                "std_version": a.std_version,
            }
        )
    return pd.DataFrame(rows)


def reaction_labels(
    measured: pd.DataFrame,
    splits: pd.DataFrame,
    split_columns: Sequence[str],
    rule: LabelRule,
    mapped_in_class: Collection[str],
) -> pd.DataFrame:
    """Label each in-class reaction (same substrates and condition) from its measurements.

    Args:
        measured: Output of ``measurements``.
        splits: ``source_id``-keyed split labels of the benchmark (``record_id`` column).
        split_columns: Splits that must agree across one reaction's measurements.
        rule: The benchmark's label rule.
        mapped_in_class: record_ids the mapping also put in this class (stage 5), for the check.

    A reaction whose measurements disagree on a split gets None for that split (unusable) and
    ``split_conflict = True``. Seen in Chemlex: acarbose written as two SMILES of one molecule was
    treated as two amines, one in train and one in test of ``one_unseen`` (4 reactions, 2026-10-09).
    """
    rows = measured[measured["in_class"]].merge(
        splits[["record_id", *split_columns]],
        on="record_id",
        how="left",
        validate="one_to_one",
    )
    rows["mapped_in_class"] = rows["record_id"].isin(set(mapped_in_class))
    grouped = rows.groupby(REACTION, sort=False)
    conflict = grouped[list(split_columns)].nunique(dropna=False).gt(1)
    first = grouped.agg(
        substrate_a=("substrate_a", "first"),
        key_a_flat=("key_a_flat", "first"),
        substrate_b=("substrate_b", "first"),
        key_b_flat=("key_b_flat", "first"),
        n_mapped_in_class=("mapped_in_class", "sum"),
        std_version=("std_version", "first"),  # one config per measurements() call
        **{column: (column, "first") for column in split_columns},
    )
    for column in split_columns:
        first[column] = first[column].mask(conflict[column], None)
    first["split_conflict"] = conflict.any(axis=1)
    labels = label_reactions(rows, REACTION, rule)
    return labels.merge(first.reset_index(), on=REACTION, validate="one_to_one")


def authors_reaction_labels(
    measured: pd.DataFrame, labels: pd.DataFrame
) -> pd.DataFrame:
    """One row per reaction with the authors' label (JnJ25, ADR 041; nothing combined, nothing dropped).

    Every measured row is kept with its ``in_class``: all of the benchmark is test, so a row the
    role SMARTS do not fit is counted, not removed.

    Args:
        measured: Output of ``measurements``.
        labels: ``record_id`` and boolean ``label`` as the benchmark's authors published them.

    Raises:
        ValueError: The measured records and the labelled records differ, or a reaction is
            measured twice (no replicate rule was fixed, so none is guessed).
    """
    measured_ids, labelled_ids = set(measured["record_id"]), set(labels["record_id"])
    if measured_ids != labelled_ids:
        raise ValueError(
            f"{len(measured_ids - labelled_ids)} measured records have no label and "
            f"{len(labelled_ids - measured_ids)} labels have no measured record"
        )
    rows = measured.merge(labels, on="record_id", validate="one_to_one")
    repeated = rows[rows.duplicated(REACTION, keep=False)]
    if not repeated.empty:
        unreadable = int((repeated["condition"] == UNREADABLE).sum())
        raise ValueError(
            f"{len(repeated)} rows repeat a reaction ({unreadable} of them with an unreadable "
            "condition); no replicate rule is fixed for them"
        )
    columns = [*REACTION, "substrate_a", "key_a_flat", "substrate_b", "key_b_flat"]
    kept = rows[[*columns, "in_class", "label", "std_version"]]
    return kept.assign(n_measurements=1, status="single").reset_index(drop=True)


def any_well_labels(
    measured: pd.DataFrame, conditions: pd.DataFrame, min_pct: float
) -> pd.DataFrame:
    """One row per reaction, positive when at least one of its wells reaches ``min_pct``.

    AIChemEco, the amide validation set (docs/design/rebuild.md, "AIChemEco"). The condition is the
    benchmark's own ID combination, so it replaces the condition ``measurements`` read from the
    agents; nothing is dropped, and a row the role SMARTS do not fit stays with ``in_class`` False.

    Args:
        measured: Output of ``measurements``; ``conversion`` holds the well's yield in percent.
        conditions: ``record_id`` and ``condition`` of every measured well.
        min_pct: The positive cut-off in percent.

    Raises:
        ValueError: The measured wells and the wells with a condition differ, or one reaction
            has wells both inside and outside the class.
    """
    measured_ids, condition_ids = (
        set(measured["record_id"]),
        set(conditions["record_id"]),
    )
    if measured_ids != condition_ids:
        raise ValueError(
            f"{len(measured_ids - condition_ids)} measured wells have no condition and "
            f"{len(condition_ids - measured_ids)} conditions have no measured well"
        )
    rows = measured.drop(columns="condition").merge(
        conditions, on="record_id", validate="one_to_one"
    )
    # Wells of one reaction share standardised keys, but the class fit is read on the raw SMILES;
    # a salt and a free base of one amine could disagree, and "first" would then pick one.
    mixed = rows.groupby(REACTION, sort=False)["in_class"].nunique().gt(1)
    if mixed.any():
        raise ValueError(
            f"{int(mixed.sum())} reactions mix wells inside and outside the class"
        )
    reactions = (
        rows.groupby(REACTION, sort=False)
        .agg(
            substrate_a=("substrate_a", "first"),
            key_a_flat=("key_a_flat", "first"),
            substrate_b=("substrate_b", "first"),
            key_b_flat=("key_b_flat", "first"),
            in_class=("in_class", "first"),  # one value per reaction, checked above
            std_version=("std_version", "first"),
            n_measurements=("conversion", "size"),
            yield_mean=("conversion", "mean"),
            yield_max=("conversion", "max"),
        )
        .reset_index()
    )
    return reactions.assign(
        label=(reactions["yield_max"] >= min_pct).astype("boolean"),
        status=np.where(reactions["n_measurements"] == 1, "single", "replicates"),
    )

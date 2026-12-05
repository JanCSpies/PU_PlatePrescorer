"""The condition-family width of a run (ADR 053 item 4; survey 4.1, agreed 2026-12-04).

A run trains at one width: ``all`` (the whole class) or one key of the class YAML's
``condition_families``. Before this module the selection ``positives[positives["family"] == p_width]``
was written at seven places and only stage S1 refused an empty result. A mistyped family therefore
reached the learner as an empty P, and ``HistGradientBoostingClassifier`` fitted on one class returns
a constant ``predict_proba`` instead of failing, so the run wrote a constant score table with a valid
hash and an ordinary-looking report. Both refusals live here, once, for stage U and every stage S
script; ``positives/`` is the lowest shared place because imports run positives -> score.
"""

from collections.abc import Collection, Mapping
from pathlib import Path

import pandas as pd
import yaml

CLASS_WIDTH = "all"


def at_width(positives: pd.DataFrame, p_width: str) -> pd.DataFrame:
    """The positives of the run's width.

    An empty frame stops the run. A mistyped family would otherwise score every pair against no
    evidence at all and write a report that looks ordinary (CLAUDE.md §5: errors never pass
    silently).

    Args:
        positives: The stage 7a positives table, with a ``family`` column.
        p_width: The family to read; ``all`` is the class width.

    Returns:
        The rows of that family.

    Raises:
        ValueError: ``p_width`` names a family the positives table does not hold.
    """
    rows = positives[positives["family"] == p_width]
    if rows.empty:
        present = sorted(positives["family"].unique())
        raise ValueError(
            f"p_width {p_width!r} names a family with no rows in the positives table; "
            f"present: {present}"
        )
    return rows


def check_p_width(p_width: str, declared_families: Collection[str]) -> None:
    """Refuse a width the class never declared, before anything is read or fitted.

    ``at_width`` catches a width that selects nothing, but only once the positives are in memory and
    with a message about the table. This one runs at script start, so a typo is reported against the
    class YAML that defines what a family is.

    Args:
        p_width: The width a model or stage U config asks for.
        declared_families: The names in the class YAML's ``condition_families``.

    Raises:
        ValueError: ``p_width`` is neither ``all`` nor a declared family, naming both.
    """
    if p_width == CLASS_WIDTH or p_width in declared_families:
        return
    raise ValueError(
        f"p_width {p_width!r} is neither {CLASS_WIDTH!r} nor a condition family the class "
        f"declares; declared: {sorted(declared_families)}"
    )


def p_width_from_config(config: Mapping[str, object]) -> str:
    """The ``p_width`` of a model or stage U YAML, refused unless it is a non-blank name.

    ``str(config["p_width"])`` turned a blank ``p_width:`` into the word ``"None"``, which names no
    family, selects nothing, and was stamped on every score row as if it were a width. The one
    place that reads the key, so S1 and stage U cannot drift apart.

    Raises:
        TypeError: the value is not a string (a blank YAML value is ``None``).
        ValueError: the value is an empty or whitespace-only string.
    """
    value = config["p_width"]
    if not isinstance(value, str):
        raise TypeError(f"p_width must be a string naming the width, not {value!r}")
    if not value.strip():
        raise ValueError("p_width must not be blank")
    return value


def declared_families(class_path: Path) -> list[str]:
    """The ``condition_families`` names of a class YAML, for ``check_p_width``.

    The scripts need the names alone; reading the full positives config would standardise every
    member SMILES for nothing. The one place that knows where the names live.
    """
    config = yaml.safe_load(class_path.read_text(encoding="utf-8"))
    return [str(name) for name in config["condition_families"]]

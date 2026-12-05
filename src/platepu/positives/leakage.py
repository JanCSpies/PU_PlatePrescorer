"""Overlap of the positives with a benchmark, counted and never enforced (ADR 010; rebuild.md 7a point 7).

**Nothing is dropped on the strength of these numbers, and nothing should be**: filtering P by
membership in the benchmark would let the evaluation set choose the training set -- leakage turned
around, and harder to see because it looks like caution. A per-row flag is not written either: a fact
derived from a CC BY-NC-ND benchmark has no place in a table licensed ``open``.

The counts are **not comparable** with the stage F report's ``overlaps`` (stereo keys, validation split
only) or the retired ``scripts/unlabeled.py``'s (at ``dccab9c``); ``docs/design/modeling.md`` tabulates all three under "The
substrate overlap is reported and never removed".
"""

import pandas as pd


def count_leakage(
    pairs: pd.DataFrame, benchmark: pd.DataFrame | None
) -> dict[str, int]:
    """Distinct substrates per role, and distinct pairs with one or both sides, in ``benchmark``.

    Counted on the ``all`` family only, which holds every kept pair exactly once, by flat key.

    ``None`` means the class has no test benchmark to overlap with, which since 2026-12-05 is
    Buchwald-Hartwig: its JnJ25 test set left the pipeline because its substrates do not move in the
    same chemical space as the literature positives. No count is returned at all, and the report's
    empty ``benchmark_labels`` is what says so -- the same choice as the library stage, and for the
    same reason as the refusal below: a zero would read as "checked, none found".

    Raises:
        ValueError: ``benchmark`` is given but empty, which is a file with no rows rather than a
            class with no test set; zero would read as "checked, none found".
    """
    if benchmark is None:
        return {}
    if benchmark.empty:
        raise ValueError(
            "no benchmark pairs to count the overlap against: zero would be indistinguishable "
            "from 'checked, none found', and CLAUDE.md §6 asks for the overlap to be reported"
        )
    keys_a, keys_b = set(benchmark["key_a_flat"]), set(benchmark["key_b_flat"])
    both = set(zip(benchmark["key_a_flat"], benchmark["key_b_flat"], strict=True))
    distinct = pairs[pairs["family"] == "all"]
    in_a = distinct["key_a_flat"].isin(keys_a)
    in_b = distinct["key_b_flat"].isin(keys_b)
    flat_pairs = zip(distinct["key_a_flat"], distinct["key_b_flat"], strict=True)
    return {
        "leak_substrates_a": distinct.loc[in_a, "key_a_flat"].nunique(),
        "leak_substrates_b": distinct.loc[in_b, "key_b_flat"].nunique(),
        "leak_pairs_one_side": int((in_a | in_b).sum()),
        "leak_pairs_both_sides": sum(pair in both for pair in flat_pairs),
    }

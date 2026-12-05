# 056 — The stage F table is checked against today's schema before any model sees it

- **Status:** Accepted, 2026-12-05
- **Supersedes:** — · **Superseded by:** — (**amended the same evening, 2026-12-05**, see the note at the end: the guard compares the whole `FeatureConfig`, not the distance alone)

## Context

An independent review of the pruning (ADR 054) found a hole. S2a and S2b read the columns they need **by
name**. A stage F table written before the pruning therefore passed, with its `morgan`, `morgan_centre`,
`subclass` and `in_validation` columns intact. The run then stamped `features_sha256` with those older bytes
and said nothing. Every score row would have carried a hash that looks like proof and proves the wrong thing.

The same gap accepted a table built at a different fingerprint distance than the one the config names.

The review found four stale-input paths in all. I decided on 2026-12-05 to close this one in code and to leave
the other three to operator discipline (ADR 054 lists them). This is the one a careful operator cannot see by
eye, because the table looks normal.

## Decision

1. **A guard, `src/platepu/score/bound.py::check_feature_table(path, config)`**, called by both S2a and S2b on
   `draw.features`, **before** the input hashes are stamped.
2. **It refuses**, in each case with a message that ends in "re-run stage F":
   - a missing file;
   - a column set that is not exactly `features/substrate.py::TABLE_COLUMNS`, with missing and unexpected names
     reported separately;
   - a `morgan_near` that is not a fixed-size list of `near_bits`;
   - a missing, unreadable or wrong-distance `substrates.report.json` beside the table.
3. **Both S2 reports now list `configs/features.yml`** among their inputs.

## Alternatives considered

- **Close all four paths in code.** Rejected by me. The other three are cheap for me to avoid and each would add
  a branch for a case that arises once, in the re-run. CLAUDE.md §8: no helper for a case the data does not
  have. The cost is that three silent failures remain possible (ADR 054). **Overtaken the same evening:**
  all three are closed in code after all — ADR 058, ADR 060 and the `score_set` check in
  `scripts/score_mean_rank.py::check_current` — because the review showed the first one's mitigation
  could not be carried out at all.
- **Keep the old subset check.** Rejected. It is the check that let the pre-pruning table through.

## Consequences

- **The stage F schema changed today, so `features_sha256` changes.** Stage F, S2a x 8, S2b x 8 and S2c must
  **all be run again, per class**. **That re-run has not happened.** Until it has, no score table on disk
  carries a hash that matches the current code.
- Old stage F tables are refused with a message that names stage F. That is the intended behaviour.
- The guard tests are in `tests/`, among them `test_a_missing_feature_table_raises_with_the_path` and
  `test_a_feature_table_from_before_the_pruning_is_refused_naming_stage_f` (named in `docs/design/modeling.md`).
  Run them with `uv run pytest -k feature_table`; I have not re-run them while writing this record.

## Amendment, the same evening (2026-12-05)

The guard compared the **distance** and nothing else, and an independent review showed that a stage F
re-run at another **radius** passed it: the schema is identical, the fingerprint is still a fixed-size
list of 2,048, and every number in it is different. Same class of fault, same consequence.

What is in the code now: stage F records the whole `FeatureConfig` as `features` in its report
(`scripts/features.py::features_report`), and `check_feature_table` compares that **whole block, field
by field**, against the config the run itself read. A field added to `FeatureConfig` later is covered
without touching the guard.

Two consequences beyond the ones below. First, the report key changed from `near_distance` to
`features`, so **every stage F report on the cluster is now refused** — correct, because stage F is
re-run anyway, and a refusal is the right way to find out. Second, the alternative the review
suggested, comparing the sha256 of `configs/features.yml` against the hash the report already records,
was **rejected**: that file holds every class's distance, so changing BH's would refuse an amide run
whose own features are untouched and force a needless re-run. The field-by-field comparison is scoped
to the class.

Tests: `tests/test_score_pu_script.py::test_a_feature_table_built_with_other_settings_is_refused_naming_stage_f`
(parametrised over distance, radius and width) and
`::test_a_stage_f_report_of_the_old_shape_is_refused_naming_stage_f`.

## References

- ADR 054 (the other three paths, since closed by ADR 058, ADR 060 and the `score_set` check in
  `scripts/score_mean_rank.py`), ADR 051 (the bound bytes).
- `src/platepu/score/bound.py`, `src/platepu/features/substrate.py::TABLE_COLUMNS`.
- `docs/design/modeling.md`, the pruning section; `scratch/prune_docs_20261205/CHANGELOG.md`.

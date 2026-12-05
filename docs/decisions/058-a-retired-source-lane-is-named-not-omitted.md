# 058 — A retired source lane is named, not omitted

- **Status:** Accepted, 2026-12-05
- **Supersedes:** ADR 054's third open hole, item 1 ("never pass `journals`"), which cannot be
  followed as written. · **Superseded by:** —

## Context

ADR 054 deleted the journals lane: the adapter, the manifest script and the `excluded_dois` field.
It then listed, among three stale-input paths left to operator discipline:

> A run on a legacy root whose stage 3 report still names `journals` accepts `--sources journals`
> and pulls those records into training. Before the cluster re-run: **never pass `journals`.**

An independent review on 2026-12-05 showed that this is written backwards, and that the discipline
it asks for is impossible. `scripts/positives.py::check_roster` raised unless **every** source stage
3 mapped was among `--sources`. The cluster's roster is, read the same evening from
`derived/reactions/3_mapped.report.json`:

```
sources: ['uspto_grants', 'uspto_applications', 'choriso', 'journals', 'pistachio', 'orderly']
records_in: 29,586,536   rows_out: 10,777,017
```

So on the real root the only stage 7a run that **started** was the one that passed `journals`, which
is exactly the run ADR 054 forbids. The guard failed closed against the correct command and open
against the forbidden one. There was no third option short of hand-editing a provenance report.

**Why the guard exists at all.** Stage 3 ran once, on that roster, and stages 4 to 6 are keyed by
`rsmi_hash` alone: no row below stage 3 records which source it came from. The source enters again
only at stage 7a, where the reactions are joined back to records. A source silently dropped there
takes its records out of P without a word, and the positives count moves for a reason nobody can
see. That is worth a loud failure, and it stays.

## The numbers, measured before the code

`scratch/journals_roster_20261205/count_journals_only.py`, run on the cluster against
`derived/` on 2026-12-05:

| | reactions |
|---|---:|
| distinct reactions journals brought | 746,563 |
| of those, present in no other source | **725,526** |

| class | stage 6 rows | journals-only | share |
|---|---:|---:|---:|
| amide_coupling | 537,731 | 13,150 | 2.45 % |
| buchwald_hartwig | 307,677 | 5,182 | 1.68 % |

Reproduce with
`PYTHONPATH=src .venv/bin/python scratch/journals_roster_20261205/count_journals_only.py <root>`.

Those rows are the ones a journals-free roster has to account for: every one of them is a stage-6
reaction with no record in any live source, and `joined` raised on exactly that condition.

## Decision

1. **A retired lane is named with `--retired`, not left out.** `check_roster(root, sources, retired)`
   accepts a roster source that is missing from `--sources` **only** when `--retired` names it. It
   still raises when a source is neither read nor retired, when a name is given as both, and when a
   `--retired` name is not on stage 3's roster at all — that last one is a typo, and a typo must not
   quietly excuse a real source.
2. **The reactions only a retired lane brought are dropped with a counted reason.** `joined` reads
   the retired sources' `rsmi_hash` column — never their records — and tells the two cases apart: a
   stage-6 reaction held by a retired lane is dropped, one held by nothing at all still stops the
   run. The report carries `retired_sources` and `stage6_rows_only_from_retired`, so a retired lane
   that left no trace is distinguishable from one that was never there. Both are **row** counts, not
   reaction counts: one `rsmi_hash` can carry several substrate pairs of one class (2,901 amide and
   2,231 BH keys do), so `stage6_rows + stage6_rows_only_from_retired` equals the class's whole
   stage-6 row count and the report reconciles. The first version counted dropped hashes; a review
   caught it the same evening, and the measured 13,150 and 5,182 above are rows.
3. **The command for the re-run** is therefore

       uv run python scripts/positives.py <class> ROOT \
           --sources orderly uspto_grants uspto_applications choriso pistachio \
           --retired journals \
           [--benchmark-labels ...]

## Alternatives considered

- **Re-run stage 3 without journals, then stages 4, 5 and 6.** The honest-looking option: the
  reactions table would then hold no journals-only row at all. Rejected. Stage 3 itself is cheap (it
  re-joins the mapping cache, no GPU), but stages 4 to 6 are the expensive part of the pipeline —
  stage 4 alone is a day of cluster work — and the scientific result is identical, because those
  13,150 and 5,182 reactions are dropped either way. Spending a day of compute to delete 2 % of rows
  that are already excluded buys nothing, and re-running three stages is itself a risk.
- **Hand-edit `reactions/3_mapped.report.json` to remove `journals`.** Rejected outright. A
  provenance report records what a run read; editing it to make a later guard pass is falsifying the
  record, and the freeze rules (ADR 032) exist to prevent precisely that.
- **Drop the roster check.** Rejected: see "Why the guard exists at all".

## Consequences

- The retirement is now visible in the stage 7a report rather than implicit in the absence of a
  folder, which is what a reader of the paper needs: P is built from five sources, and 2.45 % of the
  amide class's standardised reactions were reachable only through a lane that no longer exists.
- The retired lane's rows stay in `reactions/4_clean` … `6_standardised` on the cluster. They are
  keyed by `rsmi_hash` and carry no source, so they are inert: no stage below 7a reads a source, and
  7a now refuses their records by name. The `journals/` source folder stays in place and read-only.
- Anything that joins stage 6 back to records in future — the candidate list does not — must take
  the same retired list. There is one such function, `joined`, and it is the only place that reads
  `1_records` for a class.
- `--retired journals` is needed on every amide and BH run against the current root until stages 1
  to 6 are ever rebuilt from scratch.

## References

- `scratch/journals_roster_20261205/count_journals_only.py` and its log on Reaction
  (`~/pu_cross_class/logs/journals_only.log`).
- ADR 054 (the pruning, and the hole this record closes), ADR 032 (freezes), ADR 043 (stages 3–5 by
  distinct reaction).
- `scripts/positives.py::check_roster`, `::joined`, `::mapped_hashes`;
  `tests/test_positives_script.py`, section "a retired source lane".

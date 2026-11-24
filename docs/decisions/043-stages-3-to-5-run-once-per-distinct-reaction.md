# 043 — Stages 3 to 5 run once per distinct reaction, in one table for all literature sources

- **Status:** Accepted, 2026-11-18 by Luka
- **Changes:** `docs/design/rebuild.md`, stages 3–5, for the literature run. Stages 1 and 2 and the
  benchmark path (Chemlex, ADR 041) stay per source.

## Context

On 2026-11-18, stage 2 turned 29,149,525 literature records into 10,677,454 distinct reactions
(`rsmi_hash`). The cross-source count in `LAB_JOURNAL.md` gives the breakdown. Pistachio repeats
itself: only 31 % of its rows are distinct reactions.

Stages 3 (mapping), 4 (clean, rxnutils) and 5 (classify) depend only on the canonical reaction
string. Roles come from the mapping (ADR 002), not from the source. None of the three reads a
yield, source, year or licence. The mapping cache is already keyed by `rsmi_hash`.

Run per record, the three stages would repeat the same work on 29.1 M rows instead of 10.7 M.
Stage 4 alone runs at about 150–280 reactions/s per core. They would also need one table per
source.

## Decision

1. For the literature, stages 3, 4 and 5 run **once per `rsmi_hash`**. Their outputs are
   `reactions/3_mapped`, `reactions/4_clean` and `reactions/5_classified`, under the output root,
   keyed by `rsmi_hash`. These tables carry no `record_id` and no `licence`, because both belong
   to records.
2. Stage 6 (standardise) runs on `reactions/5_classified`, so it also runs once per distinct
   classified reaction.
3. Stage 7a (positives) joins the reactions back to records. `<source>/2_rsmi` gives
   `record_id → rsmi_hash`, and `<source>/1_records` gives yield, year and source. The licence is
   taken from the records (ADR 040). Every positive pair therefore keeps its record IDs.
4. Adding a source processes only the hashes not yet present, as mapping already does.
5. The per-source path stays for benchmarks (Chemlex today), so existing tests and frozen outputs
   do not change.

## Check

A test pins that one `rsmi_hash` arriving from two sources gives exactly one row in stages 3–5.
After stage 7 it gives both record IDs.

## Consequences

- About 2.7 times less work in stages 3–6 for the literature, and one table instead of five.
- Stage 7 needs one extra join on a few columns (`record_id`, `rsmi_hash`, `yield_pct`, `year`,
  `source`) over 29.1 M rows. This was measured as feasible on 2026-11-18: the hash columns of
  all sources fit in a few GB.
- Two layouts exist: per source for benchmarks, per reaction for the literature. The scripts take
  the folder as an argument, so one function serves both.

## Strongest objection

If a later stage 3–5 ever needs per-record information, for example source-specific roles, this
layout must change back. ADR 002 already rules that out for roles. A stage that needs record data
belongs in stage 7, where the join happens.

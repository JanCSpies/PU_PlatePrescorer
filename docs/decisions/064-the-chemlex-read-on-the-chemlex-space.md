# 064 — The Chemlex read, now that the model ranks Chemlex's own grid

- **Status:** Accepted, 2026-12-06, by Luka, **before the Chemlex outcomes were read**. The read
  itself had not run when this was accepted; the spy source it waited for was fixed the same day
  (ADR 066: all of P).
- **Supersedes:** ADR 059 in part — where it says what is scored and with what
  stratum. Its primary test, its two references and its rule for an inconclusive result stand.
  · **Superseded by:** —

ADR 059 is Accepted and is not rewritten (CLAUDE.md §8).

## Context

ADR 059 fixed the Chemlex test on 2026-12-05 for a model fitted against a literature-built U that
only scored Chemlex. ADR 063 changed that the next day: the model is fitted against the space it
ranks, so for the rehearsal it ranks Chemlex's own acid × amine grid. Jan's own measure, the hit
rate of a model-picked selection against a random one, also has to be added. A pre-registration
whose scored set no longer exists has to be amended on the record, before the read.

**No Chemlex outcome was read for anything below.** The counts come from keys, the condition
column and the model's ranking (`scratch/jan_design_20261206/chemlex_panel.py`, run on Reaction on
the rankings of jobs 509364 and 509365; the first ranking of the morning gave the same numbers).

| | |
|---|---:|
| Chemlex reactions | 8,883 |
| … measured with HATU, DIPEA and DMF, and nothing else | 6,312 |
| … of those, ranked by the model (in U) | 6,279 |
| … a pair already reported in the literature (left U) | 3 |
| … a substrate that is not in the space (one acid, `not_single_site`) | 30 |
| flat pairs in the panel | 6,231 |
| flat pairs whose stereo rows carry different scores | 0 |
| amines in the panel / with at least 6 measured acids | 180 / 173 |
| measured acids per amine: least, median, most | 2 / 26.5 / 108 |
| ties at the cut of the top 96 | 1 |
| where the panel sits in the ranking of the whole grid (median percentile) | 0.48 |

So Chemlex measured about 13 % of its grid, and the measured pairs sit in the middle of the model's
ranking, not at its top: 15 or 16 of the grid's best 96 pairs were measured at all.

## Decision

1. **The panel is the HATU rows the model ranked.** The rows of Chemlex whose condition is in the
   family `HATU_DIPEA_DMF`, whose stereo pair is a row of the model's score table, reduced to one
   row per flat pair (the score is the mean over its stereo rows, which are equal). Rows measured
   under another reagent set are not read, even for a pair that was also measured with HATU. A pair
   that left U as known, and a pair with a substrate outside the space, are counted in the funnel
   and not evaluated. All of Chemlex's author splits are used: none of its outcomes ever entered
   training, so there is nothing to hold apart.
2. **The panel is written before the label column is opened.** `scripts/benchmark_read.py` reads
   keys and conditions, builds the panel, writes it, and only then reads `label`. It refuses to run
   when its panel or its report already exists.
3. **The label is the one stage 7b wrote** (ADR 008, `configs/benchmarks/chemlex.yml`): positive at
   20 % conversion; replicates kept when all are zero or all at least 10 %. A flat pair with two
   measured stereo rows (48 of them) keeps its label only when both rows have one and they agree.
4. **The primary model is the one trained at the HATU family** (`pu_spy_hatu.yml`). The reason
   needs no outcome: the plate runs one recipe, the panel is that recipe, and ADR 053 already
   decided that a model for one recipe is trained on that recipe's positives. The class-width model
   (`pu_spy.yml`) is read the same way and reported beside it as secondary. One width is primary
   and there is no fallback.
5. **Primary statistic, unchanged from ADR 059:** the pooled within-amine comparison of a positive
   acid with a negative acid, ties counting half, with the pigeonhole bootstrap on flat keys (2,000
   draws, seed 20261022, the 2.5th and 97.5th percentile). Success is an interval that excludes
   0.5. Beside it: how many amines and comparisons carried it, and the same value over amines with
   at least three positives and three negatives.
6. **Two references, as in ADR 059:** the model's scores shuffled over the panel, and size only.
   Size only ranks the smaller pair first; within one amine that is the smaller acid first, and the
   other convention is one minus the value, so nothing hangs on the choice.
7. **The stratum is the comparison, not the report.** ADR 059 asked for the result by heavy-atom
   decile of the acid. I make it sharper: the same statistic over only those comparisons whose two
   acids are in the same size decile. A ranking by size alone scores close to 0.5 there, so this is
   the number that says whether the model knows more than size.
8. **Jan's measure:** the positives among the 96 best-scored pairs of the panel, against 96 pairs
   drawn at random from the same panel (2,000 draws: the mean, the central 95 %, and the share of
   draws that find at least as many as the model). 96 is one plate.
9. **What is reported when the interval includes 0.5:** the value, the interval and the
   denominators, as inconclusive. An interval wholly below 0.5 is reported as a ranking that runs
   the wrong way. Nothing is tuned afterwards (CLAUDE.md §8).

## Alternatives considered

- **Class width as primary.** It has six times the positives (123,870 pairs against 19,116). It
  loses because the question the plate asks is about one recipe, and I would rather the primary be
  the model we would actually use for a HATU plate.
- **Read every condition, one label per pair.** Rejected: a pair measured under two reagent sets
  can have two outcomes, and choosing which counts is a decision made on the outcome.
- **A plate-shaped selection (8 acids × 12 amines) instead of the 96 best pairs.** That is what our
  own plate will be. On Chemlex most wells of any such matrix were never measured (the median amine
  has 26.5 measured acids of 259), so the measure would be a statement about coverage.
- **A hypergeometric interval for the random arm.** Exact, but it needs scipy as a declared
  dependency for one number; 2,000 seeded draws give the same answer to the precision we report.

## Consequences

- New code: `src/platepu/benchmarks/statistic.py` (pure: scores and labels in, numbers out),
  `scripts/benchmark_read.py`, and a `read` block in `configs/benchmarks/chemlex.yml`.
- The paper reports the funnel above with the result.
- The rehearsal tests the procedure, not the model that ranks our shelf (ADR 063 item 4).

## Strongest objection

Chemlex chose which pairs to measure, and the panel sits in the middle of the model's ranking. A
gain among the measured pairs says the score orders the pairs chemists chose to try; it does not
say the model's own favourites, which were mostly never measured, would work. Only the plate can.
The spy step adds nothing on this space either: 99.9 % of U is called reliably negative, so what is
tested here is in effect P against the whole grid.

## References

- ADR 008 item 6, ADR 053, ADR 059, ADR 061, ADR 063.
- Owen, A. B. *Ann. Appl. Stat.* 2007, 1, 386 (the pigeonhole bootstrap).

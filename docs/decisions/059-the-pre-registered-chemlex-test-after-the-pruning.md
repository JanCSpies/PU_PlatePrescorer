# 059 — The pre-registered Chemlex test, after the pruning

- **Status:** Accepted, 2026-12-05, **before the Chemlex test side was read**
- **Supersedes:** ADR 008 item 6 in part (its secondary statistical test and its stratum) and ADR 008
  item 7 point 2; resolves the open question ADR 054 left. · **Superseded by:** —

ADR 008 is Accepted and is not rewritten (CLAUDE.md §8). This record changes two parts of its item 6
and one of its item 7, keeps the rest verbatim, and says what the paper reports instead.

## Context

ADR 008 item 6 is a pre-registration: it fixed, on 2026-10-22, what would count as success before a
single PU model existed. Three of the things it names no longer exist.

1. **The secondary test's opponents are gone.** It asks for a pooled AUC against **B1 (popularity)**
   and **B4 (amine subclass)** with a paired bootstrap interval excluding zero. ADR 054 deleted the
   whole S1 baseline stack and stage E on 2026-12-05.
2. **The stratum is gone.** Item 6 ends "reported within amine class throughout (ADR 007 item 1)",
   and item 7 point 2 asks for the per-amine-class result. The amine `subclasses:` block of
   `configs/classes/amide_coupling.yml` went with the baselines (ADR 054 item 3).
3. **The set it was measured on is gone.** Every count in item 6 — 70 usable amines of 112, the
   median usable amine with one positive, the 41-amine robustness subset — is from the Chemlex
   *validation* side. ADR 055 removed the validation layer; Chemlex is now one test set, read once.

ADR 054 recorded this and deliberately resolved nothing: *"A pre-registration cannot be quietly
reinterpreted."* That is right, and it is why this is a separate record, written while the test side
is still shut.

## Decision

### 1. The primary test stands, unchanged, and moves to the single Chemlex read

**Can the model rank acids within one amine?** Carried over verbatim from ADR 008 item 6: pooled
Mann-Whitney over all (positive acid, negative acid) pairs that share an amine — pooled, never a mean
of per-amine AUCs; success is a bootstrap interval excluding 0.5, resampling acid and amine **flat**
InChIKeys (Owen's pigeonhole bootstrap); reported beside it, how many amines carried it and the same
statistic restricted to amines with at least 3 positives and 3 negatives. The mirror test (fix an
acid, rank amines) is **not** a substitute, for the reason ADR 008 gives.

**Nothing deleted is needed for it.** Its opponent is 0.5 *by construction*: a scorer that reads only
amine columns gives every acid under one amine the same score. That was the whole argument for making
it primary, and it survives the pruning untouched — which is the strongest evidence that the pruning
did not remove the result, only the leaderboard.

It is computed at the one Chemlex read (ADR 055), not on a validation side, because there is none.

### 2. The secondary statistical test against B1 and B4 is **withdrawn**

Openly, and with the reason stated in the paper rather than in a repository file: both baselines were
deleted on 2026-12-05 to make the method lean, and the only way to honour the comparison would be to
restore the popularity count, the amine-subclass taxonomy and its SMARTS, the stage-S1 scoring path
and stage E's metric layer — four pieces of code whose sole remaining purpose would be this one
comparison, each of which has to be kept correct and explained line by line (CLAUDE.md §7). The goal
of this project is a robust method, not a leaderboard.

**This is a loss and it is recorded as one.** B4 was the opponent that answers a referee's "is this
not just the amine class?", and after today the paper cannot answer it with a number.

### 3. What takes its place: two references that need no hand-written chemistry

Both are computed from what the pipeline already writes, and a referee rebuilds either in minutes.

1. **Random ranking**, the prospective plate's own control arm (ADR 051, ADR 055). It is the
   comparison the project is actually built to make — model-picked wells against randomly picked
   wells — and on the Chemlex read it is a permutation of the same scores, so it needs no model and
   no config.
2. **Size-only ranking**, by the `n_heavy_atoms` column stage F already writes. This keeps ADR 008
   item 7 point 3 (B7 and the mean heavy-atom count beside every result) alive after B7's config was
   deleted: a sort replaces a baseline arm, and the question "how much of this is molecular size?"
   still gets a number.

Both are reported with the same paired bootstrap on flat keys as the primary test.

### 4. The stratum becomes label-free: heavy-atom decile, not amine class

ADR 008 item 1 permits hand-written chemistry in the reporting, so restoring the amine taxonomy for
stratification alone would have been legitimate. It is still not done, for the same reason as item 2:
it is a taxonomy to maintain and to defend, and it was the one hand-written artefact the pruning
removed from the configs.

The result is stratified instead by **heavy-atom decile of the acid**, the stratum the stage U sampler
already uses (`positives/unlabeled.py`, size-stratified draws). It is label-free, needs no SMARTS, is
computed from a column stage F writes, and it answers the question a chemist asks of a plate: does
the scorer only work on small, simple substrates?

### 5. The power estimate carries over and is not re-measured

Item 6's counts stay as the pre-registered expectation; they are not re-derived on the test side,
because re-deriving them would mean opening it twice. If the test side turns out to carry too few
comparable acid pairs for the interval to exclude 0.5, **that is the result and it is reported as
such** — ADR 008's own "known residual risk", unchanged.

## Alternatives considered

- **Restore B1 and B4 for the one comparison.** The faithful option, and tempting. Rejected on
  robustness: four pieces of deleted code return, each with tests, so the comparison would cost more
  code than the method it tests. Recorded here so the choice is visible, not silent.
- **Report the secondary test against the deleted baselines from the old numbers.** Rejected
  outright: those numbers were measured on the validation side with an older P and an older stage F.
  Publishing them beside a new model's score would be comparing two different pipelines.
- **Declare item 6 void and pre-register a new test.** Rejected. The primary test needs nothing that
  was deleted; voiding it would throw away the one pre-registered bar this project has, and a
  pre-registration rewritten after the pruning is worth less than one amended on the record.

## Consequences

- **The Chemlex test may now be read**, which ADR 054 forbade until this record existed. It is read
  once, under ADR 055, and this record fixes everything computed at that read.
- The paper's results section loses its baseline comparison table and gains: the primary within-amine
  statistic with its interval, the random and size-only references, the heavy-atom-decile strata, and
  the adversarial AUC of the feature block (ADR 008 item 7 point 1, unchanged and still produced by
  the stage).
- No code is restored and no config is restored by this record. What it needs beyond today's
  pipeline is the statistic itself, which is written when the Chemlex read is implemented, with its
  own tests and against a hand-checked example.
- ADR 008 items 1 to 5, 7 (points 1 and 3) and 8 are untouched.

## References

- ADR 008 (item 6, the pre-registration; item 7), ADR 054 (the pruning and its open question),
  ADR 055 (Chemlex is the one benchmark left, read once), ADR 051 (the plate's random arm).
- Owen, A. B., *Ann. Appl. Stat.* 2007, 1, 386 (the pigeonhole bootstrap); Ben-David et al.,
  *Mach. Learn.* 2010, 79, 151 (the proxy A-distance behind the adversarial AUC).

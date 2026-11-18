# 034 — More positives and lower reliable-negative weight

Status: accepted for this development experiment, 2026-11-10, user authorized execution
of the two-candidate aggregated research recommendation. ADR033's frozen run is immutable.

## Candidates and controls (fixed before fitting)

- A, `p_all`: train the P-only yield regressor on all 11,261 frozen deduplicated P pairs.
  Five seeds 0–4, average raw predictions; no P subsampling. All other settings identical.
- B, `payn_rn01`: reuse exactly ADR033's five P draws, their row order, RN membership and
  zero targets. Change only the regression sample weights: P=1, RN=0.1. Do not refit spies.
- Retain the three frozen reference scores (`payn`, `p_only`, `p_vs_u`) unmodified.
- Same frozen substrate SMILES, binary Morgan vectors and nonconstant column mask; same
  CatBoost 1.2.10 depth 6 / 1000 iterations / learning_rate .05 / L2=3 / one CPU thread,
  RMSE regressor, use_best_model=False. No eval_set, optimization, new descriptors or
  cross-fitting. P draws and RN are not selected using target outcomes.
- Both candidates score all frozen U (2,611 pairs), with means over the five seeds as primary.
  The full-P model still faces literature/target shift; RN downweighting is an objective change.

## Frozen boundary

Inputs are ADR033's pre-outcome frozen P/U/substrate projections, P draws, feature mask and
scores/RN columns, verified against its manifest. No original dataset or endpoint values are
needed for fitting. Save ten new models, all per-seed and mean scores, source, input snapshots,
parameters, environment and manifest under a new external private run. Preserve the old run.

Only after that freeze, one separate evaluator reads ADR033's frozen endpoint snapshot;
do not reopen the original Chemlex file. Verify the snapshot against the original evaluation
manifest. Apply exactly ADR033's duplicate-label agreement rule, checking the same identities
and population. Test/HiTEA remain closed. This is another post-result development diagnostic,
not a renewed independent validation.

## Metrics and matched comparisons

Primary: tie-aware hits@96 of mean predictions. Compare A minus frozen P-only and B minus
frozen PAYN. Report all five methods, random expectation, precision, enrichment and pooled AUC.
No automatic winner, post-result blending, seed selection or follow-up tuning.

For each method compute expected top-k selection mass per row, distributing cutoff ties
uniformly. Within each amine, multiply that selected mass by its success prevalence among
all evaluated pairs. Sum over amines for the **amine-matched random expected hits**; report
actual expected hits minus this value. This comparator preserves each method's amine mix and
is descriptive on these same observed endpoints. Missing/excluded outcomes are not failures.

Secondary pooled within-amine AUC: count positive-negative comparisons sharing an amine;
ties count half. Pool comparison wins / number of comparisons, not a macro mean of amine AUCs.
Compute eligible amines from the actual deduplicated evaluated population, not a stale count.

Paired pigeonhole bootstrap: 2000 resamples, seed 20261110, same as ADR033. Resample acid
and amine identities independently; pair weight is their count product. Normalize weights
to original N, retaining selection fraction k/N. Recompute each method's top-k, matched
amine prevalence and excess, plus pooled within-amine AUC using pair-comparison weight
w_positive*w_negative. Report valid counts per interval and paired candidate-control
differences in hits, precision and amine-matched excess. Intervals condition on fitted models
and do not account for repeated development selection or all training uncertainty.

## Implementation and verification

Experiment code: `scratch/payn_improvements_20261110/`. Reuse immutable copies of ADR033's
core, feature, metric and provenance functions, recording their hashes. Tests precede new code:
weight assignment, identical draws/RN, all-P inclusion, matched-random counts and cutoff ties,
weighted within-amine AUC against explicit pair enumeration, multiplicity bootstrap and
tamper rejection. Run a synthetic fit/freeze/evaluate sequence before real fitting.
The result report includes regeneration commands, RN membership unchanged checks and seed
results. No source package changes, commit, push or overwrite of historical results.

# 033 — PAYN transductive development diagnostic

Status: accepted for this experiment, 2026-11-10, user instruction to execute the aggregated plan.

Question: does literature-P PAYN enrich successes in the top 96 of the existing Chemlex
HATU/DIPEA/DMF validation population, with that population supplied as U? This is a new
development diagnostic on spent validation, conditional on its historical outcome-dependent
eligibility filters. It is neither independent confirmation nor original PAYN benchmark replication.
Historical artifacts and ADRs remain unchanged. Test and HiTEA are not accessed.

## Frozen choices, before the outcome join

- P: `family=all`, finite literature max_yield in [20,100], standardisation version 2.
  Collapse flat acid/amine pairs to the largest yield; ties ordered by stereo keys.
  Remove exact U flat-pair matches from P; retain shared individual substrates.
- U: structure/identity columns only from the existing validation file. Collapse flat-pair
  duplicates deterministically by stereo keys. Current label-free counts: P 11,396 -> 11,261;
  U 2,615 -> 2,611; no P/U overlap. Counts are checked again by the fit script.
- Use the existing standardized substrate table (only keys, SMILES, standardisation version).
  Binary Morgan radius 2 / 2048 bits per substrate, no chirality, acid then amine.
  Verify duplicates have identical feature vectors. Remove constant columns on P-union-U.
- Five P samples without replacement within each sample, size |U|, seeds 0,1,2,3,4.
  Mean predictions form each method's primary score; report each draw descriptively.
- PAYN spies: floor(.2 * |P_draw|), in-sample; sorted spy score at index floor(.05*n),
  capped at .5. U score <= threshold is RN. Restore all spies to P. Regress literature
  yields plus RN zero targets. Score all U, including RN. This explicitly deviates from
  ADR016's OOF spies for this experiment only.
- CatBoost 1.2.10, CPU, depth 6, 1000 iterations, learning_rate .05, l2_leaf_reg 3,
  one thread, random_seed = draw seed, no class balancing, no eval_set, no early stopping,
  use_best_model=False, Logloss classifier / RMSE regressor. No Optuna or target tuning.
- Controls on the same P draws: P-only regressor and separate P-vs-U classifier without spies.
  Random expectation is analytic. No model selection across draws or methods.
- Fail for invalid inputs/nonfinite scores/ambiguous identities. Zero RN reduces explicitly
  to P-only; all RN and constant scores are reported, not stopped by scientific gates.

## Evaluation

Freeze models, keyed float64 scores (mean and per draw), selected P/spies/RN, feature mask,
input projections, config, source, package versions, code state and SHA256 manifest before
loading any Chemlex outcome values. Input hashes cover only the allowed projections; no
label-bearing file is hashed before evaluation. Outputs are in a fresh external `private/`
directory. No commit is required and no historical output is overwritten.

A separate evaluator verifies hashes and joins once on flat pair keys. For duplicate
validation rows, use the existing binary endpoint only if all labels agree; otherwise exclude
the flat pair from evaluation and report coverage. Never average labels or choose by outcome.
No new success threshold: existing labels encode mean conversion >=20% and replicate rules.
The primary evaluated population is the frozen U restricted to unambiguous existing labels.

At k=min(96,N), expected hits = hits strictly above cutoff + remaining slots * tied-group
positive fraction. Precision=hits/k; enrichment=precision/prevalence. Report prevalence,
counts, cutoff tie size, ROC-AUC, and per-draw results. Random expected hits=k*prevalence.
No hypergeometric p-value on fractional tie-averaged hits and no confirmatory claim threshold.

Use 2000 paired pigeonhole bootstrap resamples (seed 20261110), independently resampling
acid and amine identities and multiplying their counts. Within each resample normalize
pair weights to the original N, retaining the fixed selection fraction k/N; recompute
tie-aware precision, enrichment and ROC-AUC. Report percentile 95% intervals and invalid
resamples, plus paired differences against controls and random. These are conditional-on-fit
substrate-resampling diagnostics, not independent-validation confidence claims.

## Implementation and checks

This one-off experiment lives in `scratch/payn_transductive_20261110/`, per the project rule
that experiment code precedes promotion into src. Synthetic tests precede implementation:
threshold/equality, spy restoration, overlap/deduplication, no-outcome read allowlists,
feature parity, tie expectation, bootstrap multiplicities and freeze tamper rejection.
Fit and evaluate are separate entry points. Source is copied into the private run artifact.
Compare threshold and RN decisions against the pinned PAYN source
e3f12fde506d1adfc0a178eb87b5f21a8f4a0ed8 on synthetic scores, without installing the upstream
benchmark harness or reading any held-out outcome data.

Outputs: frozen private run; aggregate evaluation JSON and Markdown report; journal entry.
Regeneration commands are retained in the run. No commit/push, and no automatic new experiment
after reading results.

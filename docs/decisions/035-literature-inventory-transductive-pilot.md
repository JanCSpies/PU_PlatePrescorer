# 035 — Literature P and inventory U: prospective transductive pilot

Status: user selected the literature-P/inventory-U objective on 2026-11-10. The following
numerical recipe is a **proposed fixed protocol**, not an executed or validated model. Assay,
endpoint and usable-stock confirmation remain unresolved. This supersedes only the candidate
transfer section of the draft prospective pilot, not ADR033–034 or their frozen results.

## Question and scope

Can literature positives plus the structures of the target inventory improve the success rate
of prospectively assayed pairs? Train with **literature P and eligible inventory U only**.
No Chemlex pair is supplied as a benchmark-derived U row, no Chemlex model is reused, and no
Chemlex yield/label reaches fitting, tuning or model selection. An inventory pair may happen
to share chemistry with a closed benchmark; no test/HiTEA is opened to check this.

The complete target U participates in training and is scored by that same pipeline. This is
an intentional transductive test with zero-target self-inclusion, not out-of-fold prediction.
Prospective outcomes are new. However, model choices were informed by Chemlex development;
do not call the research process entirely benchmark-free or the recipe original PAYN parity.

## Freeze P and U before fitting

P: reuse ADR033's frozen literature projection (`p.parquet`), family=all, finite yields 20–100%,
11,261 unique flat pairs in that snapshot, maximum yield per pair. Do not rebuild or select P
using inventory outcomes. The all-family/max-yield condition shift remains a limitation.
Use **all P in each of five fits**, seeds 0–4; no 1:1 P subsampling and no additional all-P arm.

U: create a new full acid×amine grid from the laboratory-confirmed eligible inventory, after
role/standardisation checks and one outcome-independent physical representative per flat
substrate identity. Rebuild it from eligible substrates; do not simply reuse a historical
HATU-only grid whose P exclusions differ from family=all. Remove exact flat P–U overlaps **from
U**, keeping P unchanged: prospective selection targets unreported pairs. Report shared acids
and amines without removing them. Exclude previously measured development pairs using only
frozen identity columns, never their outcomes. These exclusions define the prospective target;
their counts and identity-only provenance must be recorded. No closed test/HiTEA read.

The archived library has 529 acid and 538 amine rows (nominal product 284,602 before deduplication,
stock checks and exclusions). These are **not** the final n_U. Its report is dated 2026-10-21,
and contains no current usable amount/purity verification. Confirm quantities for the intended
assay and practical reuse of each substrate before freezing the roster. Do not introduce an
amine cap after seeing model scores; amend eligibility/allocation first if one is necessary.

Store exact pair tables, features, stock provenance and selections externally under private/.
Require n_P>0, n_U>=32, valid finite features, one standardisation version and zero flat pair
intersection. Failure stops for data repair, not for replacing the method by a higher-scoring one.

## Full-U weighting: avoid letting grid size define the objective

Let n_P and n_U be the frozen pair counts. Define q=n_P/n_U once, before spies or RN selection.
Use all U rather than a sampled U, avoiding mixed in-sample/out-of-sample status within the
prospective ranking. Freeze source-balanced sample weights in the spy classifier:

| Rows | Classifier target | Weight per row |
|---|---:|---:|
| P remaining after spy removal | 1 | 1 |
| P spies | 0 | 1 |
| All U | 0 | q |

Thus total weight of the original P source (including spies) is n_P and total U source weight
is n_P. This is **source balancing**, not equal class mass: spies intentionally join class 0.
Using n_P=11261 and nominal n_U=284602 gives q≈0.03957; recompute from actual frozen counts.
Pass these literal weights to CatBoost; do not apply class_weights/auto_class_weights or an
additional weight rescaling. Archive resolved CatBoost parameters. Weight scaling can affect
regularisation; weighted training is not asserted to equal dataset replication/subsampling.

Spy mechanics per seed: choose floor(.20*n_P) P without replacement; combine spies, U and
remaining P, then shuffle rows with that seed. Score spies in-sample using positive-class
probabilities. Threshold=min(sorted_spy_scores[floor(.05*n_spies)], .5); U score <= threshold
is RN. Restore spies to P for regression.

Final CatBoost regression:

| Rows | Regression target | Weight per row |
|---|---:|---:|
| All P, including restored spies | Actual literature yield, percent | 1 |
| RN subset of U | 0 | 0.1*q |

If r=n_RN/n_U, the total RN weight divided by total P weight is **0.1*r**, at most .1.
The denominator is n_U, **not n_RN**; otherwise rare RN would be amplified to the same total
mass as an all-RN selection. At equal n_P and n_U this reduces to ADR034's per-RN weight .1.
When the grid is much larger, literal .1 per RN would instead scale with n_U/n_P and erase
that interpretation. This is an explicit adaptation, not the previously tested RN0.1 model.

If RN is empty, the final regressor uses all P only and the degeneracy is reported. If all U
is RN, fit the specified weighted regression and report it. Neither case triggers a threshold
search or a switch to another model. RN is a pseudo-negative designation, not a verified failure.

## Features, model settings and scores

Fresh binary Morgan radius2, 2048 bits per partner, chirality disabled, acid||amine order;
use the same declared standardisation version and representative rule. Fit a **new constant-bit
mask on P union inventory U**, freeze it, and reuse it in all five seeds. No old Chemlex-derived
mask, embeddings, descriptor engineering or label-based feature selection. Quantify invalid
structures and coverage before model fitting; do not silently drop pairs after ranking.

CatBoost 1.2.10: CPU, one thread, depth6, iterations1000, learning_rate .05, l2_leaf_reg3,
use_best_model=False, allow_writing_files=False; classifier Logloss, regressor RMSE;
random_seed=0,1,2,3,4. No eval_set, early stopping, Optuna, weight sweep or calibration.
All P and all U identities occur in every seed; seeds change spies and stochastic learning.
Score **every U pair**, including RN, with each final regressor. Primary score is mean raw
prediction over five seeds. No seed selection, clipping or averaging per-seed top-k lists.
The score is a ranking number, not a probability or a validated experimental yield estimate.

This combines three adaptations from ADR034: inventory U, all P, and count-normalized weights.
They form one prospectively evaluated recipe; this pilot cannot attribute effects separately.
Existing evidence that all-P did not improve Chemlex performance is retained. Its use here
avoids arbitrary P subsampling against a much larger U, not a claim of established superiority.

## Diagnostics and implementation checks

Before real fitting, synthetic checks must cover exact spy/order-statistic rules, actual
sample-weight forwarding, q at unequal counts, restoration of spies, RN=0/all, positive-source
and U-source weight sums, P–U exclusion, feature-mask determinism and identity alignment.
A miniature prepare→fit→freeze→select workflow must reject changed input/model hashes.
Labels/conversion fields are forbidden by allow-lists in input adapters.

Report n_P/n_U, overlaps and exclusions, unique substrates, q and per-RN weight, each seed's
RN fraction/threshold, total weighted masses, prediction distribution/ties, per-seed top32
stability, model-picked amine concentration and distance-to-P summaries if already available.
These are diagnostic outputs, not outcome-free proxies for success or model-switch gates.
A nearly all-RN result alone does not cancel measurement. A crash/nonfinite prediction or
incomplete score coverage stops execution; changing capacity, sampling or recipes requires a
recorded amendment before assays, not an undocumented fallback.

Cache substrate fingerprints once and assemble pair matrices in bounded chunks for scoring;
avoid repeatedly constructing dense float64 full-grid copies. Check memory/runtime on a
synthetic or outcome-free subset for engineering feasibility only. Exact full-U training is
the specified method; no silent U subsampling to fit the machine.

## Prospective selection and inference

Use `docs/design/payn-prospective-pilot.md`: M=top32; Q=uniform pairs preserving M's amine counts;
R=uniform32 from the complete frozen eligible U. Cross-policy overlap is allowed, measured once
and retained in all relevant memberships. At most 96 distinct reactions; do not fill leftover
slots with extra analytical picks. Uniform seeded tie-breaking and sampling are fixed before
outcomes. Score/selection freeze includes the new training artifacts, not just a method name.

Primary M−R; secondary exploratory M−Q; report Q−R descriptively. Concentration, overlaps and
substrate uncertainty are essential. This small pilot is not powered to prove modest benefit;
normal-approximation planning scenarios from the prior draft remain illustrative only.
No fourth model arm, deployment promotion or claim of B6 superiority. A null within-amine
contrast may coexist with useful global enrichment; no equivalence claim from a null interval.

## Two freezes and unresolved laboratory details

A. Before fitting: eligible stock roster, P/U identities and hashes, features/rules, numerical
recipe, settings and seeds. If practical stock eligibility changes, make a new run rather than
scoring a convenient subset with a model trained on a different declared U without disclosure.
B. Before any assay: trained models, all scores, selected policy memberships, joint pair map,
randomized layout, confirmed assay, endpoint/threshold, QC/rerun/missing rules, analysis code,
software versions and manifest. Blind analytical QC until endpoints are finalized.

User has not yet specified assay conditions or success definition. HATU/DIPEA/DMF is a project
context only. Resolve reaction conditions, calibrated measurement/product confirmation and a
meaningful effect size before final plate freeze. Do not import Chemlex's UV-area endpoint as
if it were calibrated isolated yield. Controls and technical repeats are outside the 96 slots.

This document prepares the new protocol only. No inventory model has been fitted, inventory
ranking generated, pair selected or experimental outcome read under it.

## 2026-11-10 execution amendment — provisional computational run

The user requested execution. Implement and run the numerical recipe on the existing historical
inventory projection as an explicitly **provisional computational run**, before stock/assay
confirmation. Choose the lexicographically first stereo key per role/flat identity after checking
feature equality; this is a reproducible computational representative, not a confirmed physical
stock choice. Freeze these inputs and new models/scores in a fresh private directory. No final
plate membership or assay-ready claim is produced. If later stock eligibility changes U, prepare
a fresh input freeze and refit this transductive recipe; do not relabel this run as stock-confirmed.
The historical run is retained. This amendment changes readiness and representative status, not
model weights, parameters or the requirement to fit all U.

Pre-fit preparation found a shared literature/inventory InChIKey with different fingerprints
(despite both structures reproducing that InChIKey). Exclude the entire affected flat inventory
identity before constructing provisional U; preserve P. Also exclude any inventory flat identity
whose representatives disagree in chirality-blind fingerprints. Record rejected identities and
reason privately. This outcome-independent ambiguity rule avoids silently choosing a chemical
representation and is frozen before any model fitting.

## Completed provisional execution, 2026-11-10

User-authorized computational run: `experiments_20261110/private/payn_inventory_provisional`.
P=11261; U=265982, 513 flat acids and 519 flat amines; new varying-bit mask=4094. Ambiguity
checks excluded 11 inventory rows representing four acids and one amine; 24 other duplicate
rows were collapsed. Excluded 231 exact P pairs and 34 development identities from U. No P removed.
Five classifiers/regressors completed with the fixed settings; RN fractions are 94.2342%,
94.9824%, 94.7053%, 93.2958%, 93.5966%. All scores and their mean are frozen. Diagnostic top32:
eight amines, largest amine=14 slots, mean pairwise seed intersection=19/32; no cutoff tie.
No physical plate selection or outcome evaluation. The prospective protocol remains incomplete
until stock, assay/endpoint and final allocation are confirmed.

Ten synthetic tests pass. Independent reconstruction of features and predictions on 257 pairs
has zero error for all five models; all RN memberships, spy scores, mean scores, mask, unchanged P
and manifests verified. Seed0 was retained from the initial serial execution; the serial driver
was intentionally interrupted before duplicate seed1 work. Remaining seeds ran separately, up
to three fits concurrently, still one CPU thread per fitted model. Frozen execution source and
audit clarify the initial two-additional-workers shorthand. Numerical recipe unchanged.
See the journal and external `presentation/report-sl.md` for exact regeneration commands.

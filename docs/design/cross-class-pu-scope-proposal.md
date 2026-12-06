# Cross-class PU plate enrichment: scope and cleanup proposal

> **Not part of the current pipeline.** ADR 054 (2026-12-05) pruned the project to data preparation,
> the spy method and the inventory transfer; the current design is `docs/design/modeling.md`.
> This file is kept as a record of the November 2026 work and is not maintained.

Date: 2026-11-12. Status: **proposal, not an adopted protocol or measured result**.

## 1. One task

Given literature positives for a reaction class and a candidate substrate-pair
list, rank experiments with one fixed spy-PU recipe and evaluate whether a fixed
plate budget contains more hits than matched random selection.

Initial classes: amide coupling and Buchwald–Hartwig (BH) C–N coupling. Train a
separate model for each class using the same features, algorithm and settings.
This is reuse of a method across classes, not a pooled cross-class predictor or
proof of transfer to a class with no positives.

Drop the acid-supervised model ladder, condition optimization, active learning,
descriptor search, per-class feature-radius search, and learned plate geometry
from the default scope. Do not replace one large framework with another.

## 2. Research findings

### The existing classifier is already HGB

`src/platepu/score/pu_fit.py` already fits
`HistGradientBoostingClassifier`, including sample weights. The existing
`configs/models/pu_spy_morgan_near.yml` has 20% spies, 95% spy recall, five-fold
out-of-fold scores, 200 boosting iterations and early stopping disabled.
There is no need to introduce another learner or dependency.

Keep explicit `early_stopping: false`: sklearn's automatic mode can otherwise
introduce an internal validation split above 10,000 samples. Pin the installed
environment, not whatever defaults a future sklearn release provides. This is
a pragmatic shared classifier, not evidence it is universally the best learner.

### ACS Omega paper: useful precedent, different method

Nishii et al., DOI `10.1021/acsomega.5c05523`, studies phenol oxidative
homocoupling. Its PU method bags random forests using randomly sampled U as
temporary negatives; it is not spy-PU with HGB. The iteration count and U sample
size were grid-searched using MCC, including performance on 30 known negatives
and 14 positives for one condition (paper pp. 49808–49809). The prospective
substrates were not a randomized model-picked-versus-random plate comparison.

Use it to motivate PU from literature positives, not as evidence that our exact
recipe works without tuning or that pooled condition failures are true negatives.

### BH paper: a benchmark source, not our training recipe

Neves et al., DOI `10.1038/s43588-026-01017-6`, uses supervised HTE outcomes,
including a 10% binary threshold. Its reagent-inclusive OOD clusters are not
automatically substrate-disjoint. Its condition-recommendation experiments ask a
different question from fixed-condition substrate-pair enrichment.

Use raw chemical identities and documented assays; recompute our features. Do not
train on its negative labels, reuse supplied DRFP/QM features, or import its
best-model/hyperparameter selection into the primary PU experiment.

## 3. What the BH data actually support

Audited snapshot: upstream commit
`3a44e398d9fed3f08cf396f1153be2960193f581`; main CSV SHA-256
`247473787c33fb22ee48a4177593188f2a2c6ef140756566fe4610fee89ba333`.

The published source-summary counts sum to 27,497 reaction rows. The following
counts are an independent identity-only profile of the supplied CSV, before our
standardization. A condition signature here is only catalyst/base/solvent SMILES,
not a fully verified experimental condition.

| Source | Rows | Raw substrate pairs | Raw condition signatures |
| --- | ---: | ---: | ---: |
| Merck 2025 | 4,204 | 4,204 | 1 |
| JNJ HTE 2024 | 11,328 | 888 | 1,137 |
| Dreher Doyle 2018 | 4,312 | 15 | 12 |
| Roche 2023 | 3,359 | 123 | 176 |
| AZ ELN 2023 | 750 | 469 | 147 |
| Dreher 2014 | 768 | 8 | 96 |
| Dreher 2016 | 144 | 18 | 7 |

**Recommended first BH candidate: Merck 2025 (JACS.25), selected for screen
geometry, not hit rate.** It is the closest structural match to substrate
enrichment under one reagent set. The upstream references identify Ha et al.,
JACS 2025, 147, 19602–19613. Confirm original assay, conditions and provenance
before freezing it as a benchmark. One signature alone does not establish fixed
temperature, time, concentration or equivalents.

Do not concatenate all 27,497 rows into one substrate ranking. In particular:

- Dreher Doyle 2018 has additive flags but no explicit additive identity field
  in the main CSV. Its 4,132 repeated pair+catalyst+base+solvent rows must NOT be
  collapsed as technical repeats. Recover original additive identities or exclude
  that source from this benchmark. It chiefly probes conditions/additives.
- Other repeated visible signatures also require original experiment metadata;
  a matching incomplete key is not evidence of a technical replicate.
- No missing substrates/products or invalid nonempty identity SMILES were found
  by simple RDKit parsing in the seven profiled sources. This does NOT certify
  atom mapping, reaction class, single-site applicability or valid conditions.
- Disconnected catalysts and bases occur, including in Merck 2025. Largest-
  fragment or counterion stripping must not erase their chemical identity.
- Check original data licenses and citation obligations separately from the
  repository's Apache-2.0 code license. Do not redistribute publisher datasets
  or licensed literature records merely because a repository is downloadable.

### Access qualification

The Claude reviewer read source-level outcomes, including aggregate labels of
the compilation's 2,632 HiTEA 2024 rows, despite the intended exclusion. This
was disclosed; the public compilation is development-exposed, not untouched.
Subsequent parent profiling excludes HiTEA and projects identity columns only.
No original HiTEA files, Chemlex TEST files or private/raw corpora were opened;
no fit or evaluation was run. Full scope is logged in the research scratch folder.

## 4. Minimal architecture: reuse, do not rebuild

```text
source adapter -> ReactionRecord -> clean/map -> class validation
               -> shared standardization -> P and literature U
               -> ordered substrate fingerprints -> spies + HGB
               -> frozen candidate scores -> fixed-budget evaluation
```

Keep existing stage/table contracts and packages:

- `ingest/`: source-layout adapters; `orderly.py`, `chemlex.py`, plus one small
  `bh_hte.py` for the public schema. Source adapters are not reaction classes.
- `classify/` and `configs/classes/`: amide and BH roles, bond changes, scope
  exclusions and condition eligibility. Two class definitions, not two pipelines.
- `reactions/`, `standardise/`, `io/`: shared parsing, mappings, identity,
  provenance, rejection tables, license guards and deterministic I/O.
- `positives/`, `features/`, `score/`: reuse P/U generation, Morgan fingerprints,
  spies, reliable-negative selection, weighted HGB and naive-PU control.
- `benchmarks/`: one evaluator for frozen keyed scores and assay outcomes.

Required separation:

1. Source adapter: column names, units, raw identities, experiment IDs, source,
   license, quantification and condition metadata.
2. Class definition: electrophile/nucleophile roles and verified transformation.
   BH needs appropriate aryl/heteroaryl leaving-group and nitrogen scope rules;
   do not copy the amide true-amine exclusions or assume every N–H is in scope.
   Start with documented unambiguous sites; count every rejection.
3. Run config: P eligibility, U construction and shared model config reference.
4. Benchmark manifest: candidate universe, assay, threshold, measurement groups,
   overlap policy and selection budget. Outcomes are separate from candidates.

Standardize substrates with the existing versioned molecular engine after
reviewing salt/charge/multisite examples. Preserve original fragments. Reagent
identity must remain component-aware: the current amide condition-key policy
drops Cl/PF6/BF4 and cannot simply become a global BH rule. Scope that behavior
to its documented use; preserve full catalyst/ligand/base composition. Changes
to keys require a new version and regenerated downstream artifacts, not in-place
reinterpretation of old results.

## 5. One proposed shared PU recipe

Freeze the complete resolved configuration before evaluating new outcomes:

| Component | Proposed common choice |
| --- | --- |
| Features | Ordered concatenation of full-substrate Morgan, radius 2, 2,048 bits per role |
| P | Real literature successes from a declared condition scope; no HTE-derived P |
| U | Existing literature-pool sampler; nominal 10 draws per P, current reported-pair exclusions |
| Multiplicity | Preserve `n_draws` weights; unique feature-identical draws must not cross OOF folds |
| Spies | Existing 0.20 fraction, 0.95 recall, five-fold OOF scoring |
| RN rule | Existing strict score < spy threshold; retain ties exactly |
| Learner | Existing HGB, 200 iterations, early stopping false; serialize all other parameters |
| Randomness | Existing fixed seed 20261102; no best-seed selection |
| Final fit | Restore all P; P versus RN; reuse current weight semantics |

Full Morgan is a proposed simplification, not a measured improvement over
`morgan_near`. It avoids a class-specific reaction-center-distance search. Do
not compare multiple feature blocks and report only the best on the HTE labels.

OOF spy scoring prevents direct own-row reuse; it is NOT chemical-generalization
validation. Keep evaluation substrate/campaign splits separate from spy folds.
Check RN coverage, spy counts/ties, single-class targets and feature collisions.
If the algorithm yields no RN or a degenerate fit, report failure under this
recipe; do not silently relax the threshold or substitute naive-PU.

The trained score is a ranking score, not calibrated reaction success probability.
Neither spies nor PU remove literature reporting bias automatically. U is not
known to be negative or sampled from the future laboratory inventory.

### Training-source gate

The BH HTE compilation is an evaluation source, not sufficient training data
for the real-literature-P claim. The next necessary acquisition is a verified BH
literature-positive extract through the existing source pathway. Audit coverage,
conditions, license and HTE-publication lineage before fitting. If inadequate,
report that limitation; do not quietly use successful BH HTE rows as literature
P. Simulated P/U from HTE can be a separately labeled reproduction, not the main
experiment. Do not read private/full corpora for this step without a scoped task.

Exact-condition P may be too sparse, while broad-class P supports only a broader
reactivity prior. Freeze a chemically justified condition-family rule using
source metadata, not HTE uplift, and state the resulting estimand honestly.

## 6. Evaluation that answers the actual question

**Primary proposed unit:** one eligible unique substrate pair under one declared
experimental condition. Candidates must have observed outcomes for retrospective
scoring; do not score an unmeasured Cartesian product as if its missing wells
failed. Do not take maximum yield across conditions.

Freeze K=96 unique reactions when the eligible cohort has at least 96. Use
arbitrary top-96 initially, not a mandatory 12-by-8 rectangle. If hardware needs
a rectangle, it becomes a distinct selector and every control must obey the
same geometry. A retrospective top-96 is simulated selection, not a newly run
physical plate.

Proposed primary endpoint: yield >=20% for both classes, subject to assay
compatibility; BH's published 10% endpoint is a prespecified secondary analysis.
This retains the amide threshold without searching for a favorable BH threshold.
The proposal is not yet an approved endpoint decision. Specify missing, censored,
boundary and repeat handling before outcome access; recover repeats or mark
ambiguity rather than silently averaging or keeping the best.

Compare identical eligible candidates and fixed budgets:

1. Uniform random sampling without replacement from that cohort.
2. Naive-PU HGB: same P/U/features/weights/seed, but all U labeled negative.
3. Nearest-positive structural ranking using the same fingerprints.
4. Literature substrate-frequency ranking, with a fixed role-combination rule.

Report hit@96, percentage-point uplift over random, enrichment ratio (undefined
if baseline prevalence is zero), and the spy-PU minus naive-PU difference. Beating
random alone establishes useful ranking, not that the spy step adds value.
Compute random expected hits as 96 times cohort prevalence. For a fixed finite
cohort, a hypergeometric random-selection reference answers the random-policy
question; it is not uncertainty about transfer to new substrates or campaigns.

Prespecify cutoff-tie handling without labels; report tie-averaged performance
or fixed-seed uniform tie resolution, never yield-favorable tie breaking. Show
coverage and excluded rows beside hit rate to prevent cleaning into an easy task.

Prevent exact reaction and publication/campaign leakage from P into evaluation.
Tag same-pair, one-substrate-new and both-substrates-new cohorts using standardized
identities. Make both-substrates-new the primary transfer claim if sufficient
coverage; otherwise explicitly narrow the claim rather than pooling strata.
HTE-derived literature publications must be removed by provenance, not only by
string-matching substrate pairs. Do not use outcome-dependent deduplication.

Report each class/cohort separately. Respect repeated substrates, campaigns and
plates in uncertainty calculations; resample independent experimental blocks
when available, or use justified crossed-substrate sensitivity analyses. Do not
present an iid-well bootstrap as chemical-generalization uncertainty. Reusing the
already explored amide cohort is development evidence, not a new untouched test.

Success means a frozen recipe produces useful uplift in both eligible test
cases, with honest uncertainty and coverage. A failure in one is a result, not
an invitation to optimize that class until it passes. Two classes demonstrate
two applications, not universality. Fresh prospective model-versus-random plates
remain the stronger confirmation step.

## 7. Concrete cleanup sequence, after approval

1. Add a superseding scope ADR and a short README happy path. Preserve historical
   decisions and provenance; do not rewrite old results to fit the new story.
2. Add/test the BH source adapter and class definition, with small open fixtures.
   Test salts, disconnected catalyst components, invalid/multisite substrates,
   role order, mapping, rejected rows and missing condition fields.
3. Make one generic fingerprint/model configuration the default. Decouple extra
   descriptors/subclasses and validation-membership logic from required feature
   calculation while retaining license/holdout access guards.
4. Add the fixed-budget evaluator and manifest/freeze command. Tests cover keyed
   joins, duplicate/campaign leakage, ties, absent classes, missing outcomes,
   random expectation and identical control budgets.
5. Remove acid-transfer, per-class descriptor/axis/model sweeps, automatic
   six-config comparison and condition-optimization entrypoints from the default
   path. Keep only needed historical reproduction commands documented outside
   the happy path; use Git history rather than duplicate old/v2 code folders.
6. Only after an explicit reviewed removal list, delete unused modules/scripts/
   configs and their obsolete tests. Preserve unrelated dirty files and external
   research outputs. No broad move/delete is authorized by this proposal.

Acceptance: a user can supply a source/class/benchmark configuration, obtain
audited P/U, freeze one recipe, score candidates, and get the same compact
enrichment report for either class without editing the learner.

## 8. Evidence and open gates

Research outputs (git-ignored):
`scratch/cross_class_review_20261112/source_manifest.json`,
`structure_profile.json`, `profile_structures.py`, `exposure_log.md`.
PDFs/texts/provenance catalog:
`/Users/lukapraprotnik/University/Phd/PU_memos/papers/cross_class_pu_20261112/`.
Both supplied papers, BH SI and the upstream source-reference list informed
this proposal; raw identity profiling, not outcomes, motivated the BH candidate.

Before implementation/fits: approve scope/default endpoint/selection geometry;
verify BH literature P and original Merck conditions/assay/license; define
provenance-safe evaluation and reserve any genuinely fresh outcomes. No claim
of PU improvement follows from this audit, and no data/model cleanup has run.

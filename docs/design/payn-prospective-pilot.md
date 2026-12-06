# PAYN prospective pilot — 96 reaction slots

> **Not part of the current pipeline.** ADR 054 (2026-12-05) pruned the project to data preparation,
> the spy method and the inventory transfer; the current design is `docs/design/modeling.md`.
> This file is kept as a record of the November 2026 work and is not maintained.

**Superseded for the first plate on 2026-11-11:** the user selected a full
[12-amine × 8-acid matrix](payn-matrix-pilot.md). The M/Q/R proposal below is
retained as historical design context; it is not the current allocation.

Status: draft protocol, 2026-11-10. User confirms 96 reaction slots excluding controls and
technical repeats; assay conditions and success definition are not known yet. This document
prepares the study; it does not authorize or record laboratory execution. No roster, scores,
plate or endpoint is frozen yet. Do not describe it as a preregistered completed protocol.

## Question and allocation

Does a development-nominated ranking increase the success rate of new inventory reactions?
Does it also choose better acids when its amine allocation is held fixed?

Use three policies with **32 reaction memberships each**, up to 96 distinct reactions:

| Policy | Definition | Role |
|---|---|---|
| M | Highest 32 scores from the eligible roster | Candidate policy |
| Q | For each amine, uniform sampling without replacement of the number of pairs M allocates to that amine | Amine-quota-matched random comparator |
| R | Uniform sampling without replacement of 32 pairs from the entire eligible roster | Global random comparator |

This evaluates **top 32**, not the development top-96 endpoint. No claim of reproducing 65/96.
Freeze k=32 before scoring the new roster; do not choose it after comparing new outcomes.
No cap per amine is added: a cap would change the policy. Report concentration and number of
amines; if practical supply imposes a cap, amend all relevant sampling rules before selection.

Q and R sample from the complete eligible roster, **including pairs in M and in each other**.
Excluding M would turn the comparator into a lower-ranked-only population. Sample without
replacement within each policy, independently across policies. Measure a shared pair once,
retain its membership in every relevant policy, and account for covariance in comparisons.
The union may have fewer than 96 distinct pairs. Do not top up analytical groups with lower
ranked pairs; unallocated capacity may remain unused. Any extra assay repeats need a separate,
pre-outcome rule and do not increase the number of independent chemistry pairs.

## Candidate and transductive boundary

The user selected **literature P plus laboratory inventory U** on 2026-11-10. Follow
[ADR035](../decisions/035-literature-inventory-transductive-pilot.md) for the proposed numerical
recipe: five newly fitted models, all frozen literature P and all eligible inventory U,
source-balanced spy weights and count-normalized RN regression weights. No existing
Chemlex-trained models or feature mask are reused. The final mean score ranks the same U
that participates in training; this is intentionally transductive, not cross-fitted.

ADR035 explicitly records changes from the development experiment. The 65/96 observation is
not a performance prediction for this inventory recipe. Past Chemlex results informed the
research choices, but no benchmark outcome is used in fitting the inventory model.

B6 and P-only remain development comparators. No fourth physical arm or post-result model
blend is added to this 96-slot pilot. It will not establish prospective superiority over B6.

## Outcome-independent eligible roster

Start from the standardized lab library; the existing derived file has 1067 compound rows.
Its schema contains identity, role and container metadata but **no available amount, purity,
solubility or verified current stock**. A stored container is not proof of usable material.
Inventory counts therefore do not establish assay-ready availability.

Before scoring, the chemist confirms compounds, usable quantity and practical assay eligibility
using a written rule independent of model scores and outcomes. Fix the chosen salt/stereo form,
standardisation version, allowed reaction handles and any required exclusions. Because the
current model is chirality-blind, select one physical representative per flat substrate identity
by an outcome-independent stock rule; record representative selection and rejected ambiguities.
Generate the eligible acid×amine grid, not an outcome-filtered benchmark subset.

Exclude exact flat pairs in the frozen literature P and pairs already measured in the
**development snapshot** from the primary new-pair roster; report each exclusion count. Do not
open test/HiTEA to perform additional exclusion. Any potential overlap with closed test identities
remains unverified and should be disclosed. Shared individual substrates with training/development
may remain but must be counted. This is new-pair prospective evidence, not automatically
substrate-disjoint generalisation.

Keep identifiers, stock tables, pair scores and layout under a new external `private/` directory.
Only aggregate counts and code may enter repository documentation.

## Assay and endpoint — unresolved before plate freeze

HATU/DIPEA/DMF is the project context, not yet a fully specified protocol. Confirm:

- reagent/base identity and equivalents; concentrations, scale, solvent composition;
- salt handling, dissolution/preparation, order of addition, mixing, temperature and duration;
- workup/quench, analytical method, internal standard/calibration and product confirmation;
- the measured endpoint and success threshold; valid replicate aggregation;
- technical failures, failed product confirmation, missing readings and blinded rerun rules.

Do not equate isolated yield, calibrated conversion and an LC UV-area fraction. The existing
Chemlex >=20% label does not automatically define a suitable prospective threshold. Report
continuous measurements as a secondary outcome, but freeze the binary definition before
outcomes. Do not exclude low conversion as a technical failure. Unresolved outcomes remain
visible; give all-fail/all-success bounds and the valid-read summary under the frozen rule,
rather than silently shrinking denominators. Positive/negative assay controls are outside
these 96 reaction slots and outside the policy hit-rate denominators.

Randomize physical positions across the union of selected pairs, balanced across any operational
batches. Do not place one policy on one plate region. Use blinded sample codes for analysis and
product confirmation; keep score/policy mapping separate until endpoint QC is finalized.

## Prespecified readouts and uncertainty

Primary: M minus R success-rate difference (percentage points); report counts and proportions.
Mechanistic secondary: M minus Q. Descriptive third contrast: Q minus R.
Algebraically (M−R)=(M−Q)+(Q−R), but this is policy decomposition, not molecular causation.

A positive global contrast with a null matched contrast is consistent with useful amine
allocation and unproven partner-ranking benefit. Null global contrast does not prove no benefit
or equivalence. Treat the matched contrast as exploratory in this small pilot; do not make
multiple independent confirmatory claims at alpha=.05.

Report realized membership counts, distinct assayed pairs, overlaps, unique acids/amines,
maximum amine share and effective amine count. Shared outcomes are never independent copies.
For exploratory uncertainty, use common crossed acid×amine resampling weights on the measured
union, aggregate the same weighted outcome through each fixed policy membership, and compute
paired rate differences. **Do not reselect a top-k in resamples or impute unmeasured roster
outcomes**: only the selected union is observed. Record zero-denominator resamples and valid
counts. A small number of amines can make these intervals unstable. Test coverage on synthetic
clustered scenarios with overlaps once a label-free roster and selections exist; finalize the
analysis code before outcomes. This conditions on the chosen model/roster and does not include
all training or source-shift uncertainty; random position assignment is not random assignment
of chemistry identities to a causal treatment.

## Power and practical recommendation

The planning calculation uses a two-sided normal approximation for two independent equal-size
binomial groups at alpha=.05. It is an orientation, not a calibrated power calculation for the
actual overlapping, substrate-clustered policies. The 29% reference is an illustrative scenario
near spent-validation prevalence; inventory prevalence is unknown. No expected effect is inferred
from the observed 65/96. Additional baseline scenarios .10, .50 and .65 are retained in JSON.

| Hypothetical success rates | Difference | Approx. power at 32/group | Independent n/group for 80% |
|---|---:|---:|---:|
| .29 vs .39 | +10 percentage points | 13% | 352 |
| .29 vs .44 | +15 percentage points | 24% | 161 |
| .29 vs .49 | +20 percentage points | 37% | 93 |

An assumed design effect of 2 reduces the three powers to about 9%, 14%, 21%. This multiplier
is a sensitivity assumption, not an estimate of inventory clustering; quota matching and shared
outcomes can change covariance in other ways. Exact power needs the actual policy composition,
assay model, cluster structure and a scientifically meaningful minimum effect chosen before
results. Neither the independent calculation nor the design effect substitutes for that analysis.

**Recommendation:** use 32/32/32 as a feasibility and effect-estimation pilot, not a definitive
proof of modest benefit. It preserves both questions under the user-confirmed 96-slot limit.
A two-policy 48/48 alternative would improve precision for one question but remove the direct
three-policy decomposition; do not switch after observing results. Plan a later independent
confirmatory study if the pilot supports feasibility; do not pool a selectively extended study
as if its final size had been fixed originally.

## Execution order and freeze record

1. Confirm assay/endpoint, practical minimum relevant effect and current usable inventory.
2. Freeze the literature-P/inventory-U training protocol in ADR035; implement and verify it on synthetic fixtures.
3. Build and audit the outcome-independent eligible roster; record counts and exclusions.
4. Fit the five new inventory-U models under ADR035, verify model hashes, score the roster, and sample M/Q/R with fixed seeds
   (tie=2026111001, Q=2026111002, R=2026111003, layout=2026111004).
5. Save roster, model/features, scores, policy membership, shared-pair map, randomized layout,
   analysis code, missing/rerun rule, endpoint, environment and SHA256 manifest before any assay.
6. Run assays and blinded QC under the fixed protocol; then unlock membership and report all policies.

The initial planning stage completed the draft, inventory metadata check and power scenarios.
On 2026-11-10 the user then authorized a provisional computational ADR035 run: five newly trained
inventory-U models and all 265982 scores are complete and audited. That run uses the historical
inventory with documented ambiguity exclusions, not laboratory-confirmed stock. No final
M/Q/R selection, randomized plate or assay has been performed; test/HiTEA remain closed.
The run lives at `experiments_20261110/private/payn_inventory_provisional` with a detailed report.
Its diagnostic top32 contains eight amines, with fourteen pairs sharing one amine. This concentration
must be retained in pilot uncertainty planning; do not introduce an outcome-driven cap.

## Reproduction and evidence

```sh
uv run pytest -q scratch/payn_prospective_20261110/test_power.py
uv run python scratch/payn_prospective_20261110/power.py --output NEW_PRIVATE_DIR/power_scenarios.json
```

Planning artifacts: `experiments_20261110/private/payn_prospective_planning` outside the repo.
Sources: `scratch/payn_transductive_20261110/core.py`, `data.py`, ADR033–035,
`docs/design/modeling.md`, and the frozen `payn_b6`/`payn_improvements` reports.

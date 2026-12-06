# Prospective analysis of the selected 12-amine × 8-acid matrix

> **Not part of the current pipeline.** ADR 054 (2026-12-05) pruned the project to data preparation,
> the spy method and the inventory transfer; the current design is `docs/design/modeling.md`.
> This file is kept as a record of the November 2026 work and is not maintained.

2026-11-11. User accepted the next-step plan. Analysis draft; laboratory protocol
and final physical stock eligibility remain unresolved. This supplements
`payn-matrix-pilot.md`, preserving its selected matrix and model recipe.

## What can be tested now

The exact twelve selected inventory amines have zero overlap with the saved HATU
Chemlex U roster under the historical flat-key convention. Thus none of the 96
selected cells and no complete common-acid rectangles can be assessed there.
The coverage protocol was frozen before key-only reads; no endpoints were read.
Private evidence: `experiments_20261111/private/payn_matrix_acid_check/coverage.json`.
Do not replace these amines with Chemlex amines and call it validation of this plate.
A separately specified Chemlex policy simulation would be an additional development
analysis, not evidence for the exact inventory matrix; it is not performed here.

## Primary prospective quantity

Report successful cells / 96 intended reaction slots, with numerator, denominator,
missing/invalid assay counts and reasons. Controls and technical repeats are outside
these 96 slots. The chemistry-success endpoint and analytical validity criteria must
be fixed before execution. Missing analytical measurements are not automatically
chemical failures: report a conservative all-slot success fraction and an evaluable-cell
fraction separately, with worst/best bounds for unresolved cells. Never replace
poor-performing cells after seeing outcomes.

The matrix has no randomized selection-policy comparator. Its hit rate cannot
establish enrichment over random matrices. Scores are uncalibrated, so their average
is neither predicted hit rate nor expected yield.

## Secondary diagnostics, frozen before outcomes

Retain continuous product response plus binary threshold, identity confirmation,
assay validity and technical failure reason. Separate conversion, product area ratio,
calibrated assay yield and isolated yield; do not interchange them.

Report the 8×12 response matrix, per-amine and per-acid summaries, within-amine AUC
(pooled positive-negative comparisons within amines, half credit for ties), eligible
amine counts, and mean per-amine rank correlation with continuous response. Undefined
groups are reported and excluded only from the corresponding metric. All groups
remain in plate summaries. Restricted score range can make these diagnostics weak.

Use response = amine effects as a descriptive baseline; compare with response =
amine effects + acid effects. Report additive residuals without claiming molecular
causation or independent interaction estimation. One measurement per cell cannot
separate pair-specific interactions from experimental noise. Additional fits using
model score are exploratory, not a basis for choosing the next winner on this plate.
Do not treat in-sample improvement as predictive validation. Unseen-substrate claims
require future substrate-held-out evaluation; random cell splits do not establish them.

For descriptive uncertainty, prespecify 2000 independent acid and amine resampling
draws with replacement, seed 20261111, retaining cell multiplicities; recompute hit
fraction and ranking metrics and report valid replicate counts and percentile
intervals. These are sensitivity summaries under an exchangeability assumption,
not selection-policy confidence guarantees or independent confirmation. Eight acids
and twelve selected amines provide limited support for population extrapolation.

## Required laboratory decisions — OPEN

- Actual acid/amine stock identity, salt/stereo form, purity, usable amounts and solubility.
- HATU and DIPEA equivalents, substrate equivalents, final solvent/composition,
  concentration and total well volume. HATU is selected; the complete recipe is not.
- Addition order, any preactivation, mixing, time, temperature, atmosphere/water handling,
  quench and work-up.
- Product-identity confirmation, analytical method/internal standard/calibration,
  quantitative response definition and binary success threshold.
- Assay validity criteria, missingness/retest policy, controls and technical repeats
  outside the 96 reaction slots, and whether physical dispensing permits randomization.

Do not invent these values from Chemlex or literature conventions. Freeze them before
any well is run. Their values may change which literature regime is applicable, but
this is not permission for outcome-guided refitting.

## Final execution freeze

After stock and assay confirmation: verify eligible U against frozen inputs. If stock
eligibility changes U, follow ADR035 with a new input freeze and transductive fit.
Otherwise retain the existing model, mean scores and selected matrix. Freeze input
identities, model recipe/artifacts, all scores, selection algorithm, endpoint, missingness
rules, analysis and physical well mapping. User approval is required before commits
under project rules; a commit is not created automatically.

Create a seeded randomized mapping (seed 20261111) of the 96 logical cells to physical
wells if dispensing permits; otherwise document restrictions and randomize within
feasible blocks. Do not claim randomization until the final mapping is generated.
Provide blinded sample IDs to analytical scoring where feasible. No wetlab execution
or physical layout has been completed in this computational step.

## Literature recipe follow-up, 2026-11-11

See `hatu-plate-condition-proposal.md` for the source-checked candidate recipe and stock arithmetic. It is a proposal; open assay/stock fields above are not automatically resolved. The full recipe mode has not been established.

## Polyarc analytical qualification, 2026-11-11

See `payn-gc-polyarc-compatibility.md` for the agreed workflow direction and proposed qualification. Analytical non-detection is not automatically chemical failure. Exact selected pairs measured during qualification must be flagged as premeasured in the prospective report; no outcome-guided selection change is authorized.

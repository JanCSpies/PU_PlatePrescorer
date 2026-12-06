# GC–MS / Polyarc-FID compatibility check for the PAYN matrix

> **Not part of the current pipeline.** ADR 054 (2026-12-05) pruned the project to data preparation,
> the spy method and the inventory transfer; the current design is `docs/design/modeling.md`.
> This file is kept as a record of the November 2026 work and is not maintained.

2026-11-11. User agreed to use the Glorius-group workflow as the basis for analytical
planning. Proposed check only; no injection, reaction or analytical qualification has
been performed. The local instrument nickname/model and current SOP are not independently
verified. Primary source: Katzenburg et al., Digital Discovery2025,
[10.1039/D4DD00347K](https://doi.org/10.1039/D4DD00347K).

## What changes in our plan

Use GC–MS for identification, GC–Polyarc-FID for carbon-normalized quantification
against an internal standard, and pyGecko for processing/peak correspondence. Individual
product response curves are not required by this workflow. This supersedes any assumption
that all96 products must be isolated for individual detector calibrations. It does not
remove the need to establish product transfer/recovery, chromatographic separation and
identification under the actual GC conditions. The paper uses retention-index standards
and dodecane as internal standard; retain the lab's qualified version of the method.
The exact instrument/column/inlet/oven/split settings should come from that SOP, not from
an unrelated Münster facility equipment page. Published SI retrieval failed, so these
settings have not been verified here.

## Small structure-based challenge set

Six intended products have been selected from the frozen matrix without reading scores
or outcomes. Categories cover a small tertiary amide; a halogenated/nitro aromatic
secondary amide; a chiral amino-ester product; a bulky aromatic/Boc product; multiple
tert-butyl protecting groups; and a nitrogen/oxygen-rich product. Identities, precursor
SMILES, hypothetical neutral product formula, neutral exact mass and carbon count are
kept externally in `experiments_20261111/private/payn_gc_compatibility/`.

Formulas assume exactly one amidation (acid+amine−H2O), intact protecting groups and
neutral standardized representatives. They are not confirmed products, salt formulas,
EI peak assignments, or predictions of GC compatibility. Six examples cannot establish
that all96 products are measurable. Remaining products need per-cell identity/quality
checks and explicit handling if the method fails.

## Bench sequence outside the96 experimental slots

1. Record the current lab GC–MS and GC–Polyarc-FID SOP identifiers and pyGecko version,
   column/inlet/oven settings, dilution/extraction method and internal standard amount.
2. Prefer available independently characterized challenge products or close structural
   analogues. If material must be synthesized, confirm identity/purity independently
   before treating it as an analytical recovery standard. A failed test synthesis alone
   cannot distinguish reaction failure from failure of GC detection.
3. Run solvent/reagent-matrix blanks, internal standard and retention-index standards.
   Compare known product in injection solvent with product added to a separately
   quenched, representative reaction matrix. Include a post-high-sample blank for carryover.
4. Check at two levels bracketing the proposed20% threshold, for example10% and30%
   molar yield equivalents. At10µmol limiting acid these are1 and3µmol before the
   documented extraction/dilution. These are proposed validation levels, not validated
   instrument limits. Use independent preparation duplicates where practical.
5. Inspect transfer/recovery, retention, coelution, usable EI molecular-ion/isotope or
   independently validated diagnostic evidence, integration and retention-index matching.
   Confirm whether the intended intact amide survives; do not quantify a Boc-loss fragment
   using the intact product's carbon count. Ordinary GC–MS does not establish enantiopurity.

Use the lab's established recovery, repeatability, carryover and identification limits.
If none exist for this assay, define them before reviewing the challenge data. No
numerical acceptance limits have been invented or accepted in this document. The lower
reportable quantification limit must be below the chosen success threshold. A sample
near the threshold needs an uncertainty/retest policy rather than forced classification.

## Quantification and result states

For a resolved intact product and valid Polyarc response, molar product amount is
n_product = (area_product/area_IS) × (carbon_IS/carbon_product) × n_IS,
with any unequal aliquot/dilution factors explicitly included. Yield is this amount
relative to limiting acid. Internal-standard addition timing determines what losses
can be corrected; a late standard cannot correct earlier selective product loss.

Keep three distinct states: (a) identified/quantified product, (b) valid measurement
below the reporting limit, (c) analytically unresolved or invalid measurement. A missing
EI molecular ion or missing GC peak alone is not evidence of zero chemical yield.
The provisional >=20% yield endpoint remains a proposal pending method qualification
and lab agreement. No analogue to Chemlex UV area% equivalence is asserted.

## Prospective boundary and fallback

Use existing materials or external control pairs where possible. If an exact selected
pair is synthesized during qualification, log that prior observation and report the
subsequent plate as including premeasured cells. Do not modify the selected96 using
those reaction outcomes. Record qualification outcomes separately from primary plate
results. Technical controls/repeats are outside the96 reaction slots.

If GC transfer or identification fails for a product class, qualify an appropriate
orthogonal method before the main run, or explicitly leave affected outcomes unresolved.
Do not silently drop difficult products or replace the matrix with GC-friendly substrates.
Any eligibility or selection change requires a new protocol/input freeze. No model
retraining is implied by this analytical check.

## Concrete next laboratory input

The existing Glorius GC–MS/Polyarc-FID SOP (or instrument method export), available
reference materials, actual stock salt forms and the injection-compatible work-up.
No contact messages have been sent; the lab must carry out the injections.

# PAYN 12-amine × 8-acid pilot

> **Not part of the current pipeline.** ADR 054 (2026-12-05) pruned the project to data preparation,
> the spy method and the inventory transfer; the current design is `docs/design/modeling.md`.
> This file is kept as a record of the November 2026 work and is not maintained.

Status: user-confirmed matrix design, 2026-11-11; computational selection is provisional.
This replaces the proposed M/Q/R allocation for the first 96 reaction slots. Historical
three-policy design and all earlier fitted runs remain preserved.

Select 12 distinct amines and 8 distinct acids from the frozen inventory roster, with
all 96 cross-combinations present in eligible U. Maximize the sum of the frozen mean
PAYN scores; these are uncalibrated ranking scores, not success probabilities or yields.
No retraining, outcome access, model selection or new chemistry exclusions.

Use deterministic alternating best-subset optimization with 256 fixed random starts
(seed 20261111), plus row/column upper-bound starts. Retain the best feasible rectangle.
Report a valid separable upper bound; do not claim global optimality without a certificate.
Apply the same algorithm separately to five existing seed score tables for sensitivity,
without using their results to replace the mean-score objective or select a model.

Report compound identities and standardized SMILES privately, all 96 keyed scores,
aggregate score distribution, seed-selection overlaps and numerical verification.
Rows/columns are logical matrix indices, not a finalized physical dispensing map.
Plate positions, usable quantities, physical salt/stereo representatives, assay conditions,
endpoint and technical failure rules remain to be fixed before wetlab execution.
If stock eligibility changes U, follow ADR035 with a new input freeze and transductive fit.

All 96 reaction slots are model-selected (controls/repeats outside these slots). The pilot
estimates selected-matrix hit rate and permits ranking diagnostics within each substrate.
It has no prospective random-policy comparator and cannot directly establish enrichment
over a random plate. Restricted score range may limit ranking diagnostics. Repeated
substrates create dependence; 96 cells are not 96 independent substrate draws.

# 036 — Local descriptors added to the frozen HATU PAYN task

Accepted for this experiment, 2026-11-11: user explicitly approved retraining an
existing task with Morgan plus local descriptors. This is a scoped exception to
ADR008, not a rewrite of the historical fingerprint-only protocol or evidence that
PU independently discovered the hand-written chemistry.

Reference: frozen `experiments_20261110/private/payn_hatu` HATU arm only. P623, U2611,
same pair order, five P permutations/spies, max yields, binary Morgan mask, unit RN
weights, CatBoost1.2.10 settings. No new sampling, tuning, cross-fitting, RN-weight
change, inventory refit, test/HiTEA access or candidate promotion. Reuse reference
scores, and reproduce seed0 reference fit as a numerical parity check.

Append nine existing MODEL_DESCRIPTORS per partner (centre_in_ring, n_alpha,
alpha_n_aromatic, alpha_n_in_ring, alpha_max_heavy_degree, alpha_sum_heavy_degree,
n_heavy_at_2_bonds, n_heavy_at_3_bonds, n_ewg_on_ring) plus reacting-atom Gasteiger
charge (RDKit, 12 iterations, throwOnParamFailure=True). Recompute from the same
frozen standardized SMILES; no new standardization, protonation or conformers.
These are graph-based steric/electronic proxies plus approximate partial charges,
not DFT, nucleophilicity, Sterimol or buried-volume measurements. Exclude subclass
labels and whole-molecule size. No descriptor search or selection by outcomes.
Keep constant descriptor columns and let CatBoost handle them. No scaling needed.
Pre-fit coverage found one sodium-containing amine representation without Gasteiger
parameters among 994 role-substrates. Keep its representation and every pair; encode
unavailable/nonfinite-NaN charges as NaN using CatBoost's default missing-value handling,
plus one charge_missing indicator per partner. No molecule repair or row exclusion.
Total added columns:22 (18 graph descriptors,2 charges,2 missing indicators).

Apply augmented features to both spy classifier and final regressor. RN memberships
may change as a consequence; original measured/literature targets remain unchanged.
Also retain matched P-only and P-vs-U controls. Attribution is the full feature-block
change, not any individual descriptor or mechanism. Existing EWG/steric definitions
were developed on spent validation, so the comparison inherits that history.

Freeze source, configs, dependency versions, inputs, descriptor coverage and matrices
before fitting; freeze fitted models/scores before a single saved endpoint-snapshot
join. Primary contrast augmented PAYN minus original HATU PAYN hits96; secondary
matched P-only and P-vs-U differences and amine-matched excess/within-amine AUC.
Same2610 endpoint-consistent pairs; 2000 paired acid×amine bootstrap, seed20261110.
No independent-validation or causal claim. All outputs external/private.

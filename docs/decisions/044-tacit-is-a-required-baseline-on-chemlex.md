# 044 — TACIT is a required baseline on the Chemlex test

- **Status:** Accepted, 2026-11-20 by Luka
- **Relates to:** ADR 003 (the amide PU model, HATU), ADR 009 (Chemlex licence), ADR 031 and 032
  (the validation read is fixed first; what a frozen read records), ADR 041 (the BH test set).
  Nothing is superseded.

## Context

TACIT (Wierich, Dobberstein and Glorius, "Implicit Learning: Reaction Outcome Prediction from
Positive-Only Data", ChemRxiv 2026, doi:10.26434/chemrxiv.15011216/v1) is a mechanistic
bond-edit ranking model from our own group. It is trained on positive-only literature data
(USPTO-MIT, Jin et al. 2017, filtered to reactions whose blockspace decomposition succeeds in 1 to 4
elementary steps), so it answers the same question as this project: can positive-only literature
data separate HTE successes from failures?

Its README reports on Chemlex ROC-AUC **0.80** and PR-AUC **0.56**. This is above the prototype's
unverified 0.768 (CLAUDE.md §2). The code, checkpoints and data are public under MIT:
<https://github.com/GloriusGroup/tacit> (HEAD `4a03fdc716a921bbe3838dfb589f6c18771d2ed0`, read
2026-11-20) and Zenodo doi:10.5281/zenodo.23669984.

The two numbers are not on the same test as ours:

| | TACIT README | this project (`configs/benchmarks/chemlex.yml`) |
|---|---|---|
| rows | all 11,669 wells, every coupling reagent | HATU reactions only (ADR 003), test side of the `one_unseen` / `both_unseen` splits |
| label | a well is positive at conversion ≥ 20 % | replicates kept only if all are 0 % or all are ≥ 10 %; positive at mean conversion ≥ 20 % |
| unit | well | reaction (replicates combined) |

On 2026-11-20 we also checked whether TACIT's blockspace data could replace our own USPTO and
Pistachio extraction. Both agents said no: there is no yield, year, document or licence field;
stereochemistry is stripped; and USPTO-MIT covers about 33 % of our distinct USPTO reactions
(`scratch/blockspace_v5_20261120/{claude,codex}/memo.md`). That decision stays outside this ADR.
TACIT enters the project only as a model to compare against.

## Decision

1. **TACIT is reported next to our model on the Chemlex test**, in the main results table of the
   paper.
2. **On our rows and our label.** TACIT scores exactly the test reactions our model scores, with
   the label from `configs/benchmarks/chemlex.yml`. Its published 0.80 is quoted separately and
   labelled as the authors' setting (all wells, per-well label). It is never placed in the same
   column as our number.
3. **Pinned and unchanged.** We use the published checkpoint `tacit.pt` from the Zenodo record
   and the scoring script `src/bond_match/score_hte.py` at a pinned commit, without retraining or
   tuning. Before the run we record the commit, the checkpoint sha256 and the exact command in the
   freeze record (ADR 032).
4. **Validation first, test once.**
   - TACIT may be scored on the Chemlex validation side at any time, to check that the adapter
     and the reaction-to-well conversion are right.
   - On the test side it is scored only in the same single frozen read as our model, after our
     model is frozen, so neither number can influence the other.
5. **Separate environment.** TACIT needs Python 3.11 and CUDA 12.4. It runs in its own uv
   environment on Reaction and is not a dependency of `platepu` (CLAUDE.md §5). Our code only
   writes its input (reaction SMILES per test reaction) and reads its scores back.
6. **Overlap is reported.** For Chemlex substrates, we report the overlap by InChIKey with
   USPTO-MIT train (TACIT's training data), at the levels of a single substrate and the pair, next
   to our own leakage report.

## Consequences

- The claim "our model beats a positive-only baseline" must hold against TACIT on the same rows,
  not only against popularity and nearest-neighbour baselines.
- A new adapter writes our Chemlex validation and test reactions into TACIT's `wells.csv` format.
  It is designed in `docs/design/` before it is built and lives in `scripts/`, not in
  `src/platepu/`.
- For BH (JnJ25, ADR 041), TACIT is not required. Whether it is reported there too is decided
  when the BH model reaches its validation read.

## Strongest objection

TACIT's checkpoint may have been chosen with Chemlex in view: the group's cluster holds
checkpoints whose names mention current HTE data. If so, its Chemlex number is optimistic, and
beating it is harder than a fair comparison would require. We accept this because it can only
make our comparison more conservative. We ask the authors which data chose `tacit.pt` and state
their answer in the paper.

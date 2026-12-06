# Fixed-amine supervised acid transfer

> **Not part of the current pipeline.** ADR 054 (2026-12-05) pruned the project to data preparation,
> the spy method and the inventory transfer; the current design is `docs/design/modeling.md`.
> This file is kept as a record of the November 2026 work and is not maintained.

2026-11-11. User approved execution with ChatGPT and Claude. This authorizes
implementation and synthetic verification, not invented laboratory observations.
The selected PAYN pilot and historical decisions remain unchanged. No Chemlex,
HiTEA, raw corpus or other scratch experiment is an input to this workflow.

## Boundary and estimand

Experimental code and tests live in `scratch/acid_transfer_20261111/`; they are
git-ignored, not a new production stage. Inputs are explicit paths; no discovery
or corpus scanning. All generated artifacts must be below a `private/` directory.
Parquet writes use `platepu.io.tables.write_table` with an internal licence.
No new dependency, installation, commit or push is authorized.

The question is predictive transfer to new acids across the same fixed amines
under a frozen assay. Twelve amines times eight acids are not 96 independent
acid-transfer units. PAYN amine nomination remains provisional. Learning from
measured target outcomes is supervised target adaptation, not label-free PU.

## Inputs and proposed frozen choices

Feature Parquet: `acid_key`, `amine_key`, `acid_steric`, `acid_electronic`,
`amine_steric`. Keys use an explicitly named molecular identity policy; flat keys
alone do not establish molecular identity. No label or assay columns are allowed
in features. Every acid has identical acid descriptors across amines; every amine
has an identical amine descriptor across acids. Values must be finite. The feature
table must be a unique, complete Cartesian product with the configured counts.

Outcome Parquet, read only by a separate command after protocol preparation:
`acid_key`, `amine_key`, `success`, `assay_valid`. Every intended cell must remain
present. A valid cell requires binary success; an invalid cell requires null
success. Missing measurements are not chemical failures. The initial safety rule
requires all cells valid; partial-validity analysis is deliberately not implemented.
Resolve invalid assays under the frozen retest policy, or revise/refreeze a protocol
and report the estimand change before fitting. Never drop cells silently.

The supplied YAML is a non-executable template: endpoint, identity, descriptor
definitions, recipe and assay-QC/retest definitions are OPEN. Freeze their actual
definitions and descriptor provenance SHA-256 before preparing a real experiment.
No descriptor extraction or outcome-guided descriptor choice is implemented.

M0 is L2 logistic regression with full amine one-hot columns and an unpenalized
global intercept. M1 adds exactly the two acid descriptors. M2 adds their one
prespecified `acid_steric * amine_steric` interaction. Numeric columns are scaled
on each training fold; the interaction is the product of the scaled constituent
descriptors, not a separately scaled product. C=1, lbfgs, tolerance=1e-8,
max_iter=2000, no class balancing, search, imputation or outcome-selected features.
Convergence warnings abort rather than silently accept an unreliable fit.

## Sequence, outputs and verification

1. `prepare --features ... --config ... --output .../private/run`: validate only
   label-free features, reject OPEN protocol fields, freeze source/dependencies,
   feature and protocol hashes in an exclusive new directory. No outcomes read.
2. `run --prepared ... --outcomes ... --output .../private/development`: verify
   the freeze before reading outcomes; hash and key-join the explicit target table.
   Generate leave-one-acid-out predictions/log loss for all three models and
   leave-two-acids-out, within-fold, pooled within-amine pairwise ranking (half
   credit for ties). No random-cell CV. A single-class training fold is explicitly
   undefined; comparisons must use common defined folds. Do not pool predictions
   from different fitted folds to construct the ranking metric. Full fits are
   parameter artifacts, not independent evidence. Output contains no model winner.
3. `freeze-model --development ... --model M0|M1|M2 --output .../private/frozen`:
   require an explicit human choice; no automatic promotion. Refuse if the full fit
   or any developmental fold is undefined. Hash the frozen parameter artifact.
   An exclusive choice marker in the development directory prevents freezing a
   second model from the same run. Do not copy/refit runs to bypass this guard.
4. `predict --frozen ... --features ... --output .../private/prediction`: require
   new acid identities, exactly the original amines and unchanged amine descriptors.
   Generate all scores before any future outcome command, with feature/model and
   prediction hashes. Prospective acid count equals the frozen configuration.
5. `evaluate --prediction ... --outcomes ... --output .../private/evaluation`:
   verify prediction integrity before opening outcomes; require a complete keyed
   match. Report new-acid log loss, pooled within-amine AUC, and tie-aware expected
   top-k hits against uniform selection with the same k per amine. This is a
   panel-conditional comparison, not an inventory-wide policy enrichment claim.

Private row-level outputs are Parquet; reports and manifests are JSON. Existing
directories are never overwritten. Hashes detect accidental drift, not malicious
rewriting of the entire artifact chain or independently prove temporal preregistration.
Source/dependency changes (including the shared table writer) require a new freeze.
Never deserialize executable models. Timestamps are recorded locally in UTC, not
independently certified. Model choice locking is local, not an external registry;
it cannot stop deliberate copying of runs or post-outcome refitting elsewhere.

## Decision gates and prospective design

Report the entire ladder. Keep the simpler model unless incremental acid-blocked
benefit justifies complexity; the code does not invent a practical-benefit threshold
or select a winner. Report per-acid results and undefined folds. CV and all choices
made using it remain development. Do not use bootstrap intervals over 96 cells as
if they were independent acids. No automated inferential confidence claim is made.

For confirmation, keep the same amines and measure an independent complete panel
of new acids sampled label-free from a declared eligible frame. Freeze identity,
sampling frame/procedure, practical improvement gate and tie handling before
selection/measurement; the template refuses OPEN values for these definitions.
An eight-new-acid follow-up is another pilot, not automatically a powered study.
Randomize positions and balance batches; reference reactions, blanks and technical
repeats sit outside the reaction budget. Lab execution and layout are not implemented.
Common references are needed to distinguish batch drift from chemical shift.

Confirm assay QC before unblinding. Failure, no benefit or insufficient precision
are valid outcomes; never replace the test acids or tune on their results. General
acid-space and new-amine claims remain unsupported. The principal bottleneck is
independent acid coverage, not the number of cross-combinations.

## Synthetic verification command

`.venv/bin/python -m pytest scratch/acid_transfer_20261111/test_workflow.py tests/test_io.py -q`

Tests cover source/input drift, strict schemas, keyed joins, fold leakage, missing
assays, single-class folds, ties, explicit model choice, new-acid/same-amine guards,
prediction tampering and the complete synthetic command chain. Synthetic outcomes
test software only; they are never evidence of chemistry or model utility.

## Running after laboratory inputs are available

Copy the example YAML to an external private experiment directory and replace every
OPEN field with an agreed definition. Supply descriptor values with their frozen
provenance, not placeholder chemistry. The outcome table is separate from features.
The commands below are instructions only; no real-data command has been executed.
Set `ROOT` to a new directory below the experiment's explicit `private/` folder.

```sh
PY=.venv/bin/python
CLI=scratch/acid_transfer_20261111/workflow.py
$PY "$CLI" prepare --features "$ROOT/features.parquet" --config "$ROOT/protocol.yml" --output "$ROOT/prepared"
$PY "$CLI" run --prepared "$ROOT/prepared" --outcomes "$ROOT/outcomes.parquet" --output "$ROOT/development"
```

Review the development report before making the explicit, one-time model choice.
`MODEL` must be the human-chosen `M0`, `M1` or `M2`, not an automatic winner.

```sh
$PY "$CLI" freeze-model --development "$ROOT/development" --model "$MODEL" --output "$ROOT/frozen"
$PY "$CLI" predict --frozen "$ROOT/frozen" --features "$ROOT/new-acid-features.parquet" --output "$ROOT/prediction"
$PY "$CLI" evaluate --prediction "$ROOT/prediction" --outcomes "$ROOT/new-acid-outcomes.parquet" --output "$ROOT/evaluation"
```

Make predictions before measuring/unblinding the independent acid panel. Evaluation
re-runs are deterministic audits of the same frozen predictions, not permission to
change the outcome definition, choose another model or replace unsuccessful acids.

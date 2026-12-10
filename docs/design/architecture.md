# Architecture — the pipeline in general

This page describes the shape of the pipeline: its layers, the contract every step keeps, where each
choice lives, and how it is extended. What each step does in detail, and why, is in `methods.md`.
Numbers are not repeated here; they change with every run and live in the step reports.

## What the pipeline does, and where it ends

It turns literature reactions and a laboratory's bottles into a ranked list of substrate pairs for
one reaction class. The literature gives the positives P: pairs reported to work. The laboratory's
shelf gives the space: every pair its bottles can form. A positive–unlabeled model ranks the pairs of
the space nobody has reported (U) by how much they resemble P.

The pipeline ends at the ranked pairs and two plates per class, one picked by the model and one
drawn at random, and at the one read of the measured plates, fixed and frozen before any well runs.
How many plates are run, in which order and how repeats are combined is decided with the
laboratory, as a separate decision written before the first well.

## Five layers

```
 SOURCES            one adapter per source                        what differs: file formats
   │  ingest
   ▼
 REACTION CORE      rsmi → map → clean                           the same for every source and class
   │                (once per distinct reaction)
   ▼
 CLASS LAYER        classify → standardise → positives (P, reported)   one YAML file per class
   │
   ▼
 SPACE LAYER        library (a shelf) → select (a campaign's limits)   one inventory + one campaign
   │                                                                   file per laboratory
   ▼
 MODEL              features → score → plate                        one YAML file per model set-up
   │
   ▼
 READ               the measured plate, once, against a committed freeze
```

Each layer only reads what the layer above wrote. The code imports in the same direction:
ingest → reactions → classify → standardise → positives / library → features → score, with `io`
below all of them. Nothing reaches back up.

Two rules hold across the layers:

- **The literature is never cut by a laboratory.** A campaign's limits (an excluded element, the
  product mass cap, acid groups the assay cannot take) narrow the space only; P is what the
  literature says, whatever one laboratory can measure.
- **A known pair is never unlabeled.** Every pair reported for the class, positive or not, leaves U
  before the fit, so the model never learns a reported reaction as a non-reaction.

## The contract every step keeps

- **One table in, one table out.** Every step writes `X.parquet`, `X.rejected.parquet` (each lost
  row with its reason) and `X.report.json` (rows in, rows out, rejected by reason, the git commit,
  the code hash, the sha256 of every config it read, the package versions). Stage S, the plate and
  the plate read check the hashes their inputs' reports recorded before they read them.
- **One command per step** (`scripts/<step>.py`), paths from arguments or the untracked local paths
  file, never from code. There is no driver script: a run is the sequence of commands in the
  README.
- **Identity by key, not by string.** A molecule is its InChIKey (with and without stereo), a
  reaction its canonical hash, a pair its two keys. Every molecule, from literature or shelf, goes
  through the same standardisation, so the same molecule has the same key on both sides.
- **Provenance travels with every row:** source, source ID, licence, the original string. Any number
  traces back to its records.
- **Errors are reasons, not crashes or silence.** A row that fails is kept in the rejected table with
  why; input outside the cases the data has stops the step.

## Where each choice lives

| choice | file | read by |
|---|---|---|
| what a reaction class is: roles, leaving atoms, the product check, what makes a positive, the recipe families | `configs/classes/<class>.yml` | classify, standardise, positives, library, select, features, score |
| how a molecule is standardised | `configs/standardise.yml` | standardise, positives, library |
| how a reaction is cleaned | `configs/clean.yml` | clean |
| what one laboratory can run and measure (excluded elements and compounds, acid groups, mass cap) | `configs/campaigns/<campaign>.yml` | select, score |
| how a substrate is described (fingerprint, distance from the reacting atom per class) | `configs/features.yml` | features, score |
| how the model is fitted (which recipe's positives, size bins, folds, seed) | `configs/models/<set-up>.yml` | score, plate |
| the plate's shape and the seed of the random plate | `configs/plate.yml` | plate |
| what counts as a hit | `configs/plate_read.yml` | the plate read |

Code reads these files and refuses any key it does not read, so a typo or a forgotten setting stops
the run instead of being ignored. The code holds no chemistry choice of its own.

## Extending it

| to add | what changes | what does not |
|---|---|---|
| a literature source | one adapter in `ingest/` and its name in `scripts/ingest.py` | every later step |
| a reaction class (a two-substrate coupling) | one file in `configs/classes/`, its distance in `configs/features.yml`, and a model set-up for the plate's recipe | the code |
| a laboratory or a campaign | its inventory export, and optionally one file in `configs/campaigns/` | the code and the literature side |
| a model set-up | one file in `configs/models/` | the code |

Every class is a two-substrate coupling with one bond formed between the two reacting atoms, because
a plate is a matrix of role-A bottles against role-B bottles. A reaction that does not fit that
shape is outside the pipeline.

## Where it runs

Development and tests run on small samples on a laptop. The full corpora run on a compute cluster:
the reaction core and the class layer as array jobs over parts of one shared table of distinct
reactions, the later steps as single jobs. Code is written and committed in one place and copied
one way to the cluster; every report carries a hash of the code that made it, so a report written
there can be matched to a commit.

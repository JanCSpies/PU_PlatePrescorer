# PU_PlatePrescorer

Glorius group, University of Münster — Jan Christopher Spies, Luka Praprotnik Čurič.

This code helps a chemist choose which substrate pairs to put on a high-throughput experimentation
(HTE) plate. It learns from reactions the literature reports as working (the positives, P) and from
every pair a laboratory's own shelf could make (the unlabeled pairs, U); this is
positive–unlabeled (PU) learning. A gradient-boosted model ranks the unlabeled pairs, and the plate
step picks a 96-well plate (8 role-A × 12 role-B bottles) from that ranking, beside a plate drawn
at random. The two plates are run, and a read fixed before any well runs compares their hit rates.
Two reaction classes are built: amide coupling (acid + amine) and Buchwald–Hartwig amination (aryl
halide + amine).

How each step works, and why, is in `docs/design/methods.md`; the shape of the pipeline is in
`docs/design/architecture.md`.

## Install

```bash
uv sync          # Python 3.13; installs the package and the development tools
uv run pytest
```

`uv sync` covers every step except atom mapping. Atom mapping runs RXNMapper 0.4.3 in its own
Python 3.12 environment (torch, transformers, `setuptools<81`, and rxnutils installed without its
dependencies), because its dependencies do not fit this one. Copy `configs/paths/example.yml` to
`configs/paths/local.yml` and fill in your output root, that environment's Python and the mapping
batch size; the copy stays on your machine.

## Running the pipeline

Each step is one command; `ROOT` is the output folder, outside the repository, and must match the
`root` of your paths file. Every script prints its arguments with `--help`. The steps that take
`--task N` run once per part (on a cluster as an array job; see the `.slurm` files) and are then
confirmed with `--check`.

```bash
# 1. Literature files -> standardised reactions, once per corpus
uv run python scripts/journals_manifest.py OUT FOLDER [FOLDER ...]    # journals only: list the files
uv run python scripts/ingest.py SOURCE INPUT ROOT                      # once per source
uv run python scripts/rsmi.py SOURCE ROOT [--workers N]                # once per source
uv run python scripts/map_missing.py SOURCE [SOURCE ...] --paths configs/paths/local.yml
uv run python scripts/map_shard.py SHARD --paths configs/paths/local.yml        # once per shard
uv run python scripts/mapped.py --reactions SOURCE [SOURCE ...] --paths configs/paths/local.yml
uv run python scripts/clean.py --reactions ROOT --task I [--rows 100000]        # every part
uv run python scripts/clean.py --reactions ROOT --check
uv run python scripts/classify.py --reactions ROOT --task I                     # every part
uv run python scripts/classify.py --reactions ROOT --check
uv run python scripts/standardise.py --reactions ROOT --task I                  # every part
uv run python scripts/standardise.py --reactions ROOT --check

# 2. Positives and reported pairs, once per class
uv run python scripts/positives.py CLASS ROOT \
    --sources orderly uspto_grants uspto_applications choriso pistachio journals [--retired SOURCE ...]

# 3. A laboratory's shelf -> ranked pairs -> plates, once per class and shelf
uv run python scripts/library.py CLASS INVENTORY.xlsx ROOT --space library
uv run python scripts/select_space.py CLASS ROOT --campaign configs/campaigns/amide_gc.yml
uv run python scripts/features.py CLASS ROOT --space amide_gc
uv run python scripts/score.py CLASS ROOT --space amide_gc \
    --config configs/models/pu_hgb_hatu.yml --campaign configs/campaigns/amide_gc.yml
uv run python scripts/plate.py CLASS ROOT --space amide_gc --config configs/models/pu_hgb_hatu.yml

# 4. The read of a measured plate, once, from the frozen commit
uv run python scripts/plate_read.py CLASS ROOT --space amide_gc \
    --config configs/models/pu_hgb_hatu.yml --outcomes OUTCOMES.parquet --freeze FREEZE.yml
```

`CLASS` is `amide_coupling` or `buchwald_hartwig`. The amide steps use `amide_gc.yml` and
`pu_hgb_hatu.yml` as shown; Buchwald–Hartwig uses `bh_gc.yml` and `pu_hgb_xantphos.yml`.

- **Sources.** `--sources` lists every literature source the run reads. A source that the mapping
  step read but this run leaves out must be named with `--retired`: its reactions are then dropped
  and counted, never lost silently.
- **Spaces and campaigns.** `library.py` turns an inventory export into a space named by
  `--space`. `select_space.py` applies a campaign file (elements, excluded compounds, acid groups a
  product may not keep, the product mass cap) and writes a new space named after the campaign
  file; F, S and the plate then use that name, and `score.py` needs the same `--campaign` to apply
  the mass cap to each pair. A bottle missing from the shelf goes into the campaign's
  `excluded_compounds` with a reason, and the steps from `select_space.py` on are run again.
- **The freeze.** Before any well runs, write a YAML file with exactly three keys and commit it:
  `readout_config_digest` (`platepu.io.config_digest` of `configs/plate_read.yml`), `code_sha256`
  (`platepu.io.code_sha256()`) and `plates`, mapping `CLASS/SPACE/STEM` to the
  `platepu.io.sha256` of each plate table. `plate_read.py` refuses any other plate, readout
  config or code, and reads each plate once.
- **Outcomes** are one Parquet row per pair run: `key_a_stereo`, `key_b_stereo`, `status`
  (`measured` or `failed_assay`), `product_confirmed` (true or false) and `yield_pct` (0 to 100).

## Repository layout

| Path | What |
|---|---|
| `src/platepu/` | the package, one subpackage per stage: `ingest/`, `reactions/` (reaction strings, mapping, cleaning), `classify/`, `standardise/`, `positives/`, `library/` (spaces, the select step, the built product), `features/`, `score/` (fit, plate, plate read); `io/` writes tables and reports and checks config keys |
| `scripts/` | one entry point per step; `.slurm` files for the cluster array jobs |
| `tests/` | tests for every module; `tests/data/` holds small hand-checked fixtures from open sources |
| `configs/classes/` | one file per reaction class: roles, leaving atoms, product check, positives rule, condition families |
| `configs/campaigns/` | one file per campaign: what a laboratory can run and measure |
| `configs/models/` | the model configs, one per plated recipe (`pu_hgb_hatu.yml`, `pu_hgb_xantphos.yml`) |
| `configs/plate.yml`, `configs/plate_read.yml` | the plate's shape and seed; what counts as a hit |
| `configs/clean.yml`, `configs/standardise.yml`, `configs/features.yml` | reaction clean-up, molecule standardisation, fingerprint settings |
| `configs/paths/example.yml` | the template for a machine's paths file |
| `docs/design/` | `methods.md` (every step, its rule and its check) and `architecture.md` (the shape of the pipeline) |

## Licence and data

The code is MIT (see `LICENSE`). No data file is in this repository, only the code that rebuilds
the tables. Each data source keeps its own terms, and every row carries a `licence` label that
records where it came from. The open sources are USPTO (CC0), ORD/ORDerly and CHORISO. Pistachio is
a licensed database: anyone with a licence can read it with the adapter here, and tables derived
from it are not redistributed. The journal extraction is internal to our group and not yet
publicly released, so tables derived from it are not redistributed either.

## Acknowledgement

The project grew out of a shared Glorius-group working tree, with foundational work by Florian
Boser.

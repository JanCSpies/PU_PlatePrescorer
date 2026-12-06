# PU_PlatePrescorer

Pre-scoring HTE plates from literature reaction data via Positive-Unlabeled learning.
Glorius group, University of Münster — Jan Christopher Spies, Luka Praprotnik Čurič.

## Status
The first, AI-assisted prototype is archived as tag `v0-prototype`; its results are unverified
and none of its code is used. This repository is the rebuild. Built and tested: literature to
positives (stages 1 to 7a), and from a laboratory's substrates to three plates (space, features,
the spy PU model, the plate step). The plan is `docs/design/rebuild.md`; everything after the
positives is described in `docs/design/modeling.md`.

## Run order
Each stage is one command; `ROOT` is the output folder, outside the repository.

```bash
# Part 1, once per corpus: literature -> positives
uv run python scripts/ingest.py SOURCE FILE ROOT
uv run python scripts/rsmi.py SOURCE ROOT
uv run python scripts/mapped.py --reactions SOURCE... --paths configs/paths/local.yml
uv run python scripts/clean.py --reactions ROOT --task N        # then --check
uv run python scripts/classify.py --reactions ROOT --task N     # then --check
uv run python scripts/standardise.py --reactions ROOT --task N  # then --check
uv run python scripts/positives.py CLASS ROOT --sources SOURCE...

# Part 2, once per laboratory: substrates -> plates
uv run python scripts/library.py CLASS INVENTORY.xlsx ROOT --space NAME   # amide: add --test chemlex
uv run python scripts/features.py CLASS ROOT --space NAME
uv run python scripts/score.py CLASS ROOT --space NAME --config configs/models/pu_spy.yml
uv run python scripts/plate.py CLASS ROOT --space NAME --config configs/models/pu_spy.yml
```

Every script prints its exact arguments with `--help`. A new reaction class is a new file in
`configs/classes/`; a new laboratory is a new space.

To read or run the prototype without touching this checkout:

```bash
git worktree add ../PU_v0 v0-prototype
```

## Setup

```bash
uv sync
uv run pytest
```

`uv sync` installs the package and the dev tools (pytest, ruff, mypy).

## Layout
| Path | What |
|---|---|
| `src/platepu/` | the package, one subpackage per stage |
| `tests/` | tests for every module |
| `docs/design/` | rebuild plan and stage designs |
| `docs/decisions/` | decision records (ADRs), one file per decision |
| `configs/` | chemistry and pipeline choices (YAML), e.g. the rxnutils pipeline |
| `scripts/` | thin entry points and exploration scripts |
| `LAB_JOURNAL.md` | append-only lab notebook |

Rows are added here as new folders appear.

## Licence
Code: MIT (see LICENSE). Datasets carry their own terms; Pistachio-derived data is
never committed.

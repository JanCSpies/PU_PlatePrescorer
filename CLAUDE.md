# CLAUDE.md — PU_PlatePrescorer

> Project rules only, loaded into every session; preferences go in `~/.claude/CLAUDE.md`. Keep this short, true, under 200 lines.

**Engineering agreement:** read `.agents/skills/project-engineering/SKILL.md` for all engineering
work; its 13 November 2026 rules supersede older preferences, not scientific/privacy/data rules.

## 1. Project
**PU_PlatePrescorer** — Jan Christopher Spies and Luka Praprotnik Čurič, Glorius group,
Organisch-Chemisches Institut, University of Münster. Target: a full paper in JACS or higher.

**Thesis.** Positive-Unlabeled learning on **real literature reactions** plus a **virtual
(enumerated) unlabeled substrate space** pre-scores an HTE substrate matrix well enough to **raise
the plate hit rate** — including for reaction classes with **no existing HTE dataset**.

**Prior group work.** PAYN — *"Positivity is All You Need"*, J. Am. Chem. Soc. 2026, 148,
15066–15075, doi:[10.1021/jacs.6c00127](https://doi.org/10.1021/jacs.6c00127), code
<https://github.com/GloriusGroup/PAYN> — used **synthetic** P and U carved from HTE sets. TACIT —
feasibility from positive-only data (under revision). This project uses real literature positives,
a virtual U and real reporting bias, and validates **prospectively**.

**Validation:** validation split → held-out public HTE test, touched once (Chemlex; JnJ25 of bh-hte-ood, ADR 041) →
**prospective plate, model-picked vs random**, model and scores frozen and committed before any
well is run.

## 2. Status and branches
- The AI-assisted prototype is archived as tag **`v0-prototype`** (commit `4dd8481`). Its results,
  including the Chemlex 0.768 ROC-AUC, are **unverified targets** to reproduce or explain.
- **Never copy code from `v0-prototype`.** Read it for ideas only:
  `git worktree add ../PU_v0 v0-prototype`.
- `main` = archived prototype line. **`luka/rebuild-clean-slate` = rebuild base** (PR #1). All
  rebuild work stays on this branch, with no new branches, until it is merged; never on `main`.
- **Commit only when Luka asks**, at the end of a piece of work, never automatically after each step.
  Never push without asking.
- Plan: `docs/design/rebuild.md`. **A stage is built only after that file describes it** (inputs,
  outputs, tools, verification).

## 3. Commands
    uv sync                     # install (Python 3.13; uv only, never bare pip)
    uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest   # before every commit

Dev data (open, 2,000-row samples): `~/University/Phd/Dataset/Datasets/samples_2k/`. The Pistachio
sample is licensed and lives apart in `samples_2k/private/`. Full corpora: cluster,
`/mnt/datasets/`. Paths come from config or arguments, never hard-coded.
Raw held-out sets (read-only): `~/University/Phd/Dataset/Datasets/raw/` (e.g. `raw/Chemlex/`).
Outputs of a step: `~/University/Phd/Dataset/Datasets/derived/<step-name>/`, outside the repo.

## 4. Keep the repository clean
The prototype became unreadable through leftover files. These rules prevent it.

- **Only these are tracked:** `src/`, `tests/` (with small open fixtures in `tests/data/`),
  `configs/`, `scripts/`, `docs/`, `pyproject.toml`, `uv.lock`, `.python-version`, `README.md`,
  `CLAUDE.md`, `AGENTS.md`, `.agents/skills/`, `.claude/skills/`, `LAB_JOURNAL.md`, `LICENSE`, `.gitignore`. Anything else needs agreement first.
- **Never commit** data (`*.csv`, `*.parquet`, `*.tsv`, `*.smi`), run outputs, images, logs,
  notebooks, model files, caches, `.venv/`, `scratch/` or `private/`. Run outputs go outside the
  repo or into a git-ignored folder.
- **Experiments live in `scratch/`** (git-ignored). Code moves into `src/`
  only when it is reused, tested and understood; then the scratch copy is deleted.
- **No new top-level folder or file without agreement.** When one is added, update §10 in the same
  commit.
- **Stage files by name:** `git add path/to/file`. Never `git add .` or `git add -A`.
- **Before every commit:** run `git status` and `git diff --staged`; every changed file must belong
  to this task. Unrelated changes (formatting sweeps, renames) get their own commit.
- **Delete, don't keep:** no `_old`, `_v2`, `_final`, `backup`, `test2` files, no commented-out
  code. Git keeps the history.
- **Focused commits** with prefixes: `feat`, `fix`, `test`, `docs`, `chore`, `refactor`; when
  asked to commit, split the work into one-topic commits.

## 5. Keep the code simple (no spaghetti)

- **Stages talk through tables, not through each other.** Each stage reads one table and writes
  one table. Imports go one way only: ingest → reactions → classify → standardise → positives /
  benchmarks / library → features → score → evaluate, with `io` below all. A module never imports from a later stage; no circular
  imports.
- **Separate I/O from chemistry.** Reading and writing files happens at the edges (adapters,
  scripts). Chemistry functions take values and return values; they never open files or read
  globals. That makes them testable.
- **Classes, explicit interfaces and encapsulation.** Share functions or use shallow inheritance;
  prefer composition over artificial hierarchies, pure chemistry, and orchestration ≤50 lines.
- **Small units:** functions about 40 lines, at most 5 parameters, nesting at most 3 levels;
  modules under about 300 lines. Ruff enforces complexity (`max-complexity = 10`).
- **No duplicated logic.** Chemistry logic (parsing, standardising, keys) exists in exactly one
  function; everything else calls it.
- **No hidden state:** no mutable module-level variables, no global config. Settings are passed in.
- **Names say the chemistry:** `reactant_smiles`, `agent_smiles`, `product_mol`, `n_rejected` —
  never `r`, `a`, `tmp`, `df2`. SMILES strings end in `_smiles`, RDKit molecules in `_mol`.
- **Explicit over clever:** no metaprogramming, no deep inheritance, no comprehension that needs a
  second read. If it is hard to explain, rewrite it.
- **Errors never pass silently:** no bare `except`; catch the specific exception and record why
  the row was rejected.
- Full type hints; Google-style docstrings that say *why*. `logging` in `src/`, never `print`.
- **Ask before adding a dependency.** Prefer RDKit, pandas, pyarrow and what `pyproject.toml`
  already has; test a new library on our hard cases first. Agreed: rxnutils (ADR 001),
  scikit-learn (ADR 006), openpyxl (the Chemlex workbook), pyyaml. Anything else is asked first.
- Tables are pandas/pyarrow; data files Parquet, config YAML. No custom formats.

## 6. Cheminformatics workflow

- **Never trust a raw SMILES.** Every molecule goes parse → sanitise → standardise → canonicalise
  through one function. `Chem.MolFromSmiles` returning `None` is a rejected row with a reason.
  No `sanitize=False` without a written reason.
- **Keep the raw next to the processed:** every row keeps source, source ID, licence and the
  original string, so any result traces back to its record.
- **Identity by key, not string:** molecules by canonical SMILES + InChIKey, reactions by a
  canonical reaction key. Deduplicate across sources before counting anything.
- **Every stage reports** rows in, rows out, rows rejected by reason, and saves the rejected rows.
- **Look at the chemistry:** when a step changes molecules, save a grid image of about 20 changed
  examples (before → after) for a human to check. Numbers alone do not verify chemistry.
- **Chemistry choices live in config** (`configs/*.yml`): reaction classes, condition families,
  salt rules, the definition of a positive. Code reads them; it does not hard-code them.
- **One standardisation for P, U and TEST;** every row carries `std_version`.
- **No leakage:** evaluation sets never enter training; check overlap by InChIKey and report it.
  Evaluation splits keep test substrates unseen.
- **Samples first:** develop on `samples_2k/`; run full corpora only after the sample run is checked.

## 7. Tests

- **Tests first, then code.** Every module in `src/` has tests in `tests/`.
- Chemistry tests are named after the case: `test_naoh_covalent_equals_ionic`,
  `test_k2co3_differs_from_cs2co3`, `test_orderly_row_without_temperature`.
- Fixtures are a few hand-checked rows from **open** sources only, small (under about 100 KB).
- **Nothing merges that its author cannot explain line by line.**

## 8. Working agreement

- Changes reach `main` only through a reviewed pull request (now PR #1, see §2).
- **Check the numbers before writing code.** Before code is written for a set of reactions, count
  them in the real data (rows, cases, edge cases) and agree on the rule from those counts. The code
  then implements the agreed rule and nothing more.
- **As little code as possible, as robust as possible.** Prefer the simplest version that handles
  the cases actually present in the data; fail loudly (a clear error) on input outside them instead
  of guessing. No option, branch or helper for a case the data does not have.
- `LAB_JOURNAL.md` is append-only: new dated entry at the top, written in the first person (context → done →
  result → interpretation → next). Never rewrite an old entry.
- Decisions: `docs/decisions/NNN-title.md`; accepted ones are superseded, never rewritten.
- Literature notes: one file per paper in `docs/literature/notes/`.
- Negative results are recorded. Never tune on TEST.
- Reproducibility: raw data immutable; derived data regenerated by scripts with a provenance
  record; fixed seeds; no secrets.
- Personal Claude memory is not shared; anything a collaborator needs goes in this repo.

## 9. Data and licences

- Raw HTE sets (Chemlex, bh-hte-ood) and literature corpora are **never committed**; read in place.
- Open: ORD, ORDerly, USPTO, CHORISO, CJHIF, NiCOlit (MIT).
- **Chemlex is CC BY-NC-ND 4.0** (its authors' licence): free to use; no row of it or table derived
  from it goes into git or a fixture; at publication we ship the code that rebuilds them.
- **No private tier (ADR 040, 2026-11-17):** every source is free to use and publish — Pistachio,
  the SI-gma journals, USPTO, CHORISO, ORDerly, the inventory, Chemlex. `io.write_table` refuses no
  licence; rows keep a `licence` label for provenance and `io.strictest_licence` is the one place the
  merge rule lives. The `private/` folders stay as plain paths (frozen outputs read them). Data files
  are still never committed (§4); published data goes to a data archive, not git.
- **A freeze hashes bytes, stays outside the repo and may walk the test split;** `table_digest` reads rows and never runs there (ADR 032).
- The paper's code is published from a fresh repository without the prototype history (ADR 005);
  everything it ships is reproducible from the sources above.

## 10. Layout (only what exists — update in the same commit when it changes)

    src/platepu/      package, one subpackage per stage: ingest/, reactions/ (smiles, mapping, clean),
                      classify/, standardise/, positives/, benchmarks/, library/, features/, score/,
                      evaluate/ (stage E, the only stage that reads a validation label);
                      io/ writes outputs (tables, paths, report) and records freezes (manifest, digest)
    tests/            tests for every module
    docs/design/      rebuild plan and stage designs; rebuild.md holds the target layout
    docs/decisions/   decision records (ADRs), NNN-title.md
    docs/literature/notes/  one note per paper (agent summaries say so in their header)
    configs/          chemistry and pipeline choices (YAML), e.g. the rxnutils pipeline
    scripts/          thin entry points per stage, and exploration scripts until replaced;
                      counts/ holds the count scripts publication depends on (ADR 011);
                      hooks/pre-commit refuses data paths, installed by hand per clone (ADR 032)
    LAB_JOURNAL.md    lab notebook (append-only)
    .claude/agents/   subagent definitions (§11); .claude/settings.json holds the permission rules
    AGENTS.md         Codex entry point; .agents/skills/ holds skills; .claude/skills/ links to them

## 11. Agents (`.claude/agents/`)

The main session plans, implements and talks to Luka. Roles below have bounded writes, not ten
mandatory launches. **No agent pushes, installs, or writes to GitHub.** The skill caps review at
three rounds and security auditing at two subagents total.

| agent | when | may write |
|---|---|---|
| `repo-scout` | a change touches >1 module; "where / how does X" | nothing |
| `stage-architect` | a stage, adapter, class, model step or dependency `docs/design/*.md` lacks | nothing |
| `data-counter` | before coding any rule, filter, SMARTS, family or threshold | `scratch/` |
| `chem-verifier` | before code: failing tests; after code: the four gates + grid image | `tests/` |
| `pr-reviewer` | after GREEN, before guardian; or "review PR N" | nothing |
| `architecture-reviewer` | before a stage PR is ready; new subpackage; module near 300 lines | nothing |
| `data-guardian` | before every commit; any change to `io/`, `.gitignore`, `scripts/hooks/`, paths, adapters, splits | nothing (PASS/BLOCK) |
| `journal-scribe` | end of a piece of work; decision; paper read; file or folder added | `LAB_JOURNAL.md` (prepend), `docs/`, §10 |
| `git-curator` | only when Luka says "commit" or asks for a PR body | `git add <path>`, `git commit`, `scratch/pr_body.md` |
| `repo-steward` | before a PR is marked ready; "audit the repo" | `scratch/github/` |

**Order for a piece of work:** scout → counter → architect (if the design is missing) → Luka agrees
the rule → verifier writes tests → main session writes code → verifier runs the gates → pr-reviewer →
guardian → scribe → git-curator (on Luka's word) → repo-steward before "ready". A guardian BLOCK or a
reviewer BLOCKER stops the commit. Agents never read the Chemlex test side, nor bh-hte-ood beyond its structure (ADR 041).

**Provenance.** Split from a shared Glorius-group working tree; foundational commits by
**Florian Boser** remain attributed in `git log`.

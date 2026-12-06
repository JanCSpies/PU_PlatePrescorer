# Rebuild plan — one pipeline for every source and reaction class

Status: live plan · written 2026-10-01 · restructured 2026-10-09 (ADR 002) · stages 1 to 7 and the plate step built by 2026-12-06

## Goal

Turn any literature reaction file into positives `P`: pairs of substrates per reaction class × condition
family, every molecule in one consistent form, deduplicated across sources, with provenance. The one
HTE set left is Chemlex (the amide test set, ADR 046); it goes through the same stages and becomes benchmark
labels, never training data. Buchwald-Hartwig has no test set since 2026-12-05 (Stage 7b says why).
The model side (unlabeled space `U`, features, models, plate design) starts from these tables.

## Principles

- **Only the adapter depends on the source.** Everything after ingest is the same code for every source
  (ADR 002). A new source = one adapter; a new reaction class = one YAML file.
- **Every class is a two-substrate coupling** (an HTE plate is a matrix A × B): role A + role B →
  product, with one bond formed between the two reacting atoms.
- **Stages talk through tables** (CLAUDE.md §5). Each stage reads one parquet table and writes
  `X.parquet`, `X.rejected.parquet` (with a reason per row) and `X.report.json` (rows in/out, rejects
  by reason, git commit, sha256 of each config, input size and time, rxnutils/RDKit/rxnmapper versions).
- **rxnutils is the reaction layer** (ADR 001), **RXNMapper maps everything** (ADR 002); our code only
  fills the gaps.
- **No private tier (ADR 040, 2026-11-17).** Every source is free to use and publish; `licence`
  is a provenance label and `io.write_table` refuses nothing. The existing `private/` folders stay
  as plain paths (`io.source_dir`), because frozen outputs read them. Data files are never committed.
- **Benchmarks are never filtered** for mapping quality; their mapping checks are recorded only.

## Stages

```
1 ingest       adapter (source-specific) → 1_records          record_id = "source:source_id"
2 rsmi         canonical unmapped "all molecules>>products" + hash → 2_rsmi
─ map          global: hashes missing from the cache → shards → RXNMapper (GPU) → cache
3 mapped       join with the cache; failure = confidence 0 or no atom map → 3_mapped
4 clean        rxnutils pipeline (configs/clean.yml) → 4_clean
5 classify     class YAMLs: formed bond → two substrates → roles; records dynamic bonds → 5_classified
6 standardise  molecules, keys, condition key from the reagent side → 6_standardised
7 outputs      positives (filters, families, dedup across sources, leakage counts)
               benchmark labels (Chemlex only, since 2026-12-05)
─ space        a laboratory's substrates as one table: from an inventory, or from a benchmark's structures
F features     one fingerprint and the size per substrate of P and of the space
S score        the spy method ranks the space's unlabeled pairs (docs/design/modeling.md, ADR 063)
```

**Sources today (2026-12-05).** Adapters on disk, `ADAPTERS` in `scripts/ingest.py`: `orderly`,
`uspto_grants`, `uspto_applications`, `choriso`, `pistachio`, and `chemlex` for the test set. The
journals lane (`ingest/journals.py`, `ingest/resolved.py`, `scripts/journals_manifest.py`) is gone,
and so are the adapters of the two retired HTE sets (`bh_hte`, `aichemeco`). The open
sources are ORD/ORDerly, USPTO, CHORISO, CJHIF and NiCOlit, and the licensed one is Pistachio
(CLAUDE.md §9). CJHIF and NiCOlit have no adapter on disk yet; I do not describe them as built.

| stage | code | config | output (under `derived/<source>/`) |
|---|---|---|---|
| 1 ingest | `ingest/<source>.py`, `scripts/ingest.py` | — | `1_records` |
| 2 rsmi | `reactions/smiles.py`, `scripts/rsmi.py` | — | `2_rsmi` |
| map | `reactions/mapping.py`, `scripts/map_shard.py` | `paths/<machine>.yml` | `derived/cache/rxnmapper-<version>/part-*.parquet` |
| 3 mapped | `reactions/mapping.py`, `scripts/mapped.py` | — | `3_mapped` |
| 4 clean | rxnutils, `scripts/clean.py` | `clean.yml` | `4_clean` |
| 5 classify | `classify/engine.py`, `scripts/classify.py` | `classes/<class>.yml` | `5_classified` |
| 6 standardise | `standardise/molecule.py`, `scripts/standardise.py` | `standardise.yml` | `6_standardised` |
| 7 positives | `positives/build.py`, `scripts/positives.py` | `classes/<class>.yml` | `derived/positives/<class>/` |
| 7 benchmark | `benchmarks/labels.py`, `scripts/benchmark.py` (Chemlex only) | `benchmarks/chemlex.yml` | `derived/private/benchmarks/<name>/` (ADR 009), and its structures as a space |
| space | `library/inventory.py`, `library/pairs.py`, `scripts/library.py --space NAME` | `classes/<class>.yml`, `standardise.yml` | `derived/private/spaces/<class>/<space>.parquet` |
| F features | `features/`, `scripts/features.py --space NAME` | `features.yml` | `derived/private/features/<class>/<space>.parquet` |
| S score | `score/`, `scripts/score.py --space NAME --config …` | `models/pu_spy*.yml` | `derived/private/scores/<class>/<space>/<stem>.parquet` |

Everything after stage 7 is described in `docs/design/modeling.md`, in its first section. A
**space** is the unit that makes the method portable: a second inventory or a new reaction class is
a new table under `private/spaces/`, and no stage changes (ADR 063).

There is no driver script: each stage is its own command (`scripts/<stage>.py`, and the `.slurm`
files for mapping, cleaning, classifying and standardising on the cluster). Paths come from arguments or
`configs/paths/{local,cluster}.yml` (data roots, output root, RXNMapper interpreter); never from code.

## Stage 1 — ingest

**`ReactionRecord`** (frozen dataclass, `src/platepu/ingest/record.py`):

| field | type | meaning |
|---|---|---|
| `source` | str | file name key, e.g. `"orderly"` |
| `source_id` | str | ID in that file (ORD id, patent:paragraph, row number) |
| `licence` | str | `"open"`, `"noncommercial"` (Chemlex, ADR 009), `"licensed"` (Pistachio) or `"internal"` (the inventory, ADR 004) |
| `reactants` | tuple[str, ...] | SMILES as given by the source |
| `agents` | tuple[str, ...] | catalysts and reagents as given (empty if the source pools them) |
| `solvents` | tuple[str, ...] | solvents as given (empty if the source does not separate them, e.g. USPTO) |
| `products` | tuple[str, ...] | SMILES as given |
| `source_rxn` | str \| None | the source's own (mapped) reaction string, kept for checks only (was `mapped_rxn`; ADR 002) |
| `temperature_c` | float \| None | |
| `reaction_time_h` | float \| None | reaction time in hours |
| `yield_pct` | float \| None | as given, may be above 100 |
| `yield_kind` | str \| None | what `yield_pct` measures: `"isolated"` (literature; assumed, patents sometimes report HPLC or crude yields), `"isolated_calculated"` (a literature yield the source computed from masses, USPTO `CalculatedYield`, Pistachio `derived`; same scale as `"isolated"`, kept apart so the share stays visible; 2026-11-17), `"lcms_uv_ratio"` (HTE conversion from LC-MS UV peak areas), or `None` when there is no number. A label only: literature and HTE kinds are never put on one scale |
| `year` | int \| None | year of the record's date (for patents: grant year, not experiment year) |
| `source_document` | str \| None | the source's own grouping of records, kept to split by time or document: ORDerly's `extracted_from_file` (an ORD dataset file; one grant year each, a time block of the patent corpus, not a patent; counted 2026-10-20: 489 values, median 707 reactions). `None` for Chemlex. ADR 006, item 4 |

`record_id = "source:source_id"` is the key through every later table. `records_to_table` /
`table_from_records` convert records to parquet with an explicit schema (tuples → `list<string>`,
missing → null), tested by a round trip.

Rules: missing values are `None`, never `""`, `"empty"` or `"nan"`. The adapter does **no chemistry**:
it only reads and reshapes. A row it cannot read becomes a rejected row with a reason. Source role
columns (`agents`, `solvents`) are kept for comparison only: roles used downstream come from the mapping
(ADR 002). Every adapter has the signature `read_x(path) -> (records, rejected)`; the `ADAPTERS` dict
lives in `scripts/`, not in the package.

**ORDerly specifics** (decided 2026-10-01, from the 2,000-row sample):
- `source_id` = the ORDerly row `index` as a string (unique in the sample; check on the full file).
- `solvents` = `solvent_000/001`; `agents` = `agent_000`–`agent_002`, as given, even when wrong (Et₃N
  listed as solvent, work-up NaHCO₃/EtOAc listed as agent/solvent).
- Salts arrive split into ions, each ion listed once (Na₂CO₃ → `O=C([O-])[O-]` + one `[Na+]`;
  ammonium acetate → `[NH4+]` as reactant, acetate as agent). The full stoichiometry is still in
  `source_rxn` (`rxn_str`).
- `year` = `grant_date.year`. `date_of_experiment` is empty in all sample rows, and the month in
  `grant_date` is garbled (stored in the minutes field), so only the year is used.
- `yield_000` above 100 % (80 of 2,000 rows) is kept as given; a later stage filters it and reports
  the reason.
- `reaction_time_h` = `rxn_time`, as given. ORDerly uses conventions here too ("room temperature" →
  25 °C, "overnight" → 8 h) and misses some times stated in the procedure (row 167959: "for 3 hours",
  `rxn_time` empty). Atmosphere (N₂, Ar) is not captured.
- Verified by 5 hand-checked rows in `tests/data/orderly_5rows.parquet`.

**Chemlex specifics** (benchmark; Zhong et al., *Nat. Commun.* 2025, 16:4522): 11,669 measured
acid–amine couplings in DMF, failures included; read in place from
`Datasets/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx` (one sheet).
- `load_chemlex(path)` reads the sheet (0-based row index = `source_id`); `records_from_table(table)`
  and `splits_from_table(table)` are pure, so tests run on a fixture with the original row index.
- `reactants=(Acid, Amine)`, `agents` = `Reagents` split on `"."`, `solvents=(Solvent,)`,
  `products=(Products,)`, `yield_pct` = `Conversion`, `yield_kind="lcms_uv_ratio"`; no source mapping,
  temperature, time or year. Both HATU drawings and PyBrOP's mis-charged `F[P+](F)(F)(F)(F)F` stay as
  written.
- Checked 2026-10-09: no missing value in any column except `Stratified_Split_Both_Unseen` (4,475),
  conversion always 0–100, no multi-fragment acid, amine or product, so no rejected rows: a missing
  value or a conversion outside 0–100 raises `ValueError`. The 116 exact duplicate rows are all 0 %
  conversion: replicates that both gave nothing.
- **Splits** live in a side table keyed by `source_id` (`random`, `one_unseen`, `both_unseen`; values
  `"train"`, `"test"` or `None`). The random split puts replicates of one reaction on both sides in 212
  of 505 replicate groups (221 HATU reactions); both stratified splits never do. Results are reported
  on the both-unseen split.
- Verified by 6 hand-written rows in Chemlex's layout, `tests/data/chemlex_like_6rows.parquet`
  (2026-10-20; they replace 6 rows cut from the real file, so no Chemlex data is in the repository).

Checked 2026-10-09: 625 k ORDerly records build and write in 9.8 s, so adapters read whole files
(Pistachio, 7.2 M, about 2 min).

**Retired 2026-12-05: row 4 (`journals`) of the table below and the `journals` bullet further down.** I
dropped the SI-gma journals because the extraction was unaudited and a reader cannot rebuild it. The
code (`ingest/journals.py`, `ingest/resolved.py`, `scripts/journals_manifest.py`) and its tests are
deleted. The agreement stays readable; do not build from it. The sources left are rows 1, 2, 3 (not
read) and 5.

**Literature sources with yields (agreed with Luka 2026-11-17; order revised 2026-11-18 after ADR 040).**
For positives only the sources that carry a yield matter (counted 2026-11-16/17, `LAB_JOURNAL.md`).
They are added from the smallest and simplest file to the largest, one at a time; the `licence`
column is a provenance label only (ADR 040) and decides nothing:

| # | source key | file (under `data_root`) | licence | adapter |
|---|---|---|---|---|
| 1 | `uspto_grants`, `uspto_applications` | `DynaMAIK/uspto_76_16.csv` (grants), `DynaMAIK/uspto_01_16.csv` (applications) | open (Lowe, CC0) | `ingest/uspto.py`, `read_uspto(path, source)` |
| 2 | `choriso` | `DynaMAIK/choriso_extracted.csv` | open | `ingest/choriso.py`, `read_choriso(path)` |
| 3 | ~~`orderly`~~ | not read (2026-11-18): every ORDerly forward and condition reaction with a yield in [20, 100] is already in USPTO | open | — |
| 4 | `journals` | manifest of the SI-gma `resolved.json` files (`scripts/journals_manifest.py`) | licensed | `ingest/journals.py`, `iter_journals(manifest)` |
| 5 | `pistachio` | `pistachio/releases/latest/data/pistachio.tar` (raw JSON) | licensed | `ingest/pistachio.py`, `iter_pistachio(path)` |

Not read (no yield): Pistachio `.smi`, PUCDCO, CJHIF merged, `ord.csv`, USPTO 2023, PhotoChem. Each
open source gets a licence note in `docs/literature/notes/` before its rows count as `open`.

Shared rule for text yields, one function `yield_from_text(text) -> float | None` in
`ingest/record.py`: strip whitespace and one trailing `%`, read a plain decimal; anything else is
`None`; the adapter logs how many non-empty yields gave `None` (`yield_unparsed`). A row is never rejected for its yield.

- **uspto** (counted and agreed with Luka 2026-11-18, `scratch/adapters_20261118/uspto/`): the two
  files are disjoint (grants `US0…` 1976–2016, 1,808,937 rows; applications `US2…A1` 2001–2016,
  1,939,253 rows; no shared patent number), so both are read, as two sources `uspto_grants` and
  `uspto_applications` with one function `read_uspto(path, source)` (the same reaction published as
  application and grant is merged later by reaction key). `source_id` = 0-based row index;
  reactants / agents / products = the three `>` fields of `ReactionSmiles` after the ` |…|`
  extension is cut (55 % of rows have one; afterwards every row has 3 fields), split on `.`; the
  `reactants` column is not read (it pools reactants and agents). `source_rxn` = `ReactionSmiles`.
  `yield_pct` = `yield_from_text(TextMinedYield)` (`isolated`), else
  `yield_from_text(CalculatedYield)` (`isolated_calculated`); the two differ by > 5 points in 13.5 %
  of rows with both, and the author's text wins. The rule leaves 0.3 % of text yields unparsed
  (`~85%`, `>95%`, `80 to 90%`) and `Infinity%` calculated ones; yields of 0 or above 100 (4 %,
  mostly calculated) and exact duplicate rows (5,689; 15,287) are kept as given and removed by later
  stages. `year` = `Year`, `source_document` = `PatentNumber`. Rejects (none in the full files):
  `malformed reaction smiles`, `no reactants`, `no products`, worded as ORDerly's.
- **choriso** (counted and agreed with Luka 2026-11-18, `scratch/adapters_20261118/choriso/`):
  2,224,239 rows, no ID, patent or year column, no duplicate rows. `source_id` = 0-based row index;
  reactants / products = the outer fields of `canonic_rxn` split on `.` (always 3 fields, the middle
  one always empty, so `agents` = ()); `reagent`, `catalyst`, `solvent` are names, not SMILES, so they
  are not read (name resolution is chemistry), nor are `reactants`, `products`, `rxnmapper_aam`.
  `yield_pct` = `yield_from_text(yield)` (`isolated`; always a percent, never above 100, all parse).
  **`0.0` (44 % of rows, against 2–4 % zeros in USPTO) is kept as given but means "not reported",
  never "failed"**: no later stage may use a CHORISO 0.0 as a negative. Overlap with USPTO on a 50k
  random subsample: 0.5 % same reaction key (a lower bound, CHORISO pools reagents on the left),
  6.8 % same product set; merged later by reaction key. Rejects as in uspto (none in the file).
- **orderly** is not read for positives (counted 2026-11-18, `scratch/adapters_20261118/orderly_forward/`,
  full files, map-stripped canonical reaction key): 0 of the 413,181 forward and 317,327 condition
  reactions with a yield in [20, 100] are missing from USPTO; ORDerly would only add a yield to
  3,339 USPTO reactions (0.8 %). The ORDerly adapter stays for the earlier stages and tests.
- **journals** (**Retired 2026-12-05**, see the line above the table; counted and agreed with Luka 2026-11-18, `scratch/adapters_20261118/journals/`):
  43,833 `*.resolved.json` files in `acs/oprd_since_2000`, `acs/org_lett_since_2000`,
  `acs/jacs_since_2000` and the four `springer/nature_*` folders (15.4 GB); 893,539 records,
  698,185 with a yield in [20, 100] (Org. Lett. 630,908); without the 5 superseded copies the full
  run gave 893,308 records and 697,986 in range (2026-11-18, exact). Two steps:
  1. `scripts/journals_manifest.py OUT FOLDER...` writes one row per file, skipping any path with
     a `superseded` folder (5 older copies): `document_id`, `path` (absolute), `licence`
     (`"licensed"` for all, a label; ADR 040 restricts nothing, and the per-DOI licence names stay
     in the source's own `licenses.csv`), `held` (`False` for all: no file is held under ADR 040),
     `artifact_sha256`, `has_reactions`. `document_id` = `<doi>|<si_stem>` (one DOI can have
     several SI files): the DOI is the first component of the file path or of its `source_pdf`
     parent that starts with `10.` and contains `_`, with the first `_` turned into `/` (found for
     every file); `si_stem` is the file name before `.pathway`. `has_reactions` is false for the
     12 Org. Lett. files whose extraction failed (no `reactions` list).
  2. `iter_journals(manifest)` yields one part per manifest row: a row without reactions gives one
     rejected row `no reactions list` (keyed by `document_id`) and is not opened; every other row
     is read with the existing `ResolvedSourceAdapter.read` (source `journals`), whose rejected
     steps become `RejectedRow`s with their reason (seven reasons, `missing_substrates` the
     largest; Org. Lett. 1.14 M rejected steps against 0.80 M records). Yields in the JSON are
     always numbers with a unit; `numeric_percent` keeps only `%`. `ResolvedSourceAdapter` now sets
     `yield_kind="isolated"` whenever `yield_pct` is a number (it was always `None`, which broke
     the record rule). Yields of 0 or above 100 are kept as given.
- **pistachio** (counted and agreed with Luka 2026-11-18, `scratch/adapters_20261118/pistachio/`):
  22,283,788 records in 13,339 non-empty JSON-lines members; one record per line. Pistachio has no
  reaction ID (`data.id` is a step number), so `source_id` = `<member>:<line>` (0-based line).
  `data.smiles` is cut at the first space (CXSMILES extension in 30 %), then split on `>` (always 3
  fields, never empty reactants or products). `agents` = the middle field plus every `Catalyst`
  component SMILES that is not already one of its fragments: Pd is a catalyst component only in
  22,672 of 59,685 Pd-catalyst records (38 %). `solvents` = () (93 % of solvent components are
  already in the middle field, as in USPTO). `yield_pct` = first non-derived `Yield` quantity of a
  `Product` component (`isolated`), else the first derived one (`isolated_calculated`); never both
  on one record; values below 1, above 100 or negative are kept as given; with yields on several
  products (0.15 %) the first is taken, as in the scratch count. `year` = `int(data.date[:4])`,
  `None` when the date is empty (3,788); `source_document` = `title` up to the first `_` (the
  patent number). `temperature_c`, `reaction_time_h` = None: values exist, but for most records
  no single action is the reaction step. Rejects: `malformed json`, `malformed reaction smiles`
  (none today). 8,380,806 records have a yield in [20, 100].
  **Read in parts.** 22 M records do not fit in memory as Python objects (the table is about
  2.7 GB as zstd Parquet), so `iter_pistachio(path)` yields `(records, rejected)` once per tar
  member, and `scripts/ingest.py` appends each part to one `1_records.parquet` with a
  `pyarrow.parquet.ParquetWriter` (`RECORD_SCHEMA`). The list adapters are the one-part case of
  the same loop, so the script has one write path.

**Scale (agreed 2026-11-17).** About 27 M records. Every record is mapped (ADR 002 unchanged, no
prefilter): RXNMapper on the cluster's GPU partition, one array task per shard, then stage 4 on the
GPU nodes' free cores. A throughput measurement on 10,000 records on one A40 comes first; if the
whole run projects to more than about one day, a role-group prefilter is proposed as its own ADR.

## Stage 2 — canonical reaction SMILES

`reactions/smiles.py`: every molecule of the record (reactants, agents, solvents) goes left of `>>`,
products right; each molecule is parsed and written as RDKit canonical SMILES (no other change, so this
is not standardisation), each side sorted. `rsmi_hash` = sha1 of that string, the mapping cache key.
Unparsable molecule → rejected (`unparsable`). Output `record_id, rsmi, rsmi_hash`. To count first:
USPTO `|f:|` groups (strip and count) and unparsable rows per source.

**Note 2026-12-05.** The journals figure in the next paragraph (1.7 %) belongs to the retired lane.

**At full scale (measured and agreed with Luka 2026-11-18; `scratch/rsmi_20261118/` (Claude) and
`scratch/rsmi_20261118_gpt/` (codex), independent, same numbers).** On the first 200k rows of each
source `rsmi_table` runs at 2,500–3,500 rows/s in one process; unparsable: USPTO 0.06 %, CHORISO
0.01 %, Pistachio 1.2 %, journals 1.7 % (perchlorate drawn with a hypervalent Cl, `F[PH](F)(F)(F)(F)F`,
abbreviations such as `N(Ph)`: correctly unreadable, the rule stays). Reading a whole table would
need about 150 GB for Pistachio, above the 64 GB a user may use on the Reaction login node (cgroup
limit; codex found it, `free -g` alone shows 460 GB). Hence:
1. `scripts/rsmi.py` reads `1_records.parquet` in batches of 200,000 rows and calls `rsmi_table`
   unchanged on each, so each batch has a fresh molecule cache (hit share still 69–83 %; about
   2 GB per process). `--workers N` (default 1) maps the batches over N processes in file order
   (`multiprocessing.Pool.imap`); 8 workers measured 16.5k rows/s, 16 workers 29k rows/s, so all
   29.1 M rows take about 17–30 min instead of about 3 h. Output order equals input order. The
   script prints one line per batch: a worker killed for memory makes `Pool.imap` wait forever,
   so a stall shows as lines that stop. Keep workers × about 2 GB well below the 64 GB limit
   (16 workers measured 6.4 GB in total). One run per output folder: two runs writing the same
   table would share its `.partial` file (codex review, 2026-11-18).
2. `io.write_parts(tables, path, schema)` writes an iterable of tables to `<name>.partial` and renames
   it when the last part is written; stages 1 and 2 both use it (it replaces `write_records` in
   `scripts/ingest.py`), so a stopped run never leaves a table that looks complete.
3. The report's `unique_reactions` is `pyarrow.compute.count_distinct` of the written `rsmi_hash`
   column. Distinct reactions **across** sources are counted in a separate short step that reads
   only the hash columns (full USPTO: 3,746,796 rows → 1,455,776 distinct, 732,369 shared by grants
   and applications, measured by both agents).

## Mapping — global, cached

**Literature run, stages 3–5 per distinct reaction (ADR 043, 2026-11-18).** For the literature,
stages 3, 4 and 5 (and 6) run once per `rsmi_hash` in one table for all sources
(`reactions/3_mapped`, `reactions/4_clean`, `reactions/5_classified`, `reactions/6_standardised`),
with no `record_id` or `licence`. Stage 7a joins back to records through `<source>/2_rsmi`
(`record_id → rsmi_hash`) and `<source>/1_records` (yield, year, source, licence). This is the only
layout: until 2026-12-06 a benchmark could run stages 3–6 per source (`<source>/3_mapped.parquet` …),
which was removed with its one consumer (Stage 7b).

- `rxnutils/data/mapping.py` (rxnmapper 0.4.3) is called directly with the RXNMapper environment's
  Python (3.12, torch, transformers, `setuptools<81`, rxnutils installed without dependencies), so its
  `confidence`, `--batch` and `--mapper_batch_size` are kept.
- The cache is append-only files `derived/cache/rxnmapper-<version>/part-*.parquet` with
  `rsmi_hash, rsmi, mapped_rsmi, confidence`; one cache for all sources (ADR 040).
- `scripts/map_shard.py` maps one shard (one SLURM array task) and writes one new part file; no file is
  ever edited, so parallel tasks are safe.
- `to_map(stage2_batches, cache)` yields the reactions not yet in the cache, once each, and
  `map_reactions(items, mapper)` maps them with the mapper as an argument: tests use a fake; a small fixture of
  open rows is mapped once for real and kept in `tests/data/`; one test marked `rxnmapper` runs only when
  `RXNMAPPER_PYTHON` is set.
- Failure = `confidence == 0` or no atom map in the output (the script then returns the input
  unchanged); counted per source. Token length (RXNMapper's limit is 512 tokens) is not recorded
  yet: 15 failures in 625,664 ORDerly reactions did not call for it.
- Verified on 500 Chemlex rows (2026-10-09): 0 failures, 500/500 roles, ~20 reactions/s on CPU.

**At full scale (agreed with Luka 2026-11-18, counted by both agents).** Of 10,677,454 distinct
literature reactions, 515,019 are cached and 10,162,435 are to map; about 10.6k (0.1 %) exceed 512
tokens. Measured: 271 reactions/s on one A40 at batch 64, model load about 10–15 s.
1. **One cache** `derived/cache/rxnmapper-<version>/` (ADR 040): no open/private split; no
   `private/cache` exists on either machine (checked 2026-11-18), so none is read.
2. `scripts/map_missing.py SOURCE... --paths P [--shard-size 100000]` reads only `rsmi_hash, rsmi`
   of each source's `2_rsmi`, in batches, and only the `rsmi_hash` column of the cache. Each missing
   hash goes once, first-seen order, into `todo/shard-NNNNN.parquet` of 100,000 rows (about 102
   shards). Numbering starts after the highest existing part; if `todo/` already holds shards, it
   stops (they would be queued twice).
3. `scripts/map_shard.slurm`: a SLURM GPU array, task `i` maps shard `FIRST + i` with
   `map_shard.py` (A40, 4 cores, `--mem=16G`, at most 6 at a time). `configs/paths/cluster.yml`
   sets `mapper_batch_size: 64`.
4. **Pilot first:** one shard of 100,000 mixed reactions; it measures reactions/s, the failure
   share and the cost of reactions over 512 tokens. Only then is the array released, and a
   `too_long` reason or a different `TIMEOUT` (now 1800 s per shard) is decided from the pilot.
   **Pilot result (2026-11-19).** The full shard-00150 (Pistachio) on a 3090 hit the 1800 s timeout,
   nothing cached. Measured on its first 10,000 rows through the production path
   (`scratch/phaseA_pilot_20261119/probe.py`): A40 178 reactions/s, A6000 32, 3090 33 (both on
   worker.product_1, so the node, not the card); 1 failure in 10,000 on each. Decided: A40 only,
   `TIMEOUT` stays (100,000 rows ≈ 560 s), no `too_long` reason (its cost is already in the speed).
5. **Stage 3 for the literature** (ADR 043): `scripts/mapped.py --reactions SOURCE... --paths P`
   writes `reactions/3_mapped.parquet` (`rsmi_hash, rsmi, mapped_rsmi, confidence`), one row per
   distinct hash of the sources, read part by part from the cache with Arrow (no Python dict).
   Failed mappings go to `reactions/3_mapped.rejected.parquet` with `record_id = rsmi_hash`,
   reason `mapping_failed`. A hash missing from the cache stops the run; a hash cached twice stops
   it too. `--reactions` is required; the per-source mode (`mapped.py SOURCE`) was removed on
   2026-12-06.
6. **A killed shard task is finished by its retry** (2026-12-06). `map_shard.py` renames the part
   into place and then removes the shard; a task killed in between left both, the retry refused
   ("already holds mappings") and `map_missing.py` refused too ("already queued"). The retry now
   compares hashes before starting the mapper: the part holds exactly the shard's reactions → remove
   the shard and stop; it holds other reactions → refuse, as before.

## Stage 4 — clean (rxnutils)

`configs/clean.yml` (replaces `rxnutils_std.yml`): `remove_unchanged_products` → `reactants2reagents`
→ `remove_extra_atom_mapping` → `count_components` → `product_atommapping_stats` →
`cgr_dynamic_bonds`. Counted 2026-10-09: `remove_unsanitizable` changed nothing after stage 2, and
reaction keys come later from standardised molecules, so both are left out. Rejects: `no_product`,
`no_reactant`, `no_cgr`; one-reactant reactions go on (classify rejects them as `no_formed_bond`). Desalting and neutralising stay off (ADR 001). After `reactants2reagents`, every
molecule that gives no atom to the product is a reagent (Schneider; Gimadiev 2021): this is where roles
and the reagent side come from for every source.

**At full scale (agreed with Luka 2026-11-19, counted by both agents,
`scratch/phaseB_counts_20261119/`).** One core cleans 49–72 reactions/s (the CGR step), about 54
core-hours for 10.68 M; peak RSS about 0.5 GB per 20k rows. USPTO rejects 4.5 % (`no_product`
4.4 %), ORDerly 0–0.005 %, `no_cgr` 1 in 80k, no silent loss. The CPU queue is full (about 2,000
jobs pending), so many small tasks fill the gaps better than one large job.
1. Input `reactions/3_mapped.parquet` (ADR 043); it holds no failed mapping, so a null
   `mapped_rsmi` stops the run (ValueError) instead of becoming a new reason.
2. `clean_table(mapped, pipeline)` keeps `rsmi_hash` and the computed columns (`CLEAN_SCHEMA`); its
   rejects have `record_id = rsmi_hash`, as in stage 3. (The `ids=` parameter, which let a benchmark
   keep `record_id` and `licence`, went with the per-source layout on 2026-12-06.)
3. `scripts/clean.py --reactions ROOT --task I [--rows 100000]`: one SLURM array task cleans rows
   `[I·rows, (I+1)·rows)` of `3_mapped`, read in batches of 20,000 (one progress line each), with
   rxnutils' `global_apply.max_workers = 1` (its default, swifter, would spread over the node). It
   writes `reactions/4_clean/part-IIIII.parquet`, `part-IIIII.rejected.parquet` and
   `part-IIIII.report.json`, each atomically (`.partial`); an existing part stops the task.
4. `scripts/clean.slurm`: partitions `CPU_Express,CPU`, 1 core, `--mem=4G`, no concurrency cap
   (as many cores as the queue gives), about 107 tasks of about 30 minutes.
5. `scripts/clean.py --reactions ROOT --check` sums the parts: kept + rejected = rows of
   `3_mapped`, every hash once, and writes `reactions/4_clean.report.json`. Stage 5 reads the
   folder of parts.
6. Two tasks first, checked, then the rest.

**After review (both agents, 2026-11-19).**
- A task holds `fcntl.flock` on `part-IIIII.lock`: `srun` without `-n 1` started one task twice
  on the cluster, and both wrote the same `.partial`. A second copy now stops ("already running").
- The task report, written last and atomically (`write_report` renames a `.partial`), marks a
  finished task. A part without a report is discarded on retry; part and report together stop it.
- Each task report records `stage3` (rows, bytes, `mtime_ns` of `3_mapped`). `--check` removes an
  old `4_clean.report.json` first, and requires: unique hashes in `3_mapped`; every part with a
  report naming a config and the current `stage3`; one config for all parts, written as
  `part_configs`; every hash once.
- A task skips the row groups before its range using the footer row counts, instead of decoding
  all earlier rows from the shared disk.
- **Pilot (2026-11-19, 200k USPTO rows, old code):** 2 tasks of 100k, 26 and 29 minutes, 0.38 and
  0.46 GB; kept 96,317 and 96,348, `no_product` 3,615 and 3,480, `no_reactant` 67 and 47, `no_cgr`
  1 and 1. The new code was then run end to end on 4,000 rows (lock, sbatch task, `--check`).
- Not coded (no case in the data): a zero-row `3_mapped`; a config
  edited while a task runs (only I change configs; its hash is read after parsing).

`cgr_dynamic_bonds` counts bonds formed + broken (not bond-order or charge changes). Verified
2026-10-09: 498/500 Chemlex at 2, the 2 mis-mapped ones at 4. Also to count here (Gimadiev 2021):
reactions with radicals and with isotopes.

## Stage 5 — classify

One YAML per class in `configs/classes/` with:
- two roles, each a SMARTS with the reacting atom marked (charge-tolerant, because classify runs before
  standardisation: carboxylates, ammonium salts);
- `formed_bond: [role_a, role_b]`;
- `allowed_dynamic_bonds` (amide coupling: `[2]`);
- `positives.single_reactive_group`: whether stage 7 counts the role SMARTS on the standardised
  substrates and keeps only one group of its own role and none of the other (`classify/groups.py`,
  also used by the lab library);
- condition families, each "condition key contains reagent X" (e.g. `HATU_DIPEA_DMF`).

Engine: take the bond formed between atoms of two different reactant molecules in the mapped reaction;
each role SMARTS must match its molecule at that atom. Output one row per (reaction, class match):
`record_id, class, substrate_a, substrate_b, n_dynamic_bonds, n_products`. Rejects, first reason that
applies: `unparsable` (a molecule RDKit cannot read), `no_formed_bond` (no bond between atoms of two
reactant molecules: one-substrate and intramolecular reactions, e.g. lactams), `no_class` (a formed
bond no class fits). Each reaction is parsed once. A reaction matching two classes keeps both rows
(full ORDerly: 38,459 rows from 38,454 reactions); positives decide by config. Nothing is filtered by
dynamic bonds here.

Decided 2026-10-09 from the counts: the amine role is a true amine only (N-H not on C=O, C=S, C=N,
SO2, C#N, N or O). Not amide coupling: Chemlex's sulfonamides, amidines/guanidines, thioamides (1,697
rows) and hydrazines/hydroxylamines (589 rows; hydrazides, hydroxamates, Weinreb amides). Benchmarks do
not take class or roles from the mapping: their roles come from their own columns and the class is
checked with the role SMARTS on the given molecules (stage 7b); the mapping result is a check only.

Verified by cases (acid + amine, carboxylate, ammonium, sulfonamide, Weinreb, hydrazide, lactam) and on
samples: ORDerly 141 couplings (121 at 2 dynamic bonds); the old crude rule's 137 differ by 6
non-couplings it counted (reductive methylation, alkylation, Boc protection, oxadiazole, imide) and
NH4+ couplings it missed. Chemlex 9,370 (9,356 at 2; 6 mis-mapped ones are `no_class` here).

**At full scale (agreed with Luka 2026-11-23, counted by both agents,
`scratch/phaseC_counts_20261123/`).** On the 10,548,989 rows of `reactions/4_clean`: amide 531,642,
BH 304,496, both 670, `no_formed_bond` 3,213,233, `no_class` 6,484,119, and 16,169 rows the old
parser crashed on because a dative bond (`->`) contains the field delimiter. All 16,169 have three
intact fields through stages 3 and 4 (`scratch/phaseC_counts_20261123/dative_audit.py`).
1. **One reaction splitter.** `ingest/record.py` gets `reaction_fields(rsmi)`: splits on `>` not
   preceded by `-`, and raises ValueError unless there are exactly three fields. Every
   `split(">")` in `src/` calls it. Dative rows are kept: expected to add 586 BH, 9 amide, 3,534
   `no_formed_bond` and 12,040 `no_class` (sum 16,169).
2. **Identity columns.** `classify_table(cleaned, rules)` follows `clean_table`: the row is keyed by
   `rsmi_hash` (`CLASSIFIED_SCHEMA`) and its rejects have `record_id = rsmi_hash`. (No `ids=`
   parameter since 2026-12-06.)
3. **BH graph check is recorded here and applied in stage 7.** A class YAML may set
   `exact_product_check: true` (BH). The check moves from `standardise/bh.py` to `classify/`, since
   imports point one way, and its behaviour does not change. New column `graph_status`:
   `not_checked` (classes without the check), `confirmed`, or the check's reject reason. Stage 5
   rejects nothing on it. Stage 7 uses `confirmed` for the primary BH positives (ADR 037); a
   pre-registered validation view also admits `[2]` with the same constitution ignoring stereo
   and allowing a salt coproduct (about 8,687 reactions). Anchor on the old rows: of the 251,508
   BH rows at two dynamic bonds, 240,817 are confirmed.
4. **Layout.** `scripts/classify.py --reactions ROOT --task I` classifies `4_clean/part-IIIII`
   into `reactions/5_classified/part-IIIII.{parquet,rejected.parquet,report.json}`. Same safeguards
   as stage 4 (lock, report written last, unfinished part discarded), in one shared helper rather
   than a copy. `--check` requires every part present, one set of class configs, the current
   `4_clean` part identity, and that matched and rejected hashes together equal `4_clean`, each
   hash in exactly one of the two. About 45 s and 0.4 GB per part; `scripts/classify.slurm`.
5. **Not in stage 5.** No scope widening (acid chlorides, esters, azoles, aryl fluorides,
   triflates; charged BH amines would add 513 reactions). Mapper confidence and NameRxn are audits,
   not filters. The amide "new R–C(=O)–N in the product" check belongs to stage 7, so `fits_roles`
   and Chemlex do not change; its effect after `[2]` is counted before it is coded.

**After review (both agents, 2026-11-23).** `--check` needs `4_clean.report.json` to agree with the
parts on disk, the same part names in both folders, each part's files to match the identity in its
report, and each part to cover exactly its own `4_clean` part (one part in memory at a time). A task
stops if its input part or a class file changes while it runs. A retry removes an orphan report.

**Result (2026-11-23, 107 tasks, at most 1 min 3 s and 0.40 GB each, `--check` passed).** Of
10,548,989 reactions: 836,063 matched (amide 531,651, BH 305,082, both 670), `no_formed_bond`
3,216,767, `no_class` 6,496,159; every anchor above holds exactly. 842,684 rows, because a reaction
can match with more than one substrate pair. BH at two dynamic bonds: 251,972, of which 241,266
`confirmed` and 10,706 not; no reaction is `confirmed` at another count
(`scratch/phaseC_counts_20261123/stage5_final_audit.py`).

**Open for stage 6.** A dative Pd reagent gets `no_inchikey`, which nulls the whole condition key, so
stage 7 would find no Pd and reject the recovered reaction as `no_required_element`. Count and agree
the fix in Phase D. Stage 6 also still expects `record_id` and `licence` and drops `graph_status`.

## Stage 6 — standardise

**Scope now: amide couplings.** Built only for what the data has (counted 2026-10-09):

| question | Chemlex | ORDerly | so |
|---|---|---|---|
| multi-fragment SMILES (`.`) | 0 | 0 in all 8 columns | no step needed for reactions (the inventory needs one: `std_version` 2, below) |
| unparsable | 0 substrates; 7 agents (PyBrOP `F[P+](F)(F)(F)(F)F`) | 0 of 379 agent/solvent strings | fail with a reason, counted |
| HATU drawing | O-form 7,242, N-oxide 1,212 | O-form only (3,560 rows) | one synonym, O-form → N-oxide |
| DIEA vs DIPEA | `CCN(C(C)C)C(C)C` | same SMILES | no synonym |
| carboxylate as the acid (amide product + amine) | 2 charged acids | 1,181 (+12 with ammonium) | neutralise substrates |
| ammonium as the amine | 3 charged amines | 196 | neutralise substrates |
| stereo in substrates | 101 acids, 53 amines | common | two keys |
| covalent alkali/Mg/Zn | 0 | ~24,000 entries overall, 2 in HATU rows | not now; when a class needs it |

`src/platepu/standardise/molecule.py` (tests in `tests/test_standardise.py`, written 2026-10-09):
- `standardize(smiles, role, config) -> StdResult`, `role` in `substrate`, `agent`, `solvent`. Parse,
  drop atom-map numbers; **substrates** are reduced to their largest organic fragment (`std_version` 2,
  2026-10-09: the inventory writes salts and `[H+]`; reactions never have multi-fragment SMILES, so
  the pipeline did not change) and neutralised with RDKit's `Uncharger`, called directly with the
  same steps as rxnutils' `neutralize_molecules` (2026-10-20: importing rxnutils.chem pulls in
  rdchiral, which switches RDKit's log off for the whole process) (carboxylate → acid,
  ammonium → amine, sulfonate/phenolate protonated; nitro, azide and quaternary N stay); **agents and
  solvents** get synonyms from `configs/standardise.yml` (HATU O-form → N-oxide, its real structure)
  and keep whole ions. `StdResult` carries the original SMILES, the canonical SMILES (or `None` with a
  reason: `unparsable`, `neutralise_failed`, `no_inchikey` for a dummy atom), `key_stereo` (full
  InChIKey), `key_flat` (first block, stereo-agnostic) and `std_version`. RDKit's log is blocked
  only while a data molecule is read (`BlockLogs`), never for the process.
- `required(result, record_id)`: a substrate or product of a classified reaction (stage 6) or of a
  benchmark (stage 7b) that fails standardisation stops the stage with the record id. Counted
  2026-10-20: none fails in full ORDerly (38,459 reactions) or Chemlex (23,338 substrates), so a
  failure is input not seen yet; when a new source brings real failures, count them and add a
  rejected table then.
- `in_family(condition, members)`: the one family rule for positives and benchmark splits (every
  member present, extras allowed); `condition_text(key)` writes a key as `"A + B"` or
  `"(unreadable)"`, `condition_from_text` reads it back (benchmark labels store the text).
- `condition_key(agents, solvents, config)`: the sorted set of the standardised reagents, counter-ions
  dropped (`Cl`, `[Cl-]`, PF6⁻, BF4⁻; config). In the pipeline it is built from the **reagent side of
  the mapped reaction** (ADR 002), so it is the same for every source. `None` when any part is
  unparsable.
- Not now: covalent metal salts, organometallics, tautomers (open), DIPEA ≈ Et3N.
  `[I-]` and `[Li+]` in ORDerly HATU rows (counter-ions of substrates, ~1 %) stay in the key for now.

Verified 2026-10-09: 14 hard-case tests pass; with the old crude amide rule on full ORDerly the new
`condition_key` gives HATU + DIPEA | DMF = 1,376 and the next bins 547, 387, 326, 301, exactly as in
LAB_JOURNAL 2026-10-02; the exploration scripts were then deleted (last at commit `7161120`). An empty
condition key means no reagent was reported (ORDerly sample: 62 of 141 couplings; 51 have no agents
or solvents at all, 11 only HCl); null means a reagent could not be read.

**BH through stage 6 (agreed 2026-11-17).** `scripts/standardise.py` picks the standardiser from the
class YAML's `std_version` (`bh-mol-v2` → `standardise/bh.py`, ADR 045), so BH positives from the new
adapters reach 7a through the same pipeline; the narrow `bh_run.py` flow was retired on 2026-12-04.
`bh-mol-v2` is the only BH policy: the `bh-mol-v1` branch, which no config asked for, was deleted on
2026-12-06, and a class YAML naming it is refused like any unknown `std_version`.

### Stage 6 at full scale (agreed with Luka 2026-11-24)

Counted first by two independent agents on the 842,684 rows of `reactions/5_classified`
(`scratch/phaseD_counts_20261123/{claude,codex}/memo.md`); both agreed on every number below. The
rules implement those counts and nothing more.

1. **A rejects table replaces `required()` stopping the stage.** `required()` would stop on 399 amide
   and 7,516 BH rows, mostly BH products written with a `.`; none of them is among the BH rows
   confirmed at two dynamic bonds. A row that fails standardisation is written to
   `6_standardised.rejected.parquet` with its reason and its `rsmi_hash`, and the stage continues.
   The counts in `rebuild.md` Stage 6 above, which said no row fails, were measured on ORDerly and
   Chemlex only and do not hold for the full corpus.
2. **The BH element rule reads the raw reagent side of the mapped reaction**, not the condition key.
   The condition key drops counter-ions and is null when any reagent is unparsable, which loses Pd on
   4,714 of the confirmed two-bond BH rows, 2,388 of them with a yield of at least 20. Reading the
   raw reagent side instead raises the BH pairs from 24,434 to 26,518, which is 8.5 %. The condition
   key itself is unchanged. Stage 6 writes a new column `reagent_elements`, the sorted distinct
   element symbols of the raw reagent side, and **null when any reagent fragment cannot be parsed**.
   **The element rule of stage 7a point 1b then fails closed on null:** a class that names
   `required_elements` or `excluded_elements` rejects the row with `unreadable_reagents`, so an
   unreadable reagent side is never read as "no Pd" and never as "Pd present". Amide names neither,
   so it is unaffected.
3. **The amide product check runs at the formed bond**, and it lives where the formed bond is already
   known: stage 5, as a class rule beside BH's `exact_product_check`, recorded in `graph_status` and
   gated in stage 7. The SMARTS is `[#6][#6X3](=O)[#7]` and it must match the bond the reaction
   forms, not anywhere in the product. Checking the whole product (P1) fails 2,472 of 416,205 rows;
   the formed-bond check (P2) removes 774 of about 133,800 pairs, 637 of them formamides. This means
   stage 5 is re-run; it costs about one minute per task over 107 tasks.
   **Interface.** The amide YAML gets one key, `formed_bond_smarts: "[#6][#6X3:1](=O)[#7:2]"`.
   Atom `:1` is role A's reacting atom (the acyl carbon), `:2` role B's (the nitrogen), and the two
   must be bonded in the pattern; a pattern without exactly those two marked, bonded atoms stops the
   load. Stage 5 writes `graph_status = "confirmed"` when, for some formed bond the class's roles fit,
   the product has a match of the pattern with `:1` and `:2` on that bond's two atoms, and
   `formed_bond_not_amide` otherwise. A class with neither this key nor `exact_product_check` stays
   `not_checked`; a class with both stops the load. Duplicate non-zero atom maps give
   `invalid_atom_mapping`. The status is per (reaction, class), not per substrate pair as the count
   was. The two differ only when one reaction holds two role bonds belonging to different pairs, one
   an amide and one not. A two-dynamic-bond row can form two bonds (Codex's review, 2026-11-24:
   formic acid and ethylenediamine closing a ring), so this is not ruled out by construction. It is
   ruled out by measurement instead: **after the stage-5 re-run, the per-pair verdict of the count is
   recomputed on the same frozen inputs and proxy filters, keyed by reaction and ordered substrate
   pair, and every disagreement is listed.** If there are any, the status moves to per pair.
   **Stage 7a gates on it:** a class with a product check keeps a row as a positive only when
   `graph_status == "confirmed"`; a missing status fails closed. `positives/build.py` does not read
   `graph_status` yet, so until stage 7a is rebuilt the 774 pairs are not yet removed.
4. **Formamides stay out of the amide class.** They match the amide SMARTS but their acid is formic
   acid, which is not the chemistry the plate will run. 637 pairs.
5. **Ammonia counts as an amine.** `NH4+` appears as the amine of 10,742 amide rows; after
   neutralisation it is ammonia, and an ammonia coupling is a real amide coupling.
6. **The ids are `rsmi_hash`** (ADR 043), and `graph_status` and `clean_rsmi` are carried through
   unchanged for stage 7 to gate on (ADR 037).
7. **A BH product written as a salt is read by the same `bh-mol-v2` policy as the substrates**
   (agreed with Luka 2026-11-24, `scratch/bh_product_salts_20261124/memo.md`). Of 7,478 BH products
   with a `.`, v2 accepts 4,927; the rest stay rejected. None of them is `confirmed` (all are
   `unsupported_component_count`), so stage 7a gains no positive pair. They are kept because they
   are known reactions: their 4,182 pairs, 3,375 of them new, are subtracted from U as known pairs.

Verification: rows in equals rows out plus rejected, per part and in total; the reject reasons are
counted and reported; the Phase C and Phase D anchors above are reproduced exactly.

## Stage 7a — positives

`positives/build.py` is called once, with all rows (ADR 040; the open-only training set of ADR 038 is
no longer required). An open-only call stays possible as an ablation: it selects rows by their own
`licence` (a pair is open when at least one open record passes every filter with a usable yield ≥
`min_yield_pct`), not by `PRIVATE_SOURCES`. `build.py` does not change. **Parity with the scratch counts (agreed 2026-11-17):** every pair the
scratch view has and `src` does not must carry an `src` reject reason; there is no percentage
tolerance, because mapping-based and mapping-free classification really differ. Per class and
condition family:
1. keep reactions with `n_dynamic_bonds` in `allowed_dynamic_bonds`, exactly one product, and both
   substrates passing the single-reactive-group filter (on the standardised molecule);
1b. element rule (ADR 037): `positives.required_elements` must all occur in some agent of the
   condition key (an unreadable key cannot show them), `positives.excluded_elements` must not.
   BH: `[Pd]` and `[Cu, Ni]`; amide: none. Rejects `no_required_element`, `excluded_element`.
   `reported.parquet` is not filtered by it: a pair without Pd is still a known reaction;
2. yield cut-off: config `min_yield_pct: null | 10 | 20` (decided 2026-10-09: yield only stored so far;
   P sizes reported at each value before choosing);
3. deduplicate after standardisation: reaction level (class, family, substrate `key_stereo`s, product)
   and pair level (class, family, `key_A`, `key_B`) with provenance (record_ids, number of sources,
   first year, max yield) — this removes CJHIF's re-merged CHORISO/ORD/USPTO rows;
4. leakage counts against the class's test benchmark, if it has one (ADR 010): a substrate's `key_flat`
   in the benchmark, and the pair in the benchmark (Chemlex `both_unseen` is defined by substrates).
   **Live rule since 2026-12-06.** Stage 7a finds the class's test benchmark by name and reads its
   key table itself (flat keys and `std_version` only; another `std_version` is refused); the
   `--benchmark-labels` flag is gone, because a table passed by hand could be any table. Which
   classes have one is read from `configs/benchmarks/*.yml`
   (`class` and `split: test`) by `io.class_test_benchmarks`, not from the operator's word. That
   function refuses an answer it cannot derive -- no `configs/benchmarks/` folder, no YAML in it, or
   a config without a `class` or a `split` key -- because an empty list is acted on by two stages.
   Today amide has one (Chemlex) and BH has none. A class with no test set reports
   `test_benchmarks: []` and **no leakage count at all**: a 0 would read as "checked, none found".
   `count_leakage(pairs, benchmark=None)` returns `{}`; an empty table that *was* given still raises;
5. report which substrates the filters remove (e.g. share of acids with a second amide before and after),
   so a systematic loss is visible.

### Stage 7a at full scale (agreed with Luka 2026-11-27)

**Retired 2026-12-05, parts of this agreement.** (a) Point 4 (`excluded_dois`, the `excluded_doi`
filter reason, the `doi_removed` report key, `record_doi`, the eight DOIs in
`configs/classes/buchwald_hartwig.yml`) and the ADR 041 point 5 it implements: the rule matched
nothing once the journals went (it removed 0 records even before), and with the BH test set gone it
protected nothing. A test now pins that a DOI is no longer a reason. (b) The "six sources" and the
journals records in point 1 and in the expected numbers: the journals lane is gone. (c) The BH
leakage against JnJ25 in point 7: BH has no test set. The live rule for leakage is item 4 of the list
above. I have not re-measured the expected-numbers table without the journals lane; it needs the
cluster re-run from stage 7a (the stage F schema changed, so everything after 7a runs again), which
has not happened. Do not quote that table as current. (d) Point 1's roster: the cluster's stage 3
report still names `journals`, so the run passes `--retired journals` and stage 7a drops the 13,150
amide and 5,182 BH reactions that lane alone brought, counted in the report (ADR 058).

Counted first by two independent agents on `reactions/6_standardised` joined to every source's
records (`scratch/stage7a_counts_20261124/{claude/out,codex}`, reconciled in `reconcile.md`). Both
agree on every step for both classes. The rules implement those counts and nothing more; where they
differ from the list above, these points supersede it.

1. **Input.** The 107 parts of `reactions/6_standardised` for one class, joined back to records
   through each source's `2_rsmi` (`record_id`, `rsmi_hash`, `licence`) and `1_records`
   (`source`, `yield_pct`, `year`, `source_document`). One stage-6 row can join many records, and
   one (class, `rsmi_hash`) can hold more than one substrate pair (2,901 amide and 2,231 BH keys),
   so every filter runs on match row × record, and a pair counts each `record_id` once. All six
   sources are read in one call; no `PRIVATE_SOURCES` split (ADR 040). **The run stops** when a
   source named in `reactions/3_mapped.report.json` is not given (ORDerly joins on top: stage 3 did
   not map it, its records share USPTO's reactions), when a stage-6 reaction has no record, and when
   a `2_rsmi` record has no `1_records` row: each would lower counts silently. Since 2026-12-06 it
   also stops when stage 6 is incomplete: `6_standardised.report.json` (written by
   `standardise.py --check`) lists the parts it approved under `parts`, and the folder must hold
   exactly those, so a missing part is an error naming the part and not fewer positives. A report
   written before that date has no list; run the check again. The join lives in
   `positives/join.py`.
2. **Filters, first failing reason per match row × record, in this order:**
   `excluded_doi` first (point 4: a record from a test paper is out entirely, so it can never count
   as a known negative or in `n_below_min`; moved first after review, 2026-11-27, which changes no
   count because it removes 0 records); `dynamic_bonds`, `n_products`; `graph_not_confirmed` for a class with `exact_product_check` or
   `formed_bond_smarts` (fails closed on a missing status); the element rule on `reagent_elements`
   with `unreadable_reagents` for null (Stage 6 at full scale, point 2); `multiple_groups`;
   `yield_out_of_range`, `below_min_yield`, `no_yield`. **The `n_reactants == 2`
   filter (`extra_reactant`) is dropped:** it changes no count in either class.
3. **BH gets `single_reactive_group: true`** (ADR 047 item 4).
4. **DOI removal (ADR 041 point 5). Retired 2026-12-05, see the head of this section.** `positives.excluded_dois` in the class YAML lists the eight
   bh-hte-ood source papers (the JnJ25 entry is the Neves paper itself, `10.1038/s43588-026-01017-6`;
   crosswalk in `scratch/stage7a_counts_20261124/codex/memo.md`). A record is removed when its `source_document`, up to
   the first `|`, equals a listed DOI ignoring case. Only SI-gma journals carry DOIs there; patent and
   ORD identifiers never equal one. Today it removes **0** records: none of the DOIs is among the
   35,318 SI-gma DOIs. The rule stays for when SI-gma extracts one of them.
5. **A pair is positive when at least one of its records passes every filter.** The pair row keeps
   `n_reports` (distinct records that pass), `n_below_min` (records of the pair whose only failure is
   `below_min_yield`, under any condition, also on a family row), sources, record ids, first year, max yield and the strictest licence, so a pair
   with discordant yields stays visible.
6. **Known pairs (`reported.parquet`) are every pair stage 6 holds for the class**, whatever its
   filters: amide 401,408, BH 213,620 ordered stereo pairs. Each is a reported reaction of the class,
   so it must not be drawn as unlabeled. `label` is `positive` when the pair is in P, `negative` when
   every record of the pair fails on `below_min_yield` alone, `unlabeled` otherwise. Stage-6
   rejects (2,988 rows) have no reliable key and are only counted.
7. **Leakage is reported, never enforced** (ADR 010, `_count_leakage`): distinct substrates per role,
   pairs with one side, pairs with both sides, against the class's benchmark (amide Chemlex, BH
   JnJ25 by flat key; **BH part retired 2026-12-05**). Measured: JnJ25 shares 13 aryl halides and 4 amines with BH P, 0 pairs, so
   0 reactions; condition-level overlap is not measurable from structure and is reported as such.
   The 63 pairs BH P shares with the other seven bh-hte-ood papers are counted, not removed.
   These overlap numbers come from a structure-only JnJ25 key table built during the count; the
   stage's own BH benchmark input is the JnJ25 key table of work-plan step 10. The amide overlap with
   Chemlex is not measured yet (no full Chemlex label table exists on Reaction), so the 2026-11-27
   verification run used a placeholder and its amide leakage numbers mean nothing.
8. **Report:** rows in, records in, P records, rejects per reason (distinct records and pairs), pairs at yield cut-offs none, 10 and
   20, DOI removals per DOI, distinct substrates the group filter removes per role, leakage.

**Expected numbers (the verification):**

| step | amide | BH |
|---|---:|---:|
| joined (records / pairs) | 1,734,208 / 401,408 | 1,019,394 / 213,620 |
| P pairs, family `all` | 133,006 | 18,385 |
| P records | 507,928 | 57,854 |

Updated 2026-11-27 after the re-run with the 110,532 ORDerly reactions stage 3 had missed (before: joined 1,731,299 / 401,390 and 1,016,593 / 213,619; P pairs 133,005 / 18,385; P records 507,221 / 57,821); see the journal entry of that day.

The P pair set equals the counters' set key by key. Against the scratch anchors (BH 27,707, amide
148,989) every missing pair has its first failing step in the counters' ledger
(`codex/anchor-missing-*.parquet`), reproduced by the stage's reasons.

## Stage 7b — benchmark labels

**Retired 2026-12-05: the JnJ25, JACS.25 and AIChemEco subsections and the validation-set section
below.** My rule: a test set stays only if its data moves largely in the same chemical space as the
literature corpus. I measured it as the nearest-neighbour Tanimoto (Morgan r=2, 2048 bits) of each
set's substrates against P, calibrated by 1,000 random P substrates against the rest of P
(`scratch/chemspace_20261205/`, cluster job 503389):

| set | share already in P (exact) | share with NN >= 0.6 | P-vs-P control |
|---|---|---|---|
| Chemlex acid | 59.6 % | 0.862 | 0.745 |
| Chemlex amine | 26.7 % | 0.394 | 0.695 |
| JACS.25, JnJ25 | 6-12 % | 0.18-0.24 | - |
| AIChemEco | 96 % already in P | - | - |

Chemlex stays. JnJ25 and JACS.25 sit far from P. AIChemEco is 96 % in P already, so it measures
nothing new. Their adapters (`ingest/bh_hte.py`, `ingest/aichemeco.py`), configs, `benchmarks/split.py`
and `scripts/benchmark_split.py` are deleted.

**Buchwald-Hartwig now has no test set.** What that costs: I cannot score a frozen BH model on held-out
public data. BH is validated prospectively, on a plate, and nowhere else. The amide class keeps one
test set, Chemlex (`configs/benchmarks/chemlex.yml`, `split: test`), read once on a frozen model
(ADR 046); the library refuses its substrates.

`benchmarks/labels.py`, rule per benchmark in `configs/benchmarks/<name>.yml` (today only
`chemlex.yml`; `scripts/benchmark.py` raises, naming the config, unless `label_source ==
"conversions"`). Benchmarks are never
filtered for mapping quality. **Chemlex** (measured 2026-10-09 on the 515 HATU replicate groups:
replicates that disagree are rarely near the cut-off; median gap 62 conversion points, in 70 of 101
conflicting pairs one replicate is exactly 0 %):
- replicates of one reaction are kept only when **all are 0 %** or **all are ≥ 10 %**; anything else is
  `inconsistent` and leaves the test set (HATU: 162 of 515 groups). Reactions measured once (`single`)
  are kept;
- a kept reaction gets the **mean conversion** and is **positive when the mean is ≥ 20 %** (the paper's
  cut-off; conversions only);
- `label_reactions(table, keys, rule)` returns one row per reaction with `n_measurements`,
  `conversion_mean`, `status` (`single`, `all_zero`, `all_above_min`, `inconsistent`) and `label`
  (missing for `inconsistent`); inconsistent reactions stay in the table and are counted.

Roles come from the benchmark's columns; the class is checked with `fits_roles` (role SMARTS on the
given molecules); molecules go through the same `standardize()`; a reaction is (substrate keys,
condition). Splits listed in `reaction_splits` must
agree across a reaction's measurements; if they do not, the split is None and `split_conflict` is set.

**2026-12-06: the mapping cross-check on Chemlex was removed.** It was one count
(`n_mapped_in_class`, and `reactions_not_all_mapped_in_class` in the report) of how many measurements
the atom mapping also put in the class; nobody acted on it, and it was the only consumer of a second,
per-source way to run stages 3–6, which is deleted with it. Stage 7b now needs stage 1 of the
benchmark only, and the label table has one column fewer. `benchmark.py` also lost `--config`: it
reads `configs/benchmarks/<name>.yml` like every other reader and refuses a file whose `name` differs.

Verified 2026-10-09 on the full Chemlex: the old HATU check (all N-nucleophiles) gives the same 8,454
rows and 28.3 % positive; reactions 7,898 instead of 7,923 because two amines written as two SMILES of
one molecule now merge (a sulfonate and its acid; acarbose). Class amide_coupling: 9,383 rows →
8,883 reactions → 8,735 labelled, 28.1 % positive; HATU + DIPEA + DMF 6,177, 30.9 %; both-unseen test
1,942, 39.2 %. Chemlex's own `one_unseen` split treats acarbose as two amines (one train, one test):
4 split conflicts. A noise ceiling as ROC-AUC was left for the baseline step; the baselines were dropped on 2026-12-05, so it is not planned.

### JnJ25 of bh-hte-ood (agreed with Luka 2026-11-27, ADR 041)

**Retired 2026-12-05.** JnJ25 was the BH test set. Only 6-12 % of its substrates are already in P and
0.18-0.24 have a near neighbour (NN >= 0.6), against the table above; it does not move in the
literature's chemical space. The adapter, `configs/benchmarks/bh_hte.yml` and the label stage are
deleted. Nothing below is built.

Counted on structure only by two agents on 2026-11-18 (`scratch/bh_hte_structure_20261118/`):
11,328 JnJ25 rows, no missing structure value, 110 aryl halides, 68 amines, 888 pairs with 4 to
672 conditions each, **no replicate** (every row is one reaction), one aryl halide with Cl and Br
(80 rows).

1. **Adapter `ingest/bh_hte.py`** reads only the structure columns (`Unnamed: 0`, `Source`, `Aryl
   SMILES`, `Amine SMILES`, `Catalyst SMILES`, `Base SMILES`, `Solvent SMILES`, `Product SMILES`) of
   the rows with `Source == "JNJ HTE 2024"`; the other seven sources are never read. A record is
   `bh_hte:<Unnamed: 0>`, reactants (aryl halide, amine), agents catalyst and base split on `.`,
   solvents split on `.`, the product, no yield; licence `open` (CC BY 4.0). A missing structure
   value stops the read.
2. **Label: the authors' `labels` column** (yield ≥ 10 %, ADR 041 point 1), read by the benchmark
   stage alone, by record id, from the raw file whose sha256 the benchmark YAML pins. The bytes are
   read once, hashed, and both the labels and a rebuild of the records are parsed from those same
   bytes; `1_records` must equal that rebuild, so a label can only land on the row it belongs to.
   Every column is read as text and the source filter runs first, so no other source's row changes
   how a JnJ25 row reads. A label other than 0 or 1 stops the stage. No threshold of ours is applied.
3. **Roles from the columns, the class checked with the role SMARTS**, molecules standardised by
   the class's own substrate policy (`substrate_policy`, so `bh-mol-v2` exactly as for P; Chemlex is
   unaffected because amide uses the default policy). No atom mapping: the product is given, and the
   mapping was only ever a check.
4. **One row per reaction (pair + condition), nothing combined, nothing dropped.** Every row is
   kept with its `in_class`; the measured records and the labelled records must be the same set. A
   second measurement of one reaction stops the stage, because no replicate rule was fixed. Pair success (any condition,
   ADR 041 point 3) is computed at scoring, not here. The aryl halide with two halides stays in the
   test (benchmarks are not filtered) and is counted.
5. **`label_source: authors` also makes the report and the printed line structure-only.** The report holds: rows, rows in class, reactions, pairs, conditions per pair,
   reactions with a substrate outside the single-site rule (`positives.build.group_fails`, the
   same function stage 7a filters with). Measured 2026-11-27: 11,328 reactions, all in class, 888
   pairs, 272 outside the single-site rule (the Cl+Br aryl halide in 80, an aryl bromide that also
   carries two N–H amines in 192). **No label count or share**: all of
   JnJ25 is test, and nobody sees an outcome before the frozen model is scored (ADR 041 point 6).
6. Output `private/benchmarks/bh_hte/labels.parquet`; stage 7a for BH is then re-run against it.

### JACS.25 of bh-hte-ood, the BH validation set (agreed with Luka 2026-11-27, ADR 046, ADR 049)

**Retired 2026-12-05.** Same measurement as JnJ25 (6-12 % in P, NN >= 0.6 share 0.18-0.24). The
validation layer of ADR 046 is gone for both classes; ADR 049 (its twelve shared aryl halides) no
longer has a set to apply to. Adapter and `configs/benchmarks/jacs25.yml` deleted. Nothing below is built.

**Counted first** by two agents, structure columns only (`scratch/jacs25_counts_20261127/`), and in
agreement: the rows with `Source == "Merck 2025"` are 4,204, one per pair (357 aryl halides, 348
amines), one condition set, no missing value, integer unique `Unnamed: 0`, no standardisation
failure, every row fits the class roles, no repeated reaction. 740 rows (17.6 %) fail the single-site
rule, all on the aryl side. **12 aryl halides are JnJ25 substrates** (436 rows; ADR 049); no amine
and no pair is. With literature BH P: 35 aryl halides, 21 amines, 1 pair (reported, never removed).

1. **One adapter for both sources.** `ingest/bh_hte.py` reads the rows of one named source:
   `bh_hte` → `JNJ HTE 2024` (the test), `jacs25` → `Merck 2025` (the validation). Each name has its
   own records (`record_id` prefix), its own stage-1 folder, label table and report, so the two never
   mix. Everything else is JnJ25's rule above: structure columns only, read as text, source filter
   first; the authors' `labels` column, read separately from the pinned bytes; the class's substrate
   policy; one row per reaction, nothing dropped, `in_class` kept; a repeated reaction stops the stage.
2. **`split` in the benchmark YAML** says what a set is: `test` (JnJ25; the report and printed line
   hold structure counts only) or `validation` (JACS.25; shares may be shown and every read is
   journalled, ADR 046 point 7).
3. **Test substrates are flagged** (ADR 049): a JACS.25 row whose aryl halide or amine has the flat
   InChIKey of a JnJ25 substrate of the same role gets `shares_test_substrate = True`. The JnJ25 keys
   come from the JnJ25 rows of the same pinned bytes through the same policy; no JnJ25 label is read.
4. **Scored rows** are those in class, inside the single-site rule and not sharing a test substrate.
   The others stay in the table and are counted.
5. **Report** (validation): the JnJ25 structure counts, plus `rows_sharing_test_substrate`,
   `rows_scored` and the positive share of the scored rows.

### AIChemEco, the amide validation set (agreed with Luka 2026-11-27, ADR 046)

**Retired 2026-12-05.** 96 % of AIChemEco is already in P, so reading it tells me nothing the
literature does not. Adapter (`ingest/aichemeco.py`) and `configs/benchmarks/aichemeco.yml` deleted;
ADR 052 (its Chemlex-shared rows) no longer has a set to apply to. Nothing below is built, including the
within-condition ROC-AUC of point 7.

**Source, pinned.** Zhang et al., *Chem. Sci.* 2025, doi:10.1039/d5sc03364k. File
`data/all_HTE_with_condition.csv` of GitHub `aichemeco/amide_coupling` at commit
`fa29d551e732c22186a158b536d0579cf40cc03a`, sha256 `5085e1ae50ee26173bd170a4b10a99c4e3101a46b706d115e425aff17c091b41`,
read in place from `Datasets/raw/AIChemEco/` (TACIT's README points to the same file and commit).
**Licence:** the repository's `LICENSE.md` licenses its code (OpenNMT MIT, rxnmapper BSD) and says
nothing about the data; TACIT lists the file as MIT. We use it for validation and publish no row of
it, only the code that rebuilds the tables; rows carry `licence: open` as a provenance label (ADR 040).

**Counted first** by two agents on structure columns only (`scratch/aichemeco_counts_20261127/`):
47,015 wells, 66 acids (`sub_2_smiles`), 70 amines (`sub_1_smiles`), 632 pairs, all as TACIT reports.
Every substrate standardises. **Overlap with Chemlex (ADR 046 point 5): 3 of 66 acids, 0 of 70
amines, 0 of 632 pairs** on stereo InChIKey, so AIChemEco is the amide validation set. 10 of the 632
pairs are in literature P; reported, never removed from training. 96 `condition_id` values, 95
distinct (activation, additive, base, solvent) ID combinations: IDs 9 and 75 hold the same reagents.
One well has a malformed `condition_SMILES`. `train_or_test` is the authors' split and puts 626 of
632 pairs on both sides.

1. **Adapter `ingest/aichemeco.py`** reads only `idx`, `sub_1_smiles`, `sub_2_smiles`,
   `product_smiles`, `Activation_ID`, `Additive_ID`, `Base_ID`, `solvent_id`, `condition_SMILES` and
   `yield`; `yield_clf`, `y_pred`, `text`, `train_or_test`, `archive` and `name0` are never read. A
   record is one well: `source_id` = `idx`; reactants (`sub_2_smiles`, `sub_1_smiles`), so the
   acid plays the class's first role; agents = `condition_SMILES` split on `.`, as written (provenance
   only); `yield_pct` = 100 × `yield`, `yield_kind` = `hte_yield`. A missing value, a duplicate `idx`
   or a yield outside 0 to 1 stops the stage.
2. **The condition is the ID combination** `Activation_ID/Additive_ID/Base_ID/solvent_id`, not the
   condition SMILES and not `condition_id`: IDs 9 and 75 become one condition (95 in all), and the
   malformed SMILES does not matter. Read by `condition_ids(raw)` from the pinned bytes.
3. **Labels** (`label_source: any_well`, `positive_min_pct: 20`): a reaction is (acid key, amine key,
   condition). Its wells are combined into `n_measurements`, `yield_mean` and `yield_max`, and it is
   **positive when at least one well reaches 20 %** (`yield_max ≥ 20`). A pair is positive when at
   least one of its reactions is, so a pair positive under any condition is positive, as ADR 041 and
   046 rule for BH. The well-level view TACIT reports is kept beside it through `yield_mean`. No
   replicate rule beyond that.
4. **Nothing is dropped.** Every reaction stays with `in_class`; the five amines the class role does
   not fit (N,O-dimethylhydroxylamine and four primary sulfonamides; 51 pairs, 3,409 wells) are
   counted and left out of scoring, not removed.
5. **Pinned bytes:** the raw file's sha256 must equal `raw_sha256` in
   `configs/benchmarks/aichemeco.yml`, and the stage-1 records must equal those rebuilt from the
   same bytes, as for JnJ25. No mapping is used.
6. **Report** (a validation set, so shares may be shown, and every read is logged in the journal,
   ADR 046 point 7): rows, rows in class, reactions, pairs, conditions, reactions with replicate
   wells, and the positive share of in-class reactions and of in-class pairs.

7. **The primary measure is ranking within a condition** (agreed with Luka 2026-11-27, after the
   first labelled read). Read 2026-11-27 on the pinned file: 46,212 reactions, 632 pairs, 95
   conditions; 60.2 % of in-class reactions are positive, but **96.0 % of in-class pairs** are positive
   under at least one condition, so the pair label of point 3 barely separates pairs. For each
   condition, the ROC-AUC of the model's pair score against that condition's reaction labels
   (`yield_max ≥ 20`), in-class reactions only; the mean over conditions is the primary number, with
   the number of conditions it averages over (a condition with only one label class has no ROC-AUC
   and is counted, not used). This holds the condition fixed, as on a plate, and asks only what we
   claim: which substrate pairs work. Reported beside it: the pair-level ROC-AUC on the point-3 label,
   and the well-level ROC-AUC TACIT reports. The stage 7b table is unchanged; this is computed at
   evaluation.

8. **Rows sharing a Chemlex substrate are not scored** (agreed with Luka 2026-11-30, ADR 052, extending
   ADR 049 to this set). A row whose acid or amine has the flat InChIKey of a Chemlex substrate of the same
   role is flagged `shares_test_substrate`; `scored` = in class, inside the single-group rule, and not
   flagged. The Chemlex keys are read through `io.benchmark_labels` (`key_*_flat`, `std_version` only), the
   test named by `test: chemlex` in `configs/benchmarks/aichemeco.yml`. Counted 2026-12-01: 1,518 of 42,845
   scored rows (4 acids, 1 amine on flat keys), leaving 41,327 rows, 560 pairs and all 95 conditions.

The first look at the file, on 2026-11-27, printed one whole row by mistake while checking the
download (its yield among it), before the overlap count; it is logged as the first read.

### Validation sets, and what may be decided on them (ADR 046, 2026-11-24)

**Retired 2026-12-05.** There is no validation set left, for either class. The list of five
questions below therefore has nowhere to be decided; I have not re-assigned them. The part of ADR 046
that is still live is the Chemlex test read: once, on a frozen model, logged in the journal.

Each class has one validation set we may read as often as needed, and one test read once on a frozen
model: amide AIChemEco → Chemlex, BH JACS.25 (`Merck 2025` in the bh-hte-ood CSV) → JnJ25. **This
list is written before the first read; anything not on it is not decided on a validation set.**

1. Which unlabeled space to use: the ADR 015 literature sampler, uniform, popularity, or (if ADR 047's
   open item is adopted) the size-matched variant.
2. The number of draws to average, and whether eight is enough for a stable top 96.
3. Whether the BH single-reactive-site rule of ADR 047 item 4 helps or only costs positives.
4. The feature set and the learner, among the candidates already named in `docs/design/modeling.md`.
5. Whether the model beats the named baselines: popularity, nearest neighbour, TACIT (ADR 044), and —
   if ADR 047's open item is adopted — heavy-atom count alone.

Not decided on a validation set: any threshold or rule belonging to a test set, and anything about
the prospective plate after the model is frozen. **Every read is logged in `LAB_JOURNAL.md` with its
date and reason.** Before AIChemEco is read at all, its acids and amines are compared with Chemlex's
by InChIKey; a large overlap sends the question back to Luka (ADR 046 point 5). The same report
covers JACS.25 against JnJ25, where the overlap is already measured as zero of 357 aryl halides and
zero of 348 amines.

A failure means different things in the two BH sets: in JACS.25 a pair failed under its one condition
set, in JnJ25 under all 4 to 672 of them. A validation score is never quoted as an estimate of the
test score.

## Library, the plate frame (agreed with Luka 2026-11-27)

The plate frame is the group's inventory export, `Export Inventory Aktuell - Group.xlsx` (sha256
`3e9d7bd12089d5486d748dab9af1e50b8e1370e11b5a23e6f6ba8455c4ccaad0`; 10,212 containers), for both
classes. Luka decided this on 2026-11-27 over the institute stockroom CSV. `library/inventory.py`
and `scripts/library.py` build it as a **space** (ADR 063):
`scripts/library.py CLASS INVENTORY ROOT --space NAME [--test BENCHMARK]` writes
`<root>/private/spaces/<class>/<NAME>.parquet` with its rejected table and report. Our inventory is
the space `library`; another inventory is another name, with the same command. (Until 2026-12-06
the table was `private/library/<class>.parquet`.)

Rebuilt 2026-12-06 on the cluster (jobs 508612, 508613): amide 495 acids and 519 amines (61
containers refused as `test_substrate`), BH 503 electrophiles and 430 amines.

**Counted first** for BH by two agents (`scratch/inventory_library_counts_20261127/`), in agreement.
Both reproduce the 2026-10-21 amide library exactly (529 acids, 538 amines). For BH:

| | electrophile | amine |
|---|---:|---:|
| amide `standardize()` path: containers / compounds | 700 / 576 | 660 / 533 |
| `bh-mol-v2`: containers / compounds | 618 / 503 | 507 / 430 |
| compounds also in literature BH P (flat key) | 233 | 228 |
| compounds that are JnJ25 substrates | 7 | 3 |
| compounds that are JACS.25 substrates | 11 | 0 |

(The two JnJ25 and JACS.25 rows are from the 2026-11-27 count; both sets are retired, so they are
history, not inputs.)

`bh-mol-v2` recovers no container the amide path refuses and refuses 235 it accepts, all
`fragment_ambiguous`: the export writes acids as a carboxylate with a separate `[H+]`
(`C(=O)[O-].[H+]`, 213 of the 235), and `bh-mol-v2` refuses a charged carboxylate by design
(ADR 045).

1. **The class's own standardisation** (`substrate_policy`): `bh-mol-v2` for BH, the default for amide.
   One standardisation for P, U, test and plate (ADR 045 point 7). The `[H+]` carboxylates are refused
   with that reason and counted; `bh-mol-v2` is not changed for them.
2. **One reactive site, by the one rule** P uses: a compound plays role A when it has exactly one
   group of A and none of B (`(1, 0)`), role B for `(0, 1)`. The rule lives in
   `classify/groups.py` (`single_site_role`), and both `positives.build.group_fails` and the library
   call it. Haloanilines (one halide and one NH) stay out as `both_roles`.
3. **Test substrates are refused** (ADR 047 item 2): a compound whose flat InChIKey is a substrate of
   the class's test set in the same role gets reason `test_substrate`. Only amide has a test set
   (Chemlex); BH has none since 2026-12-05. The keys are read from the test label table, key columns
   only. `scripts/library.py --test NAME` is therefore optional: omit it for a class with no test set
   and the report says so. `library_table(inventory, rule, std, test_keys)` raises `ValueError` when
   `test_keys` does not name exactly the class's roles.
4. **Retired 2026-12-05:** validation substrates were flagged `in_validation` and kept. The column and
   `--validation` are gone, because the validation sets are gone.
5. **Overlap with literature P** is counted in the report and nothing is removed for it.

The amide library of 2026-10-21 predates points 1–3 (it used the default policy already, but it does
not refuse Chemlex substrates); it is rebuilt with the same code.

## Work plan

Each step: count the cases in the data first, then tests, then code; verified on samples; LAB_JOURNAL
entry; commit only when Luka asks.

| # | step | done when |
|---|---|---|
| — | ORDerly adapter + `ReactionRecord`; rxnutils run (ADR 001); Chemlex adapter, splits, test labels | done 2026-10-01 … 10-09 |
| 0 | ADR 002; this document; CLAUDE.md §10 | done 2026-10-09 |
| 1 | `ReactionRecord` parquet round trip, `record_id`, `source_rxn`; `scripts/ingest.py` (ORDerly, Chemlex) | done 2026-10-09 (625,697 in 9.8 s) |
| 2 | `reactions/smiles.py`, `scripts/rsmi.py` | done 2026-10-09 (ORDerly 33, Chemlex 7 unparsable) |
| 3 | `reactions/mapping.py`, `scripts/map_missing.py`, `map_shard.py`, `mapped.py` | done 2026-10-09 (13,170 mapped, 0 failed; roles checked in step 5) |
| 4 | `reactions/clean.py`, `configs/clean.yml`, `scripts/clean.py` | done 2026-10-09 (Chemlex 11,642 / 11,662 at 2) |
| 5 | `classify/engine.py`, `classes/amide_coupling.yml`, `scripts/classify.py` | done 2026-10-09 (ORDerly sample 141, 121 at 2; Chemlex 9,370) |
| 6 | `standardise/molecule.py`, `standardise/table.py`, `scripts/standardise.py` | done 2026-10-09 (1,376 reproduced; exploration scripts deleted) |
| 7 | `benchmarks/labels.py`, `benchmarks/measurements.py`, `configs/benchmarks/chemlex.yml`, `scripts/benchmark.py` | done 2026-10-09 (8,735 / 28.1 %; old check 8,454 rows / 28.3 % reproduced; old script deleted) |
| 8 | `positives/`, `io.write_table`, leakage counts | done for open sources 2026-10-09 (full ORDerly: 28,158 pairs, 1,177 HATU_DIPEA_DMF); the private run waits for Pistachio |
| 9 | adapters uspto, choriso, journals (`read_journals`; journals retired 2026-12-05), pistachio; `yield_from_text`; `configs/paths/cluster.yml`; sharded GPU mapping; BH via stage 6 | each adapter verified on a sample and its count; the positives per class compared with a re-runnable scratch count by InChIKey pair, every scratch-only pair with an `src` reject reason; grid of 20 scratch-only and 20 src-only pairs per class checked by hand |
| 10 | **Retired 2026-12-05** (BH has no test set; `excluded_dois` gone). Was: bh-hte-ood adapter (JnJ25 only, ADR 041) + `configs/benchmarks/bh_hte.yml` + `classes/buchwald_hartwig.yml` | structure count first (no outcomes); replicate rule; authors' 10 % label; main test and both-substrates-unseen subset; training reactions of the eight source papers removed by DOI; overlap by InChIKey at substrate, pair and reaction level (HiTEA is no longer a separate test) |

**Still to come (2026-12-05; not done, not described as done).**

| # | step | done when |
|---|---|---|
| 11 | ~~the candidate-list stage~~ **replaced 2026-12-06 by the plate step** (Jan's step 4, `docs/design/modeling.md`): a model-picked, a random and a popularity plate from the score table of a space (ADR 065). The scratch script read the mean-rank table, which no longer exists | the plate rule is written in modeling.md and in an ADR; tests green; nothing is frozen before Luka and Jan agree the spy source |
| 12 | ~~the `anionic_substrate` library rule~~ **done 2026-12-05, ADR 057** | a container is refused when some fragment of its source SMILES carries a negative formal charge borne by its carbon and nitrogen in sum: 89 of 9,635 containers with a SMILES, 15 of them in the amide frame and none in BH's; **no compound loses either frame** (amide 1,067, BH 933). `PYTHONPATH=src .venv/bin/python scratch/anion_rule_20261205/borne.py` |
| 13 | ~~one full re-run from stage 7a on the cluster, per class~~ **done 2026-12-05 (7a) and 2026-12-06 (space, F, S)** | space, F and S ran for both classes on the space `library` and for amide on the space `chemlex` (jobs 508612 to 508619, 508658 to 508660); S2a, S2b and S2c no longer exist (ADR 063) |
| 14 | re-measure the fold-width numbers | `scripts/counts/count_fold_width.py` summed adjacent buckets until 2026-12-05 (fixed: `reshape(rows, -1, width).sum(axis=1)`); every row below 2,048 bits was wrong, so ADR 018's width grid must be re-measured before it is cited |

## Open questions

**Reserved by Luka, still open (2026-12-05):** whether U's design is fair; the ORDerly leakage
question (settled: all 489 ORD datasets are monthly USPTO grant blocks, 1976-2016).

Two of that list were closed on the evening of 2026-12-05.

- **The acid SMARTS stays as it is**, `[CX3:1](=O)[OX2H1,OX1-]`, without a required carbon on the
  acyl carbon. The carbon is already required where it decides a positive: `formed_bond_smarts`
  is `[#6][#6X3:1](=O)[#7:2]`, so a formamide, urea or carbamate fails the product check and is
  counted there (774 of 133,778 positive pairs, 637 of them formamides, "Stage 6 at full scale").
  Adding `[#6]` to the role SMARTS would change nothing about P and would only change which
  inventory bottles get the acid role — a different plate frame for no measured gain. If the frame
  is ever in question, the count comes first (CLAUDE.md §8).
- **Whether B1 counts documents or distinct pairs** is moot: B1 was deleted with the baseline stack
  (ADR 054), and the comparison that named it is withdrawn (ADR 059).

The older list below dates from October and November. I have not checked each line against what was
decided since; the ones I can tie to the code are marked.

### PAYN development experiment (2026-11-10)

**Retired 2026-12-05.** Both experiments (ADR 033, ADR 034) are scratch work that read validation
labels and score them with the evaluation package. The validation sets and the package
(`src/platepu/evaluate/`) are deleted, and the pipeline has one model arm (`pair_hgb_spy`). The code
stays in `scratch/payn_*` as a record only; no part of it is the plan now.

ADR 034 adds two separately frozen development candidates: all-P regression and the same PAYN
RN sets with regression weight 0.1. It reuses ADR033's private input snapshots, freezes new
scores, then evaluates against the saved endpoint snapshot with amine-matched random and
pooled within-amine AUC. Experimental code: `scratch/payn_improvements_20261110/`.

ADR 033 specifies the authorized transductive PAYN experiment. Inputs are literature P with
yields, validation identities/structures only, and standardized substrate SMILES. A separate
evaluation process reads existing validation labels only after the source, config, models and
scores have been frozen. Implementation is experimental under `scratch/payn_transductive_20261110/`;
outputs use a new external private run directory. Synthetic correctness and boundary tests precede
fitting; no test/HiTEA reads, no historical-output replacement. See ADR 033 for exact choices.

- Which salts and organometallics keep their counter-ion as substrates? (list for config)
- First plate class: amide/SNAr (open data suffices) or a cross-coupling (Pistachio needed early)?
- Yield cut-off for positives (none, 10 or 20 %): chosen in step 8 from P sizes.
- How exactly is Chemlex conversion computed (wavelength, denominator)? Check Zhong et al., Methods.
- Answered, kept for the record: the cluster mapping setup and the sharding of stage 4 (both done,
  see Mapping and Stage 4 above); allowed dynamic bonds for BH (`[2]`, `configs/classes/buchwald_hartwig.yml`);
  the yield cut-off (`min_yield_pct: 20` in both class YAMLs).

## Narrow BH baseline (14 November 2026)

**Retired 2026-12-05.** The narrow flow was already retired on 2026-12-04 (Stage 6, "BH through
stage 6"). Its inputs were resolved-JSON artifacts, which is the journals lane, now deleted. What is
still the plan: the BH molecule policy. It lives in `standardise/bh.py` and is read by
`bh-mol-v2` (ADR 045), described in Stage 6. Nothing else below is built.

Authorized implementation, synthetic validation only; no corpus, mapper, benchmark or server run.
Amide stages, schemas and v2 identities remain unchanged. BH v1 covers intermolecular aryl/heteroaryl
Cl/Br/I substitution by carbon-bound primary/secondary amines. Other nitrogen/leaving-group classes
stay outside v1. Multiple sites are allowed when the mapped product identifies one transformation.

Inputs: one explicitly cleared resolved-JSON artifact, explicit document/licence/lineage metadata,
and an explicitly supplied compatible mapping-cache table. The adapter preserves parsed entry
and step JSON, artifact SHA-256 and positional locators alongside `ReactionRecord`. Original bytes
remain at the hashed source path; parsed JSON is not a byte-identical copy. Duplicate object keys
are rejected. Clearance metadata must name the exact artifact SHA-256, checked before JSON parsing.
Missing structures,
unknown roles, ambiguous products, templates and failures retain reasons; no name resolution,
product fallback, source mapping adoption or chemistry repair. Holds are checked before file reads.

Flow: adapter → existing canonical reaction SMILES → validated cached mappings → existing rxnutils
cleaning → BH graph/evidence gate → separate `bh-mol-v1` standardisation. Cache entries must match
exact inputs; conflicting entries, altered mapping payloads and broken joins stop the run. Missing
or failed mappings are recorded, never submitted automatically. Existing cleaning configuration is
unchanged. Full mapped reactants/product must reproduce one C–halogen loss and C–N formation;
whole-product comparison catches additional transformations. Experimental catalyst evidence remains
same-occurrence, source-typed and independent of graph classification. Missing Pd is unknown, not U.

BH molecule policy: reject disconnected substrates rather than choosing the largest fragment;
otherwise reuse existing canonicalisation/key primitives without amide synonyms/counter-ion drops.
Keep charges, stereo and isotopes. Conditions remain raw, not converted into the amide condition key.
Full keys identify exact pairs; flat keys are conservative leakage groups, not exact identities.
Numeric percent yield ≥20, no explicit failure/template, same-step Pd catalyst and no Cu/Ni support
define candidate eligibility, not training approval. Missing/conflicting evidence stays reviewable.

Outputs: occurrence dispositions with raw evidence, keys and reasons, retained per occurrence; no
training positives or P/U split. All new output is private through the guarded writer. A manifest is
published last, only in a new output directory, with input/code/config/environment hashes and stage
timings. Synthetic tests cover adapter errors, graph/evidence separation, site ambiguity, salts,
cache misses/conflicts and a real rxnutils end-to-end flow. Existing amide tests pin regression.
The initial CLI is bounded to 10,000 steps and 64 MiB source bytes (128 MiB / 50,000 rows for its
explicit cache subset); parsing over 300 s stops before chemistry. Real-data
pilot and cache compatibility approval remain separate work; no performance claim before measurement.

# Modeling plan — amide coupling, HATU / DIPEA / DMF

Status: accepted 2026-10-09 (ADR 003, `docs/decisions/003-pu-model-amide-hatu.md`); remaining open
items are marked **[open]**.

> **Retired on 2026-12-04, on Luka's decision of that day** (the dead-code survey
> `scratch/cleanup_survey_claude.md`, sections 2a to 2c). None of the following was reached by any
> command that produced a table of the current tree — 906 stage reports were checked. Everything
> listed here is in git history at commit `966825c`, which is the last commit that contained it.
> The ADRs that cite these files are Accepted and are **not** rewritten (CLAUDE.md §8); this note is
> the record, and the tenses below are corrected where the text would otherwise read as present.
>
> - **The Chemlex family split**: `src/platepu/benchmarks/split.py` (`family_split`),
>   `scripts/benchmark_split.py`, `tests/test_benchmark_split.py`,
>   `tests/test_benchmark_split_script.py`. Stage `benchmark_split` never ran in the current tree and
>   nothing read its `validation.parquet` / `test.parquet`; ADR 046 made AIChemEco the amide
>   validation set and `score/sets.py` reads the labels directly. Cited by ADR 008 and ADR 009.
>   **What is lost:** `family_split`'s seal rule — it raised when no row of the split column equalled
>   `test`, and `scripts/benchmark_split.py` aborted when the two sides shared one substrate. The
>   single Chemlex test read of ADR 041 has no reader yet, so if that rule is wanted again it must be
>   rebuilt inside stage E rather than recovered by habit.
> - **The pair K-NN probe**: `src/platepu/score/pair_knn.py`, `tests/test_pair_knn.py`, and the three
>   October count scripts that were its only callers — `scripts/counts/count_anchor_ablation.py`,
>   `count_block_ladder.py`, `count_pipeline_control.py`. Cited by ADR 020, ADR 021 and ADR 023; the
>   numbers they produced (0.6843 anchored against 0.6867; 0.859 / 0.879 for the pipeline control;
>   ADR 020's block ladder) stay in those records and in `LAB_JOURNAL.md`. ADR 021 listed the three as
>   publishable, so republishing them means restoring them from `966825c`, not rewriting them.
> - **B3, `additive_scores`** in `src/platepu/score/baselines.py`, and the B3 half of
>   `tests/test_score_baselines.py` and `tests/test_score_baselines_oracle.py`. B3 never ran at full
>   scale (ADR 051 item 7) and did not differ from B2. The name `B3` stays in `NOT_RUN`, so a config
>   that lists it is still refused by its own name.
> - **The six October S2 model configs**: `configs/models/pu_spy_morgan.yml`,
>   `pu_spy_morgan_centre.yml`, `pu_score_spy_morgan.yml`, `pu_score_spy_morgan_centre.yml`,
>   `pu_score_naive_morgan.yml`, `pu_score_naive_morgan_centre.yml`. ADR 030 moved the primary block
>   to `morgan_near`; no run of the current tree used these. Cited by ADR 027 and ADR 028. The
>   October `morgan` / `morgan_centre` S2 results are reproducible only from `966825c`.
> - **`configs/models/unlabeled_both_sides_k10.yml`**, the anchor ablation's both-sides draw rule.
>   Only the October ablation used it. `tests/test_unlabeled_literature.py` no longer parametrises
>   over it.
> - **Four unused names**: `MORGAN_CENTRE` (`score/baselines.py`), `CLASSIFIED_SCHEMA`
>   (`classify/engine.py`, also dropped from its `__all__`), `STANDARDISED_SCHEMA`
>   (`standardise/table.py`) and `read_cache` (`reactions/mapping.py`, test-only). The
>   `classified_schema(ids)` and `standardised_schema(ids)` functions they called are live and
>   untouched; `cache_parts` is live and untouched.
>
> **Not retired, and why.** The `bh-mol-v1` branch of `BHStandardiser` and of `substrate_policy`
> stays: ADR 045 replaced it with `bh-mol-v2` but records that `bh-mol-v1` is the `std_version`
> written into every BH table that already exists, and the branch is the live refusal path for a
> multi-fragment SMILES that v2 falls back to. `ResolvedMetadata.held` stays: it is the active guard
> that raises `held document: content was not opened`, pinned by `tests/test_bh.py`.
> `evaluation_lineage_flag` stays because `ResolvedBatch.evidence`, which carries it, was not retired.
> The licence value `noncommercial` stays: `ingest/chemlex.py` stamps it and `io.LICENCE_PRECEDENCE`
> ranks it (ADR 009).

> **Retired on 2026-12-05, on Luka's decision of that day.** The project is now data preparation, the
> spy PU method, and the transfer to the group's lab inventory, ending in a ranked candidate list
> for a plate. Model comparison, the baselines, stage E and the validation benchmarks are out. The
> full record of what changed in the code is `scratch/prune_docs_20261205/CHANGELOG.md`; the
> 61 deleted files are in `scratch/prune_docs_20261205/deleted.txt`. Nothing was committed when
> this was written, so the last commit that still holds all of it is `966825c`.
>
> The rule I applied to the benchmarks: **a test set stays only if its data moves largely in the
> same chemical space as the literature corpus.** I measured it as nearest-neighbour Tanimoto on
> Morgan r=2, 2048 bits, against P, with 1,000 random P substrates against the rest of P as the
> control (`scratch/chemspace_20261205/`, cluster job 503389):
>
> | set | share already in P (exact) | share with NN >= 0.6 | P-vs-P control |
> |---|---|---|---|
> | Chemlex acid | 59.6 % | 0.862 | 0.745 |
> | Chemlex amine | 26.7 % | 0.394 | 0.695 |
> | JACS.25, JnJ25 | 6-12 % | 0.18-0.24 | - |
> | AIChemEco | 96 % | - | - |
> | the inventory | closest of all | - | - |
>
> Chemlex stays, as the amide test set. JnJ25 and JACS.25 go. AIChemEco goes: 96 % of it is already
> in P, so it measures nothing new. **Buchwald-Hartwig has no test set at all.**
>
> What this file still describes as current, after the corrections below: stage F (one fingerprint
> and the size), stage U (one sampling rule), stage S with **one arm** (`ARM = "pair_hgb_spy"`),
> **one fingerprint block** (`morgan_near`) and **one scored set** (`library`). What it keeps only as
> the record of an agreement, each marked `Retired 2026-12-05` at the head of its section: the
> baseline ladder S1, the naive arm, the size control G, stage E, the anchor ablation, the
> validation set, and the Setting-4 protocol. Numbers in those sections were measured when they
> were written and **have not been re-measured**.
>
> **Superseded on 2026-12-06 by ADR 063** for everything after stage 7a: the paragraph above
> still names stage U and S2, and both are gone. The first section below, "The model since
> 2026-12-06", is the current design; every later section that describes stage U, S2, S2b or
> stage S at full scale is marked `Retired 2026-12-06` at its head.
>
> **Not built, and not to be read as built:** the candidate-list stage. **Not done:** the cluster
> re-run from stage 7a. The stage F schema changed, so `features_sha256` changed, and F, S2a x 8,
> S2b x 8 and S2c must all run again per class. (The `anionic_substrate` library rule WAS built on
> 2026-12-05, ADR 057.)

## The model since 2026-12-06: the spy method on a space (ADR 063)

**This section is the current design of everything after stage 7a.** Where a later section of this
file disagrees with it, this section is right and the other is history.

I follow Jan's four steps. (1) P is the literature's positive pairs, from stage 7a. (2) U is the
**applicability space**: every pair we could put on a plate, built as the cross product of a
laboratory's substrates. (3) A PU model is fitted on P against that U. (4) The test is a plate: the
wells the model picks against wells picked at random, both from U. The step that picks both
plates is built ("The plate" below); no plate is frozen and none has been run.

The literature-built unlabeled space is gone: its sampler, its eight draws, its gate, the per-draw
S2a and S2b runs, the mean rank over draws and the hash binding between them. U is one table that
follows from the space, so one run does the whole stage.

### A space

A space is the list of substrates a laboratory can reach, as one table in the library's shape:
`role`, `key_stereo`, `key_flat`, `smiles`, `std_version`, `licence`. The space is an **input** of
stage F and stage S, named on the command line, so the same code and the same config rank any
laboratory's shelf.

**One path rule, for every space of every class:** `private/spaces/<class>/<space>.parquet`, with
`<space>.rejected.parquet` and `<space>.report.json` beside it. `io.space_path(root, class_name,
space)` is the one place that turns a name into that path. A name is lower-case letters, digits and
underscores; anything else is refused, so a name can never walk out of the folder. No name is
special: a second inventory or a new reaction class is a new table, and no code changes.

| who writes a space | from what | what it rejects |
|---|---|---|
| `scripts/library.py CLASS INVENTORY ROOT --space NAME [--test BENCHMARK]` | an inventory export | the library's reasons (no role, both roles, salts, …) and, with `--test`, every substrate of that benchmark |
| `scripts/benchmark.py NAME ROOT RAW` | the structure columns of the benchmark's label table, never an outcome column | a substrate that is not a single-site substrate of its role (`not_single_site`) |

Both go through one function for the role check (`classify.groups.single_site_role`), so a
substrate means the same thing in every space. Today's spaces: `library` for both classes (495
acids × 519 amines; 503 electrophiles × 430 amines) and `chemlex` for amide coupling (271 acids ×
184 amines as stereo keys, 259 × 180 as flat keys; one acid rejected as `not_single_site`).

The Chemlex space is the rehearsal of the plate on another laboratory's substrates. Its structures
enter the fit as U; its outcomes are read once, later, by a separate step (ADR 059, ADR 061).

### Stage F — features of a space

`scripts/features.py CLASS ROOT --space NAME` reads the positives (every family) and the space
table, and writes `private/features/<class>/<space>.parquet` with its report. One row per substrate
(`key_stereo`): the `morgan_near` count fingerprint and `n_heavy_atoms`. The columns `in_positives`
and `in_space` say which input a substrate came from. The positives are read by their structure
columns only. The report records the class, the space, the whole feature config, the sha256 of the
positives and of the space table, and the sha256 of the class config. Stage S checks every one of
them (ADR 056), so fingerprints left over from other inputs are refused.

### Stage S — one run ranks the space

`scripts/score.py CLASS ROOT --space NAME --config configs/models/<stem>.yml`

**Reads**, each with an explicit column list: the positives, `positives/<class>/reported.parquet`
(every pair anybody reported for the class, positive or not), the space table and the stage F table
of that space.

**Checks first:** the stage F table against the run (above), and that every positive pair of every
family is in the reported table, with no missing key in either. The two are written by one stage 7a
run; a reported table from another run would let a pair that worked under another condition family
into U as a negative.

**Does**, in this order:

1. **P** is the positives of the config's `p_width` (`all`, or one condition family), one row per
   flat key pair. The fingerprints do not see stereochemistry, so two stereoisomers of a pair are
   one training example.
2. **The grid** is every role-A substrate of the space with every role-B one
   (`library.pairs.library_pairs`).
3. **U** is the grid without the pairs somebody already reported (`score.pairs.split_grid`, on flat
   keys). A grid pair that is in P leaves with the reason `pair_in_p`; one that was reported for the
   class but is not in this run's P (another condition family, a low or missing yield) leaves as
   `pair_reported`. Known pairs are written to the rejected table and are not ranked. This is the
   only leakage rule, and it is the same for every space.
4. **Spies.** `spy_fraction` of P, drawn with the seed and rounded down, is hidden in U.
5. **Out-of-fold scores.** A gradient-boosted classifier is fitted `n_folds` times on (P without
   the spies = 1) against (U and the spies = 0); every row is scored by the model that did not see
   it.
6. **Threshold.** The k-th largest spy score, with k = ceil(`spy_recall` × number of spies). A spy
   at the threshold counts as recalled.
7. **Reliable negatives** are the U rows strictly below the threshold.
8. **Final fit**: all of P against the reliable negatives. Its probability is the `score` of every
   U row.

**Writes** `private/scores/<class>/<space>/<stem>.parquet`, one row per U pair:

| column | type | meaning |
|---|---|---|
| `key_a_stereo`, `key_b_stereo`, `key_a_flat`, `key_b_flat` | string | the pair |
| `substrate_a`, `substrate_b` | string | the two SMILES of the space table |
| `spy_score` | float32 | out-of-fold score of step 5 |
| `reliable_negative` | bool | step 7 |
| `score` | float32 | step 8; the plate is picked by this |
| `std_version`, `licence` | string | one value each; the licence is the strictest of P's and the space's |

and beside it `<stem>.rejected.parquet` (the known grid pairs with `reason`) and
`<stem>.report.json`:

- identity: `stage` (`score`), `class`, `space`, `config`, `p_width`, `std_version`;
- inputs: `rows_in` (`positives`, `reported`, `space_a`, `space_b`, `substrates`) and
  `inputs_sha256` (`positives`, `reported`, `space`, `features`); `table_sha256`, the bytes of the
  score table, written last so that a report beside a table from another run can be told apart;
- the grid: `grid_pairs`, `known` (`pair_in_p`, `pair_reported`), `rows_out` (the U pairs);
- the spy step: `n_positives`, `n_spies`, `spy_recall_configured`, `spy_recall_realised`,
  `threshold`, `n_reliable_negatives`, `reliable_negative_share`, `spy_score_deciles`,
  `unlabeled_spy_score_deciles`;
- **the spies that lie in the grid**: `n_spies_in_grid` and `in_grid_spy_recall`, the share of them
  at or above the threshold (`null` when there are none). These are the only spies made of the
  space's own substrates, so this number says whether the threshold means anything for the pairs
  hidden in U. Measured on 2026-12-06 it is the weak point of the method, see below;
- the final scores: `score_deciles`, `n_distinct_scores`, `largest_tie`, `spearman_heavy_atoms`
  (score against the pair's summed heavy atoms).

**Refuses**: a width the class does not declare or that selects no positive; an empty U; a spy
fraction that rounds down to no spy; a class with fewer rows than folds; no reliable negative;
inputs of two standardisations or a row without one; a pair key the feature table lacks; a stage F
table this code did not write, or built for another class, space, positives table, class config or
feature setting; a reported table that lacks a positive pair.

**No label, no metric.** The stage opens no outcome column of any benchmark.

### The config

`configs/models/pu_spy.yml`, `pu_spy_hatu.yml`, `pu_spy_xantphos.yml`, which differ in `p_width`,
and `pu_spy_grid.yml`, which is `pu_spy.yml` with `spy_source: in_grid` (ADR 066).

| key | value | read by |
|---|---|---|
| `p_width` | `all`, or a condition family of the class | step 1 |
| `spy_source` | `all`: spies are drawn from all of P; `in_grid`: only from the positives that are pairs of the space | step 4 |
| `spy_fraction` | 0.20, of the candidates `spy_source` names | step 4 |
| `spy_recall` | 0.95 | step 6 |
| `n_folds` | 5 | step 5 |
| `learner_params` | `max_iter: 200`, `early_stopping: false` (both required) | every fit |
| `seed` | 20261102 | the spies, the folds and the learner |

The loader refuses a missing, unknown or wrongly typed key (ADR 060).

### Code

| module | holds |
|---|---|
| `score/config.py` | `SpyConfig`, `load_spy_config(path)` |
| `score/pairs.py` | `split_grid(grid, positives, reported) -> (unlabeled, known)`, `pair_matrix(pairs, substrates)`, `one_std_version(tables)` |
| `score/fit.py` | `fit(features, target, params, seed)`, `probability(model, features)`, `out_of_fold_scores(features, target, n_folds, params, seed)` |
| `score/spy.py` | `pick_spies(n_positives, spy_fraction, seed)`, `spy_threshold(spy_scores, spy_recall)`, `run_spy(features, n_positives, config) -> SpyRun`, `spy_report(run, spy_in_grid, pair_heavy_atoms, config)` |
| `scripts/score.py` | reads, checks the stage F table, calls the four modules, writes |

`run_spy` takes the pair matrix with P in rows `[0, n_positives)` and U after them. `SpyRun` holds
`spy` and `positive_spy_score` (one per positive), `threshold`, and `spy_score`,
`reliable_negative` and `score` (one per U row).

### The plate — a model-picked, a random and a popularity plate (ADR 065; nothing frozen)

`scripts/plate.py CLASS ROOT --space NAME --config configs/models/<stem>.yml`, settings in
`configs/plate.yml` (`n_a: 8`, `n_b: 12`, `seed`). It reads the score table of the space and its
known pairs, after checking the table against its report's `table_sha256`, and the positives at
the score report's `p_width`, one row per flat pair.

1. Every pair of the grid gets a **utility**: its percentile rank among the unlabeled pairs, 0 for
   a known pair.
2. One bottle per flat key (the first stereo key).
3. **Model plate:** for every role-B bottle, the `n_a` role-A bottles that rank best with it, then
   the `n_b` role-B bottles that rank best with those; the matrix with the largest summed utility
   wins.
4. **Random plate:** `n_a` and `n_b` bottles drawn uniformly with the seed.
5. **Popularity plate:** every unlabeled pair is scored (positive pairs of its role-A compound
   + 1) × (positive pairs of its role-B compound + 1), on flat keys; steps 1 to 3 are then applied
   to that ranking. No model is involved. It is the control for "popular bottles work".
6. Writes `private/plates/<class>/<space>/<stem>.parquet` (one row per well, three arms `model`,
   `random`, `popular`; a known well keeps its place with its reason and no score) and a report
   (per arm: wells, known wells, the model's mean and lowest percentile of the unlabeled wells;
   `wells_shared` between the model plate and each of the other two; the hashes of the scores,
   the known pairs, the positives and the table).

Code: `score/plate.py` (`PlateConfig`, `load_plate_config`, `grid_pairs`, `utility_matrix`,
`pick_model`, `pick_random`, `popularity_scores`, `plate_wells`, `arm_summary`). The counts behind the rule, and the
finding that the model plate is made of the literature's most used bottles, are in ADR 065.

### The read — a benchmark's outcomes, once (ADR 064, accepted 2026-12-06; made the same day)

`scripts/benchmark_read.py NAME ROOT --config configs/models/<stem>.yml`. The benchmark's space
has the benchmark's name. The settings are the `read` block of `configs/benchmarks/<name>.yml`:
`condition_family`, `k` (96, one plate), `n_draws` (2,000), `seed`.

1. Check that the score table is the one its report describes (`table_sha256`).
2. From keys and the condition column only: the rows measured under the family, joined to the
   score table on stereo keys, one row per flat pair. That is the **panel**. It gets its two
   reference columns (`random`: the scores shuffled; `size_only`: the smaller pair first) and is
   written to `private/evaluation/<name>/<stem>.parquet`.
3. Only now is the `label` column opened. A flat pair keeps a label when every measured stereo row
   of it has one and they agree.
4. For the model and for both references: the pooled within-amine statistic with its pigeonhole
   interval; the same over comparisons whose two acids share a heavy-atom decile; the positives in
   the best `k`. Beside them, what `k` random pairs of the panel find.
5. The report is `<stem>.report.json`. **If it or the panel exists the script refuses to run**:
   that read was made.

Code: `benchmarks/statistic.py` holds the statistics as pure functions (`group_wins`,
`pooled_auc`, `pigeonhole_interval`, `within_amine`, `same_stratum`, `top_k_hits`, `random_hits`,
`blind_panel`, `attach_labels`, `ReadRule`). It is the only step besides `scripts/benchmark.py`
that opens an outcome column (ADR 061).

**The read was made on 2026-12-06** (job 510079, after commits `9ae1065` to `82dfe9e`). Primary
(HATU model): within-amine 0.557, interval 0.487 to 0.624, so inconclusive by ADR 064 item 9;
same size decile 0.518; 78 positives in the best 96 against 29.9 (21 to 39) for a random 96, base
rate 31.0 % of 6,092 pairs. Class-width model: 0.559 (0.495 to 0.626), 0.528, 76. Size only: 0.503
and 36. The full table and its reading are in the journal entry of that night.

### The production runs (2026-12-06, Reaction, jobs 509357 to 509365)

| | amide, all | amide, HATU | BH, all | BH, Xantphos | Chemlex space, all | Chemlex space, HATU |
|---|---:|---:|---:|---:|---:|---:|
| P (flat pairs fitted) | 123,870 | 19,116 | 17,321 | 2,512 | 123,870 | 19,116 |
| grid pairs | 256,905 | 256,905 | 216,290 | 216,290 | 49,864 | 49,864 |
| known: in P / reported | 2,822 / 3,499 | 148 / 6,173 | 724 / 1,451 | 25 / 2,150 | 7 / 16 | 3 / 20 |
| U (ranked) | 250,584 | 250,584 | 214,115 | 214,115 | 49,841 | 49,841 |
| spies | 24,774 | 3,823 | 3,464 | 502 | 24,774 | 3,823 |
| threshold | 0.208 | 0.096 | 0.079 | 0.005 | 0.615 | 0.415 |
| U called reliably negative | 98.3 % | 99.8 % | 99.1 % | 99.0 % | 99.9 % | 99.9 % |
| spies in the grid / recalled | 458 / 29.7 % | 24 / 8.3 % | 119 / 39.5 % | 4 / 50 % | 0 / – | 0 / – |
| Spearman, score against pair size | −0.09 | −0.04 | −0.07 | −0.01 | −0.40 | −0.39 |

Read with the section below: on every space the spy step removes almost nothing from U, and the
spies that are made of the space's own bottles are mostly below the threshold. On the Chemlex space
the score falls with molecular size (−0.40), which it does not on our shelf.

### The two spy sources, and the three plates (2026-12-06, label-free; ADR 066, ADR 065)

Jobs 509761 and 509762 (`pu_spy_grid.yml` on the space `library`), against the class-width runs of
the table above; `scratch/spy_sources_20261206/compare.py`.

| | amide, `all` | amide, `in_grid` | BH, `all` | BH, `in_grid` |
|---|---:|---:|---:|---:|
| spies | 24,774 | 463 | 3,464 | 129 |
| threshold | 0.208 | 0.026 | 0.079 | 0.0046 |
| U called reliably negative | 98.3 % | 31.5 % | 99.1 % | 62.6 % |
| in-grid spies above the threshold | 29.7 % | 95.0 % | 39.5 % | 95.3 % |
| Spearman between the two rankings | 0.947 | | 0.957 | |
| best 96 pairs shared | 0 | | 64 | |
| model plates: wells shared | 2 | | 36 | |

The two sources agree on the shelf as a whole and disagree at the top, where the plate is picked.
Luka chose `all` as the method on 2026-12-06 (ADR 066); `pu_spy_grid.yml` stays as the comparison. The three plates of every ranking: the model plate has
no known well and a mean percentile of 0.992 to 0.999; the popularity plate has no known well and
the model rates it 0.85 (amide) and 0.96 to 0.97 (BH); the random plate sits at 0.39 to 0.59. The
model and popularity plates share no well except two on BH Xantphos.

### What the first measurement says (2026-12-06, label-free)

`scratch/jan_design_20261206/spy_on_grid.py`, jobs 508268 and 508269 on Reaction, the library as
the space, `p_width: all`:

| | amide | Buchwald-Hartwig |
|---|---:|---:|
| P | 128,382 | 17,668 |
| grid pairs (stereo rows) | 256,905 | 216,290 |
| grid pairs in P | 2,822 | 724 |
| rank-AUC, spies over U | 0.993 | 0.995 |
| share of U called reliably negative | 98.5 % | 98.6 % |
| spies in the grid | 458 | 130 |
| in-grid spies at or above the threshold | 29.7 % | 44.6 % |
| Spearman, spy score against pair heavy atoms, within U | −0.13 | −0.10 |

The spies are literature pairs and the grid is shelf molecules, and the classifier tells the two
apart almost perfectly. So the threshold sits far above the grid: nearly all of U becomes a
reliable negative, and most known positives made of shelf molecules would have been called negative
too. In effect the final model is P against the whole grid. Inside the grid the score does not
follow molecular size. This is reported, not fixed: the test is the plate (ADR 062 item 8).
Drawing the spies only from the pairs in the grid would give a threshold in the right place for our
shelf (40 % and 64 % of U), but the Chemlex grid holds 6 literature positives, so that rule cannot
run on every space. `score.spy.pick_spies` is the one function to change if we decide otherwise.

## Question and setting

Which acid × amine pairs from our lab inventory work under HATU + DIPEA + DMF? I want a ranking of
pairs good enough to pick a plate: the model-picked wells should have a higher hit rate than random
wells.

- **Positives P:** amide couplings (acid + true amine) reported in ORDerly under a condition containing
  HATU, DIPEA and DMF, after the class filters (`docs/design/rebuild.md`, stage 7a). Size: from the full
  ORDerly run (expected ~1,000–1,500 pairs).
- **Unlabeled U:** acid × amine pairs of the lab inventory, 529 × 538 ≈ 285 k, minus pairs in P.
- **Validation (redefined 2026-10-22; retired 2026-12-05, no validation set is a model input any
  more, see "Validation set" below):** every labelled Chemlex row in the HATU family whose acid and
  whose amine appear nowhere in the test side, excluded on the flat (stereo-agnostic) InChIKey:
  2,615 reactions, 29.14 % positive. It used to be Chemlex's own `both_unseen == "train"` side alone
  (1,725 reactions, 32.8 % positive, 53 amines); that side shared 5 acids and 1 amine with the test
  side as stereoisomers. **Test:** both-unseen *test* side, 1,313 reactions (unchanged), read once at
  the end. Details under "Validation set" below.

## Model inputs (built 2026-10-09; written down 2026-10-20)

These three steps were built before this section existed (CLAUDE.md §2); it describes them as they
are. Each writes a table, a report and, where rows can be dropped, a rejected table through `platepu.io`.

| step | code | reads | writes | verified by |
|---|---|---|---|---|
| lab library | `library/inventory.py`, `scripts/library.py` | the inventory export (xlsx, header on row 3; internal) and the class YAML | `private/library/<class>.parquet`: one row per compound (by `key_stereo`) with its role, containers, name, CAS; `.rejected.parquet` per container: `no_smiles`, `unparsable`, `neutralise_failed`, `fragment_ambiguous`, `no_inchikey`, `metal_salt` (ADR 045, 48 amide containers counted 2026-12-04), `anionic_substrate` (ADR 057, 89 containers counted 2026-12-05), `no_role`, `both_roles`, `multiple_groups`, `test_substrate` (ADR 047 item 2) | `tests/test_library.py`; full export 10,212 containers → 529 acids, 538 amines (October count, not re-measured). Since 2026-12-05 `library_table(inventory, rule, std, test_keys)` has no `in_validation` column and refuses `test_keys` that does not name exactly the class's roles; `scripts/library.py --test` is **required for a class that has a test set and refused for one that has none**, decided by `io.class_test_benchmarks` from `configs/benchmarks/*.yml` and never by the operator's word (data-guardian BLOCK, 2026-12-05) |
| unlabeled U (October; **retired 2026-12-01**, ADR 051 item 6, kept at `dccab9c`; replaced by `library/pairs.py` and the stage S1 overlap report) | `library/unlabeled.py`, `scripts/unlabeled.py` | the library, the positives, the benchmark validation set | `private/unlabeled/<class>/<family>.parquet`: every role-A × role-B library pair not in P of the family (by stereo keys); report: overlap of lab and validation substrates with P (flat keys) | `tests/test_unlabeled.py`; 284,600 pairs, 2 lab pairs in P against the rebuilt P of 2026-10-29 (284,595 and 7 before it) |
| U literature | `positives/unlabeled.py`, `scripts/unlabeled_literature.py` | the positives at `family = "all"`, the U config | `unlabeled/<class>/<config>.parquet`: one row per drawn counter-pair, one side replaced from the same heavy-atom decile, P subtracted on flat pair keys | `tests/test_unlabeled_literature.py`; the joint size probe at ~0.5 against a uniform-U control |
| S2a reliable negatives | `score/pu.py`, `scripts/score_pu.py` | features, positives, U, the S2 config | `pu/<class>/<config>.negatives.parquet`: one row per U pair and per spy, with its spy score and whether it is a reliable negative | `tests/test_score_pu.py`; realised spy recall equals the configured 0.95 |
| S2b PU scores | `score/pu_scores.py`, `scripts/score_pu_scores.py` (written and run on all six configurations, 2026-11-02) | features, positives, the S2a negatives, the library cross product (the validation pairs were a third input until 2026-12-05) | the stage S score layout, one row per (arm, feature block, scored pair); since 2026-12-05 the scored set is the library cross product only, and the validation pairs are gone | two runs identical (the B2 and B8 reproduction went with the baselines) |
| validation / test (**retired 2026-12-04**, kept at `966825c`; ADR 046 made AIChemEco the amide validation set and `score/sets.py` read the labels directly; **the validation set itself retired 2026-12-05**, `ingest/aichemeco.py`, `ingest/bh_hte.py` and their configs are deleted; `configs/benchmarks/chemlex.yml`, the amide test set, is the only benchmark left) | `benchmarks/split.py`, `scripts/benchmark_split.py` | `private/benchmarks/<name>/labels.parquet`, the family from the class YAML | `private/benchmarks/<name>/<family>/validation.parquet` and `test.parquet` (split `test`); labelled reactions in the family only (`in_family`); the report records `shared_acids` and `shared_amines` | `tests/test_benchmark_split.py`; Chemlex HATU_DIPEA_DMF 2,615 / 1,313, 0 shared acids, 0 shared amines (flat keys) |

### Validation set (redefined 2026-10-22)

**Retired 2026-12-05.** No validation set is a model input any more. My rule: a test set stays only
if its data moves largely in the same chemical space as the literature corpus. AIChemEco fails it:
96 % of it is already in P, so it measures nothing new (table at the head of this file; command and
cluster job there too). JnJ25 and JACS.25 fail it as well (6-12 % exact overlap with P, NN >= 0.6 for
0.18-0.24). Chemlex passes and stays, as the amide **test** set, read once (ADR 041). The Chemlex
validation split described below is older still and went on 2026-12-04. Stage F and the library
detached the validation input the same day, after I measured that no key it shares with P or the
library carries a second SMILES, so no kept substrate's representative SMILES or fingerprint
changed. The section below is the record of the 2026-10-22 redefinition.

The reasoning was in the module docstring of `src/platepu/benchmarks/split.py` (retired 2026-12-04,
kept at `966825c`; see the note at the top of this file). The fingerprints are
chirality-blind, so two stereoisomers carry the identical feature vector. A substrate that is in the
test side as one stereoisomer and in validation as another is therefore a leak. Validation is every
labelled row of the family whose acid and whose amine are absent from the test side, compared on the
flat key.

**Retired 2026-12-05.** The two positive rates in this table and in the bullet above (29.14 % and
32.8 %) are shares of Chemlex labels, measured in October over the rows Chemlex's own split calls
non-test. Since ADR 055 the whole Chemlex table is our one test set and ADR 061 forbids a statistic
of any of its labels before the single pre-registered read, so the stage report no longer writes
them and they are **not re-measured**. They stay here as the record of what the retired validation
layer was.

| quantity | value |
|---|---|
| labelled rows read in | 8,883 |
| validation reactions | 2,615 |
| validation positive rate | 29.14 % (retired, see the note above) |
| test reactions | 1,313 (unchanged) |
| validation acids | 95 stereo keys, 94 flat |
| validation amines | 113 stereo keys, 112 flat |
| acids / amines shared with the test side (flat) | 0 / 0 |
| rows of the old validation set now excluded | 150 |

The flat counts (94 and 112) are the ones that matter statistically: one acid pair and one amine pair
collapse to a single feature vector. The old validation set (53 amines) is not a subset of the new one:
150 of its rows carried a stereoisomer of a test substrate (5 acids, 1 amine) and are gone.

    uv run python scripts/benchmark_split.py chemlex amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived_samples

That command produced the counts above. It no longer runs: the script was retired on 2026-12-04 and
is in git history at `966825c`.

Inventory-derived tables (library, its rejected containers, U) carry `licence = "internal"`, so
`write_table` refuses them outside `private/` (ADR 004, 2026-10-20). Chemlex-derived tables carry
`licence = "noncommercial"` for the same reason and under the same guard, the labels and the
validation and test tables included, which is why they sit under `private/benchmarks/` (ADR 009,
2026-10-22). No script writes a licence value any more: every stage reads it from its input and
merges with `io.strictest_licence`, so a substrate seen in both the inventory and validation comes
out `internal` and one seen only in validation comes out `noncommercial`.

## What the literature says (and what it does not)

**PAYN** (Boser, Spies, Glorius, *JACS* 2026, 148, 15066): one-shot *spy* PU. A CatBoost classifier
separates P from U with 20 % of P hidden in U as spies. The threshold keeps 95 % of the spies above
it, and U below it becomes "reliable negatives" (yield 0). A CatBoost regressor is then trained on P +
reliable negatives. Features: ECFP r=2, 2048 bits per component, concatenated. No class prior. P and U
are *simulated* by hiding negatives at random inside four fully labelled HTE sets (Buchwald–Hartwig,
Ni borylation, Suzuki), so SCAR holds by construction. P:U is 1:1. Evaluation is random 5-fold CV
inside the same set (yield MAE); there is no ranking metric, no amide coupling, no real literature
bias and no transfer to another source. Our setting differs on all of these points, so their settings
are a starting point, not an answer.

**Chemlex** (Zhong et al., *Nat. Commun.* 2025, 16:4522; CC BY-NC-ND 4.0):
- HATU 2.0 eq, base 3.0 eq, 0.08 M in DMF, 30 min at rt/30 °C. That is much shorter than typical
  literature conditions.
- Conversion = product area % / (1 − reagent area % − acid *or* amine area %) at 254 nm, with no
  response factors.
- Substrates were picked to match Pistachio's acid and amine type proportions. About 5,600 reactions
  were *designed as likely negatives* (weak nucleophiles, hindered pairs), which explains the
  sulfonamides, amidines and similar "amines" we found. The released file does not flag them.
- Both-unseen split: grid sorted, a corner block is test, off-diagonal blocks discarded (our 4,475
  unlabelled rows).
- Their best supervised model (DRFP + Bayesian NN) reaches AUC 0.79–0.81 on both-unseen over all
  conditions, with no per-condition result. That is a rough ceiling for a model that never saw Chemlex
  labels.

**PU theory** (Bekker & Davis, *Mach. Learn.* 2020):
- Our data are the *case-control* scenario: P from one source, U from another.
- A ranking needs no class prior if SCAR holds.
- Under SAR (propensity e(x) depends on attributes) the classifier can be reweighted, but the prior is
  not identifiable from PU data alone: it needs outside knowledge (here, Chemlex) or tuning.
- Propensity attributes should be *usage* statistics (literature frequency of a substrate,
  availability, year), not structure, or "gets reported" and "works" cannot be separated.

**Reporting bias** (Beker et al. *JACS* 2022; Strieth-Kalthoff et al. *Angew.* 2022): literature-trained
models often do no better than substrate popularity. Popularity is therefore a required baseline.

**Domain shift** (web research; to verify before citing: Hammoudeh & Lowd 2020; Kumagai et al. 2024,
2025): P substrates are literature molecules, U substrates are inventory molecules. A P-vs-U
classifier can learn "literature-like vs inventory-like" instead of reactivity. This is the main risk.

## Plan

**Retired 2026-12-05, except one line of it.** What is built from this plan is the spy arm of M1
item 2, as `ARM = "pair_hgb_spy"`. M0 (the baselines) went with the S1 stack, and the M2 checks
and the Chemlex-validation evaluation went with stage E and the validation benchmarks. The plan is
kept as the record of the 2026-10-09 agreement. Chemlex is still the amide test set, read once.
M2 item 4 (the inventory as U) was already replaced by ADR 008 item 4: U is built from the
literature.

**M0 — baselines** (no PU):
1. random;
2. substrate popularity: acid count × amine count in literature amide couplings (all ORDerly couplings,
   not only HATU);
3. nearest neighbour: Tanimoto of the pair to the closest P pair;
4. additive: acid score + amine score, each from how often similar substrates appear in P;
5. chemist rule: amine class (aliphatic primary > secondary > aniline > heteroaryl amine) and
   steric hindrance at the reacting atoms.

**M1 — PU models** (decided 2026-10-09: PAYN-style, including its yield-regression step):
1. P vs U classifier (CatBoost; the SCAR baseline);
2. PAYN: spy classifier (spy rate 0.2, tolerance 0.05) → reliable negatives at yield 0 → CatBoost
   regressor on P (literature yields) + reliable negatives;
3. bagging PU, as a variance-reduced version of (1).

The regressor predicts a yield on the literature scale; Chemlex measures LC-MS conversion. The two are
never put on one scale: the predicted yield is used only as a ranking score and evaluated against
Chemlex labels (≥ 20 %). Spearman with conversion is reported as secondary, with this caveat.

**M2 — shift checks and fixes**, run on M1:
1. *Adversarial validation*: how well a classifier separates literature, inventory and Chemlex
   substrates on the same features.
2. Correlation of the model score with a "literature-likeness" score.
3. *Pair shuffle*: retrain with the acid–amine pairing in P shuffled. If validation does not drop, the
   model learns single substrates, not pairs.
4. U composition (decided 2026-10-09): the main U is the lab inventory; on validation I compare it
   with U = inventory + literature acids × literature amines. The better one is used, and the
   difference is reported.

**Features:** Morgan r=2, 2048 bits per substrate, concatenated (as PAYN). Reacting-centre descriptors
(amine class, heavy-atom count and branching at the α-atoms) come in M2 if M1 learns single
substrates. Pretrained embeddings only later, because they may make literature vs inventory easier to
separate.

**Evaluation** (Chemlex validation; test once, with a configuration frozen and committed first):
- metrics: ROC-AUC, PR-AUC, enrichment and hit rate at k = 24 / 48 / 96 versus the base rate;
- uncertainty: bootstrap that resamples whole acids and amines;
- reported in groups: both substrates in P / one / none;
- caveat: Chemlex's designed negatives cannot be separated (not flagged), so absolute numbers are on a
  harder-than-typical set.

## Stages of the prototype (accepted 2026-10-20, ADR 006)

**Retired 2026-12-05 for two of the three rows.** Stage E is gone entirely (it was the only reader of
a validation label, and the validation set is gone). Stage S no longer has baselines B0 to B8; it
has the PU models, one arm, scoring the library. Stage F no longer reads a validation input and no
longer writes descriptors; its live description is "Stage F — features" below. The table is
the October agreement, kept as written.

Each stage reads tables and writes one table, a report and, where rows can drop, a rejected table.
Nothing reads the Chemlex test side.

| stage | reads | writes | verified by |
|---|---|---|---|
| F features | positives (both widths), library, validation | one row per substrate: Morgan counts and reacting-centre descriptors | hand-checked descriptors on 10 substrates; same key gives same row |
| S scores | features, P choice, U choice, config in `configs/models/` | a score per validation pair and per inventory pair, with seed and config hash | baselines B0 to B8 reproduce the counted AUCs |
| E evaluation | scores, validation labels | ROC-AUC, PR-AUC, hits at k = 24 / 48 / 96, paired bootstrap differences, by amine class and by substrates in P | the success rule of ADR 006 evaluated once per run |

Splits of P keep one time block (`source_document`) together (ADR 006, item 4); ORDerly has no patent id.

### Stage F — features (agreed 2026-10-21)

Carries out ADR 006, item 2. Counted first (`scratch/count_f_features.py`, `scratch/count_tautomers.py`).

**Code.** `src/platepu/features/substrate.py`, `scripts/features.py`. `features` imports `classify`
only; nothing earlier imports it, stage S will.

**Corrected 2026-12-05.** The inputs, output and column list below describe today's stage F. What
the October text said about the validation input, the three fingerprints, the ten descriptors and the
subclass is retired where it appears further down, each with its own line.

**Inputs.** Two: the positives (every family; HATU is a subset of `all`; `<root>/positives/<class>/positives.parquet`)
and the library (`<root>/private/library/<class>.parquet`). The command takes the class name and the
root, nothing else: `uv run python scripts/features.py <class> <root>`. `--validation` is gone. There is no
`private/positives/` split any more (ADR 040). Every input carries `std_version`; mixed values stop
the run.

**Output.** One table, `<root>/private/features/<class>/substrates.parquet`, plus `.report.json`. It is
under `private/` because it holds library rows (ADR 004). There is one row per `key_stereo`, no
duplicate `(key_stereo, role)`. Row counts at full scale are in "Stage F at full scale" below
(96,342 amide, 16,637 BH, counted 2026-11-30, **with the validation set as a third input**; the
validation keys are gone from the union now, so today's counts are lower and I have not re-counted
them). The numbers wait for the cluster re-run.

The columns are `features/substrate.py::TABLE_COLUMNS`, **eleven, in this order**:

| column | type | meaning |
|---|---|---|
| `key_stereo`, `key_flat`, `role`, `smiles` | string | identity; `smiles` is the lexicographically smallest of the key's SMILES |
| `n_smiles` | int16 | distinct SMILES seen for the key (2 for the tautomer pairs, rule 3) |
| `std_version` | string | one value |
| `licence` | string | `internal` if in the library, else `licensed` if any positive is, else `open` (Chemlex is `open` from stage 1) |
| `in_positives`, `in_library` | bool | where the key was seen; the report's overlaps and the pair counts read them |
| `n_heavy_atoms` | int | heavy atoms of the substrate. Not a model input: size alone separates literature substrates from lab ones at about 0.67 (ADR 012 item 2), so it is kept for reporting and for stage U's check that sizes match. Written by `heavy_atom_count`, the one function stage U uses too |
| `morgan_near` | `fixed_size_list<uint8>[2048]` | Morgan counts, radius 2, no chirality, rooted on every atom within `distance` bonds of the reacting atom; the model's one feature block |

Gone on 2026-12-05: `morgan`, `morgan_centre`, `subclass`, `in_validation` and the nine descriptors
(`centre_in_ring`, `n_alpha`, `alpha_n_aromatic`, `alpha_n_in_ring`, `alpha_max_heavy_degree`,
`alpha_sum_heavy_degree`, `n_heavy_at_2_bonds`, `n_heavy_at_3_bonds`, `n_ewg_on_ring`).
`features/blocks.py` has `FINGERPRINT_BLOCKS = ("morgan_near",)` and nothing else; `FeatureConfig`
has three fields (`near_radius`, `near_bits`, `near_distance`); `configs/features.yml` holds only the
`morgan_near` block. The whole-molecule fingerprint requires its `roots` now (`_morgan` had a `None`
default, which computed the removed column `morgan`).

**Retired 2026-12-05: the descriptors, and `n_heavy_atoms` as a descriptor.** They were written for
the baselines B4 to B7 and the within-class evaluation, which are gone, and the model never saw them
(ADR 008 item 1). The text below is the 2026-10-21 agreement, kept readable. The 2026-10-21 table
carried `n_heavy_atoms` among them; it stays as a column for the reason in the table above.

**Descriptors.** These are generic: one function serves both roles. R is the molecule atom at the `:1`
position of the role SMARTS. G is every atom of that match (acid: C, =O, OH; amine: N). The alpha atoms
A are the heavy neighbours of R that are not in G.
- `n_heavy_atoms`: heavy atoms in the substrate.
- `centre_in_ring`: 1 if R is in a ring, else 0.
- `n_alpha`: the number of atoms in A.
- `alpha_n_aromatic`, `alpha_n_in_ring`: how many atoms in A are aromatic, and how many are in a ring.
- `alpha_max_heavy_degree`, `alpha_sum_heavy_degree`: the largest and the summed heavy degree of the
  atoms in A. The bond to R counts, so methyl is 1 and the tert-butyl C is 4. Both are 0 when A is empty.
- `n_heavy_at_2_bonds`, `n_heavy_at_3_bonds`: heavy atoms not in G at topological distance 2 and 3 from R.
- `n_ewg_on_ring` (added 2026-10-21): electron-withdrawing substituents on the aromatic ring system that
  carries R, 0 when no neighbour of R is aromatic. The ring system is every aromatic ring fused to any
  aromatic neighbour of R, so both rings of a diarylamine count; a biaryl partner is a separate system. A substituent is counted once, by the atom that
  attaches it, so a ring-bound amide counts 1 although `C(=O)X` matches it twice. The SMARTS are in
  `configs/features.yml`, not in the class YAML, because what withdraws electrons does not depend on the
  reaction class.

A descriptor that is constant for one role stays in the table (acid: `n_alpha` = 1, `centre_in_ring` = 0);
S may drop it. Left out after the counts: H on R, the heavy degree of R (redundant with `n_alpha`), and
hetero atoms in A (nearly constant).

`n_ewg_on_ring` is the one descriptor the validation set cannot check. No validation aniline carries a
nitro, nitrile, trifluoromethyl or sulfonyl group at all; the whole observed effect is three anilines with
a ring carbonyl, which succeed in 2.6 % of reactions against 21.7 % for the other thirteen. It is in the
table because the chemistry is settled (Hammett rho -2.1 to -2.5 for aniline acylation) and about 10 % of
the lab amines carry such a group, not because validation shows it.

**Retired 2026-12-05: `morgan_centre` and `morgan`.** Every shipped config fits `morgan_near`
(ADR 030, ADR 050), so the whole-molecule and centre-only columns left the table with the block
comparison they existed for. `morgan_centre` is `morgan_near` at distance 0, and a test still pins
that against RDKit's `fromAtoms` (`test_near_at_distance_zero_is_rdkit_rooted_on_the_reacting_atom`).
The counts below (480, 308, 459, 314) were measured on the October tables and **have not been
re-measured**.

**The fingerprint rooted at the reacting atom** (`morgan_centre`, added 2026-10-22). The same Morgan
settings, but computed with RDKit's `fromAtoms=[R]`, so only the environments centred on the reacting
atom are counted: at most radius + 1 bits. Measured over the full table on 2026-10-22: **480** distinct
environments for the 10,254 amines and **308** for the 11,796 acids, against 2,048 bits ever set for the
whole-molecule fingerprint on either role. And **every amine environment falls inside a single
hand-written subclass** (acids 99.4 %, counted on 2026-10-21). It is therefore a generic and finer
replacement for a taxonomy, and it needs no per-class chemistry: only the `:1` mark the role SMARTS
already carries.

The 2026-10-21 table gave 459 and 314 for these two counts. The acid count fell although the table
gained acids, which cannot happen if the fingerprint is unchanged, so the root atom moved for some
acids between the two tables. I could not reconstruct which change did it, because none of this work is
committed yet. What I could check, I checked: recomputing `morgan` and `morgan_centre` from the stored
SMILES for 40 acids and 40 amines reproduces the stored vectors exactly, so the table on disk does match
the code as it stands. The earlier pair of numbers is not trustworthy and is kept here only so the
discrepancy is not silently lost.

It is not a subset of the whole-molecule fingerprint. The generator drops an environment whose bond set
is contained in another it has already recorded, and the sphere around a terminal atom sits inside the
sphere around its neighbour. An amine N is usually terminal, so its radius-2 environment is missing from
the full fingerprint and appears only here. The rooted column therefore adds information rather than
only pointing at it.

**The one block that stays, `morgan_near`** (agreed 2026-11-02; the "third block" of the time). It is the Morgan count fingerprint with the same
settings as the other two (radius 2, 2,048 bits, no chirality). Its roots are every atom within
`distance` bonds of the reacting atom, and each root contributes its radius-2 environments.
`morgan_centre` is the same construction at distance 0. At a distance beyond the molecule's diameter it
equals `morgan` bit for bit. The distance lives in `configs/features.yml` (since ADR 050 a map per
class, amide 5 and BH 4; the October form was):

    morgan_near:
      radius: 2
      n_bits: 2048
      distance: 6

The column name carries no number on purpose. ADR 030 selects the distance per reaction class: amide
coupling got 6 on the October library (5 since ADR 050), BH gets 4. A column called `morgan_d6` would lie for the next class, and
stage S validates `feature_block` against a fixed set of names. The distance is recorded in the config
and hashed into every run instead.

Why 6 for this class is in ADR 030. In short: at distance 0 only 2.0 % of the 284,600 laboratory
candidate pairs have a feature vector no other candidate shares, and the first stage S2b run gave its top
96 pairs one single score shared by 1,300 pairs. The rule takes the smallest distance within 5 points of
the best achievable share, which is 6 at 89.1 % against a best of 91.0 %.

Containment is not what a reader will assume. The series is nested from distance 1 upward, but distance 0
is special and can carry bits that no larger distance has. RDKit drops an environment whose bond set lies
inside another it has recorded, so the radius-2 environment of a terminal reacting atom survives at
distance 0 and is swallowed once its neighbour becomes a root. It holds on 7 of 14 fixtures (pivalic
acid, tert-butylamine, aniline, benzylamine, 2-aminopyridine, 4-chloroaniline, ethylamine); on
ethylamine it is bit 317. Command: `uv run pytest tests/test_features.py -k terminal_centre`
(`test_near_loses_the_radius_two_bit_of_a_terminal_centre_at_the_first_step`). The far boundary and the
containment claim: `uv run pytest tests/test_features.py -k "near_beyond_the_diameter or only_gains_bits"`. It is the same quirk the `morgan_centre` comment in `configs/features.yml`
already records. I keep default RDKit and not `includeRedundantEnvironments=True`, because the redundant
setting would break the bit-for-bit match between a large distance and `morgan`. That match is what makes
the whole distance table comparable with the numbers already measured.

Verification (tests written first; all 61 that were red are green on 2026-11-02, whole suite 765 passed,
1 skipped, `ruff check .` and `mypy src` clean; that is the 2026-11-02 count, the 2026-12-05 suite
is 1,509 passed, 1 skipped). The first two items were stated against the `morgan_centre` and `morgan`
columns; those columns are gone, so `tests/test_features.py` now compares against RDKit
called directly:
- `morgan_near` at distance 0 equals the Morgan fingerprint rooted on the reacting atom alone, on every fixture.
- Beyond the diameter it equals the whole-molecule Morgan fingerprint.
- Containment holds from distance 1 upward.
- The terminal-atom exception is pinned by name.
- The uint8 count guard is unchanged.
- A missing or non-integer `distance` raises `ValueError` naming the file.
- The stage F table carries the column, and `block_matrix` returns it as an (n, 2048) float64 matrix.

The rebuild, run 2026-11-02 at 14:52. **Historical: this command no longer runs** (`--validation`
was removed from `scripts/features.py` on 2026-12-05). Today's command is
`uv run python scripts/features.py amide_coupling ~/University/Phd/Dataset/Datasets/derived`.

    uv run python scripts/features.py amide_coupling ~/University/Phd/Dataset/Datasets/derived \
        --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

The file went from 1,853,789 to 2,693,543 bytes. The rebuild left the two existing blocks untouched. I
checked this and did not assume it, because every figure measured so far comes from those two columns, and
a rebuild that had quietly altered them would have invalidated all of it without any test failing. The
check was done once, at rebuild time on 2026-11-02, by comparing the rebuilt table against a copy of the
previous one taken immediately before the run. The previous table no longer exists, so this check is not
repeatable and is recorded on trust. If it is ever needed again, the way is to rebuild from the previous
commit's code and compare, which is a reconstruction and not the same thing.

The row count is 11,345 for the current table under `derived`. The 22,050 in the Output paragraph above
(2026-10-22) is the same root at an earlier date: it predates the 2026-10-29 rebuild of P with the 20 %
yield cut-off, which took the substrate table down with it. There is no feature table under
`derived_samples`.

| | before | after |
|---|---|---|
| rows | 11,345 | 11,345, same keys, same order |
| `morgan` | | unchanged, bit for bit |
| `morgan_centre` | | unchanged, bit for bit |
| `morgan_near` | absent | present, equal to neither |

Mean set bits per substrate: `morgan_centre` 3.0, `morgan_near` 26.8, `morgan` 34.2. These were
reproduced against the October table. **Historical: the command below now raises `KeyError` on
`morgan_centre`** (the column is gone), and the 3.0 and 34.2 cannot be regenerated from a table of
today's stage F. The `morgan_near` figure is in every stage F report as `morgan_near.mean_nonzero_bits`
(the stage report's own record, not re-measured since the schema change):

    uv run python -c "import numpy as np, pandas as pd; d = pd.read_parquet('~/University/Phd/Dataset/Datasets/derived/private/features/amide_coupling/substrates.parquet'); print({b: round(float((np.stack([np.asarray(v) for v in d[b]]) > 0).sum(1).mean()), 1) for b in ('morgan_centre', 'morgan_near', 'morgan')})"

The 26.8 is also the value the d = 6 row reported in the seven-block table that ADR 030's rule was applied
to. **Historical: `scripts/counts/count_centre_distance.py` was deleted on 2026-12-05** (last at
`966825c`); the command was

    uv run python scripts/counts/count_centre_distance.py ~/University/Phd/Dataset/Datasets

The production code reproduces, by a different code path, the scratch measurement the
decision was taken on. So the block in the stage is the block that was selected.

Consequence: the feature table is rebuilt, and stages S2a and S2b are re-run under the new block. Every
figure measured under `morgan_centre` for a fitted model is superseded for the primary line. That
includes the 15,250 reliable negatives of the first S2a run and the four S2b score tables of 2026-11-02.
They are kept and reported, not deleted, because the comparison across blocks is part of the result.

**Retired 2026-12-05: subclasses.** `Subclass`, `ClassRule.subclasses_a/b`, `_subclasses`,
`groups.subclass_of` and the amine `subclasses:` block of `configs/classes/amide_coupling.yml` are
deleted, and the `subclass` column with them. Only baseline B4 and ADR 007's within-class evaluation
ever read them, and both are gone. A new class never needed to write a taxonomy, and still does not.
The numbers below (821 of 9,973, 0.707 to 0.713) were measured in October and are not re-measured.

**Subclasses.** The class YAML key `roles.<role>.subclasses` is an ordered list of `{name, smarts}`. Each
SMARTS marks the reacting atom `:1`, and a subclass counts only when that atom is R; the first match wins
and no match gives `other`.

The amine has four: `heteroaryl_amine`, `aniline`, `aliphatic_secondary`, `aliphatic_primary`. These are
the SMARTS of `scratch/count_m0_anchors.py`, anchored at R. Anchoring changes the class of 821 of 9,973
positive amines and of 2 validation amines; the amine-class AUC on validation moves from 0.707 to 0.713.
They were left at four on 2026-10-21: the counts do not support splitting the primary amines (the
direction reverses and the last class holds one validation amine), and the cyclic-versus-acyclic split of
the secondary amines, which Mayr's nucleophilicities do support, is already `centre_in_ring`.

**The acid has none** (removed 2026-10-22). Nine were written on 2026-10-21 and taken out again the
next day under the principle of ADR 008: hand-written chemistry may live in the baseline and in the
reporting, never in the model's features. No baseline used them, so they were a feature only, and a
fingerprint rooted at the reacting atom recovers the same families generically. The nine SMARTS and
what they showed (success from 0.136 for an alpha-quaternary acid to 0.470 for a heteroaromatic one
with a pi-donor) stay reproducible in `scratch/count_subclass_evidence.py`; the acid side is still
the chemistry that matters, since Haas et al. (PNAS 2022) find the acid largely sets the rate and the
sharpest failures in Due-Hansen et al. (Org. Biomol. Chem. 2016) are acid-side.

`load_class` reads subclasses into `ClassRule`, so stage F and stage E share one definition, and the
key is optional: a new reaction class runs the whole pipeline without writing any taxonomy. Morgan
settings and the electron-withdrawing SMARTS live in `configs/features.yml`.

The acid `subclass` column is null for all 11,796 acids by design: `subclass_of`
(`src/platepu/classify/groups.py`) returns `None` for a role with no subclasses. Stage S2 must not
one-hot encode `a_subclass`; a null column encoded silently would be a bug.

**Rules (fail loudly; no rejected table).**
1. A role SMARTS with 0 or ≥ 2 reacting atoms gives `ValueError` (counted 0 in every input).
2. `ValueError` also for a key under both roles, mixed `std_version`, a SMILES that does not parse, or a
   Morgan count above 255.
3. A key with several SMILES takes its features
   from the smallest SMILES, and the report lists those keys. These are tautomers merged by the
   InChIKey: 33 in the full run, 29 inside the positives and 4 drawn differently in the library and
   the positives. Canonical tautomers in stage 6 were counted
   and rejected (Luka, 2026-10-21). RDKit's `Canonicalize` removed stereo in about 3,200 substrates and
   wrote wrong structures (indoline-2-carboxylate became an indole hemi-orthoester). It also took the
   amine role from 23 positive amines, all for 29 keys.

**Verification.** Tests in `tests/test_features.py` use hand-checked open SMILES. Two runs must give
equal tables. A full run must reproduce the key counts of "Stage F at full scale" once the cluster
re-run has happened (it has not; the October counts quoted above are history). A grid image of 20 open,
positives-only substrates with R highlighted is saved next to the table as
`substrates.grid.png`. It is drawn by `scratch/grid_features.py`, a one-off check, not part of the
stage; it also drew the alpha atoms A, which no longer exist as a concept in the stage.
Since 2026-12-05 the scoring steps also check the table itself, with `score/bound.py::check_feature_table`
(see "Stage S at full scale").

**Report** (corrected 2026-12-05; `scripts/features.py::features_report`).
- `rows_in` per input (positives, library); `rows_out` per role; `std_version`; `near_distance`, the
  class's distance (scoring reads it back, see the guard).
- `by_input`, per source and role: `{"keys": n, "n_heavy_atoms": [min, median, max]}`. The descriptor
  ranges and the subclass counts are gone with their columns.
- `overlaps`, per role: keys seen in both inputs (`positives_library`; the `positives_validation` and
  `library_validation` counts left with the validation input).
- `keys_with_several_smiles`: the tautomer keys of rule 3.
- `morgan_near`: max count, mean non-zero bits, bits never set. The one fingerprint summary; the
  summaries of `morgan` and `morgan_centre` are gone.

### Stage F at full scale (agreed with Luka 2026-11-30, ADR 050)

**Corrected 2026-12-05.** Items 3, 4 and 7 and the run order of item 6 stand. Items 1, 2 and 5 are
retired and the table is annotated, because the validation set left stage F (see below). The
agreement itself is kept readable.

The section above was built in October for amide alone, with a Chemlex split as the validation input.
Since then three inputs have changed:
- P comes from all sources.
- The library is rebuilt from the group inventory export.
- Each class had its own validation set (ADR 046): AIChemEco for amide, JACS.25 for BH. **Retired
  2026-12-05:** both are out of the pipeline (rule and measurement at the head of this file), and
  stage F reads two inputs, P and the library.

Two agents counted what F gets independently, and their counts agree on every figure
(`scratch/stage_f_counts_20261130/{claude,codex}/memo.md`):

| | amide | BH |
|---|---:|---:|
| P keys, role a / b (every family = family `all`) | 51,059 / 45,100 | 8,987 / 6,631 |
| library keys a / b | 495 / 521 | 496 / 427 |
| validation scored rows / all rows (**history**, input retired 2026-12-05) | 42,845 / 46,212 | 3,036 / 4,204 |
| validation keys a / b, scored rows (**history**) | 63 / 65 | 253 / 348 |
| union keys = output rows (**with the validation keys**; today's union is smaller, not re-counted) | 96,342 | 16,637 |
| feature failures on that union | 0 | 0 |
| `std_version` | `2` | `bh-mol-v2` |
| time, output | 107 s, 23 MB | about 21 s, 4 MB |

1. **Retired 2026-12-05.** The validation set was a named input to F; it is not any more, and
   `--validation` is gone from `scripts/features.py`. The reason and the check that nothing else
   moved are in "Validation set" above. What the item said: **the validation set is named, not given as a path:** `--validation aichemeco` or `--validation jacs25`.
   - `platepu.io.benchmark_labels` resolves the name, the same function `scripts/library.py` uses.
   - The benchmark's YAML must say this class and `split: validation`, so a test set cannot be
     passed in.
   - F reads the label table with `read_table` and an explicit column list: the substrate and key
     columns, `std_version`, `licence` and `scored`. The table's `label` column never enters the
     process; F used to read its validation file whole, and `scripts/counts/reproduce_scores.py`
     handed it a label-free copy to make up for that.
2. **Retired 2026-12-05 with item 1.** **Only `scored` rows enter F.**
   - Fed every row, F stops on both classes. AIChemEco has 5 "amines" that are not amines (4 aryl
     sulfonamides and `CNOC`). JACS.25 has 53 electrophiles with two or three halides.
   - JACS.25 already writes `scored` (ADR 049). `scripts/benchmark.py` now writes it for AIChemEco
     too, with the same rule: in class and passing `group_fails`. Counted first: that rule removes
     0 of the 42,845 in-class AIChemEco rows, so for AIChemEco `scored` equals `in_class`.
   - The 12 JnJ25 aryl halides that JACS.25 holds only in flagged rows therefore get no
     `in_validation` flag.
3. **The `morgan_near` distance is per class** (ADR 050).
   - `configs/features.yml` holds `distance` as a map from class name to bonds;
     `load_feature_config(path, class_name)` returns the class's value. A class without an entry
     stops the stage.
   - The ADR 030 rule, applied unchanged to the set the model will score (the library's candidate
     pairs), gives **amide 5** (86.5 % of 257,895 pairs uniquely resolved, best 90.6 %) and **BH 4**
     (90.1 % of 211,792, best 93.9 %).
   - Amide was 6 on the October library. 5 clears the threshold by 0.9 points, and Luka chose the
     rule over the old number.
4. **Positives and library are read as before.** P is read with every family; there is no
   `private/positives/` split any more (ADR 040). The remark here about four constant BH descriptors
   is retired with the descriptors. What can still be constant is a bit of `morgan_near`: 4,093 of
   4,096 concatenated columns were non-constant for BH, counted 2026-11-30 under the same block.
5. **Retired 2026-12-05.** **Report additions:** the validation name, the label table's path and sha256, its rows and its
   scored rows, and the class's distance.
6. **Run.** On Reaction:
   - Move the October amide table (`derived/private/features/amide_coupling/`) aside first.
     `write_table` overwrites, and the October table is the one every stage S figure so far was
     measured on.
   - Rebuild the AIChemEco labels so they carry `scored`. (**Retired**: no validation labels.)
   - Then run F for both classes. Because the schema changed on 2026-12-05, this run has to be
     repeated on the cluster before any S run; the old table is refused by `check_feature_table`.
7. **Leakage, reported only.** 2 of the 12 JnJ25 aryl halides are in BH P from other sources. That
   is the ADR 041 test-leakage report's business, not F's. It is reported and nothing is removed, as
   the next subsection says. **Retired 2026-12-05 for BH:** JnJ25 left the pipeline, BH has no test
   set, and stage 7a reports no leakage count for it.

### The substrate overlap is reported and never removed (written down 2026-10-29)

This was decided for stage U from the start and never said for P or F, so data-guardian looked for
the code that removes the overlap and could not find it. It does not exist, and it should not.

**Why nothing is dropped.** Filtering P, U or the feature table by membership in the validation split
would mean reading the validation set to decide what may be trained on. That lets the evaluation set
choose the training set — leakage turned around, and harder to spot because it looks like caution.
The same sentence already governs stage U below ("Stage U must not … subtract the validation pairs
from U — that last would use Chemlex labels to build training data"). The overlap is counted, named
in the report, and carried into the paper as a number.

**What *was* enforced** was validation against **test**: validation is every labelled family row whose
flat acid key and flat amine key are both absent from the test side, and `scripts/benchmark_split.py`
aborted if the two sides shared one substrate (0 shared acids, 0 shared amines). That script was
retired on 2026-12-04 (`966825c`) and no code enforces the seal today; the reasoning below stands.
Stage E, where I wrote that the rule would be rebuilt, is gone as well (2026-12-05), so the seal has
to be rebuilt wherever the single Chemlex test read ends up being written; that reader does not exist yet. Substrates shared
between P and validation are a different thing and are allowed: the task is a *pair*, no validation
pair is in P, and a real plate reuses known building blocks in new combinations.

**Three measurements, none comparable with another.** This is the trap, and on 2026-10-29 I fell into
it and reported a count of pairs as a count of molecules:

| where | key space | unit | measured against |
|---|---|---|---|
| stage F, `overlaps` | stereo | substrate keys | the family validation split |
| stage P, `leak_pairs_one_side` / `leak_pairs_both_sides` | flat | **pairs** | every labelled Chemlex row, test side included |
| `scripts/unlabeled.py` (retired, at `dccab9c`), `share` / `pair_groups` | flat | pairs | the family validation split |

**What is counted today (corrected 2026-12-05).** Of the three rows, two are history:

| where | status | what it counts now |
|---|---|---|
| stage F, `overlaps` | live, changed | stereo keys seen in P and in the library, per role (`positives_library`). The validation columns are gone with the input, so the "17 acids and 6 amines" below, which compared against the validation split, cannot be regenerated by today's stage F |
| stage P, `leak_pairs_one_side` / `leak_pairs_both_sides` | live, changed | flat **pairs**, against the benchmark labels given with `--benchmark-labels`. That flag is required for a class that has a test set and refused for one that has not (`io.class_test_benchmarks` reads which classes have one from `configs/benchmarks/*.yml`, and refuses an answer it cannot derive). A class with no test set (BH) reports `benchmark_labels: []` and **no leakage count at all**, because a 0 would read as "checked, none found" |
| `scripts/unlabeled.py` | history | retired 2026-12-01 (`dccab9c`); the S2b report counts the scored library pairs found in P and in U (`score/sets.py::pairs_found`) |

The "split" row (stage F against the family validation split) and the inventory-U figures in the table
below were measured in October against a validation set that no longer exists; they are the record
of the trap, not numbers to cite. The rule stands: the overlap is reported and never removed.

So stage F's 17 acids and 6 amines and stage P's 215 are answers to three different questions, and
putting two of them in one sentence is a mistake. The stage P keys were `leak_substrate` and
`leak_pair` until 2026-10-29; both always counted pairs (ADR 010, "the counts now mean distinct
pairs"), so the rename implements that record rather than changing it. The three implementations are
left as they are, deliberately: one function would be tidier, but it would touch three stages and
their reports for no new number.

A worked example of the incomparability, so the point is not abstract: at the class width 21 of 94
validation acids are in P on **flat** keys, where stage F reports 17 on **stereo** keys. Flat keys
merge stereoisomers, so a flat comparison can only ever match more. Both numbers are right.

**The figure the paper needs** — how many validation pairs have *both* substrates in P at all — is
`validation_pairs_by_substrates_in_P_*` in the inventory-U report. Re-read against the rebuilt P on
2026-10-29:

    uv run python scripts/unlabeled.py amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived \
        --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

| width of P | both substrates in P | one | neither |
|---|---|---|---|
| class, all conditions (what the model trains on) | **18** | 602 | 1,995 |
| HATU family | 0 | 28 | 2,587 |

of 2,615 validation pairs; flat-key substrate overlap at the class width is 21 of 94 acids and 6 of
112 amines. This section carried "50 of 2,615" until 2026-10-29. That figure was measured on
2026-10-22, before the 20 % cut-off took P from 28,158 reported pairs down to 11,396 positives, and
it is 18 now. The same rebuild moved the inventory U from 284,595 pairs to 284,600 and the lab pairs
in P from 7 to 2, because a smaller P subtracts less.

## Open questions

**Rewritten 2026-12-05 to what is still open.** Four questions I reserved, none decided here:

1. **The acid SMARTS:** whether to require a carbon on the acyl carbon.
2. **B1:** whether it counts documents or distinct pairs. (I took this wording from my changelog of
   2026-12-05; I have not re-derived from the code which B1 it is, and the popularity baseline of
   that name was deleted the same day.)
3. **Whether U's design is fair.** Stage U closes the two shortcuts it could name and measure
   (popularity, size) and the rest are reported, not removed; whether that is enough is not settled.
4. **The ORDerly leakage question: settled.** All 489 ORD datasets are monthly USPTO grant blocks,
   1976-2016. Listed because it was reserved; it is closed.

Also not done and not a question: the cluster re-run from stage 7a and the candidate-list stage.
The `anionic_substrate` library rule is done (ADR 057): a container is refused when some fragment of
its source SMILES carries a negative formal charge borne by its carbon and nitrogen in sum, which is
89 of the 9,635 containers that have a SMILES, 15 of them in the amide frame and none in BH's. No
compound loses either frame (amide 1,067 compounds, BH 933), because each of the five it touches
still reaches the frame through an honest bottle
(`PYTHONPATH=src .venv/bin/python scratch/anion_rule_20261205/borne.py`).

The two items below are what this section held before. **Both are closed or retired**; they stay as
the record.

1. **Closed (decided 2026-10-21, reversed 2026-10-29):** P takes a 20 % yield cut-off
   (`min_yield_pct: 20` in `configs/classes/amide_coupling.yml`, with its three citations). What
   changed is the definition rather than the arithmetic below: a reaction counts as working at 20 %
   yield or above, so a pair reported at 15 % becomes a **negative** instead of a discarded row,
   and a pair with no usable yield becomes **unlabeled** instead of a positive. All three labels
   are written to `reported.parquet`, and a yield outside (0, 100] is rejected under its own reason
   (`yield_out_of_range`) before the cut-off is applied. Counts after the rebuild are in the
   journal, 2026-10-29; at the HATU width P went from 1,177 to 627.
   The 2026-10-21 reading is kept because the earlier numbers in this file assume it: a cut-off
   drops a pair reported at 15 % while keeping the 37.6 % that report no yield at all, and it
   changes P by at most 6.6 % (1,177 pairs with no cut-off, 1,145 at 10 %, 1,099 at 20 %).
2. **Retired 2026-12-05 (was: open, goes to ADR 008).** It asked for a comparison on validation,
   and the validation set is gone; the learner was settled as `HistGradientBoostingClassifier`
   (ADR 013 item 3). Whether a 1:1 subsample of U is still wanted I have not decided. What it said:
   P:U ratio for the classifiers (PAYN used 1:1; ours
   is ~1:242): subsample U to 1:1 and compare with the full U on validation. Also open there: the U
   composition, and whether catboost is added or scikit-learn's `HistGradientBoostingClassifier` is
   enough.

Decided 2026-10-09: target as PAYN (classifier + yield regression, used for ranking); U compared as
above; Chemlex-derived tables are never shared, only the code that rebuilds them (CC BY-NC-ND, CLAUDE.md
§9); the plate's outcome is the same as Chemlex's (LC-MS conversion ≥ 20 % under a short HATU
protocol), so Chemlex is the right benchmark.

### Stage S — scores (agreed 2026-10-21)

**Retired 2026-12-06 (ADR 063), all of it.** S2 as described here is gone too: there is one run, `scripts/score.py`, on a space. The live design is the first section of this file, "The model since 2026-12-06". Kept as the record of the October agreement; the code it names is in git at commit `b56d7e6`.

**Retired 2026-12-05 for S1.** The baseline ladder S1 (B0 to B8) is deleted: `score/baselines.py`,
`axes.py`, `similarity.py`, `pair_knn.py`, `scripts/score_baselines.py`,
`configs/models/baselines_*.yml`, their tests and five count scripts. I took model comparison out of
the project; what stays is the spy PU method and its transfer to the inventory. What is left of
stage S, and live: **S2 only, one arm** (`score/pu_config.py::ARM = "pair_hgb_spy"`), **one
fingerprint block** (`morgan_near`), **one scored set** (`library`, the full cross product of the
class's library; `score/sets.py`). `score/pairs.py` keeps `pair_matrix`, the one matrix builder,
which accepts only a fingerprint block; `size_matrix`, `model_matrix` and `pair_features` are gone.
S2a, S2b and S2c are described in the sections below and in "Stage S at full scale". The S1
text that follows is the record of the 2026-10-21 agreement and its October numbers, none of them
re-measured, and **stage E, which it names, is gone too**. Nothing in it can be run.

Carries out ADR 006 item 5 and ADR 007 item 5. One score per pair and nothing else: no metric is
computed here (that is stage E) and no label is ever read.

**Two steps.** S1 are the baselines B0 to B8, which fit nothing. S2 are the PU models, which fit a
learner and need a U choice, a P:U ratio and a learner. They are two scripts over one shared
pair-assembly function, because one stage would need a branch between a pure function of the tables
and a fit-then-predict, and ADR 006 item 5 runs them weeks apart. They write the same columns, so
stage E reads one layout. **S1 is built first** (Luka, 2026-10-21); the S2 inputs go to ADR 008.

**Code.** *(Corrected 2026-12-05. Live: `src/platepu/score/pairs.py` with `pair_matrix` (the
fingerprint-only matrix) and `substrate_index`, the one key lookup. Deleted: `pair_features`,
`size_matrix`, `model_matrix`, `score/similarity.py`, `score/baselines.py`, `score/pair_knn.py`,
`scripts/score_baselines.py`. The October text follows.)* `src/platepu/score/pairs.py` (pair rows, the feature matrix `pair_features`, the
fingerprint-only matrix `pair_matrix`, and `substrate_index`, the one key lookup, which
`score/similarity.fingerprints` now calls instead of holding its own copy), `score/similarity.py`
(the stage's one per-side substrate similarity, public since 2026-10-30 because B2/B3/B8, the pair
K-NN probe and ADR 023's base kernel are three callers) and `score/baselines.py`;
`scripts/score_baselines.py`. Stage S2b adds `score/pu_scores.py` and `scripts/score_pu_scores.py`, both written and run (2026-11-02); S2a's `scripts/score_pu.py` is written and run too. Stage S2a adds four modules: `score/pu.py` (the spy step: `spy_labels`,
`spy_threshold`, `reliable_negatives`), `score/pu_config.py` (`PuConfig`, its loader, `config_sha256`),
`score/pu_fit.py` (the one place the learner is constructed, shared with S2b) and `score/pu_audit.py`
(`score_deciles`, `selection_shift`). `score` imports `features.blocks` and, in `score/pu.py`,
`io.strictest_licence` (CLAUDE.md §5 puts `io` below all stages); the script imports `io` and
reads the positives, library and benchmark tables, and hands DataFrames in. Nothing imports `score`.

**Inputs.** The feature table `private/features/<class>/substrates.parquet`; the positives at both
widths (`family = "<family>"` and `"all"`, ADR 006 item 1); U, `private/unlabeled/<class>/<family>.parquet`;
and the validation file, read with an explicit column list so that `label` and `conversion_mean`
never enter the process. The script refuses any file not named `validation.parquet`. A pair whose
substrate key is missing from the feature table, or a mixed `std_version`, raises `ValueError`;
coverage was counted at 100 % for all four inputs, so a miss is input we have not seen.
P takes a **20 % yield cut-off** (Luka, 2026-10-29; the line said "no yield cut-off" from
2026-10-21 until then, see the open questions above). A pair whose largest usable yield is 20 % or
above is a positive, below 20 % a negative, and with no usable yield unlabeled; S1 scores the
positives, as before.

**Output.** `private/scores/<class>/<family>/<stem>.parquet` and `.report.json`, under `private/`
— `baselines.parquet` for S1, which holds every baseline in one table rather than one file per
model; the line said `<model>.parquet` until 2026-10-28 and never matched the code —
because the inventory pairs are internal (ADR 004); every row carries `licence`, so `write_table`
enforces the path from the column. One row per scored pair: `score_set` (`validation` or
`inventory`), `key_a_stereo`, `key_b_stereo`, `score` (float32, higher is better, comparable only
inside one `score_set`), `model`, `feature_block`, `p_width`, `seed`, `config_sha256`,
`std_version`, `licence`. `feature_block` is `morgan` for B2 and B3, `morgan_centre` for B8, **null**
for B0, B1 and B4 to B7 — null and not a placeholder string, so a baseline that reads no fingerprint
cannot be mistaken for one that does — and the configured block for a stage S2 model, so one row is one
(model, feature block, scored pair) and stage E needs no lookup of which model used what.
There is **no rank column** (Luka, 2026-10-21). A rank is derived, it is not comparable between
models, and its meaning depends on a tie convention; stage E and the plate step each compute the
ranking they need. The report records the tie structure instead, because the coarse baselines are
heavily tied: on the inventory 90.1 % of the aniline pairs share one B5 score (110,560 of 122,727,
`scratch/count_stage_s_inputs.py` section 3, re-counted 2026-10-22), so any ranking of them
is a decision about ties and not about chemistry.

**From substrate rows to a pair row.** Two functions in `score/pairs.py`, not one.
`pair_matrix` returns only the chosen fingerprint block, the acid's columns and then the amine's,
float64, one row per pair, and refuses any non-fingerprint block by name (ADR 008 item 1); the PU
models use it. `pair_features` is the wider function described next. It joins the feature table twice, on
`key_a_stereo` and on `key_b_stereo`, prefixing the columns `a_` and `b_`. Block order, returned with
the matrix: the two Morgan blocks, the nine model descriptors of each side, then the one-hot subclass
columns, whose categories come from the class YAML order plus `other` (five for the amine; the acid has
no subclasses since 2026-10-22) and never from the data, so a column means the same in every run. `n_heavy_atoms` is **not** a
model feature: validation pairs average 38.66 heavy atoms against 23.73 for inventory pairs, so a model
given size can rank the inventory by size alone. It is kept for stratification and for B7.

Dropping that column is the cheapest step and not a cure. The sum of a Morgan count vector is about
(radius + 1) x heavy atoms, so **size is still in the features** through the fingerprint and cannot be
removed without changing what the fingerprint is. The real defences are B7, which says how far size
alone gets on validation, and the adversarial-validation check of M2, which stage E must report
beside every model: the correlation of the model score with pair size, and the AUC of a classifier
separating literature from inventory substrates on the same features. A model whose score correlates
with size as strongly as B7 does has not learned chemistry.

**The baselines.** None fits a parameter; B2 and B3 only look up P. B4 to B7 are defined on the amine
or on size alone (the acid subclasses were removed on 2026-10-22 from `configs/classes/amide_coupling.yml`,
see `docs/decisions/008-hand-written-chemistry-belongs-in-the-opponent.md`), so they give many pairs the same score; the report records the tie structure of each.
- **B0 random:** `numpy.random.default_rng` over the pairs of one `score_set`, sorted by both keys,
  with a seed derived from the config seed **and the set name**. One stream over both sets would make
  the validation scores change whenever U changes, which is not reproducible.
- **B1 popularity:** summed `n_reports` per `key_flat` from positives `family = "all"`, score
  `log1p(n_a) + log1p(n_b)`. It is weak here and must be read with that in mind: on the 2,615
  validation pairs, the amine is in no literature positive in 2,379 (91.0 %) and the acid in 1,789
  (68.4 %); these are shares of pairs, not of distinct amines. 1,615 pairs (61.8 %) tie at zero because
  both sides are unreported, and the score takes 43 distinct values
  (`scratch/count_stage_s_inputs.py`, section 2). On the old validation set the shares were 90.6 % and 68.6 %.
- **B2 nearest neighbour:** Tanimoto on the binarised Morgan counts, per side; the pair similarity is
  the **minimum** of the two sides; the score is the maximum over the P pairs of the chosen width.
  The minimum, not the mean (Luka, 2026-10-21): a pair that shares its acid with a known pair but has
  an unrelated amine is not an analogue, and the mean would give it a middling score. The minimum also
  keeps B2 and B3 asking different questions. Because
  the similarity is per side, the two substrate-to-substrate matrices are small (529 lab acids against
  790 P acids, and 538 against 680) and are computed once; what remains is a reduction over
  284,595 (before the 2026-10-29 rebuild; now 284,600) x 1,177 pair combinations at HATU width, and x 28,158 at class width, chunked at 5,000
  scored pairs. A concatenated 4,096-bit version was measured instead at about 2 s and about 0.6 min,
  with 96 GB in one piece at class width, so chunking is needed either way.
- **B3 additive:** per side, the Tanimoto to the single most similar P substrate of that role;
  score = acid score + amine score. One neighbour, not a mean over k (Luka, 2026-10-21): k would be an
  arbitrary constant, and with k = 1 the contrast with B2 is exactly the question worth asking, namely
  whether the pair matters or the two substrates on their own are enough. Needs only the two
  substrate-to-substrate matrices, so it is trivial.
- **B4 amine subclass:** the per-subclass score in the model YAML, `other` listed explicitly.
- **B5:** rank sum of B4 and `-b_n_heavy_at_2_bonds`. **B6:** B5 plus `-b_n_ewg_on_ring`. Measured
  2026-10-22 on the new validation set: **0.810** and **0.822** (0.791 and 0.802 on the old one).
  ADR 007 item 5 records 0.775 and 0.793 for B5 and B6; those figures come from the exploratory script,
  which built the steric part from two descriptors (`-(alpha_sum_heavy_degree + n_heavy_at_2_bonds)`)
  rather than one, and were measured on the old set. The two-descriptor variant of B5 gives 0.794 on the
  new set, so the discrepancy is the descriptor choice, not an error in either number. The two steric
  scores agreed at Spearman 0.982 on the old set but not exactly. The one-descriptor form is what is implemented,
  because it is simpler and scores higher, so it raises the bar rather than lowering it. ADR 007 is
  accepted and not rewritten; the correction is recorded here, in the journal, and in ADR 008.
- **B8 nearest positive pair on `morgan_centre`** (declared 2026-10-23, **before** stage S2 ran).
  B2's definition on the rooted fingerprint. Measured **0.7115** on validation against B2's 0.6317,
  from the same production code path, on the pre-cut-off positives; after the rebuild of 2026-10-29 the
  pair is **0.7221** and **0.632**. It sits below B4 (0.743), so it is not the binding bar; it
  exists to isolate what *fitting* adds over the same fingerprint with none. It is a **new** baseline
  and not a redefinition of B2, which ADR 012 item 4 forbids because B2 is named in a
  pre-registration.
- **B7 size only (added 2026-10-21):** `-(a_n_heavy_atoms + b_n_heavy_atoms)`. This is a control, not
  a chemistry baseline: it shows how much of a model's validation score is explained by size alone.
  Its sign comes from the prior that a less hindered pair reacts faster, not from validation, where
  it scores 0.598. The report also carries the acid-only and amine-only variants as diagnostics
  (acid-only 0.486, amine-only 0.645; 762 positives and 1,853 negatives; old set 0.575 and 0.628;
  `scratch/count_stage_s_inputs.py`, section 4). The amine alone carries almost all of it and the acid
  alone is at chance. The amine-only variant scores higher than the pair, but the pair is
  the pre-registered form, because picking the higher one would be a choice made on validation.

**Determinism.** One YAML per configuration in `configs/models/` with `model`, `p_width`, `seed` and
the baseline settings; `write_report` records the hash of it, of the class YAML and of
`configs/features.yml`, plus the git commit and package versions. Before the test side is read, the
model YAML and the validation report are committed.

**Stage S must not** compute a metric **against a benchmark label**, read a label or any
`test.parquet`, choose between configurations, or search hyperparameters. The adversarial AUC that
ADR 008 item 7 requires beside every model is computed from stage F's `in_positives` and
`in_library` columns and touches no label, so it belongs in the stage's own report.

**Verification.** Tests first in `tests/test_score_pairs.py`, `tests/test_score_baselines.py` and
`tests/test_score_script.py`, on open hand-written rows. A full run (seed 20261021, `std_version` 2)
scores 2,615 validation pairs and 284,595 inventory pairs (before the 2026-10-29 rebuild; now 284,600) under ten (model, width) groups, 2,872,100
rows out, in 1 min 29 s (89.2 s wall, `/usr/bin/time -p`). A second run gave the identical table
(`pd.testing.assert_frame_equal` passed on the before and after parquet). P has 1,177 HATU pairs and 28,158
class pairs.

    uv run python scripts/score_baselines.py amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

Measured on validation, 2026-10-22 (the same command; this replaces the 2026-10-21 table, which was
on the 1,725-reaction set):

| baseline | ROC-AUC | distinct scores | largest tie |
|---|---|---|---|
| B0 random | 0.504 | 2,615 | 1 |
| B1 popularity | 0.524 | 43 | 1,615 |
| B2 nearest pair, HATU width | 0.590 | 350 | 154 |
| B2 nearest pair, class width | 0.632 | 392 | 101 |
| B3 additive, HATU width | 0.621 | 2,244 | 6 |
| B3 additive, class width | 0.621 | 1,385 | 71 |
| B4 amine subclass | 0.743 | 4 | 916 |
| B5 + sterics | 0.810 | 17 | 363 |
| B6 + electronics | 0.822 | 24 | 298 |
| B7 size only | 0.598 | 62 | 102 |

B0 at 0.504 is the floor, as it should be.

The two B3 columns give the same AUC to three decimals at both P widths. The two score vectors are
genuinely different (Spearman 0.414 between them; means 0.818 at HATU width and 1.213 at class width; `uv run python scripts/counts/count_b2_vs_b3.py`, section `width_coincidence`). I checked that they are not identical, so this is a
coincidence and not a bug.

The earlier table led me to write that B2 beats B3 by about 0.012 at either width. **I retract that
claim.** It was never supported. I now quote uncertainty from paired differences and not from each AUC
on its own: the scores are correlated, so the paired interval is far narrower than two single
intervals would be. Method: Owen's pigeonhole bootstrap, 2,000 resamples, seed 20261022, resampling
whole acids and whole amines by flat key (`uv run python scripts/counts/count_b2_vs_b3.py`).

| difference | estimate | 95 % interval | share of resamples ahead |
|---|---|---|---|
| B2 class width minus B3 class width | +0.010 | [-0.070, +0.084] | 57.6 % |
| B2 HATU width minus B3 HATU width | -0.031 | [-0.109, +0.044] | 18.6 % |
| B6 minus B4 | +0.080 | [+0.037, +0.134] | 100 % |
| B6 minus B1 | +0.298 | [+0.204, +0.383] | 100.0 % |

- B2 against B3 at class width is indistinguishable from zero. I cannot say whether knowing which acid
  went with which amine helps at all.
- Validation amine subclasses (113 stereo keys): aliphatic_secondary 34, aniline 30, heteroaryl_amine 27,
  aliphatic_primary 17, other 5.
- Pair overlap with P: no validation pair is in P at either width, on stereo or flat keys. Inventory
  pairs are: 406 on stereo keys and 669 on flat keys at the class width (measured 2026-10-22 against the
  pre-cut-off P; superseded by the counts in "S2b", 2026-11-02).
- Narrowing P from the class to the HATU family hurts B2: B2 at the HATU width is ahead of B3 at the
  HATU width in only 18.6 % of resamples. The interval still covers zero.
- A paired comparison here resolves about **0.05 AUC**. That is the size of edge a PU model has to
  show over a pre-registered baseline before I call it real.
- The amines carry most of the uncertainty. Resampling amines alone gives a half-width of 0.083 for
  B6 minus B2; resampling acids alone gives 0.029.

### Stage U — the literature-built unlabeled space (agreed 2026-10-23)

**Retired 2026-12-06 (ADR 063), all of it.** There is no literature-built unlabeled space, no sampler, no draw and no gate. U is the applicability space: the cross product of a space's substrates minus the pairs already reported (the first section of this file, "The model since 2026-12-06"). `positives/unlabeled.py`, `positives/unlabeled_config.py`, `scripts/unlabeled_literature.py`, `scripts/counts/count_u_probes.py` and the `unlabeled_literature*.yml` configs are deleted; the last commit that holds them is `b56d7e6`. The numbers below were measured when they were written and describe a space the model is no longer fitted on.

**Retired 2026-12-05: the anchor ablation, and with it every sampling rule but one.**
`size_stratified_both_sides` (the unanchored draw of ADR 017), the constants `BOTH_SIDES` and `MATCH`,
`unlabeled_pairs`'s `match` choice and `_counter_pair`'s `unanchored` branch are deleted, as are
`configs/models/unlabeled_both_sides_k10.yml` and `scripts/counts/count_anchor_ablation.py`. The
ablation only existed to compare the anchored rule with an unanchored one inside the model
comparison; the comparison is out of the project, and nothing in the shipped configs drew
both sides. `unlabeled_pairs` now **refuses any `match` other than `size_stratified_one_side`**. The
anchored behaviour, the eight draws, the seed parity, the `n_draws` weights, the known-pair
subtraction and the ADR 017 gate are untouched, and every measured number below is unchanged
(67.4 % / 67.3 % singletons, the 0.497 frequency probe, correlations -0.388 / -0.137 / -0.041,
the 0.640 marginal shortcut): none of them depended on the deleted branch. The October ablation
result (0.6843 anchored against 0.6867) stays in ADR 021 and the journal, and was not re-run.

Carries out ADR 008 item 4: U comes from the substrates that appear in the literature positives, never
from the inventory. The inventory enters only at scoring time, with the adversarial AUC beside the
score. `library/unlabeled.py` keeps building the inventory grid; since ADR 008 item 4 that grid is a
**scoring set**, not training data, and the two must not be confused in a table or a report.

**Why the stage is a sampler.** The class-wide cross-product is 11,543 acids × 9,959 amines =
**114,956,737** pairs against 28,158 positives (`scratch/count_u_space.py`), so enumeration is not an
option and *how* it is sampled is the whole design. Two shortcuts had to be closed, and both were
measured before anything was written.

**First, popularity.** 67.4 % of acids and 67.3 % of amines appear in exactly **one** reported pair.
Draw U uniformly and a substrate reported 321 times is in P 321 times and in U about as often as one
reported once, so a classifier separates P from U by how often a molecule gets reported rather than
by whether the pair fits. Matching U's per-role marginals to P's removes it: a probe that sees
nothing but each side's literature frequency scores **0.511** against a matched U and **0.892**
against a uniform one of the same size.

**Second, the pair structure.** The literature is strongly disassortative in size —
`corr(size_acid, size_amine) = −0.388` — because a complex fragment is coupled to a simple building
block. Drawing both sides independently destroys that (U comes out at +0.003), and a classifier given
**two numbers**, the heavy-atom count of each side, then separates P from U at **0.640**: above B2
(0.632) and B7 (0.598), reached with no chemistry at all. So each counter-pair replaces **one side**,
drawn from the **same heavy-atom decile** as the substrate it replaces, weighted by P frequency; half
the draws perturb the acid and half the amine. Measured: the joint probe falls to **0.510** and U's
correlation to **−0.390** (ADR 015 item 1).

This does not make U bias-free and nothing can — P's joint structure is shaped throughout by what
people chose to publish. It removes the shortcuts that could be **named and measured**; the rest are
reported.

**Code.** `src/platepu/positives/unlabeled.py` (the sampler) and
`src/platepu/positives/unlabeled_config.py` (its settings, split out 2026-12-05 at 393 lines),
`scripts/unlabeled_literature.py`. It sits in
`positives/` because its only input is the positives table and its output is a counterfactual of that
table built from its own marginals. It imports nothing from `platepu` but `io`, so the one-way rule
holds.

**Config,** one YAML per configuration in `configs/models/`: `p_width: all`, `k: 10`, `seed`,
`subtract_p_on: key_flat`, `match: size_stratified_one_side`, `size_bins: 10`. The k = 5 and k = 20
sensitivity runs are two more files and the same code; the config hash distinguishes them.

**Identity.** Draws are on **stereo** keys, because every pair table in this project joins on them.
**P is subtracted on the flat pair key** (ADR 013 item 2): the fingerprints are chirality-blind and
isotope-blind, so two stereo variants are one input to the model, and the error is asymmetric —
removing one pair too many costs one candidate, leaving a known positive in U teaches the model that
a published reaction is unknown. **U is not deduplicated against itself** (ADR 015 item 2): about
19 % of draws repeat a pair at k = 10 and repeats concentrate on popular substrates, so deduplicating
would pull exactly those below their P frequency and reopen the first shortcut in reverse. A repeat
is legitimate weight and is carried in `n_draws`.

**No top-up loop.** k × |P| draws are made once and rejects are not replaced: a drawn pair is already
a known positive **1.11 %** of the time, so the loop would be a branch for a case the data does not
have (CLAUDE.md §8). The report carries the realised deficit.

**Output.** `<root>/unlabeled/<class>/<config-stem>.parquet`, `.rejected.parquet`, `.report.json`,
**outside `private/`**: every substrate comes from the open positives, so the whole training side of
the model is publishable and only the scoring side is internal. Columns: `key_a_stereo`,
`key_b_stereo`, `key_a_flat`, `key_b_flat`, `substrate_a`, `substrate_b`, `n_draws` (int16),
`licence`, `std_version`. Rejected reasons: `pair_in_p_flat`, and nothing else — a key is never under
both roles, so an acid cannot be drawn as its own amine.

**Report.** The P side (pairs, acids, amines, cross-product, the single-partner share this stage
exists to neutralise); the draws (k, seed, requested, rejected by reason, out, realised P:U); marginal
fidelity per role at both key levels (total-variation distance, the largest per-substrate deviation
and which substrate, Spearman between P and U counts); the single-partner share recomputed on U, which
must land on P's; U pairs also in P on stereo and on flat keys, both of which must be 0.

**Verification,** tests first on a hand-written open P with a deliberately lopsided popularity:

1. **The gate: the marginal.** The **rank**-AUC of one side's raw literature frequency must be
   about 0.5 (measured **0.5036** on the real draw), and each substrate's U count must match k times
   its P count within a tolerance fixed before the run. This is what frequency matching promises.

   The measure is the rank-AUC of the feature itself, **not** a classifier fitted on it. On a single
   monotone feature with classes at 1:9.7 and near-identical distributions there is nothing to fit,
   so a gradient booster fits fold noise: on this same draw it returned **0.377**, an AUC below 0.5
   on a feature whose own rank-AUC is 0.504. That is a property of the instrument, not of U. A model
   is needed only where the probe has more than one feature and cannot be ranked directly.
2. **Diagnostics, reported and never pass/fail** (ADR 017). The **joint** popularity probe — both
   sides' frequencies — reads **0.597**; the **joint** size probe, the two sides' heavy-atom counts
   and **not their sum**, reads **0.536**. The sum is blind to this and reads 0.498 even on an
   independently drawn U, because anti-correlated sizes sum to about the same as uncorrelated ones.
   Both are classifier-based, because a two-feature probe cannot be ranked directly; a value near
   0.5 from a classifier therefore carries the noise described above and is read as "nothing much",
   not as a measurement to three decimals. The controls are what give them force: the same joint
   popularity probe reads 0.892 against a uniformly drawn U.
   These numbers do not gate the stage, because a U whose joint structure matched P's in every
   respect would **be** P: something must differ and a classifier with enough features will find it.
   They are reported so that what a model could reach without chemistry is on the page beside what it
   did reach. Part of the residual is unavoidable: subtracting known positives takes 5.8 % of the
   top-30 acids' draws and 9.1 % of the top-30 amines', against 0.6–1.2 % for single-partner
   substrates, because a popular substrate has more known partners to collide with.
3. **The marginals as an assertion**, per substrate against P's counts, under a tolerance fixed before
   the run.
4. **The shuffled-P probe.** Permute P's amine column to get P′, which has P's exact marginals and no
   real pairing, and fit the same classifier on P′ against U. If it separates P′ from U about as well
   as it separates P, then what the model learns is not the pairing.
5. **Determinism**, and a grid image of 20 drawn pairs for a human to confirm they are plausible
   unreported pairs rather than nonsense (§6).

**Stage U must not** read any benchmark table, read the inventory, or subtract the validation pairs
from U — that last would use Chemlex labels to build training data. The overlap is counted in stage E
instead; only 50 of the 2,615 validation pairs have both substrates in the literature at all.
*(Retired 2026-12-05: stage E and that validation set are gone. The "50" is the 2026-10-22 count; it
was corrected to 18 on 2026-10-29, see "The substrate overlap". Today the S2b report counts the
scored library pairs found in P and in U.)*

### Stage U at full scale (agreed with Luka 2026-11-27)

**Retired 2026-12-06 (ADR 063)**, with the section above.

**Corrected 2026-12-05.** There is one sampling rule: item 1 below is the whole sampler, and the
anchor ablation is retired (see the head of "Stage U"). Every number in this section is as measured
on 2026-11-27 and has not been re-run; the code that produces them is untouched.

The section above was built and measured on ORDerly alone (28,158 amide pairs). P now comes from
all six sources: amide 133,006 pairs, BH 18,385 (family `all`). Two agents counted the existing
sampler on that P independently, 8 seeds each, and agree
(`scratch/stage_u_counts_20261127/{claude,codex}/memo.md`, `reconcile.md`):

| | amide | BH |
|---|---:|---:|
| distinct substrates a / b | 51,059 / 45,100 | 8,987 / 6,631 |
| substrates in one pair, a / b | 70.5 % / 71.1 % | 75.3 % / 70.8 % |
| size Pearson / Spearman, a vs b | −0.137 / −0.269 | −0.041 / −0.054 |
| draws rejected as reported (flat) | 2.77–2.80 % | 4.74–4.86 % |
| draws repeating a pair | 4.8 % | 7.2 % |
| rank-AUC a / b | 0.507 / 0.510 | 0.510 / 0.517 |
| marginal TV / null, max (gate 2.0) | 0.86 | 0.93 |
| pairwise Jaccard of the 8 draws | 0.030 | 0.048 |
| keys under both roles; self-pairs | 0; 0 | 0; 0 |

The ORDerly-era figures quoted above (19 % repeats, `corr = −0.388`) do not hold at this scale; the
table replaces them. The gate passes on all 8 seeds in both classes.

1. **The sampler is unchanged** (`unlabeled_pairs`, ADR 015 item 1): one side kept, the other drawn
   from its heavy-atom decile weighted by P frequency, k = 10, every reported pair subtracted on
   flat keys. It applies to both classes; side a is the class's first role, side b its second.
2. **Sizes come from P itself.** The stage no longer reads the stage F table, which does not exist at
   full scale and also holds library and validation rows stage U must not read. The heavy-atom count
   of each P substrate comes from `heavy_atom_count(smiles)` in `standardise/molecule.py`, the one
   function stage F uses too. A substrate key with two different counts (two SMILES of one key) stops
   the stage; the counters found none.
3. **Eight draws** (ADR 047 item 3), `draws: 8` in the config, seeds `seed + i`. All eight are drawn
   and gated before anything is written; one failing draw writes nothing. Output
   `<root>/unlabeled/<class>/<config-stem>/draw-<i>.parquet` and `draw-<i>.rejected.parquet`, one
   `<config-stem>.report.json` with a section per draw. The old single-file path is gone on purpose,
   so a later stage that expects one U fails loudly instead of silently pooling eight.
4. **Size matching (ADR 047 item 8) is reported, not gated** (ADR 048). Before subtraction the decile draw
   matches each role's heavy-atom distribution within sampling noise (TV below 0.65 × the null).
   After subtraction a residual stays: TV 0.005 / 0.014 (amide) and 0.016 / 0.020 (BH), the amide
   amine side 0.25 heavy atoms larger on average, because the pairs removed are popular and small.
   It cannot be undone without putting known reactions back into U. The report carries per draw and
   role the size TV and the P and U size correlation; the guard was the size-only baseline of ADR 047
   item 9, whose surface went with control G on 2026-12-05. **ADR 062 replaces it**: the size-only
   twin is fitted through the whole pipeline and the real model must beat it on in-grid positive
   recovery by 5 percentile points, paired per pair, before the Chemlex read.
5. **Names.** Gate and report keys are the class's role names (`acid`/`amine`,
   `electrophile`/`amine`), not hard-coded `acid`/`amine`.
6. **The joint size probe stays a diagnostic outside the stage** (`scripts/counts/count_u_probes.py`).
   A classifier fitted on repeated draw rows anti-learns (an exact copy of P scores 0.32–0.56), so the
   probe is to be read on distinct pairs weighted by `n_draws` with folds by pair (Codex's design:
   0.521 amide, 0.504–0.509 BH). Changing that script is a separate step.
7. **Runs on Reaction** with `OMP_NUM_THREADS` set to the allocated CPUs (one run without it stalled
   for over 40 minutes). Measured per draw: about 100 s and 1 GB for amide, 5 s for BH.

### Stage S2 — the PU models (agreed 2026-10-23)

**Retired 2026-12-06 (ADR 063) as a description of the code.** What survives is the method: the spy step, the pair model, `HistGradientBoostingClassifier` with `early_stopping: false`, out-of-fold spy scores, the `morgan_near` block. It runs once, against the space, in `score/spy.py` (the first section of this file, "The model since 2026-12-06"). `score/pu.py`, `pu_config.py`, `pu_fit.py`, `pu_audit.py` and `scripts/score_pu.py` are deleted.

**Corrected 2026-12-05.** Live: the spy method, the pair model, `HistGradientBoostingClassifier`
with `early_stopping: false`, out-of-fold spy scores, and **one fingerprint block, `morgan_near`**.
Retired, each at its paragraph: the comparison with B2 and B3 (those baselines are deleted; the
+0.010 interval stays as the October measurement), the plain P-against-U control (the naive arm,
ADR 016 item 2), and the block pair `morgan_centre` / `morgan` (the legal `feature_block` values are
`FINGERPRINT_BLOCKS = ("morgan_near",)`). Nothing here reads a validation set. The live shipped
configs are `pu_spy_morgan_near{,_hatu,_xantphos}.yml` (S2a) and
`pu_score_spy_morgan_near{,_hatu,_xantphos}.yml` (S2b), with
`unlabeled_literature{,_hatu,_xantphos}_k10.yml` for U.

The method is **the spy technique**, as PAYN used it (ADR 013 item 3): hide a random subset of known
positives in U, train a classifier on P against U, set the threshold so about 95 % of the spies score
positive, call everything in U below it a **reliable negative**, and fit the final model on P plus
those negatives.

**Only the pair model is fitted.** ADR 008 item 5 asked for a substrate-level competitor; under
matched marginals a one-sided classifier has identical class-conditional inputs and scores **0.5 by
construction**, so it cannot answer the question. The question already has its answer: B2 sees the
pair, B3 sees the sides separately, and Owen's bootstrap could not separate them (+0.010, interval
[−0.070, +0.084]). On this data the pair cannot be shown to matter, and that is reported as the result
it is (ADR 015 item 3). *(2026-12-05: B2 and B3 are deleted, so this comparison cannot be re-run;
the figure is the October measurement on the Chemlex validation split that has since been retired.)*

**Two sub-steps, two tables,** because the reliable negatives are the part most in need of auditing.
**S2a** fits the spy classifier and writes one row per U pair and per spy with its score and its flag;
**S2b** fits the final model on P plus those rows and writes the stage S score layout.

**Spy scores are taken out of fold** (5 folds), with in-sample run beside it as a secondary
configuration (ADR 016 item 1). A spy sits in its own training set labelled unlabeled, so a flexible
learner can partly memorise it; every U row is in there with the same label, so the direction of the
contamination is **not known and not bounded**. Out of fold removes the question instead of answering
it, and the in-sample run makes the size of PAYN's choice a measurement rather than an assumption.

**Retired 2026-12-05: the plain P-against-U control (the naive arm).** It answered what the spy step
bought, and I removed model comparison from the project; `PuScoreConfig.negatives` is required now,
so a config without a spy table is refused. What it said:
**A plain P-against-U classifier runs as a secondary control** (ADR 016 item 2): the same classifier
with no spies and no threshold, its raw score used as a ranking. It answers what the spy step bought,
which nothing else can.

**Features are the fingerprint and nothing else.** ADR 008 item 1: hand-written chemistry lives in a
baseline and in the reporting, never in the model. The descriptors, the amine subclasses and
`n_heavy_atoms` are all out (and since 2026-12-05 the descriptors and subclasses are not even in the
table). **Corrected 2026-12-05:** the one legal `feature_block` is `morgan_near`
(ADR 030 moved the primary to it on 2026-11-02; the October text named `morgan_centre` as primary
and `morgan` as secondary, ADR 014 item 2, and ran each block as its own full run, spies included,
because the reliable negatives depend on the block). Nothing is one-hot encoded.

**The learner** is `HistGradientBoostingClassifier` — scikit-learn is already a dependency and our
matrix has no categorical columns at all, so CatBoost's distinctive strengths do not apply (ADR 013
item 3). **`early_stopping` is written out as `false`** with a fixed `max_iter`: scikit-learn
otherwise enables it above 10,000 rows and carves an internal validation split with its own seed, and
our training set is about 287,000 rows. That is a tuning decision taken by the library on data we
chose with a seed we did not set, which §5 calls hidden state (ADR 016 item 3). `learner` is a
recorded value and not a branch; any other value raises.

**Config** in `configs/models/`, hashed into every row: `model`, `feature_block`, `p_width: all`,
`unlabeled` (the U config stem), `spy_fraction`, `spy_recall: 0.95`, `spy_scoring`
(`out_of_fold` | `in_sample`), `n_folds`, `learner`, `learner_params`, `seed`.

**S2a output.** `<root>/pu/<class>/<config-stem>.negatives.parquet`. Columns: the four
pair keys, `in_p` (true for a spy), `weight` (1.0 on a positives row and on a spy, `n_draws` on a U row; ADR 029), `fold`, `spy_score` (float32), `reliable_negative`, `threshold`,
plus `model`, `feature_block`, `seed`, `config_sha256`, `std_version`, `licence`. The table carries
**one** licence for all rows, the strictest of P's and U's (`io.strictest_licence`), as
`scripts/score_baselines.py` did for stage S1 (deleted 2026-12-05). Today that is `open`, because P and U are
100 % `open` (12,023 rows in the whole positives table, both family widths, the class width the model trains on being 11,396; 102,200 rows in U; counted 2026-10-30). **Open question for Luka and
data-guardian, not a decision:** this does not close a gap that S1 shares. The feature table's own
licences are not considered, and of the 10,641 substrates the fit reads, 535 are `internal` and 16
`noncommercial`. The same reasoning applies (incomplete, not wrong, until a private-only substrate enters
P or U); it is written under "Licence" in the S2b section. Its report is the
audit record: spies, configured and realised recall, both thresholds, the number of reliable negatives
and their share of U by rows and, as `reliable_negative_share_weighted`, by draws (ADR 029), the spy and U score deciles, and **the shift the selection introduces** — the
marginal distance of the reliable negatives against U as a whole, their mean heavy-atom count against
U's, their single-partner share (the share of a set's distinct substrates that appear in exactly one of
its pairs, both roles pooled). U was built to match P's marginals and the threshold breaks that
match on purpose; how far it breaks it is the number a later reader will want.

### S2b — the final fit and the two arms (designed 2026-11-02, ADR 028, ADR 029)

**Retired 2026-12-06 (ADR 063), all of it.** The final fit is step 8 of the one run (the first section of this file, "The model since 2026-12-06"). There are no draws, so nothing binds a second run to a first: the hash columns, `score/pu_scores.py`, `scripts/score_pu_scores.py` and the `pu_score_spy_*.yml` configs are deleted.

**Corrected 2026-12-05: there is one arm.** `score/pu_config.py::ARM = "pair_hgb_spy"`, the spy arm.
The naive arm (ADR 016 item 2) is **retired**: it fitted P against all of U, to show what the spy cut
bought, and it left with the model comparison. `PuScoreConfig.negatives` is a required field (a
config with `negatives: null` is refused), `negative_source` is gone from `pu_scores.py`, and
`training_rows(positives, negatives)` reads `negatives["reliable_negative"]` directly. There is one
fingerprint block, `morgan_near`, so S2b is one run per (class, condition family, draw), not four. The
validation pairs are no longer scored: **one scored set, `library`.** The size control G (ADR 051
item 3) is retired with it (see "Stage S at full scale"). Live configs:
`pu_score_spy_morgan_near{,_hatu,_xantphos}.yml`. The fit is still one fit with no cross-fitting; the
scored-in-training counts below were measured on 2026-11-02 and are not re-measured.
What follows is the 2026-11-02 design; read the arm table, the validation rows and the "four
configurations" as history.

**Two arms, both blocks, four runs.** The spy arm (primary, ADR 014 item 1) fits P against the reliable
negatives. The naive arm (secondary, ADR 016 item 2) fits P against all of U. They differ in one thing,
where the negative class comes from. Both run on `morgan_centre` and on `morgan`, so S2b is four runs
and four config files: `pu_score_spy_morgan_centre.yml`, `pu_score_spy_morgan.yml`,
`pu_score_naive_morgan_centre.yml`, `pu_score_naive_morgan.yml`. Each is one fit and one table. I chose
the extra fits on 2026-11-02 (ADR 028 item 6). All four files, and the two S2a files they name, were
retired on 2026-12-04 and are in git history at `966825c`: ADR 030 moved the primary block to
`morgan_near`, and the live configs are the `*_morgan_near*` ones.

**Config.** S2b has its own record, `PuScoreConfig`, in `score/pu_config.py` beside `PuConfig`. It has
eight keys and none is inert in either arm. The naive arm needs no `spy_fraction`, `spy_recall`,
`spy_scoring` or `n_folds`, and a file that carried them would claim spies were drawn.

    model: pair_hgb_spy                    # pair_hgb_naive in the naive arm (stage E needs no lookup)
    feature_block: morgan_centre           # morgan | morgan_centre, as in S2a
    p_width: all                           # the class width, 11,396 positives
    unlabeled: unlabeled_literature_k10
    negatives: pu_spy_morgan_centre        # the S2a config stem; null in the naive arm
    learner: HistGradientBoostingClassifier
    learner_params:
      max_iter: 200
      early_stopping: false
    seed: 20261102

`negatives` picks the arm. A stem names the S2a config whose `<stem>.negatives.parquet` supplies the
negative class. `null` means this run reads no such table and trains against all of U, the same
convention S1 uses for `feature_block`.

**The pointer is checked.** S2b loads the named S2a config. It raises unless `feature_block`, `p_width`,
`unlabeled`, `learner` and `learner_params` agree with its own, and unless that record's value hash
equals the single distinct `config_sha256` in the negatives table. A table cut under `morgan` is never
fitted under `morgan_centre`. The spy settings stay traceable through that hash and are not copied.

**Training set, exactly.**

| arm | positive class | negative class | weight |
|---|---|---|---|
| spy | the 11,396 positives of P **plus the spies**, which rejoin P | the reliable negatives of the S2a table | 1.0 per positives row; `n_draws` per U-derived row |
| naive | the 11,396 positives of P | every row of U | 1.0 per positives row; `n_draws` per U row |

The spies rejoin P because the draw existed only to place a threshold, and a spy is a reported
positive. `reliable_negative` is never true on a spy, so no row enters twice; the script asserts it by
checking that the flat pair keys of P and of the reliable negatives are disjoint. Every fit is weighted
and a spy weighs 1.0 (ADR 029 items 1 and 2). The P:U ratio is quoted by rows and by draws.

**Scored sets.** *(Corrected 2026-12-05: one set, `library`, the full cross product of the class's
library, `score/sets.py::read_scored_sets` returns `sets={"library": ...}`. The October text below
had two sets and the 287,215 rows of 2026-11-02 are history; the library count at full scale is in
"Stage S at full scale", 257,895 amide and 211,792 BH pairs, counted 2026-11-30.)* In October:
`validation` (2,615 Chemlex pairs) and `inventory` (284,600 lab pairs): 287,215 rows per
run. The literature U is **not** scored. In the naive arm it is the training negative class; in the spy
arm it is the pool the negatives were cut from.

**One fit, no cross-fitting.** Some scored pairs are in training. Counts, `uv run python scratch/count_s2b_inputs.py ~/University/Phd/Dataset/Datasets`, run 2026-11-02
(output in `scratch/count_s2b_inputs.out.txt`):

| scored set | in | keys | pairs | share of the set |
|---|---|---|---|---|
| validation | P | stereo and flat, both widths | 0 | 0 |
| validation | U | stereo and flat | 1 | 0.038 % of 2,615 |
| inventory | P, class width | stereo | 208 | 0.073 % |
| inventory | P, class width | flat | 267 distinct pairs in 335 rows | 0.118 % |
| inventory | P, HATU width | stereo | 0 | 0 |
| inventory | U | stereo | 1,587 | 0.558 % |
| inventory | U | flat | 1,925 distinct pairs in 2,307 rows | not given |

The one validation pair in U carries `n_draws` 1 and matches on flat keys too. Its substrate keys
are deliberately **not** written here: a Chemlex row's identity is a row of a CC BY-NC-ND set, which
CLAUDE.md §9 and ADR 009 keep out of anything we share, and the count above is what a reader needs.
It is recoverable from the two tables with the command in this section. The flat inventory has
duplicate rows, which is why rows and distinct pairs differ.

The 406 and 669 of 2026-10-22 are superseded. They were measured against the pre-cut-off P and are not
comparable, not wrong. The likely cause, which I have not verified, is that `positives.parquet` was
rebuilt on 2026-10-29 and the 20 % cut-off took P from 28,158 reported pairs to 11,396 positives (the split is recorded, with its command, in ADR 024, Context), so a
smaller P subtracts less; the same file records that the rebuild moved the lab pairs in P from 7 to 2.
The old "about 0.14 %" is withdrawn; the figure is 0.073 % on stereo keys.

**These pairs are reported and never removed.** The validation pair sits in the training negative class
in the naive arm and in the pool the negatives are cut from in the spy arm. Filtering U by membership in
the validation split would use the evaluation set to decide what may be trained on, the same leakage
turned around as in "The substrate overlap is reported and never removed". The 1,587 inventory pairs in U
are scored by a model that trained on them as the negative class, 1,587 times the situation of the single
validation pair, on the set the plate is picked from. They are counted in the report, not removed.
**Effect on the plate, to report:** those pairs are trained on as the negative class, so their scores are
pushed down, and the plate is picked from the top of the inventory ranking. U was drawn from P's own
substrates, so these 1,587 are pairs with literature-like substrates, the ones a "looks publishable"
model would otherwise rank highest. The effect is therefore not a harmless nudge on an AUC: it steers the
plate systematically away from 0.56 % of the grid. **Open for Luka, not decided here:** whether anything
should be done about it. Removing them from U would use a scoring set to shape the training data, the same
class of error as removing the validation pair. For the validation pair the bias is conservative: a pair told "not known to work" is scored lower, so a Chemlex success among them
pushes the validation AUC down, not up. The inventory pairs in P get an in-sample score. Dropping any of
these would filter a scoring set; cross-fitting only them would put two kinds of score inside one
`score_set`.

**Output.** *(Paths corrected in "Stage S at full scale", item 3: `<root>/private/scores/<class>/<stem>/draw-<i>.parquet`;
`score_set` has the one value `library`; S1 is gone, so "S1's eleven columns" is just the eleven columns, with the four bound-input
hashes of the full-scale section added.)* `<root>/private/scores/<class>/<family>/<config-stem>.parquet` and `.report.json`, under
`private/` because the inventory pairs are internal (ADR 004). The columns are **S1's eleven, in S1's
order** (`score_set`, `key_a_stereo`, `key_b_stereo`, `score`, `model`, `feature_block`, `p_width`,
`seed`, `config_sha256`, `std_version`, `licence`), `score` float32. `feature_block` is never null for
a PU model. There is no rank column.

**Licence.** Per scored set, widened by the training side through `io.strictest_licence`: the validation
rows carry `noncommercial` and the inventory rows `internal`, as `scripts/score_baselines.py` (deleted
2026-12-05) wrote them; with the validation set gone, the one scored set carries `internal`. **Open, a question for Luka and data-guardian, not a decision:** the feature table's own
licences are not in the merge (535 `internal` and 16 `noncommercial` of the 10,641 substrates the fit
reads). The gap is the one S1 and S2a share, and it bites harder here, because the fitted model then
scores the plate. **Assessed 2026-11-02 (pr-reviewer): incomplete, not wrong,** for a structural reason.
The matrix the fit sees is only the fingerprint rows of the P and U pairs, and both tables are built from
the open positives, so every number entering the fit is a Morgan count of a molecule in an open corpus.
The `internal` (535) and `noncommercial` (16) stamps on those feature rows record co-occurrence with the
lab inventory or with validation; that fact never reaches the fit, because the script reads `key_stereo`,
the block, `n_heavy_atoms` and `std_version`, and not `in_library` or `in_validation`. **It becomes wrong
the day a substrate whose structure comes only from a private source enters P or U.**

**Report.** *(Corrected 2026-12-05. Today `score/pu_scores.py::_report` gives `n_positives`,
`n_negatives`, the negatives per positive by rows and by weight, `negative_weight_sum`, and per scored set
the score deciles, `n_distinct_scores`, `largest_tie`, `spearman_heavy_atoms`, and the pairs already in
training on stereo and flat keys. `negative_source` is gone. **The adversarial AUC, the per-set mean
heavy atoms and the B7 pointer listed below are not in the S2b report**: they were computed by S1 and
carried by stage E, both deleted. I did not look for another place they are computed.)* The October
list: provenance and the two config hashes (the S2b record's and, in the spy arm,
`spy_config_sha256`); `arm`, `negatives`; `n_positives`, `n_negatives`, `negative_source`; the P:U ratio
by rows and by draws and `n_draws_sum`; rows in and out per scored set, and the number of scored pairs found in P and in U on each key type (287,215 = 2,615 + 284,600, arithmetic on the two set sizes; the 284,600 comes from `scripts/unlabeled.py`, command at the 2026-10-29 rebuild note in "Stage U" of this file, around line 345). Beside every model, as ADR 008
item 7 requires: the adversarial ROC-AUC of the block used, per role, with its bootstrap interval and
size-adjusted value (intervals about ±0.04, so a gap under 0.04 is not a gap, ADR 012 item 2); the mean
heavy-atom count of each scored set; and B7 as a **pointer** to the baselines report, not a recomputed
metric. The label-free diagnostics: score deciles, the tie structure, the Spearman correlation of score
against pair heavy atoms, and the scored-in-training overlap on stereo and flat keys.

**S2b must not** compute a metric against a label, read a label or any `test.parquet`, choose between its
four configurations, or search hyperparameters. The validation ROC-AUC is read afterwards by a count
script, as `scripts/counts/count_baseline_aucs.py` does for S1.

**Verification,** tests first, on hand-written open rows:

1. A config with `negatives: null` loads; one carrying `spy_fraction` raises as an unknown key.
2. A spy-arm config that disagrees with its named S2a config raises; so does a negatives table whose
   `config_sha256` is not that config's.
3. A negatives table with two distinct `config_sha256` values raises.
4. A planted separable case in which every scored pair's side of the boundary is written by hand.
5. S1's eleven columns in order, `score` float32, and the two licences.
6. A P row that is also a reliable negative raises.
7. A missing substrate and a mixed `std_version` raise.
8. Two runs give identical tables and reports but for timestamps.
9. The full run reproduces 11,396 positives and 287,215 rows out.

**Status, 2026-11-02.** Code written: `score/pu.py`, `pu_config.py`, `pu_fit.py`, `pu_audit.py`,
`pu_scores.py` and `scripts/score_pu.py`, `scripts/score_pu_scores.py`. S2a run on all three feature
blocks: `<root>/pu/amide_coupling/pu_spy_{morgan_centre,morgan,morgan_near}.negatives.parquet`. S2b run on
all six configurations: `<root>/private/scores/amide_coupling/HATU_DIPEA_DMF/pu_score_{spy,naive}_{morgan_centre,morgan,morgan_near}.parquet`,
287,215 rows each. The validation read was spent once, by `scripts/counts/count_pu_aucs.py`; its six
numbers are in the journal entry of 2026-11-02 (the day's last entry) and are not repeated here.

**Stage S2 must not** compute a metric against a benchmark label, read a label or any `test.parquet`,
choose between configurations, or search hyperparameters. The strata, the comparisons and every
interval are stage E. The evaluation is ADR 008 item 6, a pre-registration, and is not touched.

**Verification,** tests first on hand-written open rows: a spy set whose threshold can be computed by
hand; a planted separable case where the reliable negatives must be exactly the planted ones; a matrix
that must contain no descriptor column, and an input carrying one, which must raise; realised spy
recall equal to 0.95 under the written tie rule; two runs identical.

### Stage S at full scale, and stage E (agreed with Luka 2026-11-30, ADR 051)

**Retired 2026-12-06 (ADR 063), all of it.** The space is fitted as U, not only scored; there are no draws to average, so `score/mean_rank.py`, `score/sets.py`, `score/bound.py` and `scripts/score_mean_rank.py` are deleted. The stage F check of item 14 (ADR 056) is the one part that lives on, in `scripts/score.py::check_feature_table`. The sentence below that the model "must beat" a size-only twin was already withdrawn by ADR 062 item 8: a control that fires does not change the design, the plate is the test.

**Corrected 2026-12-05.** Stage E is **retired entirely**: `src/platepu/evaluate/` (7 modules),
`scripts/evaluate.py`, `configs/evaluate.yml` and 7 test files are deleted. It was the only reader of a
validation label, and the validation sets are gone. The stage S part below is live except where an
item says **Retired**. In short, of the fourteen items: 2, 3, 4, 6 and 10 (with the corrections
noted) are live; 1 (naive arm), 5 (G), 7 (S1), 9 (validation input), 11 (stage E), 12 and the
validation halves of 8 and 13 are retired. Item 14 and the new guard are described last. Every number
below was measured on 2026-11-30 or 2026-12-01 under the stage F schema of that date and **has not been
re-measured**; the cluster re-run has not happened.

**The stage F guard (new, agreed with Luka 2026-12-05).** `score/bound.py::check_feature_table(path, config)`
is called by S2a and S2b on `draw.features` **before the input hashes are stamped**. It refuses a table
that today's stage F would not have written. The four faults, each with a message that names the path
and ends in "re-run stage F":
1. the file is missing;
2. the column set is not exactly `TABLE_COLUMNS` (missing and unexpected names reported separately);
3. `morgan_near` is not a fixed-size list of `near_bits`;
4. the `substrates.report.json` beside the table is missing, unreadable, or records another
   `near_distance` than the one in `configs/features.yml` (that report is the only record of the
   distance; it is in no column).

Why it exists: the scoring steps read columns by name, so a table from before the pruning passed the
old subset check with its old columns intact, and the run bound its `features_sha256` to those older
bytes without a word. Both S2 reports now list `configs/features.yml` among their config hashes. The
hash check of item 4 below still catches a changed file; this guard catches a stale schema from the
start.

**Changed the same evening.** The guard compared the distance alone, so a stage F re-run at another
*radius* passed it: same schema, same 2,048-wide list, every fingerprint different. Stage F now
records the whole `FeatureConfig` as `features` in its report and the guard compares the whole block,
field by field, so a field added later is covered without touching it. Every report on the cluster
records only `near_distance` and is therefore refused, which is correct: stage F is re-run anyway.

**Retired 2026-12-05 (the same evening): the three holes left to discipline are closed in code.** I
had written them as operator discipline — (a) never pass `--sources journals`; (b) rename the
orphaned draw folders on the cluster; (c) check by eye that no YAML holds a removed key. An
independent review then showed (a) was written backwards: `check_roster` raised unless *every* mapped
source was given, so on the cluster root, whose roster does name `journals`, the only stage 7a run
that started was the forbidden one. What is in the code now:

- **(a) ADR 058.** A retired lane is named: `--retired journals`. Its records are never read, and the
  reactions only it brought are dropped with a counted reason, reported as
  `stage6_rows_only_from_retired` (measured: 13,150 amide and 5,182 BH stage-6 rows, 2.45 % and
  1.68 %). A roster source that is neither read nor retired still stops the run.
- **(b) closed in `scripts/score_mean_rank.py::check_current`.** The draws' `score_set` values must
  be exactly `score/sets.py::SCORED_SET_NAMES`, so a draw of an older generation that also scored
  `validation` stops before the subset check it used to pass.
- **(c) ADR 060.** `io/configkeys.py::KNOWN_KEYS` lists every key the code reads, and the loader that
  owns a file or a block refuses any other, naming the file, the key and what is read.

The sections on S above were built in October for amide only. They assume one HATU family, two P
widths, a Chemlex `validation.parquet`, a single literature-U file, and an inventory U from
`scripts/unlabeled.py`. None of these holds any more.

Two designs were written independently and agree on everything below except two points, which Luka
decided (`scratch/stage_s_design_20261130/{claude,codex}/design.md`). Two counts and pilots also agree
(`scratch/stage_s_counts_20261130/{claude,codex}/memo.md`). Two reviews of the first draft
(`scratch/stage_s_review_20261130/`) found the beat rule, the per-draw interface and stage E
underspecified; Luka decided the open points the same day, and this text is the revision.

| | amide | BH |
|---|---:|---:|
| P rows (family `all`) | 133,006 | 18,385 |
| U rows, draw 0 (draws 1–7 within 0.1 %) | 1,231,616 | 162,414 |
| P ∩ U, every draw, stereo and flat | 0 | 0 |
| library cross product | 257,895 | 211,792 |
| library pairs in P (stereo / flat) | 2,375 / 2,922 | 744 / 756 |
| validation scored pairs (stereo) (**history**, sets retired 2026-12-05) | 560 (AIChemEco after ADR 052; 581 before), 95 conditions | 3,036 (JACS.25; 3,030 flat) |
| distinct scored substrates, role A / role B (**history**, validation sets) | 59 acids / 64 amines (ADR 052; 63 / 65 before) | 253 aryl halides / 348 amines |
| `morgan_near` columns non-constant | 4,096 of 4,096 | 4,093 of 4,096 |
| one naive fit, draw 0: wall time (**history**: the naive arm is retired; the same fit shape as the final spy fit, so read it as an upper bound only, not re-measured) | 386 s at 16 threads, 772 s at 8 | 78 s at 16, 157 s at 8 |
| one naive fit, draw 0: peak RSS (**history**, same note) | 91–93 GB | 15–21 GB |
| one spy out-of-fold fold: fit / peak RSS | 349 s / 98.3 GB (job 475720) | 63 s / 13.8 GB |

1. **Scope of the first run, per class, one code path.** **Corrected 2026-12-05: one arm.** The
   naive arm (control, ADR 016 item 2) is retired, and G, which the spy arm "had to beat", is retired
   (item 5). There is no beat rule left to apply. What it said:
   - **The PU model:** the spy arm (primary, ADR 014 item 1; the model that must beat G) and the naive
     arm (control, ADR 016 item 2; reported, decides nothing). Both use `morgan_near` (amide d = 5, BH
     d = 4; ADR 050) and the HGB settings of the existing configs. Live: the spy arm on `morgan_near`.
   - **Not in this run:** the `morgan` and `morgan_centre` blocks (one config each; a validation read
     may add them, rebuild.md "Validation sets" item 4), and TACIT (ADR 044), which gets its own design.
2. **The plate is scored, never fitted** (Luka, 2026-11-30).
   - The training U is literature only (ADR 047 item 1). The plate's structures are used label-free in
     stage F and in the ADR 050 distance, nowhere else.
   - **Retired 2026-12-05 (G and the validation read are gone):** **If the spy arm does not beat G, that is a negative result** (Luka, 2026-11-30). It goes into the
     journal. Fitting on the plate (ADR 035, ADR 047's fallback) is not chosen by the validation read:
     it is not on the list of rebuild.md "Validation sets" (ADR 046 item 6), so it gets its own design
     and ADR before it runs.
3. **One fit per U draw (S2a, S2b), `--draw i`, i in 0–7.**
   - Draw i reads `unlabeled/<class>/unlabeled_literature_k10/draw-<i>.parquet` with its `n_draws`
     weights (ADR 029). The spy arm cuts its own reliable negatives per draw, because the cut depends on U.
   - The config files keep one base `seed`. The run uses `seed + i`. `config_sha256` stays the hash of
     the base config, the same for all eight draws, and the draw is a column, so (config, draw) names a
     fit.
   - **Paths.** S2a: `<root>/pu/<class>/<stem>/draw-<i>.negatives.parquet`. S2b:
     `<root>/private/scores/<class>/<stem>/draw-<i>.parquet`. S1:
     `<root>/private/scores/<class>/baselines.parquet`. S2c: `<root>/private/scores/<class>/<stem>.parquet`.
     The family level goes away; the October tables under `HATU_DIPEA_DMF/` are not touched.
4. **Bound inputs.** S2a writes, as constant columns of its table, `draw` int8, `positives_sha256`,
   `features_sha256` and `unlabeled_sha256`: the bytes of the P, F and draw-i files it read. S2b reads
   the same three files, hashes them, and raises unless all three equal the columns, and unless the
   negatives' `draw` is its `--draw`. Before either stamps or compares a hash, `check_feature_table`
   (above) has checked that the F table has today's schema, fingerprint width and distance. Its score rows carry the same four columns. This stops old d = 6
   negatives meeting d = 5 features, a rebuilt P meeting old negatives, and draw j's negatives meeting
   draw i's U. The F path holds only the ADR 050 table; the d = 6 table was moved aside.
5. **Retired 2026-12-05: the size control G** (ADR 051 item 3). `pair_hgb_size`, `feature_block: size`,
   `size_matrix`, `model_matrix` and `pair_features` are deleted; `pair_matrix` accepts only a fingerprint
   block. G existed to be the bar the spy arm had to beat on a validation set, and that set is gone. Stage U
   still reports the size match it draws (item 4 of "Stage U at full scale"), but G was that item's named guard, so the
   residual size shift of U is now reported with no model-side check beside it. What it said: **The size control G** (ADR 047 item 9; rebuild.md "Validation sets" item 5). It is the naive arm
   with `model: pair_hgb_size` and `feature_block: size`: a two-column float64 matrix
   `[n_heavy_atoms of role A, n_heavy_atoms of role B]`, with the naive arm's draws, weights, learner and
   settings. `PuScoreConfig` accepts `size` only with `pair_hgb_size`, and `pair_hgb_size` only with
   `size`. `PuConfig` (S2a) keeps refusing `size`, so size never reaches the spy cut or a fingerprint arm.
   This is within ADR 008 item 1, which allows hand-written features in "a baseline the model has to
   beat". B7 (size, unfitted) stays beside it.
6. **S2c, `scripts/score_mean_rank.py <class> ROOT --config PATH`, combines the draws.** Before
   combining it raises unless:
   - exactly draws 0–7 are present, with one `config_sha256`, one `positives_sha256` and one
     `features_sha256`;
   - each draw's `unlabeled_sha256` equals the sha256 of that draw file now on disk;
   - each draw holds exactly one finite score per (`score_set`, `key_a_stereo`, `key_b_stereo`), and the
     eight draws hold the same keys;
   - no draw is constant within a `score_set` (a constant draw is a failed fit).

   Then, within each `score_set` and each draw, it ranks the scores (rank 1 is the lowest, ties get the
   average rank, `pandas.Series.rank(method="average")`), takes the plain mean of the eight ranks, and stores it
   as `score` float32 (exact: the mean of eight ranks is a multiple of 1/16, at most about 4.1 M). Rows
   keep S1's eleven columns with `p_width` `all`; the report lists the four hashes. The report also gives,
   label-free, the Spearman correlation between every two draws on `library` and their top-96 overlap,
   where a tie group crossing rank 96 is taken whole and the set size is reported (ADR 031 item 4).
7. **Retired 2026-12-05: the baselines (S1).** `score/baselines.py`, `scripts/score_baselines.py` and
   `configs/models/baselines_*.yml` are deleted, and with them the subclass baselines B4 to B6 (the
   amine `subclasses:` block they read is gone from the class YAML). Their October AUCs stay in the
   journal. What it said, per class, from `configs/models/baselines_<class>.yml`:
   - amide: B0, B1, B2, B4, B5, B6 and B7. B4–B6 stay, because the amine-subclass baselines were the
     strongest in October (B6 0.822 on the old validation).
   - BH: B0, B1, B2 and B7. BH has no subclasses, so no subclass code runs for it.
   - B3 is not run: it did not differ from B2 (B2 − B3 +0.010, interval [−0.070, +0.084]). B8 is not run:
     it existed to isolate what fitting adds on the model's own fingerprint, `morgan_centre`, and the model
     is now on `morgan_near`. B2 keeps `morgan` (ADR 030 item 4).
8. **What is scored, and by whom.**
   - `score_set` `library`: the full cross product of `private/library/<class>.parquet`, built by one
     function, `library_pairs(library, role_a, role_b)` in `src/platepu/library/pairs.py`. It subtracts
     nothing, because exclusion is a plate rule, not a scoring rule; the pairs in P (2,375 / 744, counted
     2026-11-30) and in each U draw are counted in the report (S1 did it in November; now S2b, via
     `score/sets.py::pairs_found`). It replaces `library/unlabeled.py`. **This is the only scored set.**
   - **Retired 2026-12-05:** `score_set` `validation`: the distinct ordered stereo pairs of the `scored` rows.
     `ValidationPairs`, `read_validation_pairs`, `VALIDATION_COLUMNS`, `PAIR_COLUMNS`, `mean_heavy_atoms` and
     `io.read_validation` are deleted.
   - **The unit is the pair** (ADR 047 item 5). A condition-blind score can only rank pairs inside a
     condition, and that is exactly the claim.
9. **Retired 2026-12-05.** `--validation` is gone from `scripts/score_pu_scores.py`, `features.py` and `library.py`.
   What it said: **Validation input in S1, S2b and E** works as in stage F (S2c reads no benchmark at all): `--validation NAME` through
   `io.benchmark_labels`; `read_table` with the four keys, `std_version`, `licence` and `scored`; only
   scored rows; `scored` must be bool. This replaces ADR 031 item 6's file-name guard; nothing before E
   reads `label`.
10. **Memory and fits, per draw:** S2a fits 5 out-of-fold spy models plus one model on all of P and U
    that scores U for the cut; S2b fits the final spy model (P against its reliable negatives).
    **Corrected 2026-12-05:** that is 7 fits per draw and 56 per class (6 + 1, times 8 draws); it was
    9 and 72 with the naive model and G. This is arithmetic on the fit list, not a new measurement.
    The memory and time figures below were measured with the naive arm and G in the list and are not re-measured.
    - `pair_matrix` fills one preallocated float64 array instead of `np.hstack`, and S2b predicts each
      `score_set` separately instead of `np.vstack`-ing them (`score/pu_scores.py`). That removes the
      transient copy: naive, G and the final fit drop from 91–93 GB to about 56 GB for amide and run on
      `CPU`.
    - **The amide out-of-fold fits stay above the 75 GB `CPU` cap.** Measured on one fold (job 475720,
      draw 0, 16 threads): the 44.7 GB matrix plus the 35.8 GB `features[train]` copy, peak RSS 98.3 GB
      (`getrusage`; sacct MaxRSS 93.7 GB), fit 348.7 s. They run on `CPU_Express`.
    - At 16 threads, draws one after another: about 74 minutes for BH and about 6.6 hours for amide (the
      earlier 6.1 h estimate assumed 309 s per fold; 5 folds × 40 s × 8 draws add about 27 minutes). The
      draws are independent; how many run at once depends on free `CPU_Express` memory.
11. **Retired 2026-12-05: stage E.** The package, its script and config, and its 7 test files are
    deleted (CLAUDE.md §5's import order and §10 lose `evaluate`; that is the main session's edit, not
    mine). The validation sets it read are gone, so the beat rule of spy against G has nothing to
    run on. Note for ADR 008 item 6: the pre-registered Chemlex test statistic names B1 and B4 as
    comparators, and both baselines are deleted, so that pre-registration cannot be run as written;
    the ADR is accepted and not rewritten, and what replaces it is a decision for Luka. What
    item 11 said:
    **Stage E, `src/platepu/evaluate/` and `scripts/evaluate.py <class> ROOT --validation NAME`**
    (Luka, 2026-11-30). It is the only step that reads a validation label.
    - **Before any label is read**, it checks: the name resolves through `io.benchmark_labels` to a
      validation set; the S2c tables of the spy, naive and G configs exist and each carries one hash set;
      each holds exactly one score per scored stereo pair; the S1 table likewise. Only then is `label` read.
    - **Join** on ordered stereo pairs (`key_a_stereo`, `key_b_stereo`): for AIChemEco many scored
      reactions (pair × condition, `scored` true only) to one score, for JACS.25 one scored row to one score; any other
      cardinality raises. **Resampling units** are the flat keys per role.
    - **Primary measure.** AIChemEco: the set Q of conditions that hold both outcomes on the full scored
      data is fixed once; for each condition in Q the ROC-AUC of the pair score against that condition's
      reaction label; the primary number is the plain mean over Q (each condition counts once, rebuild.md
      "AIChemEco" item 7). JACS.25: the ROC-AUC over its scored pairs.
    - **The beat rule**, per class, spy arm against G (Luka, 2026-11-30). 2,000 replicates, seed 20261102
      (ADR 031 item 5). In each replicate, role-A flat keys and role-B flat keys are drawn with replacement,
      independently, as many as each role has; a row's weight is the product of the two keys'
      multiplicities, and the same weights serve the model and G (paired). The statistic is the weighted
      ROC-AUC (ties count one half), for AIChemEco within each condition of Q and then the plain mean over
      the conditions of Q that still hold positive and negative weight in that replicate. A replicate with
      no such condition is discarded and counted. The interval is the 2.5th and 97.5th percentiles
      (`numpy.percentile`, linear) of (spy − G) over the kept replicates. **The spy arm beats G when the
      lower end is strictly above 0**; exactly 0 does not beat. The naive arm's difference is reported with
      its own interval and decides nothing.
    - **Reported beside it:** every baseline's measure; ADR 008 item 7 (B7 and the mean heavy-atom count
      of each scored set; for amide the per-amine-class strata with their sizes; the adversarial AUC of
      `morgan_near` per role); AIChemEco's secondary numbers of rebuild.md (pair-level ROC-AUC on the
      any-well label; well-level dropped, see "Decided while building"); the conditions in and out of Q; the rows left out as
      `shares_test_substrate` (AIChemEco 1,518, ADR 052; JACS.25 436, ADR 049).
    - **ADR 008 item 6 governs the test, not this step** (Luka, 2026-11-30). Its pooled within-amine
      statistic and its interval against B1 and B4 are the pre-registered primary for the one Chemlex read
      on the frozen model, unchanged. ADR 051 sets the validation measure only.
    - The code is new, not moved: one `weighted_auc` (the two October copies become one), one pigeonhole
      resampler, and `within_condition_auc`. No configurable aggregation.
    - Output: `private/evaluation/<class>/<validation>.report.json`. Every run gets a dated
      `LAB_JOURNAL.md` line with its reason (ADR 046 point 7).
    - New subpackage: CLAUDE.md §5 (evaluate after score in the import order) and §10 change in the same
      commit; architecture-reviewer runs before it is called ready.
12. **History, 2026-12-01; none of these exists today.** **Retired from HEAD**, each pinned at `dccab9c`, its last version: `scripts/counts/count_{pu,within_amine,baseline}_aucs.py`,
    `count_b2_vs_b3.py`, `scripts/unlabeled.py` and `library/unlabeled.py`. This follows
    `reproduce_scores.py` (ADR 050).
13. **Leakage: reported, never removed.**
    - **Corrected 2026-12-05:** the S2b and S2c reports count the scored pairs in P and in each U draw,
      on stereo and flat keys. (S1 and E reports are gone.)
    - S reads no test table. Test substrates are already refused from the library (rebuild.md "Library").
    - **Retired 2026-12-05:** validation rows sharing a test substrate are flagged and not scored, in both classes (ADR 049, ADR 052):
      AIChemEco 1,518 rows (4 acids and 1 amine on flat keys), JACS.25 436. E reported both counts.
14. **Size.** `score/pu.py` (317 lines) and `scripts/score_pu_scores.py` (312) are already over 300.
    The draw argument and the hash checks go into one helper module `score/bound.py`, used by S2a, S2b
    and S2c, not into those files. `bound.py` also holds `check_feature_table` since 2026-12-05.
    (The line counts are from 2026-11-30 and not re-counted.)

**Verification** (corrected 2026-12-05: items 2, 5 and 7 are retired with S1, G and stage E; the rest is
live and is pinned by tests in `tests/test_library_pairs.py`, `test_score_bound.py`, `test_score_pu*.py`
and `test_score_mean_rank*.py`; the guard's four faults are pinned in `tests/test_score_pu_script.py`
(`test_a_missing_feature_table_raises_with_the_path`, `test_a_feature_table_from_before_the_pruning_is_refused_naming_stage_f`,
`test_a_feature_table_without_its_report_is_refused_naming_stage_f`,
`test_a_feature_table_built_at_another_distance_is_refused_naming_stage_f`). I did not map the other items to named tests), tests first on hand-written open rows (chem-verifier):

1. `library_pairs` returns every role-A × role-B pair once, subtracts nothing, and refuses a library
   with a role outside the class.
2. S1 per class: the amide config runs B4–B6, the BH config raises on any subclass baseline; a
   `--validation` naming a test set raises before any read; a non-bool `scored` raises.
3. S2a writes `draw` and the three hashes; S2b raises when P, F or the draw file changed after S2a, and
   when `--draw` disagrees with the negatives.
4. `seed + i` reaches the learner; `config_sha256` is the same for draws 0 and 1.
5. G: `pair_hgb_size` with `size` builds a two-column matrix in role order; `size` with a spy or naive
   model raises; `pair_hgb_size` with a fingerprint raises; `PuConfig` with `size` raises.
6. S2c: a planted three-draw case whose mean ranks are written by hand (ties included); a missing
   draw, a second hash, a changed draw file, a duplicate pair, a NaN and a constant draw each raise.
7. E: the label is not read when a check fails (the label column is absent from the fixture until the
   checks pass); a planted AIChemEco case whose within-condition mean is written by hand; a condition
   with one outcome is left out of Q and counted; a planted case whose interval lower end is exactly 0
   does not beat; a fixed seed gives identical intervals twice; a cardinality other than the two allowed
   raises.
8. Two runs of each step give identical tables and reports but for timestamps.

**Decided while building (2026-12-01).** *(Corrected 2026-12-05: the bullets about E, S1 and the validation
labels are retired with them. Live: the hash rule for P, F and U in S2a, S2b and S2c, the number of draws
living in the stage U config, and the licence widening of S2b. The record follows.)*

- **What a hash guarantees, and what it does not.** The P, F and U files of S1, S2a, S2b and S2c,
  and S1's library and validation labels (its adversarial AUC and overlap read them), are hashed
  before they are read and checked after; S2b's scored sets are checked downstream instead (S2c
  against the library now, E against the validation pairs); S1 and S2c write the sha256 of the table they wrote into its report, and E
  refuses a table that is not its report's; E parses the labels from one snapshot of their bytes. This
  catches a file rebuilt or replaced during or between runs. The validation labels are bound the same
  way: `benchmark.py` writes the table's `table_sha256` into `labels.report.json`, and E requires it
  and S1's `labels.sha256` to equal the hash of the snapshot it parses, compares the file with the
  snapshot right after its label-free structure read, and opens the labels report (which carries
  outcome-derived shares) only after the label-free checks. The S2b reports also record the labels
  hash, but E does not compare it: S2b scores are label-free and keyed by pair, so an S2b table from
  an earlier labels file with the same scored pairs gives the same measure. It does not catch two runs writing the
  same output at the same time, or a file swapped and swapped back between two hashes of one run.
  Runs on Reaction have one writer per output and are never concurrent; that is the operating rule,
  and the code does not enforce it.
- **No well-level ROC-AUC in E** (Luka). The label table holds one row per reaction (pair x
  condition), not per well, and the decision does not need it; TACIT's well-level number stays a
  comparison in their paper. E reports the primary measure and the pair-level ROC-AUC.
- **The adversarial AUC of ADR 008 item 7 is label-free and computed in S1** (Luka); E copies it
  into its report. The validation read stays short and fits nothing. Each population holds one row
  per flat identity (the fingerprints are chirality-blind, so two stereo variants are one row).
- **An undefined pair-level AUC is `null`**, not an error: when every pair is positive under some
  condition, the secondary number does not exist, and the primary measure is still reported.
- **The number of U draws** lives only in the stage U config (`draws`); S1 and S2c read it from there.
- **S1's licence** is widened by P, which B1 and B2 read, as S2b's is by its training side.

### The information axis — the Setting-4 protocol (agreed 2026-10-30, ADR 023)

**Retired 2026-12-05, the whole section.** It was a protocol to choose the fingerprint distance `d`
among seven candidate blocks by a cross-fitted PAUC. It was never built: no module, script or config of
it is on disk. Everything it stood on is gone or already decided. The seven candidate blocks came
from `scripts/counts/count_centre_distance.py` (deleted); its model-free reading was `score/pair_knn.py`
(deleted); its controls compared candidates that no longer exist as columns (`morgan`, `morgan_centre`);
and the distance itself was chosen by ADR 030's label-free rule and re-applied per class in ADR 050
(amide 5, BH 4), which do not need a fitted model. I judged that no part of it is still the plan. The
one idea that could return is its split (Setting 4, nothing of the test cell seen in training) as a
way to read a model, but that would be a new design and a new ADR, and I am not writing it here. The text
below is the 2026-10-30 agreement, kept as written; its numbers were measured in October and not re-measured.

ADR 018 item 3 asked for the ROC-AUC of ranking P above U, cross-fitted over 5 folds grouped on the acid
flat key, and ADR 019 named it PAUC and added a bootstrap interval. The fold rule does not survive
measurement: under it **100 % of test pairs have an amine that appears in training**, at all 5 folds and
all 5 CV seeds, for P and for U, and **no** test pair has both sides unseen. 4,658 amines carry 113,596
pairs, so the rule cannot produce an unseen amine at any seed. That is Setting 3 of Viljanen, Airola and
Pahikkala, "new acid, known amine". Our deployment is their Setting 4, a new class with new substrates
on both sides. ADR 023 replaces the rule. This section is what gets built.

**This is not a pipeline stage.** It fits models to choose a column; it writes no stage table, and no
stage reads it. It is a protocol, run once, whose output is a decision recorded in an ADR and in the
journal.

**Inputs.**

| table | columns |
|---|---|
| `<root>/positives/amide_coupling/positives.parquet`, `family = "all"` | `key_a_flat`, `key_b_flat`, `key_a_stereo`, `key_b_stereo`, `n_reports`, `std_version`, `licence` |
| `<root>/unlabeled/amide_coupling/unlabeled_literature_k10.parquet` | the same four keys, `n_draws`, `std_version`, `licence` |
| `<root>/private/features/amide_coupling/substrates.parquet` | `key_stereo`, `role`, `smiles`, `std_version`, restricted to keys that occur in P or U, so no library row and no `internal` licence enters the protocol |

The seven candidate blocks are computed from `smiles` by the same code as
`scripts/counts/count_centre_distance.py`, so stage F is untouched until a `d` wins (ADR 018 item 6).
No benchmark table is opened: not `labels.parquet`, not `validation.parquet`, and never any
`test.parquet`. A mixed `std_version` across the three inputs raises.

**The split (ADR 023 item 1).** The distinct acid flat keys of P ∪ U go into 3 near-equal parts and the
distinct amine flat keys into 3, independently, under partition seed `20261030`. 3 × 3 is fixed, not
2 × 2 or 4 × 4. For each of the 9 cells `(i, j)` the **training block** is every pair whose acid is
outside part `i` and whose amine is outside part `j`; the **test cell** is every pair whose acid is in
part `i` and whose amine is in part `j`; every mixed pair is **discarded**. Counted at 3 × 3: 44 %
discarded, training block about 51,100 pairs, test cell about 12,400; over 20 partition seeds the
smallest cell held 1,025 P and 9,776 U pairs over 1,821 acids and 1,517 amines. Flat keys, because the
fingerprints are chirality-blind. A hyperparameter, if any survives ADR 023 item 3, is chosen on the
training block split again 75/25 **by the same rule**, and the inner split never sees the test cell.

**The estimand changes.** Because of the discard, about 44 % of P is never scored. PAUC here is measured
on the Setting-4 subpopulation of P and not on P, and ADR 018 item 3's "every positive is scored out of
fold" is no longer true. The paper states this. The report carries the share of P scored and compares
the scored with the discarded positives on literature frequency and heavy-atom count.

**U is reweighted (ADR 023 item 2), in the training block and in each test cell.** U's marginals are
matched to the **whole** of P (ADR 013 item 1, ADR 015), so an in-block P is a subsample and the match
degrades. Measured: ranking P above U by **in-block** frequency reads 0.538–0.570, where by **full-P**
frequency it reads 0.495–0.516, which is stage U's own gate (0.5049 acid, 0.5095 amine). 0.04–0.07 above
chance is three times the gate's 0.02 tolerance, in every cell and at every seed, so the shortcut the
sampler closed reopens inside a block. Raking U's `n_draws` (iterative proportional fitting, 200 passes,
target = each flat key's P count in the same rows, scaled to U's mass there) takes the marginal
total-variation distance from 0.17–0.24 to **≤ 0.0009** and the frequency rank-AUC to **0.4999–0.5000**
(measured on training blocks; the test cells are not yet counted). Both sets are raked: if only the block
were, the test cell would keep the mismatch and the figure would be partly a frequency reading. PAUC is
a weighted AUC on the raked weights, and the residual TVD is reported for both. The price is counted and
reported, never hidden: **23–29 %** of block U pairs get weight 0, and U's effective sample size falls
to about **0.68**. In sample at `d = all`, where 10,943 distinct fingerprints over 11,345 substrates give
near-perfect memorisation capacity, the reweighted arm reads **0.5001**. That shows the one-sided
marginal shortcut is gone. It does not show U is clean, and nothing yet shows the raking leaves the
real pair signal alone. That is why control 3 below is a gate.

The weights live in the protocol, not in stage U's table. A block weight is a property of a split and
depends on the partition seed; writing it into `<root>/unlabeled/` would make a stage table depend on a
fold seed and hand stage S2 a column it must not use.

**The estimator (ADR 023 item 3).** The Kronecker product pairwise kernel with a normalised, binarised
per-side Tanimoto base kernel, in weighted kernel ridge regression, P at 1 and U at 0, weights
`n_draws × rake weight`, solved by conjugate gradient with the generalised vec trick. Our pair set is not
a complete matrix (113,596 observed of 6,138 × 5,015 possible), so the closed form does not apply. The
implementation is our own, about one module and one test module. RLScore (MIT) is a reference only: the
fit is checked against it in an isolated environment on SciPy 1.14.1, and it is never a dependency,
because it installs on Python 3.13 only from GitHub master and then fails on SciPy 1.18.1. The estimator
here is an instrument comparing seven descriptors, so its sensitivity must not vary with what it
measures, and the ladder spans 3.0 to 34.2 bits and 615 to 10,943 distinct fingerprints. A boosted tree
underfits 4,096 sparse columns at 120 iterations (ADR 020), so its reading depends on a candidate's
sparsity as much as on its information. Poly2D adds the per-side second-order blocks the raking just
nulled. A Gaussian pairwise kernel is the same Kronecker form with a bandwidth that would need rescaling
per candidate. Tanimoto is a ratio and reads the same way along the ladder; normalised per side, the
Kronecker kernel has unit diagonal and no scale parameter. `λ` and the iteration budget are fixed across
all seven candidates, chosen once on the inner split and recorded before any PAUC is read; the
per-candidate inner-split values are a reported diagnostic. **Two claims are verified before the axis is
read, not asserted:** that a product of PSD kernels is PSD, and that Tanimoto on our vectors is PSD, by
the minimum eigenvalue of our own per-side and pair Gram matrices.

**The readings per candidate `d`.** PAUC per cell, averaged over the 9 cells, as the primary number;
IPM beside it (ADR 019 item 5); the model-free reading beside both (ADR 018 item 3), under the same split
and the same weights. The model-free reading has two forms: the existing **minimum** of the two sides'
Tanimoto (`score/pair_knn.py`, unchanged, so ADR 020's bar of 0.6843 does not move) and a new **product**
beside it, added the way B8 was added beside B2. (`score/pair_knn.py` was retired on 2026-12-04 and
is in git history at `966825c`, so that minimum reading has to be restored from there.) A
disagreement between the readings is reported as a
finding and not resolved by convenience. The interval is Owen's pigeonhole bootstrap, 5 repeats, 500
resamples, seed 20261028, resampling the acid and amine flat keys **of the test cell** (cells share no
substrates by construction) and bracketing the mean over cells. The eligibility and tie rules of ADR 018
item 4 and ADR 019 item 4 apply unchanged, parsimony by fewest distinct fingerprints as the final
tie-break.

**Controls, fixed before any selection number exists (ADR 023 item 4).** Run on the same cells through
the same code path; the axis is void if any fails.

1. Labels shuffled with their weights inside the test cell: **0.50 ± 0.02**.
2. The identity-only oracle, per-flat-key `P / (P + U)` from the training block, no fingerprint, scored
   on the test cell: **0.50 ± 0.02**. Under pair-level folds this same oracle read **0.189** on the acid
   side against 0.498 for shuffled labels, because a pair-fold removes a held-out pair's own contribution
   from its molecule's counts, so a held-out P looks less P-like. A Setting-4 split gives that artefact no
   channel, since no test-cell molecule is in the training block. That is a deduction, which this control
   measures anyway.
3. A planted cross-side interaction on the real fingerprints, two bits actually set at the candidate `d`:
   must read well above 0.5 at every candidate, threshold and bits fixed with the counts beforehand. It
   separates a real 0.5 from a dead instrument, and it is the check that the raking did not destroy pair
   signal.
4. P's amine column permuted inside the training block (stage U's shuffled-P probe, moved here): must
   fall relative to the real reading, or the candidate is not being read on the pairing.

Controls 1 to 4 gate the **instrument**, not the data, so ADR 017 is untouched: it governs probes that
judge our U, and these judge our measuring device. A first synthetic known-answer control exists (a pure
interaction with no marginal signal: `CGKronRLS` 0.9575, logistic regression on the concatenated sides
0.5658), but its script is not yet in the repository.

**Report keys,** per candidate and per cell: `pauc`, `pauc_ci_low`, `pauc_ci_high`, `ipm`,
`pauc_model_free_min`, `pauc_model_free_product`, `n_p_scored`, `n_u_scored`, `share_p_discarded`,
`u_pairs_zero_weight_share`, `u_effective_sample_fraction`, `marginal_tv_acid_block`,
`marginal_tv_amine_block`, `marginal_tv_acid_cell`, `marginal_tv_amine_cell`,
`frequency_rank_auc_before`, `frequency_rank_auc_after`, `lambda_inner_best`, `control_shuffled_labels`,
`control_identity_oracle`, `control_planted_interaction`, `control_shuffled_pairing`, `n_acids`,
`n_amines`, `partition_seed`, `std_version`, `config_sha256`, plus the package versions and the git
commit. The seed sensitivity (partition seeds `20261030 + 1 … + 4`) is reported, never selected on.

**Verification.** Tests first, on hand-written open pairs: a hand-made 6 × 6 pair set where the nine
Setting-4 cells and the discarded pairs can be written out by hand, and the split must reproduce them
exactly; a case where one side's parts are empty, which must raise; a hand-computed raking on a 2 × 2
marginal, converged in one pass; a Gram matrix on three hand-written fingerprints whose Tanimoto values
are computed by hand; our conjugate-gradient fit against a naive dense kernel on a small hand-made case
(and against RLScore in the isolated environment); the planted chessboard, which the estimator must
separate; the identity-only oracle on a block where no molecule crosses, which must read 0.5; and two
runs giving identical numbers.

Not decided here, and not built before it is: where the code lives under `score/`, whether the protocol
writes a table through `io`, and whether the winner's stage F column is added before or after the
Chemlex agreement check of ADR 018 item 5. The counts that come first are listed in ADR 023, Consequences.


## Sources

Notes with page references in `docs/literature/notes/`: `boser-2026-payn.md`, `zhong-2025-chemlex.md`,
`bekker-2020-pu-survey.md`, `2026-10-09-pu-modeling-web-research.md` (agent summaries; see their headers). To read before ADR 003: Bekker,
Robberechts & Davis, ECML PKDD 2019 (SAR), and the domain-shift PU papers above.

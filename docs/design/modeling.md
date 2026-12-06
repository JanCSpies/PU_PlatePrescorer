# Modeling — the spy method on a space

Status: current since 2026-12-06 (ADR 063, 064, 065, 066). This file describes everything after
stage 7a as it is built today. The design before that date (the literature-built unlabeled space,
the per-draw models, the seven feature blocks, the earlier Chemlex protocol) is kept unchanged in
`docs/design/history/modeling-until-20261205.md`; a section name cited by an older ADR or journal
entry is found there.

## The model since 2026-12-06: the spy method on a space (ADR 063)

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

**Checks first:** that the positives and the reported table are one stage 7a run's (the positives'
report vouches for the positives' bytes and names the hash of the reported table); the stage F
table against the run (above; its report must vouch for its bytes too); and that every positive
pair of every family is in the reported table, with no missing key in either. A reported table
from another run would let a pair somebody reported into U as a negative.

**How a stage knows a file is the right one.** Every stage from 7a on writes `table_sha256` into
its report, and the next stage checks it with `io.vouched_report` before reading. Where a stage
reads a file an earlier stage also read, it compares hashes with that stage's `inputs_sha256`
(`io.check_same_inputs`). All paths come from `io` (`positives_path`, `reported_path`,
`space_path`, `features_path`, `scores_path`, `plates_path`, `evaluation_path`).

**Does**, in this order:

1. **P** is the positives of the config's `p_width` (`all`, or one condition family), one row per
   flat key pair. The fingerprints do not see stereochemistry, so two stereoisomers of a pair are
   one training example.
2. **The grid** is every role-A substrate of the space with every role-B one
   (`library.pairs.space_grid`).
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
| `library/pairs.py` | the key columns of a pair, defined once: `STEREO_KEYS`, `FLAT_KEYS`, `PAIR_KEYS`; `space_grid(space, role_a, role_b)` |
| `score/config.py` | `SpyConfig`, `load_spy_config(path)` |
| `score/pairs.py` | `positives_to_fit(tables, p_width) -> (positives, stamp)`, `check_reported(positives, reported)`, `split_grid(grid, positives, reported) -> (unlabeled, known)`, `positives_in_grid(positives, grid)`, `pair_heavy_atoms(unlabeled, substrates)`, `pair_matrix(pairs, substrates)`, `one_std_version(tables)` |
| `score/fit.py` | `fit(features, target, params, seed)`, `probability(model, features)`, `out_of_fold_scores(features, target, n_folds, params, seed)` |
| `score/spy.py` | `pick_spies(candidate, spy_fraction, seed)`, `spy_threshold(spy_scores, spy_recall)`, `run_spy(features, positive_in_grid, config) -> SpyRun`, `spy_report(run, spy_in_grid, pair_heavy_atoms, config)` |
| `scripts/score.py` | reads, checks the stage F table, calls the four modules, writes |

`run_spy` takes the pair matrix with P in rows `[0, n_positives)` and U after them. `SpyRun` holds
`spy` and `positive_spy_score` (one per positive), `threshold`, and `spy_score`,
`reliable_negative` and `score` (one per U row).

### The plate — a model-picked, a random and a popularity plate (ADR 065; nothing frozen)

`scripts/plate.py CLASS ROOT --space NAME --config configs/models/<stem>.yml`, settings in
`configs/plate.yml` (`n_a: 8`, `n_b: 12`, `seed`). It reads the score table of the space and its
known pairs, after checking that the table, the known pairs, the positives and the model config
are the ones stage S recorded (`table_sha256`, `known_sha256`, `inputs_sha256.positives`,
`config_sha256`), and the positives at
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

Code: `score/plate.py` (`PlateConfig`, `load_plate_config`, `pair_utilities`, `utility_matrix`,
`pick_model`, `pick_random`, `popularity_scores`, `plate_wells`, `arm_summary`). The counts behind the rule, and the
finding that the model plate is made of the literature's most used bottles, are in ADR 065.

### The read — a benchmark's outcomes, once (ADR 064, accepted 2026-12-06; made the same day)

`scripts/benchmark_read.py NAME ROOT --config configs/models/<stem>.yml`. The benchmark's space
has the benchmark's name. The settings are the `read` block of `configs/benchmarks/<name>.yml`:
`condition_family`, `k` (96, one plate), `n_draws` (2,000), `seed`.

1. Refuse a model config that is not named in `read.configs` (Chemlex: `pu_spy_hatu`, then
   `pu_spy`). Check that the score table is the one its report describes (`table_sha256`) and that
   the report is of this class, space and model config (`config_sha256`).
2. From keys and the condition column only: the rows measured under the family, joined to the
   score table on stereo keys, one row per flat pair. That is the **panel**. It gets its two
   reference columns (`random`: the scores shuffled; `size_only`: the smaller pair first) and is
   written to `private/evaluation/<name>/<stem>.parquet`.
3. Only now is the `label` column opened, and only for the rows of that condition family: the
   filter is applied when the file is read. A flat pair keeps a label when every measured stereo row
   of it has one and they agree.
4. For the model and for both references: the pooled within-amine statistic with its pigeonhole
   interval; the same over comparisons whose two acids share a heavy-atom decile; the positives in
   the best `k`. Beside them, what `k` random pairs of the panel find.
5. The report is `<stem>.report.json`. **If it or the panel exists the script refuses to run**:
   that read was made.

Code: `benchmarks/statistic.py` holds the statistics as pure functions (`group_wins`,
`pooled_auc`, `pigeonhole_interval`, `within_amine`, `same_stratum`, `top_k_hits`, `random_hits`,
`blind_panel`, `attach_labels`); `benchmarks/config.py` loads the `read` block (`ReadRule`,
`load_read_rule`). The read is the only step besides `scripts/benchmark.py` that opens an outcome
column (ADR 061).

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

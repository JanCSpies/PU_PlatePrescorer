# Lab journal

Append-only. Newest entry on top; never rewrite an old entry. Each entry, written in the first person: context → done → result →
interpretation → next. Every number can be regenerated with the commands in its entry.

---

## 2026-12-06 (re-run) — Reaction re-run with the cleaned code: every table identical

**Context.** The cleanup below changed how stages find and check their inputs, so reports written
before it lack the hashes the stages now ask for. I committed (`d3a7ee8`, `8a8e27f`, `5c4243e`),
synced Reaction and ran the library side again. The Chemlex tables were not touched and the read
was not run.

**Done.** On Reaction, code at `5c4243e`: the current outputs copied aside with the suffix
`.pre-receipts-20261206`, their sha256 written to `scratch/receipts_20261206/before.sha256`; then
job 511160 (`standardise.py --reactions $R --check`, stage 7a and stage F for both classes, space
`library`) and jobs 511161 to 511166 (stage S and the plate step: amide `pu_spy`, `pu_spy_hatu`,
`pu_spy_grid`; BH `pu_spy`, `pu_spy_xantphos`, `pu_spy_grid`). Afterwards
`cd $R && sha256sum -c ~/pu_cross_class/scratch/receipts_20261206/before.sha256`.

**Result.** All 26 tables are byte-identical to the ones before the cleanup: 6 of stage 7a, 2 of
stage F, 12 of stage S (scores and known pairs), 6 plate tables. Positives as before: amide
128,382 pairs (HATU 19,558), BH 17,668 (Xantphos 2,557). Every stage accepted the receipt of the
one before it.

**Interpretation.** The cleanup removed code and added checks and changed no number. One flaw of
mine: the new reports name the commit as `5c4243e…-dirty`, because I had put the two job scripts
in `logs/`, where only `*.log` is ignored. The code that ran is exactly `5c4243e`; the scripts
and the hash list are now in `scratch/receipts_20261206/` on Reaction and `git status` there is empty.

**Next.** Show Jan the read, the plate rule and the three plates per ranking.

---

## 2026-12-06 (audit, second round) — The decisions Luka left to me, carried out

**Context.** After the first round (entry below) Luka told me to do everything by my own
recommendations, with one condition: nothing over-engineered, and a newcomer must be able to find
their way through the code and change it. I split the work into two halves that share no file,
literature to positives and shelf to plates, and checked each against the outputs of the code
before it.

**Done.**
- **Deleted.** The per-source mode of stages 3 to 6: only Chemlex used it, for one count
  (`n_mapped_in_class`) that nothing acted on; the count and its column are gone with it. The
  `bh-mol-v1` standardiser branch, which no config could reach. A second copy of the canonical
  SMILES function. `scripts/benchmark.py --config`. Net, the scripts and `src/` lost more lines
  than they gained.
- **Made plain.** Every `main` now reads as arguments, load, check, compute, write, and none is
  longer than 50 lines (`score.py` was 86, `library.py` 68, `benchmark_read.py` 66, `plate.py`
  61, `positives.py` 65). The pair-key column lists are defined once (`library/pairs.py`:
  `STEREO_KEYS`, `FLAT_KEYS`, `PAIR_KEYS`); `library_pairs` is `space_grid`,
  `score.plate.grid_pairs` is `pair_utilities`. `benchmarks/statistic.py` opens no file again;
  the read's settings are in `benchmarks/config.py`. The stage 6 to records join moved to
  `positives/join.py`, so `scripts/positives.py` is 193 lines.
- **Three small refusals.** Stage 7a refuses a stage 6 whose parts are not exactly the ones its
  check report names (a missing part used to mean fewer positives, silently). A mapping shard
  whose part is already complete is removed without calling the mapper (an interrupted retry
  used to wedge). The read refuses a score table that repeats a pair.
- **Left as they are, on purpose.** The Chemlex author-split columns; the two fingerprint count
  scripts (step 14 of the plan is still open); `configs/` read relative to the working folder (a
  `--configs` argument on every script would be an option nobody needs); Chemlex conversions
  still pass through the general ingest as `yield_pct`, which stage 7a can no longer read because
  it accepts literature sources only.

**Result.** `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest`:
1,508 passed, 1 skipped, 75 s. Part 1: the recipe in `scripts/counts/golden_digest.py` on the
open sample gives 15 tables, each identical in path, rows and content digest to the run of the
code before the change (`dev/golden_check_20261206` against `dev/golden_check_part1_20261206`).
Part 2: `scratch/part2_check/check.py` builds invented trees, runs the five scripts and hashes 27
tables and every report; before and after are identical.

**Interpretation.** No table the decided pipeline writes changed. Two things did change on
purpose. A Chemlex label table rebuilt today has one diagnostic column fewer, so its bytes are
not those the read's report recorded; the outcome and key columns are built by the same code.
And reports on Reaction written before today lack the new hashes and the stage 6 part list, so
`standardise.py --check`, stage 7a, F, S and the plates have to run once more there.

**Next.** Commit, sync, re-run on Reaction and compare the score tables with this morning's.

---

## 2026-12-06 (audit) — Two independent audits of the whole pipeline, and the first round of fixes

**Context.** Luka asked for the whole pipeline to be checked independently by a Claude and a GPT
agent against what we decided today, and for the code to be made as plain as it can be. Both
audited HEAD `aac69b5` read-only, with the same brief and without seeing each other.

**Done.** Both found the gate green, imports one-way with no cycle, and the decided commands doing
what the ADRs say. Codex returned 27 findings, Claude 25. They agree on the main ones, and I fixed
those that needed no decision:
- **Which file belongs to which run.** Stages after 7a trusted whatever table lay at the expected
  path. Now every stage from 7a on writes `table_sha256`, and the next one checks it
  (`io.vouched_report`, `io.check_same_inputs`). Stage S refuses a reported table that is not the
  one stage 7a wrote with the positives, and a feature table whose bytes its report does not vouch
  for; the plate step refuses positives, known pairs or a model config other than the ones stage S
  recorded.
- **The read.** It refused a second run only under the same config name. It now reads only the
  model configs named in `read.configs` (`pu_spy_hatu`, `pu_spy`), checks that the score table is
  of this class, space and config, and loads the label column for the registered condition family
  only (the filter is applied when the file is read).
- **Stage 7a.** `--sources` accepts literature sources only (`ingest.LITERATURE_SOURCES`), so a
  benchmark or a retired lane cannot enter P; the benchmark key table is found by name, and the
  `--benchmark-labels` flag is gone.
- **Leftovers removed:** the validation split, the unread benchmark key `roles`, `OPEN_LICENCE`.
  All paths after 7a come from `io`.
- **Docs.** `docs/design/modeling.md` is the current design alone, 279 lines; the 1,850 lines of
  retired design moved unchanged to `docs/design/history/modeling-until-20261205.md`. `rebuild.md`
  no longer describes a driver script that never existed; the README has the run order; five
  agent files state the outcome rule of ADR 061 in place of the old split rule.

**Result.** `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest`:
1,504 passed, 1 skipped, in 71 s (it was 1,391 in about 130 s; the read's tests went from 54 s to
3 s). Stages 1 to 7a ran end to end on the open 2,000-row sample
(`dev/golden_check_20261206`), and the three stage 7a tables are byte-identical to those the
last commit writes on the same root (sha256 `f95ce907…`, `8c72a7d4…`, `9f4fcdbb…`).

**Interpretation.** None of the findings changes a number we reported: they are about what would
happen if a file were swapped or a command mistyped. The read of this morning used the right
files (its re-run was byte-identical). What the fixes cost is that every report on Reaction
written before today lacks the new hashes, so stage 7a, F, S and the plates have to be run once
more there before the plate step accepts them. The Chemlex tables are left as they are.

**Next.** Luka decides the items I did not touch: the Chemlex author-split columns nobody reads,
the per-source mode of stages 3 to 6 that only Chemlex uses, the unreachable `bh-mol-v1` branch,
the two fingerprint count scripts, one `--configs` argument for all scripts, key-name constants
in one module, and whether Chemlex conversions should stop passing through the general ingest.
Then the re-run on Reaction.

---

## 2026-12-06 (housekeeping) — Reaction: outputs of deleted stages set aside, and reports name the real commit

**Context.** Two things were left open by the rebuild: the derived root on Reaction still held the
outputs of stages that no longer exist, and every report written there said
`git_commit: 2e28d43…-dirty`, because the code copy carried an old clone's history.

**Done.** Nothing was deleted. Renamed with the suffix `.retired-20261206`: `unlabeled/`, `pu/`,
`private/unlabeled/`, `private/library/` (the space tables are in `private/spaces/` now),
`private/evaluation/{amide_coupling,buchwald_hartwig}/`, in `private/scores/<class>/` everything
except `library/` and `chemlex/`, and `private/features/<class>/substrates.*`. Left alone, though
ADR 055 no longer reads them: `private/benchmarks/{aichemeco,bh_hte,jacs25}` and `journals/`.
For the commit: the old `.git` of `~/pu_cross_class` is now `~/pu_cross_class.git-old-20261206`;
I sent the Mac's `.git` and every tracked file (`git ls-files | rsync --files-from`), and moved one
stray untracked folder into `scratch/`.

**Result.** On Reaction `git status --porcelain` is empty and `platepu.io.report.git_commit()`
returns `dd4f9ff5b26386a050fbd9e461cd42a9ae8b7448`, the Mac's HEAD.

**Interpretation.** The reports of 2026-12-06, the Chemlex read included, still carry the stale
commit; what ties them to the code is their `table_sha256` and config hashes, and for the read the
byte-identical re-run recorded in the entry below. Reports written from now on name the commit.

**Next.** Sync the history with the code before every run.

---

## 2026-12-06 (night) — The one Chemlex read: inconclusive on ranking acids, a clear gain in the best 96

**Context.** The method was fixed (entry below) and committed first, at Luka's word: commits
`9ae1065` (the method), `fec694e` (the plate), `19f9521` (the read's code and settings), `231f6f7`
(ADR 064 and 066), `82dfe9e`. The read is ADR 064. This is the log of that read (rebuild.md: every
read is logged).

**Done.** On Reaction, job 510079, with the committed code synced. Stage S was run again on the
space `chemlex` for both configs; the score tables came out byte-identical to the morning's
(sha256 `48d654385bb4…` for `pu_spy_hatu`, `b47d787cfa3b…` for `pu_spy`), so the ranking that was
read is the one the committed code produces. Then, once each:
`scripts/benchmark_read.py chemlex ROOT --config configs/models/pu_spy_hatu.yml` (primary) and
`… pu_spy.yml` (secondary). Reports: `private/evaluation/chemlex/<stem>.report.json`. The script
refuses a second run. While the job was queued Luka asked whether the inventory method should hide
spies only among shelf substrates; I counted it (2,319 amide and 649 BH positives have both
substrates on the shelf; 127 and 22 at the HATU and Xantphos widths) and he kept `all`, before
either of us had seen a number from the read.

**Result.** Funnel, the same for both models: 6,312 HATU rows, 6,279 ranked, 6,231 flat pairs,
6,092 with a usable label, 1,888 of them positive (31.0 %).

| | HATU model (primary) | class-width model | scores shuffled | size only |
|---|---:|---:|---:|---:|
| within-amine comparison, pooled | 0.557 | 0.559 | 0.481 / 0.475 | 0.503 |
| its 95 % interval (pigeonhole, 2,000 draws) | 0.487 – 0.624 | 0.495 – 0.626 | | 0.417 – 0.589 |
| amines / comparisons | 127 / 25,110 | 127 / 25,110 | | |
| amines with at least 3 of each | 0.558 (77) | 0.565 (77) | | 0.500 |
| comparisons within one size decile (2,583) | 0.518 | 0.528 | 0.468 / 0.467 | 0.485 |
| positives among the best 96 | 78 | 76 | 33 / 29 | 36 |

96 pairs drawn at random from the panel hold 29.9 positives on average (central 95 %: 21 to 39);
none of 2,000 draws reached 76.

**Interpretation.** By the rule I wrote down beforehand, the primary result is **inconclusive**:
the interval of the HATU model includes 0.5. Given an amine, the model does not reliably say which
acid will work, and what little it has shrinks to 0.52 when the two acids are the same size. Jan's
measure says something else, and clearly: the 96 pairs the model likes best hit 81 % of the time
against 31 % for a random 96. The two fit together only one way that I can see: the model finds
the good amines (or the good bottles in general), not the good acid for an amine. I have not
checked that, and I will not: it would be a second look at the outcomes, which ADR 064 does not
allow. For a plate that is still useful, since a plate is a choice of bottles; but it is the
popularity question again, and Chemlex cannot separate the two. The popularity plate on our shelf
can. The class-width model is no worse than the HATU one here, on six times the positives.
Nothing is tuned on this.

**Next.** Show Jan: the read, the plate rule, three plates per class. The earlier Chemlex
numbers in old documents (0.768 and the rest) stay set aside; this is the only read that counts.

---

## 2026-12-06 (late) — The method is fixed: spies from all of P

**Context.** I showed Luka the comparison of the two spy sources (entry below) and recommended
`all` as the method with a second amide plate from `in_grid`. **Done.** Luka chose `all` alone, no
second plate. ADR 066 is Accepted with that decision; `pu_spy_grid.yml` stays as the recorded
comparison and picks nothing that is run. **Result.** The method is `pu_spy.yml`,
`pu_spy_hatu.yml` and `pu_spy_xantphos.yml` as they stand; three plates per class (model, random,
popularity), 288 reactions. **Interpretation.** With `all` the spy step calls 98 to 99.9 % of a
space negative, so the model is in effect P against the whole space; that is what Chemlex and the
plate now test, and the paper has to say so. **Next.** The one Chemlex read (ADR 064), not yet
run; then the plate rule to Jan.

---

## 2026-12-06 (evening) — Two spy sources side by side, and a third plate that uses no model

**Context.** The first runs of the morning showed two shortcuts: the spy step called 98 to 99.9 % of
the shelf reliably negative because a spy is a literature pair and the shelf is not, and the model
plate was made of the bottles the literature uses most. I put three proposals to Luka and he agreed
to all of them: compute the spies both ways and compare; add a plate picked by popularity alone;
and read Chemlex once, by the rule of ADR 064, only after the method is frozen.

**Done.**
- `spy_source` is a required key of a model config, `all` or `in_grid` (`score/config.py`,
  `score/spy.py`); `configs/models/pu_spy_grid.yml` is the class-width model with `in_grid`.
  Stage S and the plate step on the space `library`: jobs 509761 (amide) and 509762 (BH).
- The plate step writes three arms. I first coded the popularity plate as the 8 and 12 most used
  bottles, built it on all six rankings, and it was not a usable control: 35 to 81 of its 96 wells
  were pairs already known. I replaced it: popularity is a score, (uses of the role-A compound + 1)
  × (uses of the role-B compound + 1), and the plate is picked from that ranking by the model
  plate's own rule, which gives a known pair no value
  (`scratch/spy_sources_20261206/popular_matrix.py` counted it first). The two earlier sets of
  plate files are kept on Reaction beside the new ones with the suffixes `.twoarms-20261206` and
  `.topbottles-20261206`.
- ADR 064 and ADR 065 are Accepted; ADR 066 (the spy source) is Proposed.

**Result.** `scratch/spy_sources_20261206/compare.py ROOT CLASS STEM…` on Reaction, logs
`logs/jan_20261206/compare_{amide,bh}.log`. No outcome of any benchmark was read.

| | amide, `all` | amide, `in_grid` | BH, `all` | BH, `in_grid` |
|---|---:|---:|---:|---:|
| spies | 24,774 | 463 | 3,464 | 129 |
| U called reliably negative | 98.3 % | 31.5 % | 99.1 % | 62.6 % |
| in-grid spies above the threshold | 29.7 % | 95.0 % | 39.5 % | 95.3 % |
| Spearman between the two rankings | 0.947 | | 0.957 | |
| best 96 pairs shared | 0 | | 64 | |
| model plates: wells shared, of 96 | 2 | | 36 | |

| plate (median positive pairs per bottle, role A / role B) | model | popularity | random |
|---|---|---|---|
| amide, class width | 35 / 61 | 124 / 238 | 2 / 5 |
| amide, HATU | 16 / 2 | 29 / 40 | 0 / 0 |
| BH, class width | 4 / 66 | 44 / 32 | 0 / 0 |
| BH, Xantphos | 2 / 0 | 11 / 5 | 0 / 0 |

The model gives its own plate a mean percentile of 0.992 to 0.999, the popularity plate 0.85
(amide) and 0.96 to 0.97 (BH), the random plate 0.39 to 0.59. No plate holds a known well. The
model and popularity plates share no well, except two on BH Xantphos.

**Interpretation.** With spies from the shelf the threshold does what it is meant to: 95 % of the
known shelf positives are above it, and a third (amide) to two thirds (BH) of the shelf is used as
negatives instead of nearly all of it. The ranking of the shelf as a whole hardly moves (0.95), but
its top does, and the top is all a plate sees: the two amide model plates share 2 wells. Nothing
label-free can say which top is better. `in_grid` cannot be the only source today: at the HATU and
Xantphos widths it would rest on 29 and 5 spies, and the Chemlex grid holds no positive at all, so
the rehearsal can only ever test `all`. My first popularity plate was wrong, and I only saw it
because the report counts known wells. On BH the model rates the popularity plate almost as high as
its own, so I expect the two to hit about equally there; for amides the model's choice is clearly
not the popular bottles (its acids are larger, 17.6 against 7.6 heavy atoms).

**Next.** Luka chooses the spy source (ADR 066), or we ask Jan whether a model plate per source is
worth 96 more wells per class. Then the method is frozen and Chemlex is read once (ADR 064). Three
plates are 288 reactions per class; Jan has not seen the plate rule. Still open from this morning:
the stale folders of deleted stages on Reaction, and `git_commit` in cluster reports.

---

## 2026-12-06 — U becomes the applicability space: the rebuild after stage 7a, the first runs, and what they show

**Context.** On 2026-12-05 Jan sent four steps (quoted in ADR 063): P from the literature, U as our
applicability space (the cross product of the reactants in our inventory), a PU model on that, and a test
that compares the hit rate of a random plate with a model-picked plate, both picked from U. That is simpler
than what I had built. I decided today:
- to rebuild everything after stage 7a on these four steps;
- to keep Chemlex as the amide test, with care for its conditions;
- to allow Chemlex structures as U, never its outcomes (this replaces one sentence of ADR 047 item 2);
- that the method must stay robust for more inventories and more reaction classes.

**Nothing is committed and nothing is staged. No benchmark outcome was read today.** Every number below
comes from keys, from the model's own scores, or from literature rows. ADR 063, 064 and 065 are written;
064 and 065 are Proposed.

**Done.**

*Code removed.* 33 files, about 10,000 lines: the literature-built U, its sampler, the eight draws, the
gate, the draw weights, S2a/S2b/S2c and the mean rank. The list is in ADR 063.

*Code added.*
- A "space" is an input: `private/spaces/<class>/<space>.parquet`. `scripts/library.py --space` writes one
  from an inventory. `scripts/benchmark.py` writes a benchmark's structures as a space.
- `scripts/features.py --space`.
- `scripts/score.py`: one run does the spies, the out-of-fold scores, the threshold and the final fit.
  Modules `src/platepu/score/{config,fit,pairs,spy,plate}.py`.
- `scripts/plate.py` with `configs/plate.yml`: a model plate and a random plate.
- `src/platepu/benchmarks/statistic.py`, `scripts/benchmark_read.py` and the `read` block of
  `configs/benchmarks/chemlex.yml`. **Written, not run.**

*Review.* An independent Codex review found three blockers. All three are fixed today.
1. A benchmark could be named in `--sources` of stage 7a, and its conversions would enter P as yields. Now refused.
2. A reported table from another stage 7a run would let known pairs into U. Now every positive pair must be in
   the reported table. Counted on Reaction with `scratch/jan_design_20261206/invariants.py`:

| | flat positive pairs missing from reported | null key |
|---|---:|---:|
| amide (123,870 pairs) | 0 | none |
| Buchwald–Hartwig (17,321 pairs) | 0 | none |

3. Stale fingerprints under a current space name. Now the stage F report carries the sha256 of its positives,
   its space and the class config, and stage S compares them.

Also fixed: a fold fitted on one class is refused; the spy count no longer loses one to float rounding; the
licence stamp is taken before the flat de-duplication; the score report carries `table_sha256`.

*Limitation, said plainly.* Two Claude review and design agents failed on an API rate limit. The code review
and the plate design each rest on one independent opinion (Codex) plus mine.

*Cluster* (Reaction, GPU partition; code rsynced one way). Reports carry `git_commit 2e28d43-dirty`, because
rsync does not carry `.git`. That is a known gap in provenance.
- Spaces on the shelf: jobs 508612 (amide) and 508613 (BH) of `scripts/library.py --space library`.
- Chemlex space: built on the Mac with `scripts/benchmark.py` in `Datasets/dev/chemlex_space_20261206` and
  copied to the cluster. The label table is byte-identical to the one of 2026-11-27, sha256 `3ad23646…`.
- First score runs, jobs 508616 to 508619: **cancelled after 78 minutes.** Four jobs on one 96-core node each
  opened 96 threads on 16 to 24 cores. Rerun with `OMP_NUM_THREADS` set, jobs 509357 to 509365: 2 to 10
  minutes each. The morning's first-run outputs were moved aside with the suffix `run1-20261206`, not deleted.

**Result.**

*The spaces* (jobs 508612, 508613 and the Mac run above):

| space | role A | role B | note |
|---|---:|---:|---|
| amide, our shelf | 495 acids | 519 amines | 61 containers refused as `test_substrate` |
| BH, our shelf | 503 electrophiles | 430 amines | |
| Chemlex, stereo keys | 271 acids | 184 amines | |
| Chemlex, flat keys | 259 acids | 180 amines | one acid rejected, `not_single_site` |

*The production runs* (`scripts/score.py CLASS ROOT --space NAME --config configs/models/<stem>.yml`,
Reaction, jobs 509357 to 509365):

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

*The plate rule* (`scratch/plate_20261206/plate_rules.py`, Reaction, label-free; ADR 065). Mean percentile rank
of the plate among the unlabeled pairs, 1 is best:

| rule | amide, HATU | BH, all | BH, Xantphos |
|---|---|---|---|
| the best 96 pairs (not a plate) | 96 acids × 3 amines | 68 × 3 | 56 × 42 |
| best 8 and best 12 by mean score | 0.980, 1 known well | 0.806, 18 known | 0.910, 8 known |
| **one pass from every role-B bottle** | **0.9957, 0 known** | **0.9933, 0** | **0.9958, 0** |
| iterate to a fixed point | 0.9957 | 0.9935 | 0.9961 |
| 1,000 random plates, mean (central 95 %) | 0.50 (0.33–0.66) | 0.50 (0.32–0.67) | 0.50 (0.31–0.68) |

*What the plates hold* (`scratch/plate_20261206/look.py`), median literature rows per bottle:

| | model plate | random plate |
|---|---|---|
| amide, HATU: per acid / per amine | 84 / 26 | 2 / 8 |
| amide, class width | 38 / 70 | 2 / 8 |
| BH, class width: per halide / per amine | 4 / 70 | 0 / 1 |
| BH, Xantphos | 16 / 12 | 0 / 1 |
| bottles never seen in P, of 20 (amide HATU) | 1 | 5 |

*The Chemlex panel, label-free* (`scratch/jan_design_20261206/chemlex_panel.py`, Reaction, on the rankings of jobs
509364 and 509365, identical to the morning's first ranking; keys and the condition column only):

| | |
|---|---:|
| Chemlex reactions | 8,883 |
| measured with HATU, DIPEA, DMF and nothing else | 6,312 |
| … ranked by the model (in U) | 6,279 |
| … a pair already reported (left U) | 3 |
| … a substrate not in the space (one acid) | 30 |
| flat pairs in the panel | 6,231 |
| measured acids per amine: least / median / most | 2 / 26.5 / 108 |
| median percentile of the panel in the ranking of the grid | 0.48 |

**Interpretation.** These are negative or cautionary results and I record them as such.
- (a) The spy step removes almost nothing from U on any space: 98.3 to 99.9 % of U is called reliably
  negative. The spies made of our own bottles are mostly below the threshold (in-grid recall 8 to 50 %). A
  literature pair and a shelf pair are told apart almost perfectly, so the threshold sits above the shelf. In
  effect the method is P against the whole grid.
- (b) The model plate is made of the literature's most used bottles: a median of 84 literature rows per acid
  against 2 on the random plate (amide HATU). A higher hit rate on it could mean only that popular building
  blocks couple well. A random plate is not a sufficient control.
- (c) On the Chemlex space the score falls with size (Spearman −0.40). On our shelf it does not (−0.04 to
  −0.09). The Chemlex rehearsal and our shelf do not behave alike, so the rehearsal tests the procedure and
  not the model that ranks our shelf.
- (d) The Chemlex measured pairs sit in the middle of the model's ranking (median percentile 0.48). A gain
  among them would say the score orders the pairs chemists chose to try, not that the model's own favourites
  would work.
- The plate rule itself works: one pass from every role-B bottle reaches 0.99 mean rank with no known well.
  Picking by mean score fails because the best means belong to bottles whose pairs are already reported.

**Next.** Open, for Luka and Jan. Nothing is frozen, nothing is committed, the Chemlex outcomes are unread.
1. The spy source: all of P, in-grid only, or none (ADR 063 finding 2). It changes the amide top 96 from
   "every acid with two amines" to 16 acids × 49 amines. It goes to Jan before any plate is frozen.
2. A popularity-matched control plate (ADR 065), second after the spy source.
3. Accept or change ADR 064 (primary width HATU) before the one Chemlex read.
4. Carry-overs: move the stale cluster folders of the deleted stages aside with a dated suffix; fix the
   `git_commit` provenance on the cluster (the `-dirty` stamp).

---

## 2026-12-05 — Second entry of the day: the review's BLOCKER, the retired lane, and the three holes closed in code

**Context.** This is the evening's second piece of work, after the two reviews of the pruning diff came back.
`pr-reviewer` found one BLOCKER and several SHOULDs. `data-guardian` returned a BLOCK that I had already fixed.
I did a second round on the findings and decided the open questions myself. The entry above this one is the
morning's pruning; I do not change it. **Nothing is staged and nothing is committed.**

**Done.**

*The BLOCKER.* ADR 054 listed three stale-input paths that I had left to my own discipline. The first read
"never pass `--sources journals`". The review showed that this was written backwards and that the discipline
was impossible. `scripts/positives.py::check_roster` raised unless every source that stage 3 mapped was among
`--sources`. The cluster's roster does name `journals`:

    sources: ['uspto_grants', 'uspto_applications', 'choriso', 'journals', 'pistachio', 'orderly']
    records_in: 29,586,536   rows_out: 10,777,017

Read from `derived/reactions/3_mapped.report.json` on Reaction. So the only stage 7a run that could start on
the real root was the one ADR 054 forbids. The guard failed closed against the right command and open against
the wrong one.

Before deciding I counted what the journals lane is worth:
`PYTHONPATH=src .venv/bin/python scratch/journals_roster_20261205/count_journals_only.py <root>` on Reaction.

| | reactions | share |
|---|---:|---:|
| journals, distinct reactions | 746,563 | |
| of those, held by no other source | 725,526 | |
| stage-6 amide rows from that lane alone | 13,150 | 2.45 % of 537,731 |
| stage-6 BH rows from that lane alone | 5,182 | 1.68 % of 307,677 |

The decision is ADR 058. A retired lane is named, not omitted:
- `--retired journals`. Its records are never read.
- The reactions only it brought are dropped with a counted reason, reported as `stage6_rows_only_from_retired`.
- A roster source that is neither read nor retired still stops the run.
- A `--retired` name that stage 3 never mapped also stops the run.

I rejected re-running stages 3 to 6 without journals. Stage 4 alone is a day of cluster work, and the scientific
result is the same, because those rows are dropped either way.

*The other two holes*, closed in code the same evening instead of being left to discipline:
- S2c. `check_current` now refuses draws whose `score_set` values are not exactly
  `score/sets.py::SCORED_SET_NAMES`. A draw of an older generation that also scored `validation` used to pass the
  subset check; now it stops. No folder has to be renamed on the cluster first.
- Config keys (ADR 060). `io/configkeys.py::KNOWN_KEYS` lists every key the code reads. The loader that owns a
  file or block refuses any other key. The three cases ADR 054 named each have a test: a restored
  `excluded_dois`, an old `subclasses` block under a role, and a removed feature section (`morgan`,
  `morgan_centre`, `electron_withdrawing`). `configs/clean.yml`, `configs/paths/*.yml` and `learner_params` are
  deliberately not listed, each for a reason written in the module.

*The stage F guard was incomplete.* I wrote it this morning (ADR 056) to compare the distance. The review showed
that a stage F re-run at another radius passed it: same schema, same 2,048-wide fixed-size list, every
fingerprint different. Stage F now records the whole `FeatureConfig` as `features` in its report, and the guard
compares the whole block field by field. Every report on the cluster records only `near_distance`, so every one
is refused. That is right, because stage F is re-run anyway.

*The pre-registration (ADR 059).* ADR 054 left this question open on purpose. ADR 008 item 6 pre-registers the
Chemlex test statistic, and three things it names are gone: baselines B1 and B4 (deleted), the amine-subclass
stratum (deleted with the config block) and the validation side it was measured on (gone with ADR 055).
- The primary test stands unchanged and moves to the single Chemlex read: pooled within-amine Mann-Whitney over
  acids, Owen's bootstrap on flat keys, success is an interval that excludes 0.5. It needs nothing that was
  deleted, because its opponent is 0.5 by construction.
- The secondary test against B1 and B4 is withdrawn, openly. Restoring them would mean four pieces of code whose
  only purpose is one comparison.
- In its place: random ranking (the plate's own control arm) and size-only ranking from the `n_heavy_atoms`
  column that stage F already writes. The stratum becomes the heavy-atom decile, which is label-free.

*The test-side rule (ADR 061).* `data-guardian` was right that the ADR 055 chemical-space measurement read
Chemlex substrate structures, while CLAUDE.md §11 said agents never read the Chemlex test side. The rule as
written forbade a measurement that another accepted record requires. It now says what it protects:
- Forbidden before the one read: outcome columns, any statistic from them, and any decision informed by one.
- Permitted, and in two places required: substrate keys, structures, fingerprints and the split's shape. That is
  how leakage is counted and how a test substrate is kept off the plate.
- The ADR 055 measurement is recorded as permitted.

*Smaller things from the review*, all done:
- `test_benchmarks` moved again, from `benchmarks/keys.py` to `io/paths.py` beside `benchmark_labels`, which reads
  the same configs. It is renamed `class_test_benchmarks` -- not `test_benchmarks_of_class`, which pytest
  collects as a test function the moment a test module imports it by name, as I found out. It now refuses an
  answer it cannot derive: a missing folder, no YAML in it, a config without a `class` or `split` key, or a
  `split` outside `{test, validation}`. Each of those used to read as "this class has no test set", and
  `scripts/library.py` would then build the amide plate frame with no `test_substrate` rejection.
- Four tests of `score/pairs.py::_check` had gone out with `pair_features`, while the guard they cover is live.
  They are back.
- `positives/width.py::p_width_from_config`, `declared_families` and `standardise/molecule.py::dropped_elements`
  had no tests of their own. They do now, including the two written claims about `dropped_elements` that were
  asserted nowhere.
- A dead `spy_hash: str | None` is now `str`.
- Stale docstring pointers to deleted code (stage E, `score_baselines.py`, the configs of stage S1) are corrected.
- `positives/unlabeled.py` was 393 lines against the 300 of §5. Its settings are now in
  `positives/unlabeled_config.py` (101 lines) beside a 304-line sampler. It is the same cut as
  `score/pu_config.py` beside `score/pu.py`.

*Decided, not done.* ADR 018's grid of widths below 2,048 bits stays withdrawn and is not re-measured. Every
shipped config uses 2,048 bits, where the fold is the identity. The grid is needed only if a narrower width is
ever proposed; then it is measured with the fixed script.

*Two reserved open questions closed* (`docs/design/rebuild.md`, "Open questions"):
- **The acid SMARTS stays as it is**, `[CX3:1](=O)[OX2H1,OX1-]`, with no carbon required on the acyl carbon.
  The carbon is already required where it decides a positive: `formed_bond_smarts` is
  `[#6][#6X3:1](=O)[#7:2]`, so a formamide, urea or carbamate fails the product check and is counted there
  (774 of 133,778 positive pairs, 637 of them formamides). Adding `[#6]` to the role SMARTS would change
  nothing about P and would only change which inventory bottles get the acid role, so a different plate frame
  for no measured gain.
- **Whether B1 counts documents or distinct pairs** is moot: B1 is deleted (ADR 054) and the comparison that
  named it is withdrawn (ADR 059).

CLAUDE.md is trimmed back under its own 200-line limit (199 lines, `wc -l CLAUDE.md`), and §10 names the new
`io/configkeys.py`.

*The second review, and three more fixes.* I sent the second round through `pr-reviewer` as well. No
BLOCKER this time, and three things worth having:
- `stage6_rows_only_from_retired` counted dropped **hashes**, while `stage6_rows` is a row count. One
  `rsmi_hash` can carry several substrate pairs of one class (2,901 amide and 2,231 BH keys do), so the two
  numbers would not have added up to the class's stage-6 row count, and ADR 058's 13,150 and 5,182 are rows.
  Both are row counts now, with a test for a reaction that carries two pairs. This number goes into the
  paper's provenance, so it had to be right before the cluster re-run.
- `split: Test` still read as "not the test set". My docstring claimed otherwise. I made the claim true: only
  `test` and `validation` are accepted, a third word stops the run.
- Three of the eleven entries in `KNOWN_KEYS` (`pu`, `pu_score`, `benchmark.label_rule`) had **no call
  site** -- a second copy of a key list that the dataclass next door already derives, free to drift. They are
  gone, with the reason written beside the other deliberate absences, and a test now greps the package to
  check that every listed kind is actually checked somewhere.

Also: the label-flag check came out of `main` into `check_labels_flag` (80 lines was over §5's 50 for
orchestration), `scripts/benchmark.py` checks its own config's keys too, and the function is renamed
`class_test_benchmarks`.

*The guardian's BLOCK, and a statistic I had not noticed.* I asked for the commit, so `data-guardian`
audited the tree first, and it blocked -- this time not on the code but on my own new rule. ADR 061 said in
one section that nothing before the single read opens an outcome column, and in the next that
`scripts/benchmark.py` does; both cannot stand. Worse, it then found that `summary()` in that script was
still **writing** two statistics of the Chemlex labels -- `positive_share_outside_test` and a
`positive_share` for the top five conditions -- and printing the share on the terminal. Those were added as
a *fix* on 2026-10-22, when Chemlex's own `both_unseen` split still looked like the line that mattered.
Since ADR 055 the whole Chemlex table is our one test set, so a mean of any of its labels is a test-side
outcome published early, and my own ADR 061 forbids it.

Fixed, the minimal-code way: both fields deleted, the printed line carries only how much was built, and
the `status` counter merges `all_zero` with `all_above_min` into `replicates_agree`, because the difference
between those two *is* the direction of the outcome while what the stage has to report is how many
reactions are usable. ADR 061 now defines "the test side" as the **whole benchmark table, not one of its
splits**, and names `scripts/benchmark.py` as the single bounded exception: it may open the outcome columns,
because without it there is no test set, and its report counts rows, reactions and labels and nothing about
them. Its guardian's own words on the formulation: auditable now, with one question -- did a statistic get
formed from an outcome column?

I also did the advisory rather than defer it: `class_test_benchmarks` refuses a `.yaml` file under
`configs/benchmarks/` (every config here ends in `.yml`, so such a file is read by nothing) and a benchmark
whose `class` has no class config, because a misspelled class matches nothing and so reads as "no test set".

The October shares of the retired validation layer (29.14 % and 32.8 %) stay in `docs/design/modeling.md`
with a dated head note saying they are history and cannot be re-measured. Deleting them would rewrite a
record (CLAUDE.md §8); the guardian agreed, on the condition that no code reads them, and none does.
Second audit: **PASS**.

**Result.** The gate, re-run after all of it:

| check | result |
|---|---|
| `uv run ruff check .` | clean |
| `uv run ruff format .` | clean |
| `uv run mypy src` | clean, 56 source files |
| every `scripts/*.py --help` | all 16 import and print their usage |
| `uv run pytest` | 1,613 passed, 1 skipped |

`git diff --stat` on the working tree: 141 files changed, 4,319 insertions, 16,337 deletions. The morning entry
gives 138 files, 3,137 insertions and 16,129 deletions; the difference is this evening's work.

**Interpretation.** The three reviews earned their keep. The BLOCKER is the lesson. I wrote a mitigation for a hole
without checking that the mitigation could be carried out, and the guard I trusted pointed the wrong way. Of the
three holes I left to discipline, one was unfollowable and one was already wrong. All three are now code. This is
the second time today that I made a safety argument optional and the data-guardian or the reviewer had to find
it. And the second review found the same shape of fault one level down: a docstring that claimed a refusal the
code did not make, and a table of config keys three of whose entries nothing checked against. A guard is only
as good as the test that proves it fires. The cost of the pre-registration change is real: after today the paper cannot answer "is this not just the
amine class?" with a number. I recorded it as a loss in ADR 059, not as a simplification.

**Next.**
- Done after this entry: the working tree split into one-topic commits by `git-curator`, on my word and
  with the `data-guardian` PASS above. Ten topics: the condition-family width; the metal-salt rule; the
  anion rule; the pruning; the stage F guard; the retired lane; the config-key check; the benchmark
  report; the fold-width fix; the docs.
- The cluster re-run from stage 7a per class with `--retired journals`, then F, S2a x 8, S2b x 8, S2c.
- Move the candidate-list stage out of `scratch/band_substrates_20261204/candidates.py` into `src/`, with tests
  and a measured criterion for the band depth.
- Implement the ADR 059 statistic, with its tests, before the Chemlex side is opened once.

---

## 2026-12-05 — The project pruned to data preparation, the spy method and the inventory; four ADRs; the anion rule

**Context.** The goal is a method that ingests literature reactions and their condition subclass, runs the spy
method, and for any laboratory predicts the best set of substrates to run. It has to be robust. So I decided
to leave the models for now: data preparation, the spy method and the transfer to the inventory, as lean as
possible. The repository carried a lot that this does not use. Everything below is in the working tree of
`luka/rebuild-clean-slate`. **Nothing is committed.**

**Done.**
- Pruned the code. The full record is `scratch/prune_docs_20261205/CHANGELOG.md`; the 61 deleted files are in
  `scratch/prune_docs_20261205/deleted.txt`. Removed: stage E, the S1 baselines, the naive arm and the size
  control G, the second sampler, the extra benchmarks, the journals lane and `excluded_dois`. Stage F now
  writes one fingerprint and the size.
- Measured which test sets sit in the literature's chemical space: `scratch/chemspace_20261205/space.py`,
  submitted by `run.sbatch`, cluster job 503389.
- Brought `docs/design/rebuild.md` and `docs/design/modeling.md` in line with the code.
- Wrote ADR 054 (the pruning), 055 (which test sets stay), 056 (the stage F guard), 057 (the anion rule).
- Counted the anion cases on the real inventory before writing the rule:
  `PYTHONPATH=src .venv/bin/python scratch/anion_rule_20261205/net_charge.py`, then `borne.py`, then `grid.py`
  for the image. The rule is in `library/inventory.py`.
- Had a reviewer look for stale inputs. It found four paths. I closed one in code (ADR 056) and left three to
  my own discipline (ADR 054).

**Result.**

The size of the pruning (`git diff --stat` on the working tree, `uv run pytest`):

| | value |
|---|---:|
| files changed | 125 |
| lines deleted (about) | 16,000 |
| lines added (about) | 1,900 |
| files deleted | 61 |
| source modules | 54 |
| tests passing | 1,527 |

Re-run after writing this entry: **1,527 passed, 1 skipped** in 151 s, and `git diff --stat` reads 138 files
changed, 3,137 insertions and 16,129 deletions — more than the table, which was taken before today's ADRs and
design-doc edits. The changelog's 1,509 is the count before the anion rule's 18 tests.

Test sets against the literature positives P (Morgan r=2/2048, nearest-neighbour Tanimoto, control is 1,000
random P substrates against the rest of P; `scratch/chemspace_20261205/space.py`, job 503389):

| set | share already in P | share with NN >= 0.6 | P-vs-P control |
|---|---:|---:|---:|
| Chemlex acid | 59.6 % | 0.862 | 0.745 |
| Chemlex amine | 26.7 % | 0.394 | 0.695 |
| JACS.25, JnJ25 | 6-12 % | 0.18-0.24 | not measured |
| AIChemEco | 96 % | not measured | not measured |

Chemlex stays. JnJ25, JACS.25 and AIChemEco go. **Buchwald-Hartwig now has no test set.**

The anion rule (`net_charge.py`, `borne.py`; 9,635 containers with a SMILES):

| | value |
|---|---:|
| containers refused, any C or N atom negative | 101 |
| containers refused, C and N charge summed per fragment (adopted) | 89 |
| of the 89, feeding the amide frame | 15 |
| compounds those 15 contributed | 5 |
| compounds that lose the frame | 0 |
| amide frame / BH frame | 1,067 / 933 |
| covalently drawn metal-carbon bottles, none in a frame | 6 |

Two mistakes found and corrected, one of them mine:

1. **My `--benchmark-labels` defect.** My handling of the flag would have stopped BH from building positives
   at all, since BH has no test set any more. Corrected: the flag is required for a
   class with a test set and refused for one without, read from `configs/benchmarks/*.yml` by
   `scripts/positives.py::test_benchmarks`. A class with no test set reports no leakage count, because a 0
   would read as "checked, none found".
2. **The fold-width transpose.** `scripts/counts/count_fold_width.py` folded a fingerprint with
   `reshape(rows, width, -1).sum(axis=2)`, which sums adjacent buckets. RDKit folds by `hash % fpSize`, so the
   right form is `reshape(rows, -1, width).sum(axis=1)`. Checked by hand: counts 3 at bucket 1 and 2 at
   bucket 5, folded from 8 bits to 4, gave 3 at bucket 0 and 2 at bucket 2. The correct answer is 5 at
   bucket 1. Every row below the source width was wrong. The 2,048-wide row is right. The script is fixed.
   The sub-2,048 numbers of ADR 018 are withdrawn until re-measured. Nothing shipped depends on them.

**data-guardian blocked the commit, and it was right.** Making `scripts/library.py --test` optional so that
BH could run without a test set meant an amide run that forgot the flag put the **Chemlex test substrates into
the plate frame**, with no rejection and no error. I would have weighed out the held-out test set. The second
mistake of mine today from the same cause: I made a safety argument optional instead of asking the config
whether it was needed. Fixed in the same way as the positives stage, with `benchmarks/keys.test_benchmarks` as
the single answer to "does this class have a test set", and both reports now name it. Gate after the fix:
**1,530 passed, 1 skipped**.

A dead end of my own making. A test-fixing subagent deleted **16 tests** that had nothing to do with its task:
the whole "stage U at full scale" section. That was eight draws, the ADR 017 gate per draw, the report
sections, the size diagnostics, the output-refusal promises and the BH run. I found it by diffing the list of
test function names against HEAD, and restored them. The agent's own account had not mentioned them.

**Interpretation.** The pruning is large and it is not yet checked by anyone but me. The 16 deleted tests tell
me the gate being green is not enough: a subagent can make a suite pass by removing what fails, so a
subagent's account of its own deletions is checked, not trusted. The test-name diff against HEAD is now part
of how I look at a pruning.

The price of the test-set rule is real. BH is validated on a plate and nowhere else. Chemlex amines sit below
the P-vs-P control (0.394 against 0.695), and I kept the set because the acid side sits above it. I record
that here so it is not forgotten.

ADR 008 item 6 pre-registers the Chemlex statistic against baselines B1 and B4. Both are deleted. I have
**not** resolved that. A pre-registration is not reinterpreted quietly, so it needs its own ADR before the
Chemlex test is read.

Three stale-input paths stay open on purpose (ADR 054). Before the cluster re-run: never pass
`--sources journals`; rename the orphaned `validation` draw folders; check by eye that no YAML holds a removed
key.

One slip caught by writing this up: both design docs, edited earlier today, still called the anion rule "not
built" and quoted 101 of 10,212 bottles, because they were written before the rule was. Corrected the same
evening in `rebuild.md` (the work-plan table) and `modeling.md` (the "not built" note and the open questions);
the adopted count is 89 of the 9,635 containers that have a SMILES. A design doc that describes the code is
only true until the next commit touches the code, which is the argument for doing both in one sitting.

**Next.**
- `pr-reviewer`, then `data-guardian`. Both running as I write this.
- Decide ADR 008 item 6 in a new ADR.
- One full cluster re-run from stage 7a. The stage F schema changed, so `features_sha256` changed, and F,
  S2a x 8, S2b x 8 and S2c run again, per class. **Not started.**
- The candidate-list stage, with a measured criterion for the band depth and an ADR. **Not started.**
- Re-measure the fold-width grid with the fixed script.
- Commit only when I ask.

---

## 2026-12-04 — Conditions as families, the narrow BH flow retired, a guard on `provenance_auc`

**Context.** The plate will run all 96 wells under one recipe. The model trains on positives pooled over every
condition. Closing that gap was the day's work, plus the clearing-up it forced.

**Done.**
- Measured what the conditions are in stage 6, with no join: `scratch/conditions_20261203/define_conditions.py`.
- Measured the hit rate per condition, stage 6 joined to records: `scratch/conditions_20261203/count_conditions.py`
  (jobs 491523 and 491524).
- Measured the family sizes and the BH feasibility: `scratch/conditions_20261203/size_candidates.py` and
  `scratch/bh_condition_20261204/one_draw.py`. The second runs the production sampler and the production gate.
- Five commits (list with `git log --oneline -5`):
  - `40aab9f` retired the narrow BH flow, which ADR 045 and `rebuild.md` had already declared retired. Deleted
    `bh_run.py`, `bh_cache.py`, `scripts/bh_baseline.py` and `tests/test_bh_cli.py`. Cut `BHValidator` with
    `_metal_supported` from `standardise/bh.py`. I diffed the `BHStandardiser` class block against HEAD: byte-identical.
  - `a683dbe` added `testpaths = ["tests"]`. Without it a bare `uv run pytest`, the gate CLAUDE.md names before every
    commit, also collected the git-ignored `scratch/`. Experiment files there share basenames with files in `tests/`,
    so the documented gate could never pass locally.
  - `7c2d968` journalled the two validation reads, JACS.25 and AIChemEco.
  - `4e75931` is ADR 053, a run may train at one condition family.
  - `1f1bd1b` made `p_width` a required key of the S1 config, so the baselines read the positives at the model's width.
    A width naming a family with no rows now raises.
- Uncommitted when I write this: the provenance guard in `score/axes.py` and the S1 loader. See below.

**Result.**

Conditions in stage 6 (`scratch/conditions_20261203/define_conditions.py`):

| | amide | BH |
|---|---|---|
| stage-6 rows | 537,731 | 307,677 |
| distinct `condition_key` | 56,139 | 37,343 |
| distinct pairs | 401,382 | 210,265 |
| pairs covered by the top 500 keys | 84.8 % | 88.9 % |
| pairs with an empty reagent side | 24.7 % | 25.9 % |

Hit rate per condition (`scratch/conditions_20261203/count_conditions.py`, jobs 491523 and 491524):

| | amide | BH |
|---|---|---|
| keys with at least 50 pairs | 380 | 70 |
| weighted mean hit rate | 0.9038 | 0.8606 |
| labelled pairs | 168,847 | 25,031 |

| family | pairs | hit rate |
|---|---|---|
| amide HATU + DIPEA + DMF | 23,661 | 0.8706 |
| amide EDC + HOBt | 21,925 | 0.9201 |
| BH Xantphos + Cs2CO3 | 3,205 | 0.8374 |
| BH P(t-Bu)3 + NaOtBu | 1,633 | 0.9939 |

Family sizes (`scratch/conditions_20261203/size_candidates.py`):

| family | stage-6 pairs | positives at family width | positives at class width |
|---|---|---|---|
| amide HATU_DIPEA_DMF | 51,533 | 19,678 | 133,006 |
| BH Xantphos + Cs2CO3 | 9,289 | 2,601 | 18,385 |

BH draw at that family, production sampler and production gate (`scratch/bh_condition_20261204/one_draw.py`):

| quantity | value |
|---|---|
| distinct role A | 1,583 |
| distinct role B | 1,326 |
| size bins, formed over 2,909 substrates | 10 |
| draws | 24,774 |
| rejected as already reported | 1,236 |
| unlabeled pairs | 22,585 |
| ADR 017 gate, rank-AUC electrophile | 0.5105 |
| ADR 017 gate, rank-AUC amine | 0.5135 |
| gate tolerance | 0.02 |
| positive substrates absent from U | 0 |

The gate passed.

Effect of `1f1bd1b`: tests 2214 to 2223 (`uv run pytest`). At amide condition width the old literal would have given B1
and B2 all 133,006 pairs while the model saw 19,678. Adding the key changes each S1 config's sha256. `evaluate.py`
checks that against the hash stamped on every `baselines.parquet` row, so an S1 table written before this commit is
refused until S1 is re-run. The scores do not move, only the stamp.

The retirement (`40aab9f`). The four deleted-file figures are from `git show --stat 40aab9f`. `--stat` gives changed
lines, not before and after, so for the two files that survive I counted with `wc -l` on each side:

    git show 40aab9f~1:src/platepu/standardise/bh.py | wc -l   # 273
    git show 40aab9f:src/platepu/standardise/bh.py   | wc -l   # 133
    git show 40aab9f~1:tests/test_bh.py | wc -l                # 553
    git show 40aab9f:tests/test_bh.py   | wc -l                # 335

| file | before | after |
|---|---|---|
| `bh_run.py` | 163 | deleted |
| `bh_cache.py` | 86 | deleted |
| `scripts/bh_baseline.py` | 207 | deleted |
| `tests/test_bh_cli.py` | 222 | deleted |
| `standardise/bh.py` | 273 | 133 |
| `tests/test_bh.py` | 553 | 335 |

`tests/test_bh.py` went from 48 to 28 test functions. This removed the one place chemistry opened a file, and one of the
two implementations of the palladium rule. The production rule in `positives/build.py` is untouched and tested at
`tests/test_positives.py:506-564`.

The provenance guard. A test agent reported a seven-minute hang in `_interval` (`score/axes.py`). A reviewer argued it
was unreachable because `roc_auc_score` would raise first. I had a Claude agent and a Codex agent investigate
independently (`scratch/axes_loop_20261204/`). Both reproduced the hang. Both found the reviewer wrong on the
mechanism. On scikit-learn 1.9.1, `roc_auc_score` with a single-class `y_true` returns `nan` with an
`UndefinedMetricWarning` and does not raise. I confirmed that myself. Dead end for the reviewer's argument.

| route to the loop | found by |
|---|---|
| stub of `out_of_fold` and `size_adjusted_auc` in the test suite | test agent |
| config with `repeats: 0`, which skips the loop that calls both, no stub needed | Codex |
| empty `source` | Claude |

In a normal run the loop was unreachable only by accident: `out_of_fold` and `size_adjusted_auc` happen to raise
first. The fix counts both populations at the top of `provenance_auc` and raises naming each count. The S1 loader now
refuses `repeats` or `resamples` below 1, because `np.percentile` on an empty list raises
`IndexError: index -1 is out of bounds`, which says nothing about the cause (checked). Tests 2223 to 2236
(`uv run pytest`). A reviewer showed the surviving loop is bounded: for any two-class source the acceptance
probability is at least 0.5, so the expected number of draws per resample is at most 2.

**Interpretation.** Exact keys are too fragmented to be the unit. A condition has to be a family over reagents, which
is what `in_family` already does. The literature hit rate measures substrate difficulty more than condition quality.
HATU scores below EDC/HOBt because it is the reagent reached for when the substrate is hard. That makes it the right
choice here: a condition used only on easy substrates leaves nothing to discriminate. P(t-Bu)3/NaOtBu at 0.9939 is a
ceiling. I rejected it for that, and also for the poor functional-group tolerance of a strong alkoxide base.

The guard closes the defect rather than mitigating it. The silent `nan` is now unreachable through `provenance_auc`.
The evidence for all of this lives in `scratch/`, which is git-ignored. That is why it is written here.

**Next.**
- Amide: set `p_width: HATU_DIPEA_DMF` in the stage-U and stage-S configs and run. No stage 7a re-run is needed, because
  the family rows are already in `positives.parquet`.
- BH: add a `condition_families` entry and re-run 7a. Move the existing `positives.parquet` aside and keep it, because
  `score/bound.py` binds on its bytes and a content hash will not detect the change.
- Re-run S1 before the next stage E run, for the config hash.
- Commit the provenance guard when I ask for it.

## 2026-12-03 — Validation read: first full-scale stage E read of AIChemEco (amide)

**Context.** This entry is the log of a validation read (ADR 046 point 7).
- Date: 2026-12-03. The runs are in `scratch/stage_s_run_20261201/` on Reaction, with their logs.
- What read the labels: stage E, `scripts/evaluate.py`, job 486540, 07:16 to 07:29 CET (12 min 23 s). It is the
  first full-scale stage E read of AIChemEco. The AIChemEco labels were rebuilt in 481052 `relabel_s1` (logged in
  the 2026-12-02 entry).
- Code state: the log says "code at 3f34f263390bf8e789f6adb331c64cd107939479" (HEAD `3f34f26`). The report field
  `git_commit` reads `2e28d43…-dirty`. That is the git state of the rsync'd copy on the cluster, not the code that
  ran. The code I synced was `3f34f26` (`scratch/stage_s_run_20261201/HEAD`).
- Reason: the evaluation I pre-registered, the amide model against the size control G (ADR 051 item 4). I decided
  the beat rule before any number was seen.

**Done.** On Reaction:
- 481052 `relabel_s1`: amide S1 (logged on 2026-12-02).
- 480988 S2a, draws 0, 4 and 7 (about 50 min each). Draws 1, 2, 3, 5 and 6 were killed by out-of-memory at about
  96 GB, with 120 GB requested on the shared node.
- 486537 S2a, draws 1, 2, 3, 5 and 6 rerun on CPU_Express with 140 GB, at most 3 at a time, 1 h 21 min to 1 h 30 min
  each, 2026-12-02 22:51 to 2026-12-03 06:01.
- 480989 S2b, draws 0, 4 and 7 (13 to 15 min each). 486538 S2b, the other five draws (14 to 15 min each).
- 486539 S2c (2 min 53 s).
- 486540 E (12 min 23 s). Report: `ROOT/private/evaluation/amide_coupling/aichemeco.report.json`.
- The waiting time came from a full CPU_Express node. The admin raised the priority of the jobs.

**Result.** AIChemEco, within_condition mean ROC-AUC. 94 conditions used, 1 skipped (`R1/A1/B7/S1`), 41,327 rows,
560 pairs, 1,518 rows left out because of a Chemlex substrate (ADR 052).

| arm | ROC-AUC |
|---|---|
| spy (morgan_near) | 0.557 |
| naive | 0.518 |
| G, size control (fitted) | 0.510 |
| B0 random | 0.504 |
| B1 popularity | 0.617 |
| B2 nearest literature pair | 0.573 |
| B4 amine-subclass rule | 0.636 |
| B5 B4 + sterics (rank sum) | 0.649 |
| B6 B4 + sterics + electronics | 0.697 |
| B7 size, unfitted | 0.568 |

Exact values: spy 0.55656, naive 0.51835, G 0.50989, B6 0.69655.

Beat rule (paired pigeonhole bootstrap, 2,000 replicates, seed 20261102, no replicate discarded):

| difference | value | 95 % interval |
|---|---|---|
| spy − G | +0.047 | [−0.0386, 0.1280] |
| naive − G | +0.008 | [−0.0759, 0.0842] |

The lower end of spy − G is below 0, so spy does not beat G by the rule. The naive − G difference is reported.

Pair-level ROC-AUC (secondary):

| arm | pair-level ROC-AUC |
|---|---|
| spy | 0.648 |
| naive | 0.562 |
| G | 0.532 |
| B0 | 0.524 |
| B1 | 0.582 |
| B2 | 0.654 |
| B4 | 0.641 |
| B5 | 0.685 |
| B6 | 0.768 |
| B7 | 0.624 |

Overlap and size, from the S1 report (E copies them into its report):

| item | value |
|---|---|
| validation pairs in P | 10 (stereo), 12 (flat) |
| validation pairs in U draws 0 to 7, stereo | 38, 32, 37, 34, 36, 35, 30, 47 |
| validation pairs in U draws 0 to 7, flat | 44, 40, 43, 38, 43, 42, 33, 49 |
| mean heavy atoms, validation | 22.6 |
| mean heavy atoms, library | 23.3 |
| adversarial AUC, acid (literature-only vs library-only) | 0.775 [0.714, 0.835] |
| adversarial AUC, amine | 0.861 [0.816, 0.906] |

The report also holds the amine-subclass strata (for example aliphatic_primary: spy 0.483, G 0.435, B1 0.562). I do
not tabulate them here.

Commands, run on Reaction from `~/pu_cross_class`, the same environment as the 2026-12-02 entry:

    sbatch scratch/stage_s_run_20261201/evaluate.sbatch amide_coupling aichemeco
    python -c "import json; r=json.load(open('ROOT/private/evaluation/amide_coupling/aichemeco.report.json')); print(r['models'], r['beat'], r['reported'], r['pair_level'])"

- The amide S2a, S2b and S2c jobs came from the `amide_s2a`, `amide_s2b` and `amide_combine` sbatch files in the
  same folder. E (`scripts/evaluate.py`) wrote the report. Every AUC in the tables and the beat rule come from the
  `python -c` line above. The overlap counts, the heavy atoms and the adversarial AUCs come from the S1 report
  copied into it.

**Interpretation.** By the pre-registered rule the amide model does not beat G on AIChemEco. The BH model did on
JACS.25. In both classes spy is below simple baselines. In amide it is below B1, B2, B4, B5 and B6. B6, the
hand-written chemistry, is best at 0.697. I change nothing on this read (ADR 046). Any change is a new decision,
taken knowing these numbers. I record this as a negative result for the amide primary read.

**Next.**
1. Think through what the two reads mean together, before any change.
2. Codex re-count of the coverage-map numbers (running).
3. Commit on Luka's word.

---

## 2026-12-02 — Validation read: first full-scale stage E read of JACS.25 (BH)

**Context.** This entry is the log of a validation read (ADR 046 point 7).
- Date: 2026-12-02. The runs are in `scratch/stage_s_run_20261201/` on Reaction, with their logs.
- What read the labels: stage E, `scripts/evaluate.py`, job 481354. It is the first full-scale stage E read of
  JACS.25. The BH build of stage S also printed a positive share, which is a label read too (logged below).
- Code state: HEAD `3f34f26` when E ran. Stage S and E were committed on 2026-12-01. After Codex's review I
  queued E to run automatically after S1 and S2c.
- Reason: the evaluation I pre-registered, the BH model against the size control G (ADR 051 item 4). I decided
  the beat rule before any number was seen.

**Done.** On Reaction:
- 480953 `bh_prep` (3 min 28 s). JACS.25 labels rebuilt; the old table moved to
  `private/benchmarks/jacs25.pre-20261201` and the new one is identical on every column. 3,036 pairs scored, 428
  left out because of a test substrate. The build printed a positive share of 46.0 % of the scored rows. S1 for BH
  ran for the first time (106 s, 2.6 GB).
- 481052 `relabel_s1` (13 min 39 s). Both benchmarks rebuilt with `table_sha256` (old tables moved to
  `*.pre-tablesha-20261201`). S1 rerun for BH and for amide; the first BH S1 moved to
  `baselines.run1-20261201.*`.
- 480954 `bh_draw`, 8 tasks (11 to 18 min each, 16 threads, at most 40 GB): S2a and S2b with spy, naive and G per
  draw.
- 480955 S2c (1 min 12 s).
- 481354 E for BH (6 s). Report: `private/evaluation/buchwald_hartwig/jacs25.report.json`.

**Result.** JACS.25, pooled ROC-AUC over 3,036 scored pairs:

| arm | ROC-AUC |
|---|---|
| spy (morgan_near) | 0.572 |
| naive | 0.563 |
| G, size control (fitted) | 0.504 |
| B0 random | 0.512 |
| B1 popularity | 0.585 |
| B2 nearest literature pair | 0.646 |
| B7 size, unfitted | 0.549 |

Beat rule (paired pigeonhole bootstrap, 2,000 replicates, seed 20261102, no replicate discarded):

| difference | value | 95 % interval |
|---|---|---|
| spy − G | +0.067 | [0.0086, 0.1403] |
| naive − G | +0.058 | [0.0030, 0.1208] |

The lower end of spy − G is above 0, so spy beats G by the rule.

Overlap and size, from the S1 report:

| item | value |
|---|---|
| validation pairs in P | 1 (stereo and flat) |
| validation pairs in the 8 U draws | 8, 2, 2, 1, 1, 2, 1, 3 |
| mean heavy atoms, validation | 30.1 |
| mean heavy atoms, library | 21.5 |
| adversarial AUC, electrophile (literature-only vs library-only, morgan_near) | 0.928 |
| adversarial AUC, amine | 0.889 |

Commands, run on Reaction from `~/pu_cross_class` with `PYTHONPATH=src:scripts` and
`ROOT=~/University/Phd/Dataset/Datasets/derived` (`RAW` is the raw data folder). The positive share of 46.0 % is
printed by the first command (log of job 480953).

    scripts/benchmark.py jacs25 ROOT RAW/bh-hte-ood/BH_HTE_Curated_Dataset_v20260219.csv
    scripts/score_baselines.py buchwald_hartwig ROOT --validation jacs25
    scripts/score_pu.py buchwald_hartwig ROOT --config configs/models/pu_spy_morgan_near.yml --draw I
    scripts/score_pu_scores.py buchwald_hartwig ROOT --config configs/models/<CONFIG>.yml --draw I --validation jacs25
    scripts/score_mean_rank.py buchwald_hartwig ROOT --config configs/models/<CONFIG>.yml
    scripts/evaluate.py buchwald_hartwig ROOT --validation jacs25

- `I` is the draw, 0 to 7. `<CONFIG>` is each of `pu_score_spy_morgan_near`, `pu_score_naive_morgan_near`,
  `pu_score_size`.
- S1 (`score_baselines.py`) writes `ROOT/private/scores/buchwald_hartwig/baselines.report.json`. The overlap counts,
  the mean heavy atoms and the adversarial AUCs come from it (E copies them into its report).
- E (`evaluate.py`) writes `ROOT/private/evaluation/buchwald_hartwig/jacs25.report.json`. Every AUC in the table
  (spy, naive, G and the baselines B0, B1, B2, B7) and the beat rule come from it.

Amide, not a result:
- S2a draws 1, 2, 3, 5 and 6 (job 480988) were killed by signal 9 at about 96 GB RSS, with 120 GB requested, on the
  shared CPU_Express node. Draws 0, 4 and 7 finished (about 50 min each, about 98 GB).
- I resubmitted as 486537 with 140 GB and at most 3 at once. Then S2b 486538, S2c 486539, E 486540.
- The coverage-map figure job failed. My scratch script was named `coverage.py` and shadowed a module numba
  imports. I renamed it `coverage_map.py` and resubmitted as 486541.

**Interpretation.** By the pre-registered rule the spy arm beats the fitted size control on JACS.25. It is below two
unfitted baselines, B2 (0.646) and B1 (0.585), and the absolute AUC is low. The adversarial AUC says the library
sits far from the literature, and the library molecules are smaller (21.5 against 30.1 heavy atoms). Per ADR 046
item 6, what may be decided on a validation set is listed in `docs/design/rebuild.md`. I change nothing on the
strength of this read. ADR 046 item 3: a JACS.25 failure is one condition set and stricter than JnJ25, and this
number is not a test estimate.

**Next.**
1. Amide chain (486537 to 486540) and its E read, logged likewise.
2. Think through what B2 above spy means before any change. Any change would be a new record, taken knowing this
   number.

---

## 2026-12-01 — Stage S and stage E built, not yet run

**Context.** The design in `docs/design/modeling.md` ("Stage S at full scale, and stage E", ADR 051) was agreed.
Today I built it in pieces. Each piece went through the same steps: failing tests first (chem-verifier), code,
the gates, pr-reviewer, then a Codex review. No run happened. This entry records code, and no number in it is new
data.

**Done.**
- A1. `pair_matrix` fills a preallocated float64 array in chunks, with no `np.hstack`. This lowers the peak memory
  for the amide naive/G/final fit; the new peak is not measured yet. Size control G is the model `pair_hgb_size`
  on the feature block `size` (two `n_heavy_atoms` columns), allowed for that arm only. `fit_learner` and
  `positive_probability` are separate functions. S2b predicts each scored set separately. `library_pairs` is the
  full cross product.
- A2. `--draw i` on S2a and S2b: seed + draw, `config_sha256` of the base config, per-draw paths through `Draw` in
  `score/bound.py`. The P, F and U files are hashed before they are read and verified after. S2b refuses S2a
  negatives from another P, F, U, draw or S2a config (column `spy_config_sha256`). `--validation NAME` reads labels
  through `io.benchmark_labels`, structure columns only; `io.read_validation` is shared with stage F.
- B. S1 per class, with `configs/models/baselines_<class>.yml`. Amide runs B0, B1, B2, B4–B7. BH runs B0, B1, B2,
  B7. B3 and B8 are refused. B2 uses width all on morgan. The licence is widened by P. The report counts scored
  pairs in P and in each U draw (stereo and flat), mean heavy atoms per set, and an adversarial AUC per role
  (literature-only against library-only, `morgan_near`, label-free). The adversarial check was my decision. The
  library and the labels are hashed.
- C. `scripts/score_mean_rank.py` (S2c). It checks draws 0..n-1, one config, one P and F, U files unchanged, the
  current S2a config, library coverage, finite unique scores, and no constant draw. It writes the mean rank
  (pandas average ranks, float32), the Spearman correlation and the tie-aware top-96 overlap between draws, and
  `table_sha256` in the report.
- D1 and D2. Stage E: `src/platepu/evaluate/` (auc, bootstrap, checks, config, secondary, summary),
  `scripts/evaluate.py`, `configs/evaluate.yml`.
  - Every score table is checked label-free: current config hash, finite scores, exact S1 roster, `table_sha256`,
    one P/F/U generation. Rows per pair and condition are checked before the label is read. Labels are parsed from
    one byte snapshot. Null and non-bool labels are refused.
  - Primary measure: AIChemEco within-condition mean over Q, and JACS.25 pooled. Beat rule: spy against G,
    pigeonhole bootstrap, 2,000 replicates, seed 20261102, lower end strictly above 0. Naive is reported.
  - Secondary: pair-level AUC, per-amine-subclass strata, copies of S1's overlap, mean heavy atoms and adversarial
    AUC.
  - I decided against a well-level AUC. The labels hold one row per reaction, not one per well.
- E. Retired from HEAD (they stay at `dccab9c`): `scripts/counts/count_pu_aucs.py`,
  `count_within_amine_aucs.py`, `count_baseline_aucs.py`, `count_b2_vs_b3.py`, `scripts/unlabeled.py`,
  `src/platepu/library/unlabeled.py`, their tests, and `configs/models/baselines.yml`.
- Configs and docs. `configs/models/pu_score_size.yml` is G; a test pins its parity with the naive config. The
  comments in the `*morgan_near*.yml` files now cite the ADR 050 distances. The values are unchanged, so
  `config_sha256` by value is unchanged. CLAUDE.md §5 and §10 list `evaluate/`. `modeling.md` gained "Decided while
  building (2026-12-01)": what the hashes guarantee and what they do not (no concurrent writers; an ABA swap is
  not caught, which I accept as an operating rule), no well-level AUC, adversarial AUC in S1, draws counted from
  the stage U config, S1 licence widened by P.
- Reviews. Codex reviewed A1, A–C combined, D1 and their re-checks. Its review service failed with HTTP 400 on
  several attempts, so the reviews of A2, B, D2 and one of A1+A2 did not run. I chose to continue and to get the
  Codex review before the commit.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest`.

**Result.**

| gate | outcome |
|---|---|
| ruff check, ruff format, mypy src | clean |
| pytest | 2,251 passed, 1 skipped, about 80 s |

Command: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest`.

**Interpretation.** Stage S and stage E are code-complete. They have never run on real data, and nothing has read a
validation label. The passing gates say the code does what the tests say. They say nothing about the result. The
Codex review of A2, B and D2 is still missing, so those pieces have one review fewer than the others.

**Next.**
1. Codex review of the whole tree (pending; the 400 errors).
2. data-guardian.
3. Commit split by piece, when I say so.
4. Sync to Reaction.
5. Run BH first: S1, S2a ×8, S2b ×8 ×3, S2c ×3, then E. That E run is the first read of a validation label. I
   journal it with its reason.
6. Then amide on CPU_Express (the out-of-fold fits need about 98 GB).

---

## 2026-12-01 — Stage S memory pilot, AIChemEco test overlap, ADR 052

**Context.** Two reviews of the stage S design (pr-reviewer and Codex, `scratch/stage_s_review_20261130/`) found it
not ready: beat rule details, ADR 008 item 6, the per-draw interface, the G code path, the binding of P, the
stage E joins, memory. On 2026-11-30 I decided: spy alone must beat G, per class; conditions fixed once and
equally weighted; a condition without both outcomes is skipped in a replicate; a replicate without a usable
condition is discarded and counted; the lower end must be strictly above 0. ADR 008 item 6 stays the primary of
the Chemlex test read, and ADR 051 sets only the validation measure. If the model does not beat G, that is a
negative result and the plate fallback gets its own design and ADR. I rewrote the section "Stage S at full
scale, and stage E" in `docs/design/modeling.md` (commit 76935d0). The Codex review also found that AIChemEco
had no rule like ADR 049. I chose the same rule as for BH.

**Done.**
- Amide spy pilot, one out-of-fold fold, draw 0, 16 threads, CPU_Express. Job 475720, script
  `scratch/stage_s_counts_20261130/claude/spy_pilot.py`, log
  `scratch/stage_s_counts_20261130/claude/spy_cl_spy_475720.log`. Peak RSS from `getrusage`, MaxRSS from `sacct`.
- AIChemEco against the Chemlex test substrates, counted twice and independently, on structure columns only (no
  outcome column of either table). Claude: job 477906, `scratch/aichemeco_test_overlap_20261130/claude/count.py`,
  output `count.out`. Codex: job 477633, `scratch/aichemeco_test_overlap_20261130/codex/`.
- Code and ADR 052 (`docs/decisions/052-aichemeco-rows-that-share-a-chemlex-substrate-are-not-scored.md`),
  tests first (chem-verifier).
  - `configs/benchmarks/aichemeco.yml` gains `test: chemlex`.
  - `role_keys` and `role_keys_from` moved unchanged from `scripts/library.py` to
    `src/platepu/benchmarks/keys.py`.
  - In `scripts/benchmark.py` the `any_well` path flags `shares_test_substrate` through `io.benchmark_labels` and
    `role_keys`. It reads `key_a_flat`, `key_b_flat` and `std_version` only. `scored_rows(labels, rule, shared)`
    is the one place the scored rule lives.
  - The report gains `rows_sharing_test_substrate` (all flagged) and `rows_left_out_for_test_substrate`
    (scorable without the flag, flagged), for AIChemEco and JACS.25.
  - Tests: new `tests/test_benchmark_keys.py`, changed `tests/test_benchmark_script.py`. They include a
    (R)/(S)-2-phenylpropanoic acid case (flat key equal, stereo key not) and a spy that the Chemlex file is read
    for exactly three columns. One verifier assertion was wrong (8 label rows expected; the 8 wells are 6
    reactions). I corrected it.
  - Reviews. pr-reviewer: no blocker. MAJOR: I had edited the committed ADR 051. I reverted it. Minors fixed.
    Codex: MAJOR, count only rows that were scorable before, so `rows_left_out_for_test_substrate`. Minors
    (flat-versus-stereo test, exact projection, stage E join on scored rows) fixed.
- Rerun on Reaction, job 480195, `scratch/adr052_run_20261201/run.sbatch`:
  `scripts/benchmark.py aichemeco ROOT RAW`. The old table moved aside to
  `derived/private/benchmarks/aichemeco.pre-adr052-20261201`. Nothing deleted. Comparison:
  `scratch/adr052_run_20261201/same_labels.py`, which reads every column except `label`.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest`.

**Result.** Spy pilot (job 475720).

| quantity | value |
|---|---:|
| pair_matrix, float64, 1,364,622 × 4,096 | 44.72 GB, 18.8 s |
| fold train copy, 1,091,697 × 4,096 | 35.77 GB |
| fit | 348.7 s |
| predict, 272,925 held-out rows | 0.8 s |
| peak RSS (`getrusage`) | 98.30 GB |
| MaxRSS (`sacct`) | 93.7 GB |
| earlier prediction | about 100 GB, 309 s |
| full amide stage S, 16 threads, draws in sequence | about 6.6 h (was 6.1 h) |

The extra 0.5 h is 5 folds × 40 s × 8 draws, about 27 min. The out-of-fold amide fits stay above the 75 GB CPU cap,
so they run on CPU_Express. This is written into `modeling.md` item 10, not into ADR 051, which is accepted. The
job waited about one day in the queue. Our jobs carry Slurm priority 1, other users' jobs 100,000, all factors
0, account (null). I chose to let them wait.

AIChemEco against Chemlex (job 477906 and job 477633; the two counts agree on every number). `std_version` is '2'
on both sides.

| quantity | value |
|---|---:|
| Chemlex distinct flat acids / amines | 260 / 180 |
| AIChemEco scored acids shared, flat key | 4 of 63 |
| of these, also on the stereo key | 3 |
| AIChemEco scored amines shared, flat key | 1 of 65 |
| of these, also on the stereo key | 0 |
| shared across roles | 0 |
| all rows flagged | 1,595 of 46,212 |
| scored rows flagged | 1,518 of 42,845 |
| scored pairs touched | 21 of 581 |
| conditions touched | 94 of 95 |
| after the cut: rows / pairs | 41,327 / 560 |
| after the cut: acids / amines / conditions | 59 / 64 / 95 |

The one shared amine, 3-methylmorpholine, matches only on the flat key.

Rerun (job 480195): `aichemeco: 46,212 reactions, 632 pairs, 41,327 scored (1,518 left out for a test
substrate), 96.0% of in-class pairs positive`. `same_labels.py`: the new columns are the old ones plus
`shares_test_substrate`; every old column except `scored` is equal; new `scored` = old `scored` and not the flag.
Report: `rows_scored` 41,327, `rows_sharing_test_substrate` 1,595, `rows_left_out_for_test_substrate` 1,518.
Gates: pytest 1,711 passed, 1 skipped; ruff, format and mypy src clean.

Validation read log (ADR 046 point 7): this run printed the in-class pair positive share, 96.0 %, unchanged from
2026-11-27. It rebuilt a label table. It was not a model read.

**Interpretation.** The cut is small, 1,518 of 42,845 scored rows (3.5 %), and both classes now follow one rule.
The peak memory of one amide fold is 98.30 GB, above the 75 GB CPU cap, so amide stage S needs CPU_Express. Stage F is not rebuilt. Its table holds the substrates of the old scored rows, a superset of the new
ones, and its report still names the sha256 of the pre-ADR-052 labels. I record it here so the provenance gap is
visible.

**Next.** Stage S code, tests first (chem-verifier), from `modeling.md` "Stage S at full scale, and stage E".
`scripts/benchmark.py` is 387 lines and is the next split candidate.

---

## 2026-11-30 — Stage F at full scale for both classes

**Context.** I built stage F in October for amide only, with a Chemlex split as its validation input. Since
then P comes from all sources, both libraries are rebuilt, each class has its own validation set (ADR 046),
and BH never had a stage F. I wanted one code path for both classes and the label never in the process. The
design is in `docs/design/modeling.md`, "Stage F at full scale". The distance decision is
`docs/decisions/050-the-near-distance-is-set-per-class-on-the-library-it-scores.md`. I do not repeat them here.

**Done.**
- Counted before coding. Two agents counted independently and agree on every figure. Memos:
  `scratch/stage_f_counts_20261130/claude/memo.md` and `scratch/stage_f_counts_20261130/codex/memo.md`
  Scripts: `claude/count_inputs.py`, `count_features.py`, `count_distance.py`, `count_union_sizes.py`;
  `codex/count.py`, `validation_check.py`. The rerun line of each is in its memo.
- Decided (2026-11-30, ADR 050, supersedes ADR 030 in part, the value only): amide uses the rule's 5, not
  the old 6. BH uses 4.
- Validation rows: `in_class` for amide, `scored` for BH. Implemented as `scored` everywhere.
  `scripts/benchmark.py` now writes `scored` for AIChemEco through a shared `scored_rows` helper. I counted
  first that the rule removes no in-class AIChemEco row (below).
- Code, all in the working tree, not committed. Tests first (chem-verifier).
  - `platepu.io.benchmark_labels`, moved from `scripts/library.py`. It refuses a name that is not plain.
  - `scripts/features.py` takes `--validation NAME`. It reads the structure columns plus `scored` through
    `read_table`, so `label` is never read. It refuses a `scored` column that is not bool and hashes the
    benchmark YAML into its report.
  - `load_feature_config(path, class_name)` reads the per-class distance map in `configs/features.yml`.
  - `scripts/counts/reproduce_scores.py` and its test are removed. The October state is checked at commit
    `ca2f6da`.
- Moved aside on Reaction first, nothing deleted: `derived/private/features/amide_coupling` to
  `amide_coupling.pre-20261130` (the October table), and `derived/private/benchmarks/aichemeco` to
  `aichemeco.pre-20261130`.
- Reaction jobs, 2026-11-30:
  - 475100: `scripts/benchmark.py aichemeco ROOT RAW`. Its F step did not run, because `/usr/bin/time` is
    missing on the node. The job's last step caught it. I fixed the job script.
  - 475101: rebuilt AIChemEco, then F, through `scratch/stage_f_run_20261130/run.sbatch`:
    `scripts/features.py amide_coupling ROOT --validation aichemeco` and
    `scripts/features.py buchwald_hartwig ROOT --validation jacs25`.
  - 475102: reran F on the final code, after the two guards were added.
- Checks: `scratch/stage_f_run_20261130/same_labels.py` (rebuilt labels against the old ones) and
  `scratch/stage_f_run_20261130/same_features.py` (job 475102 against job 475101). The 475101 tables sit at
  `features/<class>.run1-20261130`.
- Reviews. pr-reviewer: no blocker. I fixed its minor points (report hashes, the `rows_scored` count for
  AIChemEco, a test for the `group_fails` half of `scored`, the size of `main`, doc wording). Codex review
  called the path-like benchmark name a BLOCKER. I fixed it with the plain-name check. Its null-`scored`
  finding is fixed too. I added no provenance check in the parquet: no test label table has `scored`, so
  `read_table` refuses it anyway.

**Result.** Counts before coding (both agents; memos above).

| quantity | value |
|---|---:|
| AIChemEco non-amines that would stop F (4 aryl sulfonamides, CNOC) | 5 |
| JACS.25 electrophiles with 2 or 3 halides that would stop F | 53 |
| JnJ25 electrophiles only in flagged JACS.25 rows | 12 |
| of those, also in BH P from other sources | 2 |
| amide candidate pairs (ADR 030 rule) | 257,895 |
| amide, d = 5 resolves | 86.5 % |
| amide, d = 6 resolves | 88.7 % |
| amide, best (whole molecule) | 90.6 % |
| BH candidate pairs | 211,792 |
| BH, d = 4 resolves | 90.1 % |
| BH, best | 93.9 % |

- The 12 match ADR 049. Nothing is removed. It is ADR 041's business.
- Four BH electrophile descriptors are constant. I keep them.
- In-class AIChemEco rows removed by the `scored` rule: 0 of 42,845.
  `srun ... scratch/stage_f_counts_20261130/main/aichemeco_group_fails.py` on Reaction.
- Rebuilt AIChemEco labels equal the old ones on every old column (`same_labels.py`); `scored` = 42,845 =
  `in_class` (job 475100 report).

Stage F output (jobs 475101 and 475102, commands above; the two runs give identical tables, `same_features.py`).

| quantity | amide_coupling | buchwald_hartwig |
|---|---:|---:|
| validation | aichemeco | jacs25 |
| run time | 85 s | 15 s |
| near_distance | 5 | 4 |
| output rows | 96,342 | 16,637 |
| first partner (acids / electrophiles) | 51,140 | 9,471 |
| amines | 45,202 | 7,166 |
| file size | 23.7 MB | 3.8 MB |
| rows_in positives | 152,684 | 18,385 |
| rows_in library | 1,016 | 923 |
| rows_in validation | 46,212 | 4,204 |
| of which scored | 42,845 | 3,036 |

Overlaps on stereo keys (same commands; the report).

| pair of tables | amide acid / amine | BH electrophile / amine |
|---|---:|---:|
| positives–library | 416 / 422 | 228 / 219 |
| positives–validation | 61 / 62 | 33 / 21 |
| library–validation | 20 / 31 | 10 / 0 |

- Peak memory 1.4 GB.
- The counts match both counters exactly.
- The library–validation overlap is on stereo keys. The library's flat-key `in_validation` (29 acids, 35
  amines) is a different key, so the numbers differ. Both are right.

Gates (`uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest`): ruff and mypy
clean; pytest 1,687 passed, 1 skipped.

**Interpretation.** Stage F is in place for both classes, with the same code path, and the label is never in
the process. The amide feature table changed its distance from 6 to 5, so every stage S number so far
belongs to the October table. They are not comparable with a rerun until S is redone.

Deferred to the stage S rerun, and required before it:
- The stage S scripts (`score_baselines.py`, `score_pu_scores.py`, `unlabeled.py`) and
  `scripts/counts/count_{pu,within_amine,baseline}_aucs.py` and `count_b2_vs_b3.py` still take a Chemlex
  `validation.parquet` path. They must use named benchmarks, or be pinned as October-only.
- S2a must record the feature table's digest, and S2b must require it to match, so that old d = 6 negatives
  cannot be mixed with new d = 5 features.
- Three model configs still say "distance 6" in comments. They are hashed into score rows, so I left them
  unchanged until the S rerun.

**Next.**
- The stage S prerequisites above, then the stage S rerun for both classes.
- The `scripts/benchmark.py` refactor (337 lines).
- The Chemlex licence version check.
- Update `count_u_probes.py` and `count_pipeline_control.py` to the U layout.

---

## 2026-11-30 — The amide library rebuilt with test-substrate refusal; the lost `.venv` on Reaction

**Context.** The BH library code (2026-11-27, commit 3a54c5c) also builds the amide library, with Chemlex
test substrates refused (ADR 047 item 2) and AIChemEco substrates flagged (`in_validation`). The old amide
library (2026-10-21: 529 acids, 538 amines) had no such rule. I moved it aside to
`derived/private/library/amide_coupling.pre-20261127/` on Reaction, then rebuilt it. I wanted to know what
the rule changes, and nothing else.

**Done.**
- Reaction job 462331 (2026-11-27, 3.5 min, committed code) ran three commands. Log:
  `~/pu_cross_class/scratch/bh_library_run_20261127/amide-462331.log`.
  1. `scripts/ingest.py aichemeco RAW ROOT` (into `derived/aichemeco`).
  2. `scripts/benchmark.py aichemeco ROOT RAW`.
  3. `scripts/library.py amide_coupling "Export Inventory Aktuell - Group.xlsx" ROOT --test chemlex --validation aichemeco`.
- **Validation read, 2026-11-27 (ADR 046 point 7). Reason: the library needs the AIChemEco keys.** The
  AIChemEco benchmark build on Reaction read the yield column to make the labels. This is an AIChemEco
  validation read on the cluster, by the benchmark stage only. No agent looked at outcomes.
- Compared old and new by `key_stereo`. Counted twice, independently.
  - By me: `scratch/amide_library_rebuild_20261130/lost.py`, run with `srun` on Reaction.
  - By Codex: `scratch/amide_library_check_20261130/codex/memo.md` and `count_amide.py` in the same folder.
    Codex also checked that the library report matches the parquet files.

**Result.** AIChemEco benchmark (job 462331, `scripts/benchmark.py aichemeco`). Same as the Mac dev run.

| quantity | value |
|---|---:|
| records | 47,015 |
| rejected | 0 |
| reactions | 46,212 |
| pairs | 632 |
| in-class pairs positive | 96.0 % |

Amide library (job 462331, `scripts/library.py amide_coupling ... --test chemlex --validation aichemeco`).

| quantity | acids | amines |
|---|---:|---:|
| containers | 765 | 653 |
| compounds | 495 | 521 |
| in_validation | 29 | 35 |
| also in literature P (family all) | 436 | 435 |

Containers in the export: 10,212. Rejected containers by reason (same command):

| reason | containers |
|---|---:|
| no_role | 7,204 |
| unparsable | 621 |
| no_smiles | 577 |
| both_roles | 150 |
| multiple_groups | 149 |
| test_substrate | 71 |
| neutralise_failed | 22 |

Label sha256 recorded in the report: Chemlex `3ad23646…d971`, AIChemEco `43ee2582…6673`.

Old against new by `key_stereo` (`lost.py`; Codex `count_amide.py`; the two agree):

| quantity | old | new |
|---|---:|---:|
| compounds | 1,067 | 1,016 |
| lost | | 51 (34 acids, 17 amines) |
| gained | | 0 |
| Chemlex overlap, role-matched | 51 / 1,067 | 0 / 1,016 |
| AIChemEco overlap | 65 / 1,067 | 64 / 1,016 |

- Every container of every lost compound is now rejected as `test_substrate`: 71 of 71 containers.
- Among the 1,016 kept compounds, 0 changed role and 0 changed `key_flat`.
- One lost compound was in both Chemlex and AIChemEco, hence 65 to 64. `in_validation` matches row by row.

**Incident.** On Reaction, `~/pu_cross_class/.venv` disappeared on 2026-11-29 at about 13:04. It was the only
change in that folder at that time. I did not remove it. No Claude or Codex session, on the Mac or on the
cluster, shows a command that did. `derived/` was untouched. I recreated it on 2026-11-30 with
`srun ... uv sync --frozen` from the same `uv.lock`. The versions match the library report: rdkit 2026.3.6,
pandas 2.3.3, pyarrow 25.0.1, reaction-utils 1.9.4. The cause is unknown. From now on I check that
`.venv/bin/python` exists before each cluster run.

The report's `git_commit` reads `2e28d437…-dirty`, because the cluster copy is synced with rsync and is not
a clean checkout. The `-dirty` provenance stamp is a known open item.

**Interpretation.** The only change to the amide frame is the ADR 047 item 2 refusal of Chemlex test
substrates: 51 compounds out, none in. Nothing else moved. The amide frame is now 495 acids by 521 amines,
and no Chemlex substrate is in it. The lost `.venv` did not touch any output. The cause stays open, so I do
not trust the folder silently.

**Next.**
- Stage F at full scale for both classes.
- Refactor `scripts/benchmark.py` (321 lines).
- Check the Chemlex licence version.
- Update `scripts/counts/count_u_probes.py` and `scripts/counts/count_pipeline_control.py` to the new U layout.

---

## 2026-11-27 — The BH library from the group inventory export (plate frame)

**Context.** Stage F needs the plate frame per class. Only the amide library existed (2026-10-21: 529 acids,
538 amines). It came from `Export Inventory Aktuell - Group.xlsx` (sha256
3e9d7bd12089d5486d748dab9af1e50b8e1370e11b5a23e6f6ba8455c4ccaad0, 10,212 containers). I first proposed the
export. Luka then chose the institute stockroom (`/mnt/datasets/stockroom/inventory_resolved_smiles.csv`,
5,670 rows) and I started counts on it. Later the same day he corrected himself to the group export. I stopped
the stockroom counts before they wrote anything; the folders `scratch/stockroom_library_counts_20261127/` are
empty.

**Done.**
- Counted before any code. Two independent counters, Claude (data-counter) and Codex, one brief:
  `scratch/inventory_library_counts_20261127/brief.md`. Memos:
  `scratch/inventory_library_counts_20261127/claude/memo.md` and
  `scratch/inventory_library_counts_20261127/codex/memo.md`. The two agree. Both reproduce the amide library
  exactly (529 acids, 538 amines).
- Process note. The Claude counter ran its scripts on the login node under `nice` after `srun` had waited
  over 15 minutes. That goes against the cluster rule (login node for reading and submitting only). I record it
  here as a deviation.
- Luka agreed on 2026-11-27 (points 1 to 5, option 2a):
  1. The class's own standardisation. `[H+]` carboxylates are refused with that reason; `bh-mol-v2` stays
     unchanged.
  2. One reactive site, by the one rule. It is now `single_site_role` / `role_of_counts` in
     `src/platepu/classify/groups.py`, used by `positives.build.group_fails` and by the library.
  3. Test substrates are refused (`test_substrate`, ADR 047 item 2).
  4. Validation substrates are flagged (`in_validation`), not refused.
  5. Overlap with P is counted only, not used to filter.

  The rule is in `docs/design/rebuild.md`, "Library, the plate frame". It also applies to the amide library
  (Chemlex substrates refused, AIChemEco flagged). The amide library is not rebuilt yet.
- A correction of mine. I had told Luka that about 270 / 290 compounds would remain. That was wrong. The
  library rule already equals the single-site rule, so it is 503 / 430 before test removal.
- Code, described only.
  - `library_table(inventory, rule, std, test_keys, validation_keys)` carries the class policy.
  - `scripts/library.py --test NAME --validation NAME`. The benchmark YAML must name this class and the
    right split. The label tables are read for `key_a_flat`, `key_b_flat` and `std_version` only. Empty,
    null or other-version keys stop the run. The report is built before any write and carries the label
    sha256.
  - `split: test` in `configs/benchmarks/chemlex.yml`, `split: validation` in
    `configs/benchmarks/aichemeco.yml`.
  - Tests were written first by chem-verifier.
- Reviews. pr-reviewer: no blocker. It warned that the label files could be swapped, that the report was
  written after the data, that the BH `std_version` was untested, and that groups could be counted twice.
  Codex found two blockers: swapped test and validation tables were accepted silently, and empty or null
  keys silently disabled the exclusion. All are fixed, each with a test. data-guardian: PASS.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest tests` gave
  1,663 passed, 1 skipped.
- Runs on Reaction.
  - **Validation read, 2026-11-27. Reason: the library needs the JACS.25 keys; only keys are used.**
    First JACS.25 labels on the cluster: `scripts/ingest.py jacs25 RAW ROOT`, then
    `scripts/benchmark.py jacs25 ROOT RAW` (job 462319).
  - Library: `scripts/library.py buchwald_hartwig "Export Inventory Aktuell - Group.xlsx" ROOT --test bh_hte --validation jacs25`
    (job 462330). Run 1 used the earlier flags (job 462319, moved to
    `derived/private/library/buchwald_hartwig.run1-20261127/`). The output is identical.

**Result.** Counts of the two counters (commands: the two memos above).

| path | electrophile containers | electrophile compounds | amine containers | amine compounds |
|---|---:|---:|---:|---:|
| amide `standardize()` | 700 | 576 | 660 | 533 |
| `bh-mol-v2` | 618 | 503 | 507 | 430 |

`bh-mol-v2` recovers 0 containers that the amide path refuses. It refuses 235 that the amide path accepts, all
`fragment_ambiguous`. The export writes acids as `C(=O)[O-].[H+]` (213 of the 235).

Overlap by flat key (same memos):

| set | electrophiles | amines |
|---|---:|---:|
| literature BH P | 233 | 228 |
| JnJ25 | 7 | 3 |
| JACS.25 | 11 | 0 |

JACS.25 labels (job 462319, `scripts/benchmark.py jacs25 ROOT RAW`):

| quantity | value |
|---|---:|
| reactions | 4,204 |
| scored | 3,036 |
| positive | 46.0 % |

Library (`scripts/library.py buchwald_hartwig ... --test bh_hte --validation jacs25`, job 462330, 14 s):

| quantity | electrophiles | amines |
|---|---:|---:|
| compounds | 496 | 427 |
| containers | 611 | 504 |
| in_validation | 10 | 0 |
| in P, per stereo compound | 229 | 231 |
| in P, distinct flat keys | 228 | 226 |

| rejected container reason | containers |
|---|---:|
| no_role | 5,326 |
| fragment_ambiguous | 2,226 |
| unparsable | 621 |
| no_smiles | 577 |
| multiple_groups | 243 |
| both_roles | 94 |
| test_substrate | 10 |

The containers add up: 10,212 = 1,115 usable + 9,097 rejected (same command). Of the 11 JACS.25 aryl halides,
one is also a JnJ25 substrate, so it is refused as `test_substrate` and 10 are flagged `in_validation`.

**Interpretation.** The BH frame is about 500 electrophiles by 430 amines. About half of the compounds are
already seen in literature P. No test substrate is in it. The `[H+]` carboxylates are refused with a
named reason (`fragment_ambiguous`), so the loss is visible in the report.

**Next.**
- Rebuild the amide library with the same code. Count the Chemlex and AIChemEco overlap first.
- Stage F at full scale for both classes.
- `scripts/benchmark.py` refactor (321 lines).
- Chemlex licence version check.

---

## 2026-11-27 — JACS.25 becomes the BH validation set; ADR 049; three validation reads

**Context.** ADR 046 makes JACS.25 the BH validation set. These are the `Merck 2025` rows of the pinned
bh-hte-ood CSV (v20260219, sha256 247473787c…a333), read through the JnJ25 adapter and label rule. ADR 046
also said that JACS.25 and JnJ25 share no substrate. That claim came from the 2026-11-24 count, which
compared SMILES strings. Before I build the validation labels I wanted the numbers by key.

**Done.**
- Counted from structure columns only. Two independent counters, Claude (data-counter) and Codex, one
  brief: `scratch/jacs25_counts_20261127/brief.md`. Memos: `scratch/jacs25_counts_20261127/claude/memo.md`
  and `scratch/jacs25_counts_20261127/codex/memo.md`. The two agree. Claude's reruns:
  `uv run python scratch/jacs25_counts_20261127/claude/count_jacs25_abc.py`, `count_jacs25_extra.py` in the
  same folder, and on Reaction `count_jacs25_d.py`. Codex's numbers are in its memo.
- Luka agreed on 2026-11-27 (points 1 to 4, option 2a): one adapter for both sets, with `split` set per
  set; rows that share a JnJ25 substrate are flagged and not scored; the 740 rows outside the single-site
  rule are kept and not scored. ADR 049 is written. It supersedes ADR 046 in part, only the claim that no
  substrate is shared. The rule is in `docs/design/rebuild.md`, "JACS.25 of bh-hte-ood, the BH validation
  set".
- Code, described only.
  - `src/platepu/ingest/bh_hte.py` reads a named set (`bh_hte` is JNJ HTE 2024, `jacs25` is Merck 2025)
    and parses only the lines of that set: a first pass reads the Source column only, then `skiprows`.
  - `scripts/ingest.py` has the adapter `jacs25`.
  - `scripts/benchmark.py` binds `split` per set in the code (bh_hte is test, jacs25 is validation; a YAML
    that disagrees stops the stage). `shares_test_substrate` compares flat InChIKey per role against the
    JnJ25 structure of the same pinned bytes; no JnJ25 label is read. A `scored` column (in class,
    single-site, not shared) is written once. The report and the printed line carry the left-out count.
  - `configs/benchmarks/jacs25.yml` is new; `bh_hte.yml` gets `split: test`.
  - Tests were written first by chem-verifier.
- Reviews. pr-reviewer: no blocker. It warned that the scored rule could be duplicated (now the one
  `scored` column), stale docstrings, and one test that was too loose. Codex: its first attempt failed with
  an API 400 and was re-run. It found two blockers, both fixed. The label reader parsed the `labels` column
  of every source before filtering; it now never parses it. A config could set jacs25 to `split: test` and
  skip ADR 049; this is now refused. It also found an empty scored set that crashed on NaN (now null / n/a)
  and a console line without the left-out count (added). data-guardian: PASS.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest tests` gave
  1,624 passed, 1 skipped.
- **Validation reads 1 to 3 (ADR 046 point 7), 2026-11-27. Reason: building and checking the labels.**
  `uv run python scripts/ingest.py jacs25 RAW ROOT`, then `uv run python scripts/benchmark.py jacs25 ROOT RAW`.
  Three times. ROOT was `Datasets/dev/jacs25_20261127`; `_run2` after I added the scored column; `_run3`
  after the Codex fixes. The labels were identical each time.
- Regression. I rebuilt the JnJ25 labels with the new reader into
  `Datasets/dev/bh_hte_regression_20261127_run2`. They are identical to the committed stage 7b run in
  `Datasets/dev/stage7b_bh_hte_20261127`. Its report and printed line stay structure-only. The
  comparison was a table-equality check (`DataFrame.equals`) that printed only True or False; no
  JnJ25 label value was looked at.

**Result.** Structure counts (commands: the two memos and the three count scripts above).

| quantity | value |
|---|---:|
| rows | 4,204 |
| pairs | 4,204 |
| aryl halides | 357 |
| amines | 348 |
| condition sets | 1 |
| missing values | 0 |
| standardisation failures (bh-mol-v2) | 0 |
| rows out of class | 0 |
| repeated reactions | 0 |
| rows failing the single-site rule | 740 (17.6 %) |

The index is a unique integer. The 740 rows are all on the aryl side.

Overlap on InChIKey (same memos):

| compared with | level | count |
|---|---|---:|
| JnJ25 aryl halides (of 357) | molecule | 12 |
| rows of those 12 aryl halides | row | 436 |
| JnJ25 amines | molecule | 0 |
| JnJ25 pairs | pair | 0 |
| literature BH P aryl halides | molecule | 35 |
| literature BH P amines | molecule | 21 (25 flat) |
| literature BH P pairs | pair | 1 |

The 1 pair shared with literature P is reported, not removed.

Label read (validation reads 1 to 3, command above):

| quantity | value |
|---|---:|
| reactions | 4,204 |
| outside single-site | 740 |
| sharing a JnJ25 substrate | 436 |
| scored | 3,036 |
| positive among scored | 0.4595 (46.0 %) |

JnJ25 labels, new reader against stage 7b: identical (regression run above).

**Interpretation.** The ADR 046 overlap claim was a string comparison. By key, 12 of 357 aryl halides are
JnJ25 substrates, so ADR 049 corrects it. I flag those rows and do not score them. JACS.25 is a usable
validation set. It has one condition, so the pair label is the measurement, and 46 % positive leaves
room both ways. Identity by key, never by string, applies to evaluation overlaps too. I should have
counted by key on 2026-11-24.

**Next.**
- `scripts/benchmark.py` is now 321 lines, over the 300 I aim for. I split it in a separate refactor
  commit.
- The Chemlex licence version is still unchecked (CC BY-NC or CC BY-NC-ND).
- Build the BH library from the stockroom (bh-mol-v2).
- Stage F at full scale for both classes, with AIChemEco and JACS.25 as validation inputs.

---

## 2026-11-27 — AIChemEco becomes the amide validation set; two validation reads

**Context.** Stage F at full scale needs a validation set per class (ADR 046: amide AIChemEco, BH JACS.25).
I first thought only about 3,000 AIChemEco wells were public. Luka pointed me to the TACIT README
(github.com/GloriusGroup/tacit). It names `data/all_HTE_with_condition.csv` of
github.com/aichemeco/amide_coupling at commit fa29d55. Two more things from that README. `tacit.pt` is on
Zenodo, doi:10.5281/zenodo.23669984; this closes the open item of asking the TACIT authors for it. And
TACIT lists Chemlex (Zenodo, November 2025 version) as CC BY-NC 4.0, while CLAUDE.md says CC BY-NC-ND 4.0.
I have not checked which version we hold.

**Done.**
- Downloaded two files at commit fa29d551e732c22186a158b536d0579cf40cc03a into `Datasets/raw/AIChemEco/`,
  with a `SHA256SUMS` file. Copied to Reaction, hashes verified there.

| file | sha256 |
|---|---|
| `all_HTE_with_condition.csv` | 5085e1ae50ee26173bd170a4b10a99c4e3101a46b706d115e425aff17c091b41 |
| `HTE Data-Substrate and Products.xlsx` | c09d0ed7e32d054d65c147a20372d295fd99467e5c513b0f14d16e0ca13494b1 |

- Licence. The repository `LICENSE.md` covers code only (OpenNMT MIT, rxnmapper BSD) and says nothing about
  data. TACIT lists the data as MIT. We publish no row.
- **Validation read 1 (ADR 046 point 7), 2026-11-27. Reason: checking the download.** I printed the head of
  the file. So I saw one whole row, its yield (0.43) and the authors' model prediction, before the Chemlex
  overlap count that ADR 046 point 5 puts before any read. This was a mistake. I record it here.
- Counts, from structure columns only. Two independent counters, Claude (data-counter) and Codex, one brief:
  `scratch/aichemeco_counts_20261127/brief.md`. Codex memo: `scratch/aichemeco_counts_20261127/codex/memo.md`.
  Claude's numbers are in its reply. Codex's first attempt failed with an API error and was re-run.
- Luka agreed on 2026-11-27: AIChemEco is the amide validation set. The adapter rule is in
  `docs/design/rebuild.md`, "AIChemEco, the amide validation set", points 1 to 6. Label option a: a
  reaction is positive when any well reaches 20 % yield; a pair is positive when any of its reactions is.
- Code, described only. `src/platepu/ingest/aichemeco.py` (`read_aichemeco`, `condition_ids`; `usecols`
  leaves out yield_clf, y_pred, text, train_or_test, archive, name0). New `yield_kind` value `hte_yield` in
  `src/platepu/ingest/record.py`. The adapter is wired into `scripts/ingest.py`. `any_well_labels` in
  `src/platepu/benchmarks/measurements.py`. An `any_well` branch and `validation_summary` in
  `scripts/benchmark.py`. Config `configs/benchmarks/aichemeco.yml`. Tests were written first by
  chem-verifier.
- Two independent reviews. Codex found a blocker: the record check compared structures, not yields, while
  the labels come from stage-1 yields. Fixed. `check_records` now compares `yield_pct` and `yield_kind`, and
  the new test fails on the old check. pr-reviewer found that a reaction could mix in-class and
  out-of-class wells without a message (it now stops), and an untested idx branch (now tested).
  data-guardian: PASS.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest tests`
  gave 1,601 passed, 1 skipped.
- **Validation read 2, 2026-11-27. Reason: checking whether the agreed label is usable.**
  `uv run python scripts/ingest.py aichemeco RAW ROOT`, then `uv run python scripts/benchmark.py aichemeco ROOT RAW`.
  ROOT is `Datasets/dev/aichemeco_20261127`; the rerun in `_run2` gave identical labels after the review
  fixes. 38 s on the Mac.
- Dead end: I could not check how AIChemEco measured its yields. The RSC pages refused the download (403 and
  404). So `yield_kind` is `hte_yield` with that caveat.

**Result.** Counts (commands: the two scratch memos above).

| quantity | value |
|---|---:|
| wells | 47,015 |
| acids (`sub_2_smiles`) | 66 |
| amines (`sub_1_smiles`) | 70 |
| pairs | 632 |
| condition_id | 96 |
| ID quadruples | 95 |
| standardisation failures | 0 |
| amines outside the class role | 5 |
| pairs / wells of those 5 | 51 / 3,409 |
| pairs on both sides of `train_or_test` | 626 of 632 |

Wells, acids, amines and pairs equal what TACIT reports. IDs 9 and 75 have the same reagents, which gives
95 quadruples. One condition_SMILES is malformed; this explains TACIT's 94. The five amines are
N,O-dimethylhydroxylamine and four primary sulfonamides.

Overlap on InChIKey (same memos):

| compared with | level | stereo | flat |
|---|---|---:|---:|
| Chemlex acids (of 66) | molecule | 3 | 4 |
| Chemlex amines (of 70) | molecule | 0 | 1 |
| Chemlex pairs (of 632) | pair | 0 | 0 |
| literature P pairs (of 632) | pair | 10 | 12 |

The 10 and 12 pairs shared with literature P are reported, not removed.

Label read (validation read 2, command above):

| quantity | value |
|---|---:|
| rows | 47,015 |
| rows in class | 43,606 |
| reactions | 46,212 |
| pairs | 632 |
| conditions | 95 |
| reactions with replicate wells | 797 |
| positive share of in-class reactions | 60.2 % |
| positive share of in-class pairs | 96.0 % |

TACIT gives 60 % for reactions.

**Interpretation.** With 95 conditions almost every pair works somewhere, so the pair label barely separates
pairs. At well level the conditions dominate; TACIT's baselines are 0.47 to 0.51. Luka agreed on 2026-11-27
that the primary measure is the ROC-AUC of the pair score within each condition, averaged over conditions.
The pair-level and well-level ROC-AUC are reported beside it (`docs/design/rebuild.md`, AIChemEco point 7).
The stage 7b table is unchanged. Both reads above are recorded because each looked at yields or labels
of the validation set.

**Next.**
- BH validation JACS.25 (Merck 2025 rows of bh-hte-ood) through the `bh_hte` adapter.
- BH library from the stockroom (bh-mol-v2).
- Stage F at full scale.
- Check the Chemlex licence version we hold (CC BY-NC or CC BY-NC-ND).

---

## 2026-11-27 — Stage U at full scale: eight draws per class, ADR 048

**Context.** I built and verified stage U on ORDerly alone (28,158 amide pairs). P is now much larger:
amide 133,006 and BH 18,385 pairs. ADR 047 adds 8 draws (item 3), size matching (item 8) and the BH
single-site rule (item 4, applied in P). Counts first: two independent counters, Claude (data-counter)
and Codex, from one brief, `scratch/stage_u_counts_20261127/brief.md`. Memos in
`scratch/stage_u_counts_20261127/{claude,codex}/memo.md`, reconciled in
`scratch/stage_u_counts_20261127/reconcile.md`. I agreed the rule on 2026-11-27 (points 1 to 7; point 4,
option a: size match is reported, not gated). It is written in `docs/design/modeling.md`, section "Stage U
at full scale (agreed with Luka 2026-11-27)". ADR 048 "Size matching of U is reported, not gated"
supersedes ADR 047 item 8 in part.

**Done.**
- `heavy_atom_count` now lives in `src/platepu/standardise/molecule.py`. Stage F and `substrate_sizes` in
  `src/platepu/positives/unlabeled.py` both call it. Stage U no longer reads the stage F table, which
  holds library and validation rows too.
- New config key `draws` (integer, at least 1). `draws: 8` in both `configs/models/unlabeled_*.yml`.
- `scripts/unlabeled_literature.py`: draw i uses seed + i. Every draw passes the gate (ADR 017) before
  anything is written. An empty draw stops the stage. Role names come from the class YAML
  (`acid`/`amine`, `electrophile`/`amine`). Per draw it reports size diagnostics (size TV per role, size
  Pearson in P and in U), report-only. Output is
  `<root>/unlabeled/<class>/<stem>/draw-<i>.parquet` plus `.rejected.parquet`, written into
  `<stem>.incomplete/` and then renamed; the report is written last. The script refuses to run if any
  output of either layout exists.
- Tests first by chem-verifier. Then two independent reviews, pr-reviewer and Codex. Reconciled findings:
  stale outputs could be read silently (both); an interrupted rerun could mix generations; an empty draw
  could pass the gate on NaN; NaN Pearson; non-integer `draws`; one test did not exercise its case; stale
  docstrings. All fixed.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest tests`
  gave 1,559 passed, 1 skipped.
- Run on Reaction, from `~/pu_cross_class`, one job per class (`sbatch -c 4`):
  `OMP_NUM_THREADS=4 PYTHONPATH=src:scripts .venv/bin/python scripts/unlabeled_literature.py <class> <derived root> --config configs/models/unlabeled_literature_k10.yml`
- I moved the old ORDerly-only U aside, nothing deleted:
  `derived/unlabeled/amide_coupling.orderly-20261029`. Run 1 (jobs 461990, 461991, code before the review
  fixes) is in `<class>.run1-20261127`. Run 2 (jobs 462035, 462036, final code) is byte-identical to run 1
  in all 8 draws and in the rejects, for both classes.
- Run time and memory, amide 12 min 16 s, 1.65 GB max RSS; BH 52 s, 0.47 GB.

**Result.** All numbers come from the stage reports of jobs 462035 and 462036 (command above). Ranges are
over the 8 draws.

P:

| class | roles | distinct in P | in one pair only |
|---|---|---:|---:|
| amide | acids | 51,059 | 35,984 |
| amide | amines | 45,100 | 32,082 |
| BH | electrophiles | 8,987 | 6,764 |
| BH | amines | 6,631 | 4,694 |

U:

| quantity | amide | BH |
|---|---:|---:|
| U pairs, all draws | 9,850,615 | 1,298,532 |
| U pairs per draw | 1,230,999 to 1,231,662 | 162,108 to 162,491 |
| requested per draw | 1,330,060 | 183,850 |
| kept per draw | 1,292,762 to 1,293,183 | 174,918 to 175,131 |
| rejected per draw | 36,877 to 37,298 | 8,719 to 8,932 |

Gate and size diagnostics (role 1 / role 2: acid/amine, electrophile/amine):

| quantity | amide | BH |
|---|---|---|
| rank-AUC | 0.5066 to 0.5068 / 0.5101 to 0.5105 | 0.5090 to 0.5103 / 0.5156 to 0.5174 |
| TV / null (gate 2.0) | 0.788 to 0.795 / 0.850 to 0.859 | 0.811 to 0.821 / 0.904 to 0.932 |
| size TV | 0.0051 to 0.0056 / 0.0141 to 0.0148 | 0.0155 to 0.0167 / 0.0198 to 0.0210 |
| size Pearson, P | −0.137 | −0.041 |
| size Pearson, U | −0.133 to −0.134 | −0.058 to −0.059 |

Seed-0 numbers equal the Codex counter's to the last digit (memo `scratch/stage_u_counts_20261127/codex/memo.md`).

Grid images, 20 drawn pairs per class (draw 0), in `scratch/stage_u_run_20261127/grid/`. I looked at them.
Every acid has a COOH. Every amine has a free N–H that is not an amide or a carbamate. Every BH
electrophile has one aryl halide. The pairs are plausible unreported literature pairs. No nonsense.

**Interpretation.** The sampler holds at full scale. Every draw is far under the gate. The size shift that
remains comes from subtracting the known pairs. I report it (ADR 048) and do not gate on it. The guard is
the size-only baseline of ADR 047 item 9. The 8 draws barely overlap (Jaccard 0.03 amide, 0.05 BH). That
is why ADR 047 averages over 8.

**Next.**
- Not done: `scripts/counts/count_u_probes.py` and `scripts/counts/count_pipeline_control.py` still read the
  old single-file layout. They now fail loudly. I move the joint size probe to Codex's design (distinct
  pairs weighted by `n_draws`, folds by pair) as a separate step.
- The report `git_commit` on the cluster tree is still `2e28d43…-dirty`.
- Then stage F (features) at full scale, then S2.

---

## 2026-11-27 — Stages 3 to 7a re-run with the missing ORDerly reactions

**Context.** While checking stage 7a I found that 110,532 of ORDerly's 625,539 distinct reactions
(`rsmi_hash`) were never in stage 3. 515,007 were. All 110,532 have mappings in the cluster cache. No
decision to exclude ORDerly was ever recorded, so this was an omission. I agreed to re-run stages 3 to 7a
(option A).

**Done.** On Reaction, from `~/pu_cross_class`, with `.venv/bin/python`, `PYTHONPATH=src:scripts` and
`--paths configs/paths/cluster.yml`:
- I moved the old outputs aside, nothing deleted: `derived/reactions.pre-orderly-20261127/` and
  `derived/positives/<class>.pre-orderly-20261127/`.
- Stage 3: `scripts/mapped.py --reactions uspto_grants uspto_applications choriso journals pistachio orderly --paths configs/paths/cluster.yml`.
- Then one SLURM chain with `afterok`: clean array (108 parts, `%32`), `clean --check`, classify array,
  `--check`, standardise array, `--check`, then positives for amide (Chemlex labels) and for BH
  (`bh_hte` labels). Jobs 461243 to 461250, all COMPLETED.
- Logs on Reaction: `scratch/stage7a_run_20261127/{amide,bh}_orderly-<job>.log`.
- Independent check: Codex (gpt-6.2-sol) recounted with its own scripts from stage 6, `2_rsmi` and
  `1_records`. Memo on Reaction: `~/pu_cross_class/scratch/stage7a_counts_20261127_orderly/codex/memo.md`.

**Result.** Numbers come from the stage reports of the jobs above and from the Codex recount.

| step | before | after |
|---|---:|---:|
| stage 3 mapped | 10,666,500 | 10,777,017 |
| stage 4 rows out | 10,548,989 | 10,659,496 |
| stage 4 no_product | 108,251 | 108,261 |
| stage 5 amide | 535,219 | 538,130 |
| stage 5 BH | 307,465 | 310,266 |
| stage 6 amide | 534,820 | 537,731 |
| stage 6 BH | 304,876 | 307,677 |
| stage 7a joined records, amide | 1,731,299 | 1,734,208 |
| stage 7a joined records, BH | 1,016,593 | 1,019,394 |
| P records, amide | 507,221 | 507,928 |
| P records, BH | 57,821 | 57,854 |
| P pairs, family `all`, amide | 133,005 | 133,006 |
| P pairs, family `all`, BH | 18,385 | 18,385 |
| P pairs, HATU_DIPEA_DMF, amide | 19,678 | 19,678 |
| known pairs, amide | 401,390 | 401,408 |
| known pairs, BH | 213,619 | 213,620 |

Also in the reports: stage 3 failed 10,957 (12 of the 110,532 were not added, they were among the
earlier failures); stage 4 no_reactant 7,648 and no_cgr 1,612; stage 6 rejects 2,988.

`reported_per_label`, positive / unlabeled / negative:

| class | before | after |
|---|---|---|
| amide | 133,005 / 258,947 / 9,438 | 133,006 / 258,968 / 9,434 |
| BH | 18,385 / 193,346 / 1,888 | 18,385 / 193,347 / 1,888 |

P pairs against the old run: amide +1 added, 0 lost; BH 0 added, 0 lost.

Leakage is unchanged: amide vs Chemlex 158 / 49 / 3,305 / 1, BH vs JnJ25 13 / 4 / 233 / 0.

The one new amide pair is Boc-glycine (VRPJIFMKZZEXLR-UHFFFAOYSA-N) + ethyl
3-(quinolin-3-yl)alaninate (KVIWDMQIWAIWBV-LBPRGKRZSA-N), record `orderly:334074`, yield 90.9 %, year
1989. Before, it was a negative pair (8 records below 20 %). Now it is positive with `n_below_min` 8.

`n_reports` on pairs present in both runs: +706 (family `all`) and +24 (HATU_DIPEA_DMF, the same records
counted again), so +730. With the 1 record of the new pair this matches the +707 P records. My first quick
diff said +781. I had joined old and new without `family`, which cross-joined the two family rows. Codex's
recount caught it. Codex got the same 133,006 / 507,928 and 18,385 / 57,854, 0 pairs only in either set,
and the same added and lost pairs.

Provenance caveat: the report `git_commit` is still `2e28d43…-dirty` (cluster tree), as in the earlier runs.

**Interpretation.** ORDerly is extracted from USPTO, so its missing reactions were almost all present
already through the USPTO sources. They add reports to existing pairs and almost no new pairs (1 in
amide, 0 in BH). The stage 7a and 7b conclusions stand.

**Next.** Stage U on the new positives and known pairs.

---

## 2026-11-27 — Stage 7b: benchmark labels for Chemlex and JnJ25 of bh-hte-ood

**Context.** The leakage counts of stage 7a (entry below) need the real benchmark key tables. Neither
existed on Reaction. The BH numbers in the entry below are marked provisional because of that. Stage 7b
builds them: `docs/design/rebuild.md`, "Stage 7b" and "JnJ25 of bh-hte-ood (agreed with Luka
2026-11-27, ADR 041)". I agreed the whole JnJ25 rule today: JnJ rows only; the authors' `labels`
column; roles from columns, with the class's own substrate policy (bh-mol-v2); no mapping; one row per
reaction, nothing combined, nothing dropped; the report shows structure only; the dihalide stays in the
test and is counted.

**Done.**
- Chemlex: I re-ran the existing chain on the full file. `Datasets/derived` on the Mac is frozen
  read-only (ADR 032) and its cache has no Chemlex mappings (they are in `derived_samples/cache`). So I
  used a new dev root, `~/University/Phd/Dataset/Datasets/dev/stage7b_chemlex_20261127`, paths file
  `scratch/stage7b_chemlex_20261127/paths.yml`.
  `uv run python scripts/ingest.py chemlex RAW ROOT`, then `rsmi.py chemlex ROOT`,
  `mapped.py chemlex --paths …`, `clean.py chemlex ROOT`, `classify.py chemlex ROOT`,
  `benchmark.py chemlex ROOT RAW`.
- JnJ25 code, as described, not pasted:
  - New `src/platepu/ingest/bh_hte.py` (`read_bh_hte`, `authors_labels`). All columns are read as text,
    the source filter comes first, only structure columns are read.
  - `measurements()` standardises through the class's `substrate_policy`. Chemlex is unchanged: the
    labels key digest is identical before and after.
  - `authors_reaction_labels`: exact record-id coverage, no in-class filter, a duplicate reaction stops
    the run.
  - `scripts/benchmark.py`, authors path: the bytes are read once, sha256 checked, labels and a rebuild
    of the records are parsed from those bytes, and `1_records` must equal the rebuild. The report and
    the print are structure-only.
  - `configs/benchmarks/bh_hte.yml` pins `raw_sha256` (ADR 041, point 4) and has
    `label_source: authors`. `chemlex.yml` gets `label_source: conversions`.
  - `positives.build.group_fails` is public now, so stage 7b counts with the same rule stage 7a filters
    with.
- JnJ25 run on the Mac, root `~/University/Phd/Dataset/Datasets/dev/stage7b_bh_hte_20261127`:
  `uv run python scripts/ingest.py bh_hte ~/University/Phd/Dataset/Datasets/raw/bh-hte-ood/BH_HTE_Curated_Dataset_v20260219.csv ROOT`
  then `uv run python scripts/benchmark.py bh_hte ROOT RAW`.
- Two reviews, `pr-reviewer` and Codex, independent. Codex, two blockers, both fixed with tests:
  - Rows of other sources were parsed before the source filter, so a non-JnJ value could change the
    dtype of a JnJ label.
  - The in-class filter and the left join could publish fewer than all JnJ25 rows without a message.

  `pr-reviewer`: READY, with three points, fixed: the sha pinned the labels but not the records they
  join to; a third copy of the single-site rule; two config keys for one fact.
- `data-guardian`: PASS.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest tests`.
- Labels tables copied to Reaction, never committed: `derived/private/benchmarks/{chemlex,bh_hte}/`.
- Leakage re-run, stage 7a on Reaction, one job per class:
  `scripts/positives.py <class> ~/University/Phd/Dataset/Datasets/derived --sources … --benchmark-labels derived/private/benchmarks/<chemlex|bh_hte>/labels.parquet`

**Result.**

Gates (`uv run pytest tests`):

| | n |
|---|---|
| passed | 1,510 |
| skipped | 1 |

Chemlex (`benchmark.py chemlex ROOT RAW`, report in the dev root). Reproduces the 2026-10-09 numbers:

| | n |
|---|---|
| rows | 11,669 |
| rows_in_class | 9,383 |
| reactions | 8,883 |
| labelled | 8,735 |
| both_unseen, test | 1,942 |
| split_conflicts | 4 |

| status | n |
|---|---|
| single | 8,398 |
| inconsistent | 148 |
| all_zero | 191 |
| all_above_min | 146 |

The labels key digest is the same before and after the `measurements()` change: 8,883 rows, `67df4c29…`.
The report shows outside-test shares only, as designed; I do not quote them.

JnJ25 (`benchmark.py bh_hte ROOT RAW`):

| | n |
|---|---|
| rows | 11,328 |
| rows_in_class | 11,328 |
| reactions | 11,328 |
| pairs | 888 |
| reactions_outside_single_site | 272 |

Of the 272: Cl+Br aryl halide 80 rows; an aryl bromide that also carries two N–H amines 192 rows.

| conditions per pair | pairs |
|---|---|
| 4 | 288 |
| 5 | 192 |
| 8 | 96 |
| 16 | 276 |
| 32 | 24 |
| 192 | 10 |
| 672 | 2 |

This equals the 2026-11-18 structure count. The key digest is identical before and after the review
fixes: `8876b466…`.

Leakage against the real tables, stage 7a re-run, reported and never removed (ADR 010):

| class, against | leak_substrates_a | leak_substrates_b | leak_pairs_one_side | leak_pairs_both_sides |
|---|---|---|---|---|
| amide, Chemlex (all labelled, both sides) | 158 | 49 | 3,305 | 1 |
| BH, JnJ25 | 13 | 4 | 233 | 0 |

Amide P is unchanged at 133,005 (`positives.report.json`).

**Interpretation.** The BH leakage against the real JnJ25 table equals the provisional
structure-only table. The caveat in the stage-7a entry below is resolved; I did not edit that entry.
Chemlex is reproduced, so the changed `measurements()` did not move it. The 272 JnJ25 reactions
outside the single-site rule stay in the test and are counted, as agreed. One amide pair has both
substrates in Chemlex; it stays and is reported.

**Next.**
- Commit on my word.
- Stage U (unlabeled) on the new positives and known pairs.
- Open question: ORDerly is not mapped in stage 3. Decide before stage U.

---

## 2026-11-27 — Stage 7a (positives) at full scale, amide coupling and Buchwald-Hartwig

**Context.** Stage 7a still read the old ORDerly-only table. It had to move to the ADR 043 layout
(stage 6 per `rsmi_hash`, 107 parts) and to the rule I agreed today, written in
`docs/design/rebuild.md`, "Stage 7a at full scale". On 2026-11-24 two independent counters (Claude
`data-counter` and Codex) counted both classes step by step. They were identical at every step:
`scratch/stage7a_counts_20261124/reconcile.md`.

**Done.**
- Rule decisions, today:
  - A pair is positive when at least one record passes. `n_below_min` is kept.
  - No `n_reactants == 2` filter. It changes no count.
  - DOI removal by `source_document` of the eight bh-hte-ood papers. None of the 8 DOIs is among the
    35,318 SI-gma DOIs, so it removes nothing today.
  - JnJ25 overlap is reported, never removed (ADR 010, same as the Chemlex rule). I first
    recommended removing it. That was wrong against the documented rule; I corrected it.
  - Known pairs for U are every stage-6 pair of the class (option b). Option a (step-2 pairs plus
    product salts) gives fewer pairs, see Result.
  - BH `single_reactive_group` is true (ADR 047, item 4).
- Code, as described, not pasted:
  - `src/platepu/positives/build.py` rebuilt. Reasons are computed once. Reject order:
    `excluded_doi`, `dynamic_bonds`, `n_products`, `graph_not_confirmed`, `unreadable_reagents`,
    `no_required_element`, `excluded_element`, `multiple_groups`, `yield_out_of_range`,
    `below_min_yield`, `no_yield`. The element rule reads `reagent_elements`. Pair sizes are counted.
  - New `src/platepu/positives/config.py` (`PositivesConfig`, `excluded_dois`) and
    `src/platepu/positives/leakage.py` (`count_leakage`).
  - `scripts/positives.py` joins `reactions/6_standardised` parts to each source's `2_rsmi` and
    `1_records`. It stops on a stage-3 source that is missing, on a stage-6 hash without records, and
    on a `2_rsmi` record without a `1_records` row.
  - `configs/classes/buchwald_hartwig.yml`: `single_reactive_group: true` and `excluded_dois`.
  - `scripts/counts/golden_digest.py` and `tests/test_golden_digest.py` moved to the literature
    layout for stages 3 to 6.
- Two reviews, `pr-reviewer` and Codex, independent. Fixed:
  - `excluded_doi` was checked last, so a record from a test paper at 5 % yield could make its pair
    a known negative. It is checked first now. Same-day edit to the `rebuild.md` text, no count
    changes.
  - A `2_rsmi` record missing from `1_records` was dropped silently by an inner merge. It stops now.
  - Source roster check; crashes on an empty source and on a nullable `graph_status`.
  - The report counted match rows, not distinct records and pairs.
  - Reasons were recomputed six times. Module size: `build.py` is 280 lines after the split.
- `data-guardian`: PASS.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest tests`.
- Full run on Reaction, one job per class:
  `PYTHONPATH=src:scripts .venv/bin/python scripts/positives.py <class> ~/University/Phd/Dataset/Datasets/derived --sources orderly uspto_grants uspto_applications choriso journals pistachio --benchmark-labels <file>`
  Jobs 461150 (amide, 2:15, 3.6 GB) and 461151 (BH, 1:20, 3.2 GB). Reports:
  `derived/positives/<class>/positives.report.json`. The old ORDerly-only amide output is now
  `derived/positives/amide_coupling.pre-stage7a-20261127`.

**Result.**

Gates (`uv run pytest tests`):

| | n |
|---|---:|
| passed | 1,477 |
| skipped | 1 |

Positives, from `derived/positives/<class>/positives.report.json` (full run above):

| | amide | BH |
|---|---:|---:|
| stage-6 rows | 534,820 | 304,876 |
| rows in | 1,738,477 | 1,023,895 |
| records in | 1,731,299 | 1,016,593 |
| P records | 507,221 | 57,821 |
| P pairs | 133,005 | 18,385 |
| reported positive | 133,005 | 18,385 |
| reported negative | 9,438 | 1,888 |
| reported unlabeled | 258,947 | 193,346 |
| known pairs (sum) | 401,390 | 213,619 |
| substrates removed, group a | 13,047 | 5,310 |
| substrates removed, group b | 12,144 | 2,220 |
| DOI-removed | 0 | 0 |

Pairs by minimum yield, same report:

| min yield | amide | BH |
|---|---:|---:|
| 0 | 246,690 | 34,236 |
| 10 | 142,599 | 20,233 |
| 20 | 133,005 | 18,385 |

- Amide pairs with `HATU_DIPEA_DMF`: 19,678 (same report).
- Pair comparison, on Reaction from `~/pu_cross_class`:
  `srun -p CPU_Express -c 2 --mem=8G -t 00:10:00 .venv/bin/python scratch/stage7a_run_20261127/compare_pairs.py`

| | amide | BH |
|---|---:|---:|
| P pairs, source | 133,005 | 18,385 |
| P pairs, Codex counter | 133,005 | 18,385 |
| only in source | 0 | 0 |
| only in counter | 0 | 0 |
| known pairs, option a (step 2 + product salts) | 323,542 | 181,484 |
| known pairs, option b (every stage-6 pair) | 401,390 | 213,619 |

  Codex's memo has 181,418 for BH option a, with a slightly different salt definition. The figure
  above is from this script.
- Against the scratch anchors. Claude reducer:
  `PYTHONPATH=src:scripts .venv/bin/python scratch/stage7a_counts_20261124/claude/e_anchor.py`
  (writes `claude/out/anchor_parity.json`). Codex reducer:
  `scratch/stage7a_counts_20261124/codex/run.sh audit` (writes `codex/audit.json` and
  `anchor-missing-*.parquet`; full command in `codex/memo.md`, "Reproduction"). Both agree.

| anchor pairs missing from P | BH | amide |
|---|---:|---:|
| anchor | 27,707 | 148,989 |
| kept | 18,374 | 121,607 |
| site gate | 8,151 | 23,333 |
| not in stage 6 | 396 | 1,967 |
| ndb / product | 404 | 1,830 |
| elements | 200 | 0 |
| graph | 113 | 0 |
| yield | 69 | 252 |

- Predictions against the measurement:

| | predicted | measured |
|---|---:|---:|
| BH P pairs (ADR 047) | 18,028 | 18,385 |
| amide P2 | 133,004 | 133,005 |

- BH leakage against JnJ25 (888 structure-only flat pairs from
  `scratch/stage7a_counts_20261124/codex/jnj.json`), same run:

| | n |
|---|---:|
| substrates, group a | 13 |
| substrates, group b | 4 |
| pairs, one side | 233 (stereo pairs) |
| pairs, both sides | 0 |

**Interpretation.**
- The BH count is 357 higher than ADR 047 predicted. Stage 6 now runs `bh-mol-v2` (ADR 045), which
  reads salts, so more products pass. The amide prediction was 133,778 − 774 = 133,004. In the full join the
  formed-bond gate removes 773 of the 133,778 proxy pairs, not 774 (`codex/memo.md`, "Proxy anchor
  bridges": 133,778 → 133,005). The pair-level graph status now comes from the per-(reaction, class)
  stage-5 status joined to every record, so one pair differs from the earlier per-pair proxy count.
- Both counters and the code agree on the P set, so I trust the rule as implemented. The numbers are
  only as good as the stage-6 table beneath them.
- No BH test pair is in P on both sides. The 233 one-side pairs are stereo pairs; I report them and
  do not remove them.
- `reactions/3_mapped.report.json` lists five mapped sources (`uspto_grants`, `uspto_applications`,
  `choriso`, `journals`, `pistachio`), not ORDerly. ORDerly records join only through reactions
  they share with those sources. I have not yet looked at how many ORDerly rows this costs.
- Provisional, do not cite:
  - Amide leakage against Chemlex is not measured. There is no full Chemlex label table on Reaction.
    The placeholder benchmark was used and its zeros mean nothing.
  - The BH benchmark table was built from a counter's scratch file. The real one comes with
    work-plan step 10 (bh-hte-ood adapter).
  - The report's `git_commit` reads `2e28d43…-dirty`, because the code is rsynced to the cluster
    checkout.

**Next.**
- Commit on my word, in one-topic commits.
- Stage 7b: Chemlex full labels and the bh-hte-ood adapter (step 10), then re-run the leakage count
  with the real benchmark keys.
- Then stage U.

## 2026-11-24 — Unlabeled-space counts, ADRs 045–047, amide formed-bond check, stage 6 on all 842,684 rows

**Context.** Stage 6 was designed for a corpus in which no row fails standardisation. That was
measured on ORDerly and Chemlex only. Before running it on `reactions/5_classified`, I wanted three
things settled: how the unlabeled space is built (asked 2026-11-23), whether the amide class gets a
product check like BH has, and what happens to BH products written as salts. Two agents (Claude,
Codex) counted independently each time; I reconcile.

**Done.**
- Read four papers (agent summaries, not yet checked by me, in `docs/literature/notes/`):
  `kato-2019-pu-selection-bias.md`, `sakai-2019-pu-covariate-shift.md`, `wierich-2026-tacit.md`,
  `neves-2026-bh-ood.md`.
- Counts for the unlabeled space: `scratch/u_space_counts_20261124/{claude,codex}/memo.md`
  (briefing in `brief.md`). BH product salts: `scratch/bh_product_salts_20261124/memo.md`. Amide
  parity: `scratch/amide_check_parity_20261124/memo.md`.
- Three ADRs, accepted today:
  - 045: `bh-mol-v2` reads salts (replaces `bh-mol-v1` for BH substrates and products).
  - 046: each class gets one open validation set and one test read once (amide: AIChemEco, then
    Chemlex; BH: JACS.25, then JnJ25).
  - 047: the training U comes from the literature, the plate frame is only the target. Items 8
    (size-matched U) and 9 (size-only baseline as a mandatory guard) I decided later the same day;
    ADR 047 says so in its own section.
- Code, as described, not pasted:
  - `bh-mol-v2` in `src/platepu/standardise/bh.py`: counter-ion allowlist in
    `configs/classes/buchwald_hartwig.yml`, accepted only when one neutral fragment is left.
    Unreadable SMILES give `unparsable` first. A typo in the allowlist stops the load.
  - Amide formed-bond check: `formed_bond_smarts` in `configs/classes/amide_coupling.yml`, in
    `src/platepu/classify/{matching,graph,engine}.py`.
  - Stage 6 table, rejects and parts: `src/platepu/standardise/table.py`, `reagent_elements` in
    `molecule.py`, `scripts/standardise.py`, `scripts/standardise.slurm`.
- Two reviews, pr-reviewer and Codex, independent. Reconciled: `uniquify=False`, a match cap,
  duplicate atom maps give `invalid_atom_mapping`, strict YAML, `unparsable` first. One mistake was
  mine: `rebuild.md` claimed a two-bond amide row forms exactly one bond. It can form two (formic acid
  with ethylenediamine closing a ring). Corrected in `docs/design/rebuild.md`, Stage 6 at full scale,
  point 3.
- Gates: `uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest`.
- Stage 5 re-run on Reaction: `sbatch --array=0-106%32 scripts/classify.slurm` (job 447179), then
  `scripts/classify.py --reactions ROOT --check`. Old output kept as
  `reactions/5_classified.pre-amide-check-20261124`.
- Parity of the new amide status against the per-pair count: `scratch/amide_check_parity_20261124/parity.py`.
- Stage 6 pilot on part 0, then the full run: `sbatch --array=1-106%32 scripts/standardise.slurm`
  (job 447474), then `scripts/standardise.py --reactions ROOT --check`.

**Result.**

Gates (`uv run pytest`):

| | n |
|---|---:|
| passed | 1,424 |
| skipped | 1 |

Unlabeled space, from `scratch/u_space_counts_20261124/{claude,codex}/memo.md` and
`scratch/research_u_space_20261123/`; the figures are the ones written in ADR 047:

| finding | number |
|---|---|
| Spearman, record count vs median yield, amide per source | +0.02 to +0.04 |
| same, BH per source | +0.05 to +0.08 |
| same, BH with Pd and no Cu/Ni (31,303 pairs) | −0.03 to +0.07 |
| CHORISO `yield_pct` exactly 0.0 | 984,893 of 2,224,239 |
| effective sample size of full-structure importance weights | 0.03–0.24 % (Codex), 0.02–6 % (Claude) |
| effective sample size of weights on heavy-atom count only | 9–21 % |
| ROC-AUC, literature frame vs stock frame, all features | 0.93–0.97 |
| same, heavy-atom count alone | 0.86–0.92 |
| top-96 overlap of two U draws, amide / BH | 48 % / 20 % |
| same, mean of 8 draws | 69 % / 75 % |
| BH pairs with the single-reactive-site rule | 26,043 → 18,028 |

Command for the CHORISO check: `scratch/u_space_counts_20261124/main/choriso_yield.py`. The pooled
Spearman +0.17 I saw first was a composition effect, so it is not used.

BH salts in the stockroom (ADR 045, count C of the same memos). The two agents do not agree on the
total, and I do not pick one:

| | Claude | Codex |
|---|---:|---:|
| BH role rows | 1,316 | 1,323 |
| refused by `bh-mol-v1` (`fragment_ambiguous`) | 104 | 111 |
| recovered by stripping and neutralising | 98 | 89 |
| literature pairs that merge under v2 | 15 of 207,755 | 12 of 215,003 |
| pairs that split | 0 | 0 |

BH product salts (`scratch/bh_product_salts_20261124/memo.md`, snapshot of the working tree, md5s in
`snapshot.md5`):

| | rows |
|---|---:|
| BH rows | 307,465 |
| product with a `.` | 7,478 |
| of these in the confirmed two-bond set | 0 |
| accepted by v2 | 4,927 |
| refused, one non-neutral fragment left | 101 |
| refused, more than one fragment left | 2,450 |
| single-fragment rows refused for no InChIKey (not touched by v2) | 38 |

7,478 + 38 = 7,516, the number the design note had. The 4,927 are all
`unsupported_component_count`, so stage 7a gains no pair from them.

Stage 5 re-run (`5_classified.report.json` and the `.pre-amide-check-20261124` copy):

| | before | after |
|---|---:|---:|
| rows in | 10,548,989 | 10,548,989 |
| rows out | 842,684 | 842,684 |
| BH confirmed | 241,266 | 241,266 |
| BH `invalid_atom_mapping` | 3,530 | 3,530 |
| BH `product_inconsistent_or_ambiguous` | 34,165 | 34,165 |
| BH `unsupported_component_count` | 28,504 | 28,504 |
| amide `not_checked` | 535,219 | 0 |
| amide `confirmed` | 0 | 502,837 |
| amide `formed_bond_not_amide` | 0 | 32,382 |
| amide `invalid_atom_mapping` | 0 | 0 |

All 107 tasks COMPLETED; `--check` passed. BH is identical, as it must be.

Per-pair parity (`scratch/amide_check_parity_20261124/parity.py`):

| | rows |
|---|---:|
| amide rows with two dynamic bonds | 416,205 |
| count fails | 2,388 |
| stage 5 disagrees | 3 |
| real disagreements | 0 |

The 3 are rows the count marks `no_formed_bond_in_product`. That comes from the count's own
substrate matching (peptide product, noted in the 2026-11-23 memo), and stage 5 is right there. For
dynamic-bond counts other than two there are 1,161 disagreements, 1,091 of them stage-5 `confirmed`.
They cannot become positives because stage 7a keeps two bonds only.

Stage 6, pilot on part 0: 10,494 rows, 53 s, 0 rejected. Parts 0–4 have no dotted products; part 5 has
371. Full run (`sbatch --array=1-106%32 scripts/standardise.slurm`, job 447474, 106 tasks COMPLETED,
`scripts/standardise.py --reactions ROOT --check` passed):

| | rows |
|---|---:|
| in | 842,684 |
| out | 839,696 |
| rejected | 2,988 |
| amide out | 534,820 |
| amide rejected | 399 |
| BH out | 304,876 |
| BH rejected | 2,589 |

BH rejected 2,589 = 7,516 − 4,927 rescued salts. Amide 399 as predicted. Reject reasons:

| reason | rows |
|---|---:|
| product_fragment_ambiguous | 2,551 |
| substrate_b_no_inchikey | 207 |
| substrate_a_no_inchikey | 86 |
| product_no_inchikey | 72 |
| substrate_a_no_inchikey + substrate_b_no_inchikey | 68 |
| substrate_a_neutralise_failed + product_neutralise_failed | 3 |
| substrate_b_neutralise_failed + product_neutralise_failed | 1 |

2,551 = 7,478 − 4,927. Rows with `no_condition_key`: 5,481. Rows with `no_reagent_elements`: 0. Row
conservation: 839,696 + 2,988 = 842,684. The config sha256 in the report equal the local files
(read from the stage-6 report and compared with the local files).

**Interpretation.**
- Reporting bias does not help me. Popularity does not follow yield in my own literature, and the
  measurement only covers pairs that were reported, so it cannot refute the assumption either. No
  claim of the paper will rest on it.
- The plate frame is mostly a small-molecule corner of the literature. Heavy-atom count alone
  separates the frames at 0.86–0.92. That is why the size-only baseline (ADR 047 item 9) is a
  mandatory guard and not an extra. If the real model does not beat it, ADR 047 is wrong and U moves to the
  plate frame; ADR 047 says so.
- A single U draw is not stable (20 % top-96 overlap for BH), so eight draws.
- v2 costs little on the literature side (12–15 merged pairs, none split) and keeps the amine salts of
  the plate frame. The stockroom numbers differ between the two counters; the implementation will
  define the count, and the report will carry it.
- The product salts rescued by v2 give no positive. They matter because they are known reactions and
  go into the known pairs that are subtracted from U.
- Stage 5 now checks the amide bond like BH. Per-(reaction, class) status holds: zero real
  disagreements with the per-pair count, so the rule "if there are any, move to per pair" in
  `rebuild.md` is not triggered.
- Every predicted reject count came out exactly. Nothing in stage 6 surprised me.
- Dead end: importance weighting on full structures (the PUc route). Effective sample size is far too
  small. Only the size-only form is usable.
- Caveat on provenance: the `git_commit` in the stage-6 report is the cluster copy's
  (`2e28d43…-dirty`), not the Mac's, because I rsync the code. The numbers do not depend on it, but
  the stamp is wrong for a reviewer.
- The ADR 046 validation layer is not yet read by anything. No validation read happened today.

**Next.**
- Stage 7a: gate on `graph_status == confirmed`; element rule from `reagent_elements`, with
  `unreadable_reagents` failing closed; BH single reactive site; leakage against Chemlex and JnJ25;
  parity with the scratch targets (BH 27,707 pairs, amide 148,989 pairs).
- AIChemEco: overlap with Chemlex substrates (InChIKey only), ORD, licence and a pinned version,
  before it is read (ADR 046 point 5).
- Fix the provenance stamp so the report carries the Mac's commit.
- Fix in writing, before the first validation read, the margin by which the real model must beat the
  size-only baseline (ADR 047 item 9).

---

## 2026-11-18 — Stage 2 (rsmi) in batches with workers, run on all five stage-1 tables

**Context.** Stage 2 turns each stage-1 record into a reaction SMILES and counts distinct reactions.
The old `scripts/rsmi.py` read a whole table into memory. Numbers first: data-counter (Claude,
`scratch/rsmi_20261118/`) and codex (gpt-6.2-sol, `scratch/rsmi_20261118_gpt/`) counted
independently. This time codex worked.

**Done.**
- Agreed with me: batches of 200,000 rows with a fresh molecule cache (`rsmi_table` unchanged),
  `--workers N` through `multiprocessing.Pool.imap` (I asked for workers now, not later),
  `io.write_parts` (`.partial`, then rename) shared by stages 1 and 2, `unique_reactions` in the
  report by pyarrow `count_distinct`. Cross-source distinct is a separate step.
- Tests by chem-verifier: `write_parts` (order, empty, failure midway leaves no file and keeps the
  older one); rsmi (workers equal to 1 worker, batch order, distinct across batches, no `.partial`
  left, one progress line per batch, `_keep_rejected` order).
- Reviews: Claude pr-reviewer READY. Should-fix: a worker killed for memory makes `Pool.imap` hang
  silently, so I added one progress line per batch. Codex rated buffering of results in `imap` a
  BLOCKER. I judged it not blocking: about 60 MB per finished batch, at most about 7 GB for all of
  Pistachio, measured 6.4 GB total RSS with 16 workers. The feeding side is bounded (the pipe
  blocks); both agree. Two runs into one folder share a `.partial` file: written in `rebuild.md`,
  not coded.
- Gates: ruff, mypy, 1,196 tests pass.
- Full runs on Reaction, 16 workers, roots `scratch/adapters_20261118/uspto/run_full` and
  `scratch/adapters_20261118/run_full`:
  `.venv/bin/python scripts/rsmi.py <source> <root> --workers 16`, numbers from `2_rsmi.report.json`.

**Result.**

| source | in | out | unparsable | distinct | time |
|---|---|---|---|---|---|
| uspto_grants | 1,808,937 | 1,808,173 | 764 | 1,088,171 | 101 s |
| uspto_applications | 1,939,253 | 1,938,623 | 630 | 1,099,974 | 102 s |
| choriso | 2,224,239 | 2,223,370 | 869 | 2,223,266 | 106 s |
| journals | 893,308 | 879,350 | 13,958 | 746,563 | 62 s |
| pistachio | 22,283,788 | 22,111,356 | 172,432 (0.8 %) | 6,965,697 | 702 s |

Total RSS with 16 workers, sampled with `ps` during the USPTO runs: 6.4–7.1 GB (the Pistachio run was not sampled).

Counts on 200k slices (both counters agree, `scratch/rsmi_20261118/`, `scratch/rsmi_20261118_gpt/`):
2,500–3,500 rows/s on one process. Unparsable: USPTO 0.06 %, CHORISO 0.01 %, Pistachio 1.2 %,
journals 1.7 %. Full USPTO: 1,455,776 distinct reactions, 732,369 shared by grants and applications
(identical in both counts).

Cross-source distinct: `nice .venv/bin/python -I scratch/rsmi_20261118_cross/cross.py` on Reaction.

| set | reactions |
|---|---|
| distinct, all sources | 10,677,454 |
| only in grants | 200,152 |
| only in applications | 198,434 |
| only in CHORISO | 2,181,185 |
| only in journals | 725,529 |
| only in Pistachio | 6,283,557 |
| USPTO union | 1,455,776 |
| Pistachio ∩ USPTO | 669,984 |
| CHORISO ∩ USPTO | 11,497 |
| journals ∩ Pistachio | 1,559 |

Disagreement between the counters: Claude judged a whole-table Pistachio run (about 150 GB) would
fit (460 GB free). Codex found the 64 GB per-user cgroup limit on the Reaction login node. Codex was
right. The old script would have been killed.

**Interpretation.** 29.1 M stage-1 records collapse to 10.7 M distinct reactions to map. Pistachio
repeats itself (31 % distinct, patent families) and covers 46 % of USPTO's distinct reactions.
CHORISO and the journals are almost entirely new. At 271 reactions/s for RXNMapper on one A40
(2026-11-17), 10.7 M reactions take about 11 GPU-hours, about 1.4 h on 8 A40s. The count includes
records without a usable yield, because ADR 002 maps every record.

**Next.** Mapping (stage 3) on the GPU partition, as in the design. Check whether
`/mnt/datasets/CHORISO/*_public.tsv` is the same version as `DynaMAIK/choriso_extracted.csv`. Commit
when I ask.

---

## 2026-11-18 — Stage-1 adapters for every yield-bearing source (USPTO, CHORISO, journals, Pistachio)

**Context.** I chose to build the stage-1 adapters for every source that carries a yield before any
mapping; RXNMapper is deferred. Order by size. Per source: counts (data-counter, in
`scratch/adapters_20261118/<source>/`), rule agreed with me, failing tests, code, sample run, full run
on Reaction, pr-reviewer, data-guardian. The rules are in `docs/design/rebuild.md`, "Literature
sources with yields". I asked that every task be done by both Claude and ChatGPT (codex). Exception:
all three codex delegations (CHORISO count, ORDerly count, USPTO review) and one retry failed with
HTTP 429 (rate limit). I continued with Claude only for these steps.

**Done.**
- New adapters: `src/platepu/ingest/uspto.py` (`read_uspto(path, source)`), `choriso.py`,
  `pistachio.py` (`iter_pistachio`, one part per tar member), `journals.py` (`document_id`,
  `manifest_rows`, `iter_journals`) with `scripts/journals_manifest.py`.
- `record.py` gains `yield_from_text`, `split_reaction_smiles` (shared by three adapters), `Part`, and
  `yield_kind` "isolated_calculated". `resolved.py` sets "isolated" for numeric % yields.
- `scripts/ingest.py` writes parts through a ParquetWriter to `1_records.parquet.partial`, renamed at
  the end.
- Review fixes: unparsed-yield count per cell, fail loudly on a missing Year, catalyst fragments,
  `.partial` write, file path on journal read errors, JSON object check.
- Gates: ruff, mypy, pytest (1,184 tests pass).
- Full runs on Reaction, outputs in `/home/employee/lpraprot/pu_cross_class/scratch/adapters_20261118/`:
  `.venv/bin/python scripts/ingest.py <source> <input> <root>` (nice, login node). For journals,
  `scripts/journals_manifest.py OUT FOLDER...` first.

**Result.** Every full run equals its count exactly.

| source | records | rejected | yield in [20,100] | isolated | calculated | none | time |
|---|---|---|---|---|---|---|---|
| uspto_grants | 1,808,937 | 0 | 861,997 | 691,339 | 267,210 | 850,388 | 75 s |
| uspto_applications | 1,939,253 | 0 | 986,264 | 853,521 | 247,853 | 837,879 | 75 s |
| choriso | 2,224,239 | 0 | 1,217,825 | 2,224,239 (984,893 of them 0.0) | 0 | 0 | 75 s |
| pistachio | 22,283,788 | 0 | 8,380,806 | 7,421,474 | 1,695,327 | 13,166,987 | 1,951 s |
| journals | 893,308 | 1,327,684 steps | 697,986 | 739,827 | 0 | 153,481 | 471 s (+ ~25 min manifest) |

Commands: the full runs above; counts in `scratch/adapters_20261118/<source>/`.
- CHORISO: yield 0.0 in 44 % of rows means "not reported"; kept as given.
- Pistachio: peak RSS 531 MB (`resource.getrusage`), table 5.5 GB.
- Journals manifest: 43,828 files (5 superseded skipped, 12 without a reactions list).

Journals, rejected steps:

| reason | steps |
|---|---|
| missing_substrates | 688,673 |
| ambiguous_or_missing_product | 225,724 |
| fragment_ambiguous | 124,335 |
| missing_participants_or_products | 106,291 |
| missing_structure | 100,106 |
| entry_without_steps | 81,231 |
| unknown_participant_role | 1,312 |
| no reactions list | 12 |

The count says 893,539 records and 698,185 in range. The run says 893,308 and 697,986. The
difference, 231 and 199, is the 5 superseded files; I checked by reading those 5 files.

Findings:
- USPTO 01_16 (applications) and 76_16 (grants) are disjoint: no shared patent number.
- CHORISO overlaps USPTO by 0.5 % of reaction keys (lower bound) and 6.8 % of product sets on a 50k
  sample (scripts in `scratch/adapters_20261118/choriso/`). The first count said 0 %, because the
  script did not strip atom maps. I caught it because 0 looked implausible, and fixed the script.
- ORDerly forward and condition add 0 reactions with a yield in [20,100] beyond USPTO, so they are
  not read.
- Pistachio has no reaction id (`data.id` is a step number), so `source_id` = member:line. Pd is only
  in the Catalyst components in 22,672 of 59,685 Pd-catalyst records, so catalysts (split on `.`,
  de-duplicated) join the agents.

Mistakes:
- The cluster copy had only `src/platepu/ingest` synced. The old licence guard in `io/tables.py`
  (removed under ADR 040) stopped the first journals manifest write after about 20 min. Fixed by
  syncing all of `src/` and `scripts/`.
- `/usr/bin/time` is absent on the login node; I measured peak memory with `resource.getrusage`.

**Interpretation.** The adapters lose nothing: 0 rejected for USPTO, CHORISO and Pistachio, and the
journals' rejects are all counted by reason. Summed over the table, 12,144,878 records have a yield
in [20,100] (10,927,053 without CHORISO) before deduplication, two thirds from Pistachio. That is
an upper bound: Pistachio also extracts US patents, so it overlaps USPTO heavily, while CHORISO
overlaps USPTO by only 0.5 % of reaction keys. The overlap is removed by reaction key, not here. `scripts/bh_baseline.py` uses
`ResolvedSourceAdapter`, so its outputs now carry `yield_kind` "isolated". Any frozen BH baseline
digest is stale and must be re-run before a commit.

**Next.**
- Stage 2 (rsmi) for every source.
- HiTEA adapter (step 10).
- Check whether `/mnt/datasets/CHORISO/*_public.tsv` is the same CHORISO version as
  `DynaMAIK/choriso_extracted.csv`.
- Other SI-gma ACS journals (J. Org. Chem. 37,593 entries, J. Med. Chem., Organometallics, ACS Catal.)
  have no `resolved.json` yet; extraction is SI-gma's job. I add their folders to the manifest once
  they exist.
- Commit when I ask, in topic commits.

---

## 2026-11-17 — No private tier (ADR 040)

Luka decided that no source needs to be restricted, Chemlex and the inventory included, and recorded
it in `docs/decisions/040-no-private-tier.md`:
- Every source is free to use.
- New outputs no longer go under `private/`.
- Chemlex's own CC BY-NC-ND licence still applies at publication: tables derived from it are shipped
  as rebuild code, not as files.
- Data files are still never committed to git.

The code (`io/tables.py`, `io/paths.py`, two scripts), CLAUDE.md §9, the data-guardian and the hook
still enforce the old rules. Changing them is the next separate change, with tests.

---

## 2026-11-17 — Literature sources may be published (ADR 039 supersedes ADR 038)

Luka was told the group may freely use and publish data from every yield-bearing source:
Pistachio JSON, USPTO, CHORISO, ORDerly and the SI-gma journals. He confirmed that publication is
allowed. I recorded this in
`docs/decisions/039-literature-sources-may-be-published.md`:
- One model trained on all 27,707 BH / 148,989 amide positive pairs; its results may be published.
- The open-only model is now an optional ablation.
- Chemlex and the inventory are unchanged.

No written reference is attached yet. CLAUDE.md §9 and `io/tables.py` still treat Pistachio as
private, so nothing leaves `private/` until that reference is in the ADR and the code change has
been checked by the guardian.

Also today: the cluster now has the RXNMapper env (`~/University/Phd/envs/rxnmapper`, the Mac's pins
plus setuptools 80.10.2). On one A40 it mapped 271 reactions/s (10,000 USPTO rows, batch 64, two
batches lost to one >512-token reaction each), so all ~27 M records take about 3.5 h on 8 A40s.
Every record is mapped; there is no prefilter. Command:
`srun -p GPU --gres=gpu:a40:1 -c 4 --mem=24G ~/University/Phd/envs/rxnmapper/bin/python scratch/all_reactions_20261116/mapper_speed.py 10000 64`.

---

## 2026-11-17 — Decision: train on all positives, report open-only separately (ADR 038)

Most ADR 037 positives are now licensed: 21,120 of the 27,707 BH pairs have their ≥ 20 % yield
only from Pistachio. Luka decided the following, recorded in
`docs/decisions/038-train-on-all-positives-report-open-only-separately.md`:
- The primary model trains on all positive pairs and picks the plate.
- An open-only model trains on the pairs with an open ≥ 20 % yield. It is reported next to the
  primary model and is the reproducible result.
- Licensed models, tables and scores stay under `private/`; the freeze records only their hash.

Next: the source adapters in `src/` must carry the per-pair licence of the qualifying yield, so
that both training sets come out of one run.

---

## 2026-11-17 — Raw Pistachio JSON gives yields: BH positives 6,587 → 27,707 pairs

The 16 November count left most BH pairs without a yield, because the Pistachio `.smi` export has
none. Luka chose to recover yields from the raw Pistachio JSON (`pistachio.tar`, 110 GB). I first
checked ORD: only 339 no-yield BH pairs depend on ORD/CJHIF alone, so a raw ORD download is not
worth it (and no raw ORD is on the server).

Done: `scan_full.py` got a tar reader. It streams every JSON member, takes `data.smiles`, the first
text-mined product yield (else the derived one) and Catalyst-role SMILES, then runs the same
classifier. A 20,000-record smoke test took 4 s. The full run went on the controller
(`nice`, 6 workers), because all 2,304 CPU-partition cores were taken: 13,339 files, 22,283,788
records, 1,937,691 occurrences, 91 min. Outputs only under
`pu_cross_class/private/pistachio_yield_20261117/`. Then
`.venv/bin/python scratch/all_reactions_20261116/reconcile_full.py --with-pistachio-json`
(writes `private/all_reactions_20261116/reconciled_20261117/`).

Result (deduplicated pairs, max usable yield ≥ 20 %; 16 Nov in brackets):
- BH ADR 037: 61,467 pairs (61,466); **27,707** positive (6,587); 4,601 with every yield < 20 % (855).
- BH typed Pd: 1,526 pairs (1,500), 1,338 positive.
- Amide true-amine core: 403,487 pairs; **148,989** positive (59,161).
- 21,120 BH and 89,828 amide positive pairs have their yield only from Pistachio, so they are
  `licensed`. Pairs with a ≥ 20 % yield from an open source: BH 5,384, amide 53,604.
- In the raw scan 84 % of yields ≥ 20 % on aryl C–N rows are text-mined, 16 % derived.

Interpretation: yield was a missing field, not a missing result. The ADR 037 primary set is now
mostly licensed. The paper's open-only rebuild (ADR 005) is about 5.4 k BH pairs, so the training
set and the open reproduction set differ, and that has to be decided before training.

Next: Luka decides whether licensed Pistachio-only positives enter training; JACS has 303
`resolved.json` files that the 13 November journal scan did not include.

---

## 2026-11-16 — Every reaction source scanned in full: BH and amide pairs

Luka asked for every BH and acid–amine reaction from every source. The 12 November counts used
local prefixes, 20–30 % of USPTO, ORD and CHORISO. I reused the 12 November graph classifier
unchanged and only moved it to the server's `/mnt/datasets`, one source per Slurm task
(`scratch/all_reactions_20261116/`: PLAN.md, scan_full.py, scan.sbatch, scan_pucdco.sbatch,
reconcile_full.py, breakdown.py). Parity first: the first 20,000 USPTO 2001–16 rows gave the same
1,402 occurrences as on 12 November, with 0 differences. Jobs 422041 and 422067 then scanned about
29.7 M rows from 14 files: USPTO ×3, ORD, CHORISO, CJHIF train/test, ORDerly forward/condition,
PhotoChem, Pistachio and PUCDCO. Luka agreed to include Pistachio and PUCDCO, both `licensed`.
I merged them with the 13 November journal partition. All 14 tasks completed with exit 0:0 and no
CSV errors. Outputs are only under `pu_cross_class/private/all_reactions_20261116/`.

Deduplicated pairs:
- BH ADR 037: 61,466 pairs; 6,587 with max yield ≥ 20 % (5,397 with open support).
- Amide true-amine core: 403,487 pairs; 59,161 with yield ≥ 20 % (53,903 open).
- All aryl C–N: 273,591 pairs.
- SNAr-activated electrophiles in BH scope: typed Pd 20.9 %, Pd agent 36.5 %, pooled 36.2 %,
  no Pd 76.9 %. ADR 037 holds on the full data.

Yield is now the bottleneck. Pistachio `.smi`, PUCDCO, CJHIF, ORD `ord.csv` and USPTO 2023 have no
yield column, so 48,707 Pistachio and 45,193 PUCDCO BH pairs cannot pass the 20 % rule. Without the
yield rule, ADR 037 gives 60,611 pairs.

Checks:
- data-guardian PASS: no evaluation set read, licences correct, outputs mode 600. I tightened the
  two log files it flagged.
- chem-verifier grid of 20 random open rows per class (`private/grid_bh.png`, `grid_amide.png`):
  amide 20/20 correct. BH 20/20 structurally correct, but 6/20 have an SNAr-capable electrophile,
  for example 2-chloro-3-nitropyridine. I looked at the BH grid myself and agree.

Limits: the typed-Pd tier comes from journals only, because CHORISO catalyst names were not
resolved this time; ORDerly forward reads two reactants. Results: `RESULTS.md`.
Next: decide whether to recover yields from raw Pistachio JSON and ORD records.

---

## 2026-11-16 — The SI-gma journals double the ADR 037 positives

Luka asked about the resolved journal SI on Reaction (`/mnt/datasets/SI-gma/acs/oprd_since_2000`,
`org_lett_since_2000`, and Springer). All 43,525 resolved files had already been classified on
13 November (`pu_cross_class/private/datasets/20261113/classified_occurrences.parquet`). My 16
November view, however, read only the local 12 November table, so it contained the legacy OPRD
copy and none of Org. Lett. or Springer. I ran the ADR 037 view on the server with
`scratch/bh_collection_20261116/collection/journals_on_server.py` (copied there, keys only back).

Journal aryl aminations: 9,544 occurrences (Org. Lett. 7,781, Springer 1,062, OPRD 701), and 3,497
of them have Pd typed as catalyst. True amine + aryl Cl/Br/I + no Cu/Ni: 1,552 pairs with Pd in any
tier, 1,363 with max yield ≥ 20 %, and 11.5 % with high SNAr susceptibility. The 876 pairs
without Pd show 50.7 %, the same pattern as ADR 037. Against the 1,404 local pairs, 143 overlap,
so the union is **2,624 pairs** (819 amines, 1,050 halides). The journal SI is mostly CC BY-NC,
and 2,155 files have an unknown licence, so these pairs are private/noncommercial, not open.

I also checked the full database files: on Reaction, USPTO 01_16, USPTO 76_16, ORD and CHORISO
have 1.8–2.4 M rows each (`wc -l`). The local `incomplete_copies` that the 12 November run used
hold 20–30 % of them, so those counts are still too low.

---

## 2026-11-16 — ADR 037 in stage 7a; ORDerly holds almost no Pd BH

I moved the ADR 037 rule into `src`, not the scratch counting: `positives.required_elements` and
`positives.excluded_elements` in the class YAML, checked on every agent of the condition key
(`src/platepu/positives/build.py`). Buchwald–Hartwig now requires `[Pd]` and excludes `[Cu, Ni]`;
amide coupling has neither. The BH yield threshold now lives only under `positives.min_yield_pct`,
which `BHValidator` also reads. Eight new tests in `tests/test_positives.py` failed first.
`uv run pytest tests -q`: 1088 passed, 1 skipped. Ruff and mypy are clean.

Then I ran the real pipeline on full ORDerly (stages 5–6, BH only, new root
`~/University/Phd/Dataset/Datasets/dev/bh_adr037_2026-11-16`, stage 1 and 4 linked from `derived/`):
`uv run python scripts/classify.py orderly ROOT --classes configs/classes/buchwald_hartwig.yml`
and `uv run python scripts/standardise.py orderly ROOT`. Of 21,538 BH-class reactions, 19,734 have
two dynamic bonds, but only 120 have Pd anywhere in the condition. `build_positives` keeps
**61 pairs** (rejects: no_required_element 19,614, dynamic_bonds 1,804, no_yield 49,
below_min_yield 6, yield_out_of_range 2), the same as my direct count. The 12 November scratch
data agree: ORDerly-condition has 119 Pd-supported occurrences against 18,859 without Pd. I read
this as ORDerly's own agent cap dropping most Pd reactions (Pd + ligand + base + solvent exceed it).
So ORDerly-condition is a poor BH source. The 1,404 pairs of ADR 037 come from USPTO, CHORISO,
Pistachio and CJHIF, which have no `src` adapter yet. I did not run `scripts/positives.py`,
because no BH benchmark labels exist locally, and a leakage count of 0 would mean "never checked".

Next: decide which source adapter comes first (USPTO/ORD open, then CJHIF), with a design entry
before code. Nothing was trained or approved.

---

## 2026-11-16 — BH positives: Pd in any role, yield ≥ 20 % (ADR 037)

The strict BH gate (Pd typed as catalyst) left 331 positive pairs. I wanted to know whether the
gate measured chemistry or only how sources label roles. I built one broad view from the saved
12 November occurrences, without re-extraction or mapping:
`uv run python -I scratch/bh_collection_20261116/collection/build.py`. It keeps all 193,865
graph-confirmed aryl C–N occurrences (72,352 pairs) with the leaving group, nitrogen family, Pd
tier, Cu/Ni and outcome as columns. My first leaving-group count compared only electrophile →
product and mislabelled 9,043 rows where the amine itself carried an aryl Cl. I now count
electrophile + amine against the product.

For true amines + aryl Cl/Br/I without Cu/Ni, the electrophile is SNAr-activated in 16 % of the
pairs with typed Pd catalyst, 30 % with Pd in another role, 37 % with Pd only pooled, and 80 % with
no Pd recorded. With Fitzner 2020, ORDerly, PAYN, Genheden and the amide 20 % rule, this gave
ADR 037: Pd in any role, no Cu/Ni, max usable yield ≥ 20 %, which yields 1,404 pairs. A sensitivity
view without the yield rule (8,788 pairs) is compared on validation only. `BHValidator` now
accepts Pd in any step role, and the column is renamed `pd_supported`. A new test,
`test_pd_recorded_in_another_role_is_supported`, failed first and passes now.
`uv run pytest tests -q`: 1080 passed, 1 skipped. Ruff and mypy are clean.

Next: move the counting into `src/` with tests, then run the identity-only overlap check against
the benchmarks and the licence/lineage clearance before any training. Nothing was trained or
approved.

---

## 2026-11-16 — Second BH document: Pd evidence present, yields missing

I continued the inspected smoke with one metadata-screened nine-step OPRD
document, DOI 10.1021/acs.oprd.5b00349. I froze the selection/protocol before
parsing, retained the 16-occurrence bound and unchanged eligibility, and reused
the existing mapper bundle and amine reaction pipeline. Only the scratch driver
was parameterised; production chemistry and amide outputs were unchanged.

Job 421719 completed exit 0:0 in 1:18. Nine occurrences were accounted for:
five adapter records/four rejects, three unique mapping inputs, no mapping
failures, three structural matches and zero eligible/training-approved rows.
All three structural matches had recognised Pd; all lacked product-level yield
fields in the resolved extraction, and two were general procedures. I did not
infer missing yields or relax the gate. I independently verified the occurrence
artifact hash, archived the unread original SI with provenance, and registered it.

Four synthetic budget checks and focused Ruff checks passed. The corrected
regression command passed 199 tests, with one existing skip in 12.55 seconds.
The initial command named a nonexistent test file and ran no tests. Results,
hashes and reproduction paths are in scratch/bh_pilot_20261116/EXPANSION_RESULTS.md.
I stopped expansion at this useful evidence diagnostic: compare source SI with
the JSON before spending the remaining mapping budget. No global leakage audit,
training, protected-data access or new security certification was performed.

## 2026-11-16 — Local amine mapping workflow reused for real BH smoke

I followed Luka's direction to extend, not replace, the local amine pipeline.
After explicit isolated-environment/fresh-mapping approval, I froze the bounded
protocol in `docs/design/bh-baseline.md` and the scratch pilot protocol. I checked
the smallest permitted OPRD document against article holds, explicit lineage
metadata, its saved SHA-256 and an automated title/step provenance screen.
Its actual participant/product schema fitted the existing adapter. I inferred
no missing product yield, catalyst, procedure or role.

I provisioned an isolated CPU RXNMapper 0.4.3 environment. Slow NFS small-file
installation was diagnosed and stopped; local temporary build/cache storage
resolved that bottleneck. I froze resolved packages/model files, persisted a
hash-verified private environment bundle and ran it from Slurm node-local storage.
The main project environment, amide outputs and old mapping cache stayed unchanged.

Job 421718 completed exit 0:0 in 1:25 (MaxRSS 642270K). The existing `to_map`
reduced two occurrences to one unique mapping input; mapping succeeded without
failures in 28.969 seconds including cold startup. Both occurrences passed the
structural substitution check, but neither passed the evidence gate: two lacked
recognised Pd evidence, one was a general procedure and one lacked eligible yield.
These are overlapping reasons, not three disjoint groups. I verified the final
occurrence artifact hash against the manifest. No training positives were approved.

Local regression ran 199 passes/one existing skip in 12.12 seconds; focused Ruff
and diff checks passed. Reproduction uses the absolute server scratch job script
and a fresh output generation; complete commands, package/artifact digests and
limits are in `scratch/bh_pilot_20261116/RESULTS.md`. No protected data, broad
corpus scan, fitting, commit or additional security delegate was used. The paper
was registered with its unread/unarchived original status. Next is a frozen small
experimental-document expansion, not weakening evidence to create positives.

## 2026-11-16 — Bounded fresh mapping authorised; mapper environment missing

I received approval to map at most 1,000 document-cleared BH pilot reactions if
a compatible cache could not be found. A wider metadata search located the old
RXNMapper-0.4.3 cache under the server's `University/Phd/Dataset/Datasets/derived`,
outside the migrated project. Its existing mapping report names software versions
and an old dirty revision, but not a checkpoint identity or canonicaliser digest.
I did not fabricate that provenance, load cache rows or declare compatibility.

I checked the project and available base Miniconda Python environments: neither
has RXNMapper, and the prior separate mapper environment was absent at the
checked user locations. A metadata-only OPRD filter found 34 possible documents,
not document-cleared inputs or positives. No reaction source content or held-out
outcomes were opened. I installed nothing, downloaded no model and performed no
mapping or fit. I am asking permission for an isolated pinned mapper environment
before proceeding; the 1,000-reaction cap and private-output restrictions stand.

## 2026-11-16 — BH code deployed and synthetically validated on Reaction

I restored key-based SSH access and verified that extraction job 415539 completed
with exit 0:0 and a fully disposed 43,525-file inventory. This is extraction
completion, not training eligibility. I compared 49 existing pipeline/dependency/
test-configuration files and both instruction files between machines, then
transferred the nine previously absent BH files using a no-overwrite operation
and verified their SHA-256 hashes. I changed no existing amide outputs or remote
source files and installed nothing.

I submitted bounded synthetic acceptance job 421713 (2 CPUs, 4 GiB, three-minute
limit). It completed with exit 0:0: 199 tests passed, one skipped, 11 dependency
warnings in 37.96 seconds of pytest runtime; sacct reports 39 seconds elapsed
and batch MaxRSS 363450K. The log is under the server project's
`private/bh_validation/20261116/synthetic_421713.log`. Reproduce with the same
nine test modules listed in the 14 November implementation entry, disabling
pytest's cache and setting PYTHONPATH to the server project's src and scripts.

I found no artifact-bound pilot-clearance or mapping-compatibility metadata in
the bounded project-private search. I did not open real reaction content or
held-out outcomes, generate mappings, run a real-data baseline, fit a model or
approve positives. The deployment and search boundaries are recorded in
`scratch/bh_pilot_20261116/STATUS.md`. Next is to locate a reviewed compatible
cache or ask Luka to approve fresh bounded mapping after document screening.

## 2026-11-14 — Narrow BH baseline implemented and synthetic checks completed

I implemented the agreed bounded BH adapter, cache validation, reaction gate and
`bh-mol-v1` standardiser, reusing canonicalisation and rxnutils while leaving amide
behaviour unchanged. I retained occurrence evidence and rejected/unknown states;
no row is training-approved and evaluation clearance remains not performed.
The protocol and CLI contracts are in `docs/design/bh-baseline.md`.

I incorporated two independent reviews (Claude and GPT; two security reviewers
total), fixing formula-metal matching, procedure variants, source-hash-bound
clearance, duplicate JSON keys and amine scope. The final reviewer found an
import-before-snapshot provenance gap. I moved project imports behind the initial
snapshot, required a fresh process, bypassed existing bytecode caches during eager
imports and checked source again immediately afterwards and after processing.
CLI tests now use fresh subprocesses; synthetic helper tests cover snapshot
mismatch, preloaded-module rejection and restoration of import settings.

I ran `.venv/bin/pytest tests/test_bh.py tests/test_bh_cli.py
tests/test_standardise.py tests/test_standardise_table.py tests/test_clean.py
tests/test_mapping.py tests/test_classify.py tests/test_reaction_smiles.py
tests/test_io.py -q --tb=short`: 199 passed, one existing skip in 10.55 seconds,
with the existing CGRtools/pkg_resources deprecation warning. Focused `ruff check`
on the seven new source/test files, `mypy --follow-imports=silent` on the five
source/script files and `git diff --check` passed. These checks establish only
synthetic correctness/regression coverage, not real-corpus throughput or chemical
evidence quality. Security review was source-only Cloudflare guidance mode, not a
dynamic audit pass; no further independent review of the final bootstrap patch
was requested. I read no production/protected data, ran no mapper or fit, made no
server change and committed nothing. Next requires an explicitly authorised,
bounded real-data pilot with verified source and cache clearance.

## 2026-11-14 — Priority methods supplements received and reviewed

I archived the twelve additional user-supplied paths, retaining ten new distinct
files (four SI PDFs and six HTML supplements) and linking two byte-identical
article duplicates to existing archived copies. I verified source/archive hashes
and saved the manifest externally. I reviewed the methods, including rendered
Fitzner query diagrams, Liu reaction-centre pseudocode and Gimadiev's invalid
reaction example. I inspected HTML titles/script dependencies without executing
the files or using embedded observations. I saved the findings in
`docs/literature/notes/2026-11-14-supplement-methods-addendum.md` and updated the
register: all three priority missing SI are now available. The strongest useful
addition is Liu's product-disconnection/isomorphism check; its all-zero-reactant
fingerprint negatives are not our virtual U. The SI still leave implementation
details unspecified. I requested an independent Claude Fitzner/Gimadiev review;
its returned findings will be reconciled separately. I changed no pipeline code,
corpus or eligibility rule and performed no fits or protected-data reads. Next I
will consolidate the evidence into the minimal protocol with Luka's scope decisions.

## 2026-11-14 — Supplied extraction and curation papers: usefulness review

I reviewed the supplied seven articles and three SI PDFs for extraction,
BH/amidation curation, standardisation and PU credibility. I combined a GPT
methods/integration pass with an independent Claude chemistry-methods review
and checked disputed claims against the supplied articles. I rendered Genheden
SI Figure S1, which was absent from the text-only review. I saved page-anchored
findings and proposed reuse/non-reuse decisions in
`docs/literature/notes/2026-11-14-extraction-standardisation-paper-review.md`
and linked the note from the literature register. Text derivatives remain beside
the originals in the external archive. These papers support a staged adapter
and evidence-aware pipeline, not automatic approval of the Gemini corpus or
prospective PU uplift. Fitzner/Liu/Gimadiev SI remain unavailable; Ai SI is also
absent. I changed no pipeline code, processed no reaction corpus and performed
no fits, installs, remote operations or protected-data reads. Next I will use
the missing priority SI and Luka's decisions to freeze the minimal protocol.

## 2026-11-14 — Project literature register and supplied PDF archive

I registered the extraction/standardisation literature in
`docs/literature/README.md` and added Luka's standing literature-registration
rule to `AGENTS.md`. I archived the ten supplied Downloads PDFs under
`/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/`
without moving or changing the source files. The import comprises seven main
articles and three SI PDFs. Each PDF parsed with `pdfinfo`; first-page text was
checked with `pdftotext -f 1 -l 1`. Original and copied SHA-256 values agree for all
ten entries in `user_supplied_manifest.json`. None matched the bytes of a PDF
already in that collection; distinct versions are retained. The archive now has
13 PDFs plus six repository XML full texts. Recheck any listed pair with
`shasum -a 256 <source_path> <archive_path>` using the manifest's absolute source
path and the collection directory plus `archived_file`.

The supplied Fitzner PDF is an accepted manuscript; OpenChemIE's published
article is retained separately from its preprint. Gimadiev's main article is now
available. The new PDFs/SI have not received a full methods review. Fitzner,
Liu and Gimadiev methods SI are still missing. No pipeline, dataset, eligibility
policy or protected evaluation record was changed. Next: obtain the remaining
methods supplements and review the newly available methods before implementing
extraction/standardisation choices. This is an archive/instructions-only change;
focused review checks hashes, provenance, version labels and external PDF
routing, not a software security or full scientific-validation certification.

## 2026-11-11 — Supervised fixed-amine acid-transfer workflow implemented

I implemented the user-approved next stage with ChatGPT authoring and two separate
Claude Opus architecture/code reviews. I kept PAYN as provisional amine nomination
and left the existing selected twelve-amine/eight-acid pilot unchanged. The new
experimental workflow lives in `scratch/acid_transfer_20261111/`; the specification
is `docs/design/payn-acid-transfer.md`. This is software preparation, not a real
target-outcome fit or a chemistry result.

I separated label-free protocol preparation from outcome access, implemented the
amine-only/additive/one-interaction logistic ladder, acid-blocked development
diagnostics, explicit one-time model freezing, new-acid/same-amine prediction and
panel-conditional tie-aware evaluation. Private Parquet output uses the existing
licence guard. Source, dependency, protocol, input and prediction hashes check
accidental drift; local timestamps and a model-choice lock are not independent
preregistration. Claude's input-serialization and OPEN-sentinel findings were
addressed, with additional regression tests and shared-writer hashing.

All verification used synthetic outcomes and temporary private artifacts, including
a synthetic eight-acid/twelve-amine matrix and CLI round-trip. Reproduce with
the following command (82 tests passed):
`.venv/bin/python -m pytest scratch/acid_transfer_20261111/test_workflow.py tests/test_io.py -q`;
lint with `.venv/bin/ruff check scratch/acid_transfer_20261111` and
`.venv/bin/ruff format --check scratch/acid_transfer_20261111`.

The supplied protocol remains intentionally OPEN: measured outcomes, endpoint,
identity/descriptor definitions and provenance, recipe, assay/retest policy,
prospective sampling frame and practical-benefit gate are required before a real
run. Invalid assays stop the run rather than becoming failures or silently dropped
cells. No Chemlex TEST/HiTEA, raw corpus or other experiment outcomes were read;
no production code, prior pilot selection, dependency or Git history was changed.
Next: resolve and freeze those laboratory inputs, measure the first matrix, then
make one explicit model choice before a genuinely new-acid panel is unblinded.


## 2026-11-11 — GC–MS/Polyarc-FID qualification plan prepared

I prepared the user-agreed analytical follow-up around the Glorius pyGecko workflow (10.1039/D4DD00347K), correcting the earlier assumption that every product requires an individual response curve. I selected six structural challenge cases from the frozen matrix, without reading scores/outcomes, and generated hypothetical neutral amidation formulas, exact masses and carbon counts. Private artifacts: `experiments_20261111/private/payn_gc_compatibility/`; protocol: `docs/design/payn-gc-polyarc-compatibility.md`.

This is a preparation, not an analytical pass: stock recovery, intact-product GC transfer, peak identity/separation and near-threshold reporting must be checked using the lab SOP. No chemistry or injections were run; no model or matrix changed. Exact selected pairs synthesized during qualification must be flagged as previously measured. The20% endpoint remains provisional. Ruff passes and stock identities were read from the frozen selected-compound table only.

Reproduce with `uv run python scratch/payn_gc_compatibility_20261111/prepare.py --compounds /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261111/private/payn_matrix_12x8/selected_compounds.parquet --output NEW_PRIVATE_OUTPUT`. Next: obtain the current analytical SOP/method and available reference material, then carry out the bench qualification outside the96 slots.


## 2026-11-11 — Literature-grounded common HATU plate recipe proposed

I recovered all627 HATU-positive linked procedure texts from ORDerly and checked the source-index/dataset-ID join. These are623 flat pairs and97 dataset identifiers, not97 independent papers. Temperature/time are present for457/418 records, jointly335. The25°C/8h numerical mode (88 records) is affected by ORDerly's room-temperature/overnight normalization;239 texts mention overnight. I did not establish a modal complete recipe or manually curate all627 procedures.

I checked a complete published HATU/DIPEA/DMF procedure (Mudasani2025,10.1016/j.bmc.2025.118116, p3) and relevant training-linked patent procedures (EP1989188B1§0254; EP2763990B1§0271). The proposal keeps1:1.2:1.5:3 acid/amine/HATU/DIPEA and2h ambient reaction, operationalizes25°C, and explicitly proposes0.10M instead of the source0.20M for common-stock dispensing. This dilution is not exact replication or demonstrated optimization. Proposed10µmol/100µL stock arithmetic was checked; stock solubility/salt form, timing, quench and quantitative endpoint remain open. Selected chiral protected acids motivate explicit stereochemical limits. No new fit, outcome read, substrate selection or assay execution occurred.

Proposal: `docs/design/hatu-plate-condition-proposal.md`. PDFs and source hashes: external `PU_memos/papers/hatu_conditions_20261111/`; private linked evidence: `experiments_20261111/private/hatu_plate_conditions/`. Reproduce into a new private output with `uv run python scratch/hatu_plate_conditions_20261111/audit.py --data-root /Users/lukapraprotnik/University/Phd/Dataset/Datasets --output NEW_PRIVATE_OUTPUT`. Ruff passes. Next: lab feasibility of proposed stocks/salts and analytical method, then execution freeze; do not reinterpret UV area as assay yield.


## 2026-11-11 — Fixed-amine matrix comparison coverage and prospective analysis draft

I checked feasibility of the user-approved comparison holding the twelve selected inventory amines fixed. I froze a coverage protocol before reading only pair-key columns from the frozen matrix and HATU U. None of the twelve amines occurs in that saved roster: 0/96 selected cells and zero complete twelve-amine acid columns are covered. I therefore did not read endpoints or substitute a Chemlex amine group. This exact prospective matrix cannot be evaluated retrospectively from the saved Chemlex data.

I recorded the prospective estimand, missingness reporting, within-amine diagnostics, limits of additive/interaction analysis, substrate-resampling sensitivity and final freeze requirements in `docs/design/payn-matrix-prospective-analysis.md`. The stock/assay/endpoint fields remain open; no lab recipe, physical layout or new fit was invented. Next: obtain assay details and stock confirmation, then freeze execution artifacts. This all-model matrix has no random-policy comparator.

Reproduction: `uv run python scratch/payn_matrix_acid_check_20261111/check.py --selected /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261111/private/payn_matrix_12x8/selected_pairs.parquet --roster /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_hatu/u.parquet`. Script reproduced counts; Ruff passed. Private evidence/report/manifest: `experiments_20261111/private/payn_matrix_acid_check/`.

## 2026-11-10 — ADR035 provisional full-inventory transductive training completed

**Context.** Luka requested execution of literature-P/inventory-U PAYN. Because stock and assay
remain unconfirmed, I recorded a pre-fit amendment for a provisional historical-inventory run;
no assay-ready plate is selected. Numerical settings remain those of ADR035.

**Done.** I retained all 11261 frozen P. Before fitting, identity/fingerprint checks
rejected 11 inventory rows representing 4 flat acids and 1 flat amine; 24 remaining duplicate
rows were collapsed by deterministic stereo-key representative. The 266247 grid
pairs lost 231 P overlaps and 34
development pairs by identity only, leaving 265982 U across 513 acids
and 519 amines. New P∪U mask: 4094 bits. Five classifier +
regressor fits used all P and all U, seeds 0–4. U spy weight q=0.042337451; RN regression
weight=.1q=0.004233745. No old Chemlex model/mask, new endpoint read or tuning.

**Result.** Per-seed RN fractions: [0.942342, 0.949824, 0.947053, 0.932958, 0.935966]. All U per-seed scores and their mean are stored privately.
Diagnostic top32 includes 8 amines, largest share
14/32; mean pairwise seed overlap
19.0/32; cutoff tie mass=1.
These are label-free diagnostics, not chemical success measurements or final plate membership.

**Verification.** Ten tests pass: spy/threshold/weights, RN=none/all, P restoration, identity
exclusion/ambiguity, feature mask, actual weight forwarding, synthetic CatBoost run and tamper
rejection. Ruff passes. Independent feature/model reproduction on 257
pairs has max errors [0.0, 0.0, 0.0, 0.0, 0.0]; all RN memberships, spy scores,
means, mask and input/fit manifests verified. P is unchanged; no test/HiTEA access.

**Artifacts.** `/Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_inventory_provisional` contains frozen inputs/source, ten models, full scores, diagnostics,
independent audit and `presentation/report-sl.md` with regenerating commands. Source is in
`scratch/payn_inventory_20261110`. New experiment only; historical runs remain immutable.

**Interpretation/next.** The full-U computation is complete; usefulness remains unmeasured.
Confirm usable stock and assay/endpoint before final prospective selection. Any change in U
requires a new input freeze and transductive refit. No final M/Q/R selection or laboratory work,
commit or push occurred.

---

## 2026-11-10 — User selects literature-P / inventory-U transductive pilot

**Context.** Luka explicitly chose literature P plus laboratory inventory U rather than
transferring the existing Chemlex-U-trained model. I prepared ADR035 and updated the prospective
pilot accordingly. The objective is user-selected; numerical settings are a proposed protocol,
not a trained or outcome-validated recipe. Assay conditions and endpoint remain unresolved.

**Done.** I specified all frozen P and all eligible inventory U in every seed (0–4), new spies,
new feature mask on P∪U, and new CatBoost models. Source weights in the spy classifier are
P/spies=1, U=q=n_P/n_U. Regression weights are P=1, RN=.1*q, giving total RN/P mass=.1*n_RN/n_U.
For nominal 11261 P and 284602 U, q=0.03956754, RN per-row weight=0.00395675; final counts must
come from confirmed stock, identity deduplication and exclusions, not this illustration.
Exact P–U pairs are removed from U; P remains unchanged. All U is scored in-sample as intended
for transductive deployment. Old Chemlex-trained models/masks are not reused. No RN/weight tuning,
new benchmark read, descriptor search or silent U subsampling is part of this protocol.

**Verification.** Nine arithmetic edge cases (equal/unequal source sizes, zero/half/all RN)
confirm source mass and RN/P ratio formulas. This is not an implementation test or a model fit.
Historical manifests are untouched; the amended draft is saved separately under
`experiments_20261110/private/payn_inventory_protocol` with hashes and arithmetic checks.

**Interpretation.** Inventory U, all P and normalized weights are explicit adaptations. The
65/96 development observation does not validate their combination. Nearly all-RN remains a
reported degeneracy, not a reason to select another method without a protocol amendment.
The 32/32/32 prospective pilot and its limited power remain unchanged.

**Next.** Confirm usable inventory and assay/endpoint, then implement/test ADR035 and freeze
P/U before fitting; freeze models/scores/selection/analysis before assays. No training, compound
selection, laboratory execution, commit or push occurred.

---

## 2026-11-10 — Prospective planning: 96-slot pilot, assay still unresolved

**Context.** Luka asked me to continue after the same-roster B6 comparison and confirmed 96
reaction slots excluding controls/technical repeats. Assay conditions and the success endpoint
are not yet known. I prepared `docs/design/payn-prospective-pilot.md` as a draft, not an accepted
or assay-frozen protocol.

**Done.** I specified M=top32, Q=random with M's amine quotas, R=global random32. Cross-policy
overlap is allowed and measured once, preserving membership and covariance; no comparator
excludes model picks. This is a top32 pilot, not replication of top96. The draft distinguishes
transferring existing Chemlex-U-trained models from a new inventory-U transductive fit; I asked
Luka to clarify that target before roster scoring. No stock identities or outcomes were printed.
Inventory metadata confirms 1067 rows (529 acids, 538 amines), report dated 2026-10-21; schema
has no amount, purity or usable-stock verification. These counts do not establish current supply.

**Result.** Illustrative two-sided normal-approximation power, independent groups, alpha=.05,
32/group, baseline .29: +10/+15/+20 percentage points yield powers .133/.236/.372. Independent
sample sizes per group for 80% are 352/161/93. Baselines .10/.50/.65 and assumed design effects
1/1.5/2 are retained as sensitivity scenarios, not fitted effects. Three mathematical checks pass;
Ruff passes. No real endpoint was read or statistical model fitted.

**Interpretation.** 32/32/32 is an effect-estimation/feasibility pilot, not a well-powered modest-
effect confirmation. Exact cluster/overlap-aware power and analysis coverage require a roster
and selection. Endpoint, meaningful effect, laboratory conditions and usable inventory remain
unresolved. No compounds were selected, no new model trained, no assay run and no test/HiTEA read.

**Artifacts/regeneration.** External `experiments_20261110/private/payn_prospective_planning`
contains a hashed planning snapshot, protocol copy, scripts and `power_scenarios.json`.

```sh
uv run pytest -q scratch/payn_prospective_20261110/test_power.py
uv run python scratch/payn_prospective_20261110/power.py --output NEW_PRIVATE_DIR/power_scenarios.json
```

**Next.** Resolve the transfer target and assay definition, confirm usable stock, then prepare
label-free roster/scores and a final pre-assay freeze. No commit or push.

---

## 2026-11-10 — Frozen B6 comparison: top-96 advantage remains uncertain

**Context.** Luka authorized the next same-roster B6 comparison after Claude/ChatGPT aggregation.
**Done.** I reused historical B6 validation scores without reranking or changing the rule, projected
onto ADR033's 2611 frozen U pairs. Stereo duplicates agree and B6 is constant within flat amine.
I froze protocol, scores and source before joining only the existing endpoint snapshot. The same
agreement filter leaves N=2610, successes=761. No training, original Chemlex/test/HiTEA read,
coefficient changes, seed selection or post-result blending occurred.

**Result.** B6 expected hits96=51.80952, precision=.53968, enrichment=1.85095, pooled AUC=.82301.
Its top tie contains 189 pairs, with all 96 slots uniformly distributed in expectation across that
tie (six amines). Within-amine AUC=.5 and matched excess=0, as required. RN0.1=65 hits;
RN0.1 minus B6=+13.19048, 95% paired acid×amine bootstrap [-28.34700,48.50582].
P-only minus B6=+3.19048 [-36.42323,37.43355]. All 2000 resamples valid; seed20261110.

**Interpretation.** RN0.1 has a higher observed top-96 yield, but superiority to B6 is unproven,
not equivalent. B6's stronger pooled AUC does not imply a stronger top-96 policy. The amine-only
rule's concentrated, tied top makes a distinction between expected tie-broken policy performance
and one realized plate essential. This remains spent-validation development evidence, conditional
on historical eligibility and fitted scores; no automatic candidate promotion.

**Verification/artifacts.** Three new synthetic tests pass (duplicate rejection, exact tie/null
checks, identical-score paired bootstrap); Ruff passes. Frozen outputs: `/Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_b6`.
Report: `presentation/report-sl.md`; aggregates: `evaluation/results.json`. Regenerate with:

```sh
uv run pytest -q scratch/payn_b6_20261110/test_b6.py
uv run python scratch/payn_b6_20261110/compare.py prepare --run NEW_PRIVATE_RUN --improvement /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_improvements --historical /Users/lukapraprotnik/University/Phd/Dataset/Datasets/derived/private/scores/amide_coupling/HATU_DIPEA_DMF/baselines.parquet
uv run python NEW_PRIVATE_RUN/source/compare.py assess --run NEW_PRIVATE_RUN
```

**Next.** Design/power a prospective global and amine-quota-matched policy comparison. No new
assay, cross-fit or descriptor model was run. No commit or push.

---

## 2026-11-10 — More P and lower RN weight: the gain is mainly amine selection

**Context.** Luka authorized the two-candidate experiment selected after independent Claude and
ChatGPT research: train P-only on all P, and reduce the regression weight of the existing PAYN
RN to 0.1. I fixed the protocol in ADR034 before fitting and reading the saved endpoints.

**Done.** I reused ADR033's frozen inputs and verified its manifest, keeping its outputs unchanged.
Candidate A uses every one of the 11,261 literature P pairs in each fit. Candidate B uses exactly
ADR033's five P draws and their ordering, RN memberships and zero targets; only the RN weight is
changed from 1 to 0.1. Both use seeds 0–4, the same CatBoost 1.2.10 settings, binary Morgan features
and column mask. Each primary score is the mean of the five predictions. The old model predictions
were reproduced from reconstructed features before each new fit (absolute tolerance 1e-12).
No spy model was refitted, no parameter was tuned and no seed was selected by outcome.

Ten new synthetic tests pass, including actual sample-weight forwarding, all-P inclusion,
matched-random tie handling, within-amine AUC against explicit weighted pair enumeration and
replication, paired bootstrap, and a full synthetic fit/freeze/evaluate run. Ruff passes.
Four reused baseline modules remain byte-identical to the frozen source; the copied evaluator
only changes imports to package-relative form. Experiment code remains in scratch; no production
src or project dependency changes were made.

**Freeze.** 36 files frozen at 2026-11-10T13:16:57.750452+00:00, manifest SHA256
`f270807b9347eb5d56ba60efb14b61282e1ee1c8a4bf55fe3efb0d350fec84a9`.
After verification, the separate evaluator read ADR033's private endpoint snapshot once. It did
not reopen original Chemlex, test or HiTEA. The old and new run/evaluation/presentation manifests
were all verified after completion. N=2,610 and 761 successes remain unchanged.

**Result.** Mean-prediction rankings, k=96:

| Method | Hits | Enrichment | Amine-matched random hits | Excess hits | Within-amine AUC |
|---|---:|---:|---:|---:|---:|
| All-P regressor | 47 | 1.6791 | 40.8579 | +6.1421 | .55643 |
| Frozen sampled-P regressor | 55 | 1.9649 | 46.5401 | +8.4599 | .58138 |
| PAYN RN weight 0.1 | 65 | 2.3222 | 64.3387 | +0.6613 | .46156 |
| Frozen PAYN RN weight 1 | 48 | 1.7148 | 52.1167 | -4.1167 | .46047 |
| Frozen P-vs-U | 45 | 1.6077 | 54.1228 | -9.1228 | .44179 |

Primary paired hits differences (95% substrate bootstrap): all-P minus sampled-P = -8
[-25.6621, 10.5889]; downweighted PAYN minus original PAYN = +17 [2.0842, 29.6830].
Downweighted PAYN precision=.67708, 95% [.40541,.87266]; enrichment=2.32219,
95% [1.46605,3.14390]. Its amine-matched excess interval is [-12.1873,10.6584];
within-amine AUC interval [.35410,.57432]. Both contain the corresponding null.
All-P per-seed hits: 44,45,43,44,48. Downweighted PAYN: 54,61,57,59,64.
No cutoff ties in the five primary rankings. 70 amines permit within-amine positive/negative
comparisons. All 2,000 resamples were valid for every reported statistic.

**Interpretation.** Downweighting RN improved observed overall top-96 performance against its
frozen comparator, with the conditional paired interval above zero. However, almost all its
observed success is matched by random acid selection within the same selected amines. There is
no demonstrated improvement in acid choice within an amine. More P did not improve the observed
top-96 count, although that paired difference is uncertain. These are post-result development
diagnostics, not fresh independent validation or a deployment guarantee. I made no further change.

**Artifacts and regeneration.** `/Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_improvements` holds source, ten new models, frozen input projections,
reference and new scores, config, manifests and diagnostics. `evaluation/results.json` contains
all seed results, matched analyses and paired intervals; `presentation/report-sl.md` is the report.
`presentation/comparison.png` and `.svg` are the scientific plots.

```sh
uv run --with catboost==1.2.10 pytest -q scratch/payn_improvements_20261110/test_candidates.py
uv run ruff check scratch/payn_improvements_20261110
uv run --with catboost==1.2.10 python scratch/payn_improvements_20261110/train.py --baseline /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_transductive --output /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_improvements
uv run python /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_improvements/source/assess.py --run /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_improvements
uv run --with catboost==1.2.10 python /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_improvements/source/present.py --run /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_improvements
```

A rerun needs a fresh output directory. **Next:** report the result and its amine-selection
limitation; any new method change is a separate experiment. No commit or push was made.

---

## 2026-11-10 — Original-style PAYN transductive development diagnostic

**Context.** Luka authorized execution of the Claude/ChatGPT aggregated protocol (ADR 033):
literature P, existing Chemlex validation pairs as U, original in-sample spies and final yield
regression, followed by a single frozen-score outcome join. This is spent-validation development
diagnostics, conditional on the historical outcome-dependent selection of the validation population.

**Done.** I counted allowed input projections before coding, wrote the protocol and 14 synthetic
tests, and implemented the experiment in `scratch/payn_transductive_20261110/`. All tests pass,
including the unmodified upstream PAYN threshold/RN methods, deterministic synthetic CatBoost fits,
and an end-to-end synthetic fit/freeze/join. Ruff passes. CatBoost 1.2.10 is used via uv --with,
without editing project dependencies or production src. I preserved the pre-existing journal edits.

I deduplicated P 11,396 -> 11,261 and U 2,615 -> 2,611 on flat pairs; P/U overlap is zero.
Five seeded P samples of 2,611 pairs use seeds 0–4, 20% spies, tolerance .05, depth 6,
1,000 trees, learning rate .05 and no validation set, early stopping or optimization. All models
score the complete U in sample. Primary scores are means across draws, never selected draws.
The old derived/ root is read-only; an attempted output mkdir there failed before any training.
I left it protected and used a new dated private output root instead.

**Freeze.** 41 files were frozen at 2026-11-10T12:33:31.600382+00:00, before outcomes.
Freeze manifest SHA256: `265e60bffde702c75efa78e568024c4a8e5439ec802178f20b4f4d480449bb24`.
The separate evaluator verified all hashes and read the validation endpoints once. No test or
HiTEA file was accessed. The run and evaluation manifests were verified again after completion.

**Result.** One duplicate flat pair has conflicting existing labels and was excluded by the
predeclared rule. N=2,610; 761 successes; prevalence 29.1571%; random expected hits@96=27.9908.

| Method | Hits@96 | Precision@96 | Enrichment@96 | ROC-AUC |
|---|---:|---:|---:|---:|
| PAYN | 48 | .5000 | 1.71485 | .58792 |
| P-only yield regressor | 55 | .57292 | 1.96493 | .55954 |
| P-vs-U classifier | 45 | .46875 | 1.60767 | .58639 |

PAYN enrichment 95% pigeonhole interval [0.97222, 2.53408]; precision [0.27167, 0.73363].
Paired precision differences: PAYN-random [-.00740, .42539], PAYN-P-only [-.33430, .21759],
PAYN-P-vs-U [-.14117, .16467]. All 2,000 bootstrap resamples were valid. No cutoff ties in the
three primary rankings. RN shares over the draws: .997319, .995787, .998085, .996936, .995787.
PAYN per-draw hits: 43,47,43,48,52; P-only: 20,44,48,41,32; P-vs-U: 47,50,49,47,49.
Mean-prediction rankings are not averages of per-draw hit counts.

**Interpretation.** PAYN descriptively enriches the top 96 versus random by 1.71x, despite almost
all U being RN. The substrate-bootstrap interval includes no enrichment, and this read establishes
no clear advantage over P-only or P-vs-U. P-only has the largest observed top-96 count. This is
neither calibrated yield prediction nor independent confirmation; no protocol is retuned afterward.

**Artifacts and regeneration.** Private run: `/Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_transductive`.
Frozen code: `source/`; models, input projections, seed membership, scores, config and environment
are in the run. `evaluation/` contains results and the private endpoint snapshot;
`presentation/report-sl.md` gives the user-facing report and `presentation/top96.png` the chart.
Commands from the repository root (a rerun must use a new output directory):

```sh
uv run --with catboost==1.2.10 pytest -q scratch/payn_transductive_20261110/test_protocol.py
uv run ruff check scratch/payn_transductive_20261110
uv run --with catboost==1.2.10 python scratch/payn_transductive_20261110/fit.py --datasets /Users/lukapraprotnik/University/Phd/Dataset/Datasets --output /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_transductive
uv run python /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_transductive/source/evaluate.py --run /Users/lukapraprotnik/University/Phd/Dataset/Datasets/experiments_20261110/private/payn_transductive
```

**Next.** Report this diagnostic as executed; any further method comparison is a new development
experiment. No commit or push was made, and historical scores were not overwritten.

---

## 2026-11-08 — Two candidate designs pass the label-free gates; none is shown to carry chemistry (the day's second entry)

**Context.** The entry below showed that PAYN's spy rule, with literature P and the plate as U, calls all of the
plate negative. Luka asked for different designs to be tried, using the papers in his Downloads folder. I gave one
brief to a Claude agent and a GPT agent, who worked independently: `scratch/briefs/phase2c_designs_brief.md`. The
setting was set (a), five draws, PAYN in-sample, labels not read. Each agent added a random-feature control, to show
what a blind design looks like on the gates.

**Done.** The code and aggregates are in `scratch/claude/designs/` (see its `out/summary.md`) and in
`scratch/gpt/designs/`. For example:

    uv run --with catboost --with optuna python scratch/gpt/designs/run_designs.py --design NAME

**Result.** Values are medians of G1 / G2 / G3 / G4. The gates are G1 0.05–0.70, G2 ≥ 0.50, G3 ≥ 0.50 and
G4 ≤ 0.70. Where both agents ran a design, the values are Claude | GPT.

| design | gates (G1 / G2 / G3 / G4) | P vs plate AUC |
|---|---|---|
| ECFP (control) | 0.998 / 0.036 / 0.850 / 0.415 \| 0.997 / 0.036 / 0.879 / 0.534, G1 and G2 fail | 1.000 |
| random features (control) | 0.057 / 0.634 / −0.004 / 0.013 \| 0.056 / 0.696 / 0.057 / 0.011, G3 fails | 0.50 |
| random code per substrate (Claude) | 0.999 / 0.018, fail | 1.000 |
| `morgan_centre` | 0.802 / 0.321 \| 0.792 / 0.330, fail | 0.97 |
| `morgan_near`, descriptors, neighbourhood P on ECFP (t 0.2–0.35) | G1 0.87–0.997, fail | 0.995–1.000 |
| mixed U (plate + literature U k10), ECFP | 0.269 / 0.732 / 0.493 \| 0.221 / 0.527 / 0.487, G3 fails | 0.9999 |
| **mixed U, `morgan_centre`** (Claude) | **0.236 / 0.768 / 0.637 / 0.133, all pass**; set (b): 0.266 / 0.769 / – / 0.195 | 0.965 |
| **neighbourhood P t = 0.4, `morgan_centre`** (GPT) | **0.571 / 0.795 / 0.946 / 0.148, all pass**; set (b): 0.428 / 0.802 / – / 0.130 | 0.886 |
| adversarial feature pruning (Claude) | 0.122 / 0.446 / 0.769 / 0.043, G2 fails; scores almost constant | 0.80 |

**Interpretation.** Where the agents overlap, they agree. Claude's random code per substrate is the clearest result:
a code that only tells substrates apart, with no chemistry, already separates P from the plate at AUC 1.000. Because
P and the plate share almost no substrates, no choice of features alone can close the gap. The two designs that pass
change something else. One changes what U is (mixed U). The other narrows what P is: only 166 literature pairs whose
acid and amine both have a plate neighbour at Tanimoto ≥ 0.4, against 2,615 U on set (a) and 2,929 on set (b).

Neither is shown to carry chemistry, and the gates cannot show that. The random control passes G1 and G2 while
knowing nothing. Mixed U puts about 100,000 literature U against 2,615 P, which is far from PAYN's 1:1. It is close
to the old pipeline, whose within-amine AUC was 0.50. Its plate scores barely vary within an amine (SD 0.003 against
0.008 overall), so I expect it to repeat that 0.5. The neighbourhood design rests on 166 positives. A label-free gate
passed by a weak model is not a working model.

**Next.** Luka decides. My proposal: each agent reruns the other's candidate. Then a labelled control on open data
with a built-in shift between P and U, so that I can see whether either candidate ranks positives above negatives
where the answer is known. Only then an ADR 033 with one design, and the single declared development read on
validation.

## 2026-11-08 — PAYN's spy rule marks almost all of the plate as reliable negative (label-free)

**Context.** The entry below predicted from P against U AUC 0.9999 that the spy rule would put nearly all of the
plate U below the threshold. A prediction is not a measurement, so I measured it. I gave one brief to a Claude
agent and a GPT agent, who worked independently: `scratch/briefs/phase2b_rn_share_brief.md`. Each followed PAYN's
code: 20 % spies, threshold = the spy score at index `int(n * 0.05)`, clip at 0.5, RN when score `<=` threshold.
Each used ECFP r=2 with 2 × 2,048 bits and CatBoost at depth 6, 1,000 iterations, learning rate 0.05, no Optuna.
There were five draws, seeds 0–4, and two variants: PAYN in-sample, and cross-fit (ADR 016). Labels were not read.

**Done.** For example, for the GPT agent:

    uv run --with catboost --with optuna python scratch/gpt/rn_share/measure.py --set validation
    uv run --with catboost --with optuna python scratch/gpt/rn_share/measure.py --set inventory

**Result.** The two agents agree to within the draw range on every gate. Values are median over five draws, Claude
/ GPT.

| U | variant | G1 RN share (gate 0.05–0.70) | G2 mixed amines (≥ 0.50) | G3 stability (≥ 0.50) | G4 size (≤ 0.70) |
|---|---|---|---|---|---|
| validation 2,615 | in-sample | 0.999 / 0.999 fail | 0.027 / 0.027 fail | 0.851 / 0.851 pass | 0.455 / 0.441 pass |
| validation 2,615 | cross-fit | 1.000 / 1.000 fail | 0.000 / 0.000 fail | 0.827 / 0.837 pass | 0.423 / 0.418 pass |
| inventory 11,396 | in-sample | 0.929 / 0.935 fail | 0.444 / 0.406 fail | not measurable | 0.016 / 0.024 pass |
| inventory 11,396 | cross-fit | 0.954 / 0.956 fail | 0.340 / 0.346 fail | not measurable | 0.025 / 0.034 pass |

The clip at 0.5 was never used. On validation, the 99th percentile of U scores (0.11–0.16) lies below the 5th
percentile of spy scores (0.16–0.42). Before drawing, 335 inventory rows whose flat pair is also in P were dropped.

**Interpretation.** The prediction holds, now as a measurement. The threshold is not the cause; the gap between
spies and U is. On the plate, the spy step calls all of U negative and leaves nothing to learn. Cross-fitting raises
the threshold and makes it worse, not better. G3 and G4 pass, but a stable ranking that sends all of U to negative
picks no wells. This is a spike with fixed settings, not the formal phase 6 run. Optuna would change the depth and
the learning rate, not the 0.9999 separation it rests on. **The port as designed, with literature P, ECFP bits and
the plate as U, cannot work.**

**Next.** Luka decides between a redesign (a new ADR before any measurement under it) and stopping, with B6 and the
negative results as the outcome.

## 2026-11-07 — Literature P and plate U are almost perfectly separable (phase 2 counts, label-free)

**Context.** Before any code of the PAYN port (U = the plate's candidate pairs), the plan asks for counts, a
timing and a first P against U AUC. If P and U separate almost perfectly, the spy step puts nearly all of U below
the threshold and the method has nothing to learn. I gave one brief, `scratch/briefs/phase1_2_brief.md`, to a
Claude agent and a GPT agent, who worked independently. Their code and outputs are in `scratch/claude/` and
`scratch/gpt/`. The same brief asked each to rebuild the within-amine test of the entry below from the ADR text
alone.

**Done.** Labels were not read for the counts. The commands are in each agent's folder; for example:

    D=~/University/Phd/Dataset/Datasets
    uv run python scratch/gpt/phase2.py "$D" --mode counts
    uv run --with catboost --with optuna python scratch/gpt/phase2.py "$D" --mode auc

**Result.** The two agents agree on every number below, to the digits shown.
- **Within-amine check:** both rebuilt the 70 amines, 7,398 comparisons, 41 dense amines and 6,517 comparisons. They
  also rebuilt every point estimate of the entry below, and B4–B6 exactly 0.5. The intervals differ from mine only
  in the third decimal (resampling order); for example primary [0.398, 0.611] and [0.400, 0.614] against my
  [0.3969, 0.6158].
- **P:** `all` 11,396, HATU 627; `max_yield` 0 null and 0 outside [0, 100] (median 64.9 for `all`). There are 135
  duplicate rows by flat pair in `all` and 4 in HATU. P, validation and the substrate table have `std_version` 2;
  the inventory table has no `std_version` column.
- **Overlap:** P shares 0 flat pairs with validation, and 21 of 94 validation acids and 6 of 112 validation amines.
  P `all` shares 267 flat pairs with the inventory. The inventory has 15,761 duplicate rows by flat pair. Eleven
  stereo keys have two standardised SMILES (`n_smiles` 2).
- **Timing** (M4 Pro): one CatBoost fit on 4,096 ECFP bits takes 4–5 s at depth 6 and 22–30 s at depth 10 on
  5,230 rows, and 9.5–12 s and 57–61 s on 22,792 rows. One arm of 510 fits takes 0.6–4.3 h on validation and
  1.4–8.6 h on the inventory.
- **P against U, out of fold** (5 folds by pair):

| U | pair AUC | acid bits only | amine bits only |
|---|---|---|---|
| validation (2,615 : 2,615) | 0.9999 | 0.998 | 0.9997 |
| inventory draw (11,396 : 11,396) | 0.988 | 0.958 | 0.958 |

**Interpretation.** The main risk the plan named has happened, before any code was written. A fingerprint model can
tell literature pairs from plate pairs almost perfectly, and from either substrate alone. The reason is visible in
the overlap: four in five plate acids and nineteen in twenty plate amines never occur in the literature P. Under
PAYN's spy rule this predicts that nearly all of U falls below the spy threshold, so the RN share fails gate G1
(at most 0.70). PAYN never met this, because its P and U came from one HTE set with the same substrates. The folds
were by pair, not by substrate, so the AUC may be slightly high; it cannot be far from this at 0.9999.

**Next.** I do not start the port as planned. Luka decides between measuring the RN share directly, changing the
design so that P and U share a chemical space, or keeping only B6 (see the reply of 2026-11-07).

## 2026-11-07 — No model ranks acids within an amine (ADR 008 item 6, first computed)

**Context.** ADR 008 item 6 pre-registered the primary test on 2026-10-22: pooled within-amine ROC-AUC, with a
pigeonhole bootstrap on flat keys, success if the interval excludes 0.5. The validation read of 2026-11-02 printed
only the pooled AUC over all pairs, so this test had never been computed. I compute it now, knowing the numbers of
that read (spy `morgan_near` 0.5503, B6 0.8221). The statistic, the success rule, the resamples (2,000) and the seed
(20261102) were all fixed before; nothing was chosen here.

**Done.** I wrote `scripts/counts/count_within_amine_aucs.py` with tests first
(`tests/test_count_within_amine_aucs.py`, 11 tests). Then I ran it on the frozen score tables, with the code at
`ca2f6da` plus that script:

    D=~/University/Phd/Dataset/Datasets
    uv run python scripts/counts/count_within_amine_aucs.py $D $D/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

**Result.** 2,615 pairs, 94 acid and 112 amine flat keys. The test is carried by 70 amines and 7,398 comparisons.
The dense subset has 41 amines with at least three of each class, and 6,517 comparisons. Both counts match ADR 008.
B4, B5 and B6 give exactly 0.5000 [0.5000, 0.5000], as they must.

| scorer | all amines | dense amines |
|---|---|---|
| naive `morgan` | 0.4483 [0.3614, 0.5314] | 0.4415 [0.3476, 0.5310] |
| naive `morgan_centre` | 0.5093 [0.4247, 0.5949] | 0.5070 [0.4187, 0.5979] |
| naive `morgan_near` | 0.4867 [0.4031, 0.5720] | 0.4906 [0.3998, 0.5854] |
| spy `morgan` | 0.5497 [0.4671, 0.6313] | 0.5456 [0.4548, 0.6347] |
| spy `morgan_centre` | 0.5020 [0.4245, 0.5829] | 0.5022 [0.4186, 0.5906] |
| **spy `morgan_near` (primary)** | **0.5065 [0.3969, 0.6158]** | 0.5097 [0.3914, 0.6306] |
| B0 random | 0.4877 [0.4131, 0.5664] | 0.4832 [0.4047, 0.5658] |
| B1 popularity | 0.5229 [0.4863, 0.5658] | 0.5279 [0.4896, 0.5733] |
| B2 `morgan`, HATU / all | 0.5483 [0.4609, 0.6364] / 0.5607 [0.4748, 0.6484] | 0.5519 / 0.5718 |
| B3 `morgan`, HATU / all | 0.5741 [0.4835, 0.6730] / 0.5234 [0.4281, 0.6245] | 0.5850 / 0.5305 |
| B7 size | 0.5816 [0.4694, 0.6969] | 0.5852 [0.4651, 0.7080] |
| B8 `morgan_centre`, HATU / all | 0.5147 [0.4463, 0.5844] / 0.4879 [0.4476, 0.5243] | 0.5154 / 0.4883 |

**Interpretation.** The primary test fails. No PU configuration and no baseline has an interval that excludes 0.5.
The primary arm sits at 0.5065, exactly where an amine-only rule sits. The dense subset tells the same story, so
this is not one-positive amines adding noise. With literature U, the whole pooled signal of 2026-11-02 comes from
ranking amines, which B6 already does better with no learning. This is a negative result and it is recorded as one.
It is also the baseline the PAYN port, with the plate as U, has to beat on this same statistic.

**Next.** Phase 2 of the PAYN port, all label-free: does CatBoost install on Python 3.13, how long does one fit
take, the `max_yield` counts, and the first pair-level P against U AUC.

## 2026-11-07 — The frozen inputs refit to the same ten tables at a clean commit

**Context.** Phase P0 closes when a refit from the frozen inputs gives the frozen tables back, run from a clean
commit so the result names the code that made it. An earlier run on 2026-11-06 gave 10 of 10 the same, but from a
dirty tree (`43f183f-dirty`), so it names no code. A first try at `ca2f6da` stopped when the Mac slept; its folder
`dev/reproduce_ca2f6da` is incomplete and I did not use it.

**Done.** At the clean commit `ca2f6da`, into a new empty dev root:

    D=~/University/Phd/Dataset/Datasets
    uv run python scripts/counts/reproduce_scores.py $D/derived $D/dev/reproduce_ca2f6da_run2 $D/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

The stages read a validation copy that holds only the key and side columns, no label (ADR 032). The script
refuses a dirty tree before it refits anything.

**Result.** From the output of the command above, 10 of 10 tables have the same `table_digest`:

| table | rows |
|---|---|
| `private/features/amide_coupling/substrates.parquet` | 11,345 |
| `pu/amide_coupling/pu_spy_{morgan,morgan_centre,morgan_near}.negatives.parquet` | 104,479 each |
| `private/scores/amide_coupling/HATU_DIPEA_DMF/pu_score_{spy,naive}_{morgan,morgan_centre,morgan_near}.parquet` | 287,215 each |

`reproduce_scores.json` records `git_commit` `ca2f6dab1224cd5d81d789a4cba92bef05348496` and has sha256
`4ef353ec08befed9b43aea865555e5c37fed433101540088066b40283f6fa105`.

**Interpretation.** The frozen inputs and the code at `ca2f6da` rebuild the feature table, the three spy negative
sets and the six score tables row for row. What is on disk can be regenerated by a named commit. This does not
bring back the feature table of the spent read of 2026-11-02, which was overwritten on 2026-11-03 (ADR 032 item 4).

**Next.** P0 is closed. Next comes the pooled within-amine AUC of ADR 008 item 6 on the existing configurations.
It reads validation labels, so it waits for my go-ahead. After that, the PAYN port (ADR 033 before any code).

## 2026-11-06 — Both data roots are frozen (the day's second entry)

**Context.** The first entry of today built the tools for a freeze. Nothing was frozen yet. ADR 032 says the
roots must be read-only before the manifest is written, so that "at this time" holds for the whole tree.

**Done.** At the clean commit 43f183f, in this order:

    git config core.hooksPath scripts/hooks
    chmod -R a-w ~/University/Phd/Dataset/Datasets/derived ~/University/Phd/Dataset/Datasets/derived_samples
    uv run python scripts/counts/freeze_manifest.py ~/University/Phd/Dataset/Datasets/derived ~/University/Phd/Dataset/Datasets/derived_samples ~/University/Phd/Dataset/Datasets/freezes/2026-11-06.json

No Parquet file was opened. Bytes only.

**Result.** From the output of `freeze_manifest.py` above:

| root | files | bytes |
|---|---|---|
| derived | 126 | 652,372,347 |
| derived_samples | 49 | 13,060,910 |
| total | 175 | 665,433,257 |

Manifest sha256 `5e1c822bf1e7f4f524778a427f8f2664f149b4bd3d9ffef2ce5721e660d174fc`, written
2026-11-06T09:15:19+00:00. A test write into each root was refused with Permission denied. The manifest is outside
the repo and is itself read-only. To undo: `chmod -R u+w` on the roots.

**Interpretation.** This freezes what is on disk today. It does not hold every input of the spent read of
2026-11-02, because the feature table was rebuilt on 2026-11-03 (ADR 032 item 4). `configs/paths/local.yml` still
points at derived_samples, so a sample run now fails loudly until it points at a dev root.

**Next.** Point `local.yml` at a new dated dev root. Record a golden baseline there. Refit the six configurations
from the frozen inputs and compare with `table_digest`.

## 2026-11-06 — The tools for a freeze exist; nothing is frozen yet

**Context.** Phase P0 of my plan. The feature table of the spent read was overwritten on 2026-11-03. Before anyone
writes to the data roots again I want a record of what is on disk. The order matters: a freeze must come before
the next write.

**Done.** `src/platepu/io.py` became the package `src/platepu/io/` (tables, paths, report). It is a pure move,
except that `_git_commit` became `git_commit`. New files:

- `io/manifest.py`: `file_manifest`, bytes only, never opens a table.
- `io/digest.py`: `table_digest`, the content of a table regardless of layout. It reads rows, so it never runs on
  the test side.
- `scripts/counts/freeze_manifest.py`
- `scripts/hooks/pre-commit`
- ADR 032

I had two agents, Claude and GPT, write this slice independently in separate worktrees. I ran each one's tests
against the other's code and adopted the Claude one. Its digest treated string and large_string alike, treated a
null list in fixed and variable layout alike, refused null keys, and did not depend on the Arrow IPC byte format.
After the reviews I cut it down: the digest got its own module, and 64 test cases collapsed.

**Result.** Regenerate with:

    uv run ruff check . && uv run ruff format --check . && uv run mypy src && uv run pytest -q

| check | result |
|---|---|
| pytest | 949 passed, 1 skipped |

Everything was checked on synthetic data only. No data root was read. The reviews by pr-reviewer and GPT found two
things:

1. Doubled compression suffixes passed the hook. Fixed.
2. The freeze is only point-in-time if the roots are read-only first. ADR 032 now says so.

Known limit, kept: the hook lists kinds of file, so `result.bin` or a tar archive pass.

**Interpretation.** `table_digest` has no caller yet. It gets one in the reproduction check; if it does not, it
should go. Nothing is protected until the hook is installed and the roots are read-only.

**Next.** Install the hook. Make both roots read-only. Write the manifest, and record its sha256 in the journal.
Then refit the six configurations and compare by digest.

## 2026-11-05 — The interval of the spent read was wrong and is corrected; the AUCs did not change

**Context.** The entry of 2026-11-02 quotes intervals from a function that collapsed each substrate draw into a
set. Multiplicity was discarded, and each resample held about 40 % of the pairs. That is a subsample
distribution. It is not Owen's pigeonhole bootstrap, which ADR 031 item 5 pre-registered. Nobody could have
caught it, because the script parsed argv at import and a test could not import it. The old entry says nothing is
re-run in search of a better figure. This re-read has one purpose, correcting the interval. It changes no score,
no model and no decision. I took this decision on 2026-11-05. The test side is untouched.

**Done.** One command, run once, at a9d9a4e plus the uncommitted corrected script:

    uv run python scripts/counts/count_pu_aucs.py ~/University/Phd/Dataset/Datasets \
        ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

2,615 pairs, 762 positive (29.1 %), 2,000 resamples, seed 20261102. The resampled units are 94 acid and 112 amine
flat keys. The script now refuses unless exactly the six ADR 031 tables are present. Atom-map stripping moved to
one helper, with no behaviour change.

A provenance fact. `scripts/features.py` wrote `morgan_near` as a variable-length list, because the width map
never named it. I fixed that on 2026-11-03. The fix rebuilt
`derived/private/features/amide_coupling/substrates.parquet` on 2026-11-03, after the six score tables were
written on 2026-11-02. The score tables were not rewritten. So the feature table on disk is not the file that fed
the read. By code reading, the change is the stored type only. The old file is gone, so I cannot compare them
directly. This computation reads scores and labels, not features, so it is unaffected.

**Result.** Same command as above. The last column is the 2026-11-02 subsample interval, kept for comparison, not
to be quoted.

| configuration | distinct scores | AUC | 95 % pigeonhole interval | 2026-11-02 subsample interval |
|---|---|---|---|---|
| naive, `morgan` | 2,251 | 0.4618 | [0.3925, 0.5294] | [0.4108, 0.5106] |
| naive, `morgan_centre` | 478 | 0.4825 | [0.4205, 0.5417] | [0.4377, 0.5242] |
| naive, `morgan_near` | 2,126 | 0.4697 | [0.4006, 0.5353] | [0.4179, 0.5212] |
| spy, `morgan` | 2,608 | 0.5243 | [0.4460, 0.6057] | [0.4653, 0.5805] |
| spy, `morgan_centre` | 595 | 0.6233 | [0.5509, 0.6977] | [0.5654, 0.6798] |
| spy, `morgan_near` (primary) | 2,603 | 0.5503 | [0.4519, 0.6376] | [0.4791, 0.6237] |

The six AUCs and the six subsample intervals are identical to the table of 2026-11-02. The same score tables were
read, and the old numbers reproduce.

**Interpretation.** The pigeonhole intervals are wider, as expected. The readings of 2026-11-02 that rest on
intervals still hold.

1. Spy `morgan_centre` tops out at 0.6977, still under B8 (0.7221).
2. Its interval still contains B7 (0.5982).
3. Every naive interval still covers 0.5.
4. `morgan_near` and `morgan_centre` still overlap: [0.452, 0.638] against [0.551, 0.698].

These remain interval-to-point comparisons, since the baselines' intervals are not in hand. This is still the
overall AUC. ADR 008 registers the within-amine statistic as primary, and I have not computed it. So the headline
"every PU configuration lost to every baseline" is not yet the registered comparison.

**Next.** Freeze both data roots with a manifest that states the feature-table overwrite. Refit the six
configurations from the frozen inputs to see whether any score moves (phase P0 of my plan). Then compute the
within-amine statistic (P1).

## 2026-11-02 — The single validation read was spent, and every PU configuration lost to every baseline (the day's last entry)

**Context.** ADR 031 fixed the protocol before I saw any number: the primary configuration, the metric, the
interval, and that all six configurations are reported whatever they score. It also records, before the read,
that a null result would be a contribution and not a failure, given the three published results in the memo
note of the same date.

**Done.** One command, run once:

    uv run python scripts/counts/count_pu_aucs.py ~/University/Phd/Dataset/Datasets \
        ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

2,615 validation pairs, 762 positive (29.1 %), 2,000 substrate resamples, seed 20261102. The script refuses any
file not named `validation.parquet`. Before the read I checked that refusal by handing it `test.parquet`. The
test side is untouched.

**Result.** AUC on the validation pairs, same command as above:

| configuration | distinct scores | AUC | 95 % interval |
|---|---|---|---|
| naive, `morgan` | 2,251 | 0.4618 | [0.4108, 0.5106] |
| naive, `morgan_centre` | 478 | 0.4825 | [0.4377, 0.5242] |
| naive, `morgan_near` | 2,126 | 0.4697 | [0.4179, 0.5212] |
| spy, `morgan` | 2,608 | 0.5243 | [0.4653, 0.5805] |
| spy, `morgan_near` (primary) | 2,603 | 0.5503 | [0.4791, 0.6237] |
| spy, `morgan_centre` | 595 | 0.6233 | [0.5654, 0.6798] |

Baselines, read on 2026-10-29 and not re-run today (point values; I do not have their intervals at hand):

    uv run python scripts/counts/count_baseline_aucs.py ~/University/Phd/Dataset/Datasets \
        ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

| baseline | AUC |
|---|---|
| B6 | 0.8221 |
| B4 | 0.7426 |
| B8 (class width) | 0.7221 |
| B2 (class width) | 0.632 |
| B7 (molecular size) | 0.5982 |

Spy minus naive on the same block (computed from the table above, no new run):

| block | difference |
|---|---|
| `morgan` | 0.0625 |
| `morgan_near` | 0.0806 |
| `morgan_centre` | 0.1408 |

**Interpretation.** Five readings.

1. Every PU configuration loses to every baseline. The best, 0.6233, sits below B2 (0.632), and its interval
   tops out at 0.680, under B8 (0.7221). This is an interval-to-point comparison, because the baselines'
   own intervals are not in hand.
2. Five of the six are below molecular size alone (B7, 0.5982) outright. The sixth, spy `morgan_centre`
   (0.6233), is above it as a point value, but its interval [0.565, 0.680] contains 0.5982, so it cannot be
   shown to be above size alone either.
3. The naive arm is at chance: 0.46 to 0.48, every interval covers 0.5. Ranking P against U carries no
   validation signal.
4. My prediction failed, in the opposite direction. ADR 031 records, written before the read, that I
   expected `morgan` to beat `morgan_centre` for fitted models. `morgan_centre` is the best of the six, and
   `morgan` is the worst of the spy arm. I wrote the prediction down so that it could fail, and it did.
5. The spy step bought something, and the question in ADR 016 item 2 now has a number. The spy arm beats
   the naive arm on all three blocks, by 0.06 to 0.14. It is a consistent gain from a low base, and not
   enough to matter.

One qualification. The block that the rule in ADR 030 selected (`morgan_near`, 0.5503) scored below the block
the rule disqualified (`morgan_centre`, 0.6233). Their intervals overlap, [0.479, 0.624] against
[0.565, 0.680], so by this project's own standard that is not a difference. The rule solved the tie problem it
was written for. The read does not show that it chose a worse block, and it does not show that it chose a
better one.

**Next.** Nothing is tuned and nothing is re-run in search of a better figure. That is what ADR 031 was
written to prevent. What follows is my decision, taken knowing the number: whether the project continues as
framed, and in what form the result is written up. The mechanism behind the null is already measured and
recorded. The P-against-U objective cannot separate reported failures from reported successes (AUC 0.46 to
0.48, ADR 027), so the model learned "looks publishable" and not "works".

## 2026-11-02 — The primary S2b model could not rank the plate; the block is the cause (the day's fifth entry)

**Context.** S2b ran for the first time today. The top 96 inventory pairs all had score 0.993091, shared by
1,300 pairs. That is a tie-break, not a prediction.

**Done.** Counted why. Then swept the class ratio. Then measured how many candidate pairs each block can tell
apart.

    uv run python scratch/count_top_tie_cause.py ~/University/Phd/Dataset/Datasets
    PYTHONPATH=scratch uv run python scratch/count_resolution_bar.py ~/University/Phd/Dataset/Datasets

**Result.** The 1,300 tied pairs have one feature vector between them. The ratio sweep did not help:

| effective class ratio | distinct scores in top 96 | note |
|---|---|---|
| 1:1.4, 1:2.8, 1:5.7, 1:10.0, 1:19.9 | at most 2 | top tie 5,292 at 1:2.8 |

Command for the sweep: the same run as the first command above (one script, both halves share a fit
setup, so they are comparable). Share of the 284,600 inventory pairs with a count vector no other pair
shares (second command above):

| d | inventory | validation | literature positives |
|---|---|---|---|
| 0 | 2.0 % | 27.5 % | 10.1 % |
| 3 | 68.3 % | 99.7 % | 71.9 % |
| 6 | 89.1 % | 99.7 % | 90.3 % |
| all | 91.0 % | 99.7 % | 97.7 % |

Full table in ADR 030, Context 4.

**Interpretation.** My hypothesis that the near-balanced spy ratio saturated the probabilities was wrong. The
representation is the cause: at d = 0 only 2 % of the plate's candidates are distinguishable. Validation
saturates at d = 3 and the inventory only at d = 6, so a rule built on validation would have missed it. I
decided, before any validation read, that the block is chosen by a label-free rule (smallest d within 5
points of the best resolution on the set to be scored). It gives d = 6 for amide coupling, and also at a
2-point margin. ADR 030 records it, and edits only the `Superseded by:` lines of ADR 014 and ADR 018. The
rule has been applied to one class only.

**Next.** Tests first, then add the block to `configs/features.yml` and `features/substrate.py`. Rebuild the
feature table, re-run S2a and S2b, and keep the `morgan_centre` tables for the comparison.

## 2026-11-02 — Stage S2a ran on the real data for the first time (the day's fourth entry)

**Context.** Until today the spy step was tested code with no entry point. `scripts/score_pu.py` did not
exist, so no S2a number existed either. The `n_draws` fix (ADR 029) is in, so the fit is weighted.

**Done.** Wrote `scripts/score_pu.py`, tests first (`tests/test_score_pu_script.py`, 14 cases). Gate:

    uv run ruff check .
    uv run ruff format --check . && uv run mypy src && uv run pytest -q

ruff and `ruff format --check` clean on 167 files, `mypy src` clean on 39, pytest 623 passed, 1 skipped. Then both
feature blocks, once each:

    uv run python scripts/score_pu.py amide_coupling ~/University/Phd/Dataset/Datasets/derived \
        --config configs/models/pu_spy_morgan_centre.yml
    uv run python scripts/score_pu.py amide_coupling ~/University/Phd/Dataset/Datasets/derived \
        --config configs/models/pu_spy_morgan.yml

Each wrote `<root>/pu/amide_coupling/<stem>.negatives.parquet` and `<stem>.negatives.report.json`, 104,479 rows
each = 102,200 U pairs + 2,279 spies. Time and memory are not in the report. I measured them by putting
`/usr/bin/time -l` in front of each `uv run` line above (shown here for the first):

    /usr/bin/time -l uv run python scripts/score_pu.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --config configs/models/pu_spy_morgan_centre.yml

| | morgan_centre | morgan |
|---|---|---|
| wall clock, real | 244.32 s | 262.36 s |
| maximum resident set size | 10,880,483,328 bytes | 11,731,271,680 bytes (of 51.5 GB) |

**Result.** Every figure below, except the 23.73 and the 0.1455 sourced after the table, is in the `.report.json` next to the table (the paths above). Both runs:
`spy_fraction` 0.20, `spy_recall` 0.95, `spy_scoring: out_of_fold`, `n_folds` 5, seed 20261102.

| | morgan_centre | morgan |
|---|---|---|
| spies | 2,279 | 2,279 |
| realised spy recall | 0.9504 | 0.9504 |
| threshold, out of fold | 0.0429 | 0.0426 |
| threshold, in sample | 0.0451 | 0.0449 |
| reliable negatives, out of fold | 15,250 | 14,031 |
| reliable negatives, in sample | 16,952 | 19,646 |
| share of U rows / of draws | 0.1492 / 0.1464 | 0.1373 / 0.1355 |
| marginal TV, acid / amine | 0.3405 / 0.3855 | 0.3754 / 0.3717 |
| mean heavy atoms, reliable / all U | 33.78 / 32.36 | 36.61 / 32.36 |
| single-partner share, reliable / all U | 0.3559 / 0.0000 | 0.3629 / 0.0000 |

Inventory grid, mean heavy atoms per pair, 284,600 pairs: 23.73 (validation 2,615 pairs: 38.66). Re-counted
today, `uv run python scratch/count_s2b_inputs.py ~/University/Phd/Dataset/Datasets`, output in
`scratch/count_s2b_inputs.out.txt`, count 3.

Spy-sweep share for this block at `spy_fraction` 0.20, tolerance 0.05, out of fold, mean of two seeds:
0.1455 (0.148268 at seed 20261030, 0.142818 at seed 20261031). Command, run 2026-10-30 on the cluster:
`bash scratch/run_spy_fractions.sh ~/University/Phd/Dataset/Datasets 4`; read from
`scratch/private/cluster/spy_sweep_full_f0.20_morgan_centre.csv`, column `rn_share_pairs`. The Mac run of the
same day, `scratch/private/spy_sweep_full_morgan_centre.csv`, gives 0.1455 for the same cell.

**Interpretation.**
1. The mechanism does what it was designed to do. Realised recall is 0.9504 against a configured 0.95: never
   below, barely above, which is the written tie rule (recorded in ADR 029). The out-of-fold share, 0.1492,
   is close to the 0.1455 the sweep of 2026-10-30 gave for this block at this fraction and tolerance. Two
   independent runs (cluster and Mac) agreed on that cell before the stage reproduced it, so the stage
   reproduces the instrument it was built from.
2. The cost of PAYN's in-sample choice is now a number, and on `morgan` it is large. ADR 016 item 1
   deviated from PAYN by scoring the spies out of fold and said the difference would be measured. In sample
   would call 19,646 rows reliably negative against 14,031 out of fold, 40 % more, same data, same threshold
   rule. On `morgan_centre` it is 16,952 against 15,250, about 11 %. ADR 016 can be cited with a figure.
3. The reliable negatives are not a random slice of U, in two ways that bear on the plate. The marginal
   distance from U is 0.34 to 0.39 on a scale where 0 is no shift, so the threshold undid much of stage U's
   matching. The design predicted this; now it is quantified. Second, the selected rows are larger (33.78
   heavy atoms against U's 32.36, and 36.61 on `morgan`, +4.3 there), while the inventory grid the plate is
   picked from averages 23.73. And they are thin: no substrate in all of U appears in exactly one pair,
   while 36 % of the selected set's substrates do. So the final model's negative class is systematically
   bigger and sparser than the pool it came from and the grid it will score. That is the strongest argument
   so far for the naive arm of ADR 016 item 2 being a serious candidate and not a courtesy: it never
   touches the reliable negatives, so it inherits neither bias.

**Next.** Stage S2b is unblocked, since the table exists: four runs, two arms on two blocks (ADR 028), tests
first. ADR 028's input list does not yet say that the S2a table carries the `weight` column (ADR 029), so
the spy arm reads its training weights from it and never joins back to U. It should say so.

Still open, and mine to decide: the 1,587 inventory pairs in U that steer the plate away from 0.56 % of the
grid; the feature table's licence gap; and whether stage S1's `config_sha256` moves from the file hash to
the value hash, so the column means one thing.

## 2026-11-02 — I ignored `n_draws` when I wrote `score/pu.py` on 2026-10-30, and fixed it (the day's third entry)

**Context.** Stage U writes one row per distinct pair and carries the repeats in `n_draws`. The spy step I
wrote on 2026-10-30 did not read that column. I found it today while writing the S2b design.

**Done.** Counted the table, listed where the code treats the draw as the unit, and made every S2 fit
weighted (ADR 029). Wrote ADR 028 (S2b config and its two arms) and the S2b subsection of
`docs/design/modeling.md` the same day.

Five places say the draw is the unit: `positives/unlabeled.py:151`; the stage U gate,
`scripts/unlabeled_literature.py:67` and `:71`; `scripts/counts/count_u_probes.py:88`;
`scratch/count_spy_threshold.py:111, 130, 140, 181` (so ADR 026 and the entries of today rest on a weighted
fit); and the P:U ratio 1:9.7, which is by draws.

**Result.** Command, run 2026-11-02:

    uv run python -c "import pandas as pd; u = pd.read_parquet('~/University/Phd/Dataset/Datasets/derived/unlabeled/amide_coupling/unlabeled_literature_k10.parquet', columns=['n_draws']); p = pd.read_parquet('~/University/Phd/Dataset/Datasets/derived/positives/amide_coupling/positives.parquet', columns=['family']); print(len(u), u['n_draws'].sum(), (u['n_draws'] > 1).sum(), u['n_draws'].max(), (p['family'] == 'all').sum())"

| quantity | value |
|---|---|
| rows | 102,200 |
| draws | 110,585 |
| rows with `n_draws` above 1 | 5,735 |
| largest `n_draws` | 58 |
| positives at the class width | 11,396 |

Fixture test, `uv run pytest tests/test_score_pu.py -q` (hand-built, every P-like pair shares one vector):

| | P-like spy score | reliable-negative share, rows | by draws |
|---|---|---|---|
| all weights 1 | 0.6394 | 0.500 | 0.500 |
| one P-like U pair at `n_draws` 50 | 0.3769 | 0.500 | 0.145 |

`uv run pytest -q`: 609 passed, 1 skipped. `uv run ruff check .` and `uv run mypy src` clean.

Rank-AUC of the U draws against P's marginal, weighted and not. Command, run 2026-11-02 (output in
`scratch/count_s2b_inputs.out.txt`; it loads the gate's own `rank_auc` from `scripts/unlabeled_literature.py`):

    uv run python scratch/count_s2b_inputs.py ~/University/Phd/Dataset/Datasets

| role | weighted by `n_draws` | gate certified | unweighted rows | drift |
|---|---|---|---|---|
| acid | 0.5049 | 0.5049 | 0.5211 | 0.0211 |
| amine | 0.5095 | 0.5095 | 0.5332 | 0.0332 |

A second, independent computation agreed to within 0.0003 (weighted 0.5052 and 0.5094; unweighted 0.5211
and 0.5332).

**Interpretation.**
- The unweighted code would have fitted a U the gate never certified. The gate measures its rank-AUC on the
  draw-expanded table, so its 0.5049 (acids) and 0.5095 (amines) certify the marginal of the draws. An
  unweighted fit sees the marginal of the rows, which the gate never measured, so the certificate does not
  transfer to the data the model would have been given. Measured afterwards, same day (command below), the
  row marginal drifts from 0.5 by more than the gate allows.
- The drift is a property of the row marginal, not of the fit. `gate_rank_auc_tolerance` is 0.02
  (`configs/models/unlabeled_literature_k10.yml`), so U as an unweighted fit would have seen it is U that
  `scripts/unlabeled_literature.py:125` refuses to write.
- No S2a run existed, so no reported number is wrong. The unweighted code would not have reproduced the
  spy-sweep measurement.
- Open: `score/pu_audit.selection_shift` still counts over rows (ADR 029, Consequences).

**Next.** Write `scripts/score_pu.py` and run S2a once. Then `score/pu_scores.py` for S2b (ADR 028). The
inventory-in-P counts of 2026-10-22 were re-run the same day with the command above; the new figures, and
the 1 validation pair and 1,587 inventory pairs found in U, are in `docs/design/modeling.md`, S2b.

---

## 2026-11-02 — A classifier trained on the question itself separates the 1,121 negatives; my reading of 2026-10-30 was wrong (the day's second entry)

**Context.** The entry below this one shows the P-against-U model cannot tell the 1,121 known negatives from
positives (AUC 0.46 to 0.48). On 2026-10-30 I read that as "the features carry no yield information". Today I
asked what a plain classifier trained on the question itself would do.

**Done.** Fitted positive against negative: 11,396 reported positives, 1,121 reported negatives,
`HistGradientBoostingClassifier(max_iter=200, early_stopping=False)`, 5 folds, both blocks, seeds 20261102 and
20261103. Only 333 of the 1,121 negative pairs have both substrates in stage F, so I featurised the other 792
substrates in the script, as `scratch/count_spy_threshold.py` does.

Command:

    uv run python scratch/count_pos_vs_neg.py ~/University/Phd/Dataset/Datasets <block> <seed>

**Result.** ROC-AUC, positive against negative:

| block | protocol | seed 20261102 | seed 20261103 |
|---|---|---|---|
| morgan | acid-grouped (Setting 3) | 0.7006 | 0.7077 |
| morgan | both sides unseen (Setting 4) | 0.6846 | 0.6872 |
| morgan_centre | acid-grouped | 0.6354 | 0.6121 |
| morgan_centre | both sides unseen | 0.5967 | 0.5684 |

Controls (same command): permuted labels mean 0.508 (null standard error about 0.009); summed heavy atoms
alone 0.4760.

**Interpretation.**
- My 2026-10-30 reading was wrong. It showed that a model trained on a different question cannot see the
  information. It did not show the information is absent.
- Caveat I cannot remove: a low-yield entry sits in the same scope table as its neighbours, and Setting 4
  removes shared substrates, not shared papers. Part of the margin may be "I recognise this scope table".
- Decision, mine, 2026-11-02, before any validation read: keep the pre-registered plan. The spy technique
  and `morgan_centre` stay primary; the negatives stay an instrument. I rejected switching to `morgan` (better
  by about 0.10 here, but the larger literature-against-lab shortcut, 0.859 and 0.879) and rejected training
  on the negatives. The finding goes into the paper as a result about the method.
- `configs/models/pu_spy_morgan_centre.yml` and `configs/models/pu_spy_morgan.yml` now exist, with
  `spy_fraction: 0.20`. The entry below says they do not; that was true when it was written. I fixed the value
  later today, after that entry. The reason: the measurement cannot choose the fraction, because the lift is far
  below 1 at every value (0.26 to 0.36 on morgan_centre) and the differences are at or near the seed spread.
  What does discriminate is the threshold's footing: 114 spies at 0.01, so the 95 % cut rests on about five
  rows, against 2,279 at 0.20, where it rests on about 114. The cost is nil, because stage S2b fits the final
  model on all of P; a larger fraction only thins the positives the spy classifier sees, leaving 9,117. So
  0.20, for that reason and not because PAYN used it.
- Reasons and the narrowing of ADR 024 item 1 and ADR 026 item 2: `docs/decisions/027-what-the-literature-negatives-can-and-cannot-measure.md`.

**Next.**
- `scratch/count_pos_vs_neg.py` is git-ignored. Whether it joins the published count scripts is open (ADR 011).
- A sentence on the scope-table confound for the paper's limitations.
- Whether a yield-aware objective is worth designing. Not decided.
- The validation read, naive arm beside the spy arm.

---

## 2026-11-02 — I kept the spy technique as the primary method before any validation read; the spy-fraction measurement is done and the check is weaker than ADR 026 says

**Context.** Two dates. The measurements below were run on **2026-10-30** (the cluster sweep between 18:09 and
18:32, the Mac run of the quartile file at 15:48). Only the choice of the method order was made on
**2026-11-02**, and that is what this entry's date stands for. The sweep is not today's work. ADR 026 item 5 owed a measurement of `spy_fraction` at our real P:U ratio, about 1:9.7. The
Chemlex validation read has not happened yet. Before it does, I had to settle one thing, because it cannot be
settled honestly afterwards.

**Done.**
- **Choice of the primary method, made today, before any Chemlex read.** I was offered two options. A: keep
  the spy technique as the primary method, as ADR 014 item 1 says. B: write an ADR superseding ADR 014 item 1,
  so that the naive P-against-U ranking could become the headline. I chose **A**.
- (Run on 2026-10-30.) Ran the spy-fraction measurement on the group cluster (reaction.uni-muenster.de, 32 cores, `OMP_NUM_THREADS=4`).
- Added `scratch/run_spy_fractions.sh`. It takes the Datasets root as an argument and refuses to run without
  it. That is the fix ADR 021 made for the published count scripts. `scratch/private/run_spy_all.sh` never got
  it: it hard-codes a Mac path and so runs only on the Mac.
- Added the mode `sweep_full_f<fraction>` to `scratch/count_spy_threshold.py`. The existing `sweep_full` mode is
  untouched, so every number already recorded from it still reproduces.

Command (eight processes: two blocks x four fractions, both seeds, both scorings; 28.5 minutes wall clock):

    bash scratch/run_spy_fractions.sh ~/University/Phd/Dataset/Datasets 4

**Result.**

*(a) The choice.* It was made before the validation read. That is the only thing that separates it from
choosing a headline on the strength of a result (ADR 008 item 6). So the spy technique stays primary. The naive
control of ADR 016 item 2 runs beside it. If the naive arm wins, I report it as "the choice of PU method changed
the answer by X", not as a substitution. ADR 014 item 1 stays as written; no superseding ADR is needed.

*(b) Lift* (share of the 1,121 known literature negatives caught, divided by the share of U called reliably
negative), tolerance 0.05, out of fold, seeds 20261030 / 20261031:

| block | f=0.01 | f=0.05 | f=0.10 | f=0.20 |
|---|---|---|---|---|
| morgan_centre | 0.364 / 0.330 | 0.277 / 0.299 | 0.316 / 0.348 | 0.259 / 0.275 |
| morgan | 0.296 / 0.236 | 0.182 / 0.228 | 0.164 / 0.217 | 0.221 / 0.288 |

Command: the one above.

| | value |
|---|---|
| seed-to-seed spread per cell, morgan_centre | 0.016 to 0.034 |
| seed-to-seed spread per cell, morgan | 0.046 to 0.067 |
| spies at f=0.01 | 114 |
| spies at f=0.20 | 2,279 |

Reliable-negative pairs, tolerance 0.05, out of fold, mean over the two seeds and both blocks (four rows per fraction):

| f | reliable-negative pairs |
|---|---|
| 0.01 | 20,071 |
| 0.05 | 19,123 |
| 0.10 | 17,798 |
| 0.20 | 14,190 |

Command: the one above. At f=0.01 the 95 % threshold rests on about five rows (5 % of 114).

*(c) Out-of-fold score quartiles, morgan_centre* (25 % / median / 75 %). These are from the **Mac run of
2026-10-30**, not the cluster run: `scratch/private/spy_sweep_full_morgan_centre.csv`, the row with
`seed == 20261030` and `scoring == "oof"`, columns `q_u`, `q_spy`, `q_neg` (a property of the fit, so they repeat
across the three tolerances in that file).

| set | quartiles |
|---|---|
| U | 0.054 / 0.070 / 0.081 |
| spies | 0.069 / 0.081 / 0.106 |
| the 1,121 known negatives | 0.069 / 0.081 / 0.114 |

Command for the quartiles (the Mac-only runner that `run_spy_fractions.sh` replaces):

    bash scratch/private/run_spy_all.sh

which for this file runs:

    uv run python scratch/count_spy_threshold.py ~/University/Phd/Dataset/Datasets morgan_centre sweep_full 20261030 20261031

`auc_n_vs_ptrain` (known negatives against training positives), out of fold, over all rows of the eight
`sweep_full_f*` CSVs of the cluster run: 0.4596 to 0.4802. Command: `bash scratch/run_spy_fractions.sh
~/University/Phd/Dataset/Datasets 4`, as above.

**Interpretation.**
- Every lift is far below 1. No fraction rescues the step.
- f=0.01 is highest on morgan_centre, 0.08 above f=0.20, against a seed spread of 0.03. On morgan there is no
  consistent order. Two seeds is thin. Every lift is far below 1, and the differences between fractions are at or near the
  seed-to-seed spread, except f=0.01 on morgan_centre. My own reading of what to do with `spy_fraction` is still owed.
- **This corrects how I read the lift on 2026-10-30.** I reported 0.27 as "three to four times worse than
  drawing negatives at random" and stopped. The arithmetic was right and the reading was incomplete. The known
  negatives are scored like hidden positives (their quartiles match the spies', not U's), and the model cannot
  tell a reported failure from a reported success (AUC 0.46 to 0.48). The low lift follows from the known
  negatives *being* published chemistry. The check cannot tell "the threshold cut the wrong subspace" from "the
  negatives look like positives".
- So the check of ADR 024 role 2 and ADR 026 item 2 is weaker than ADR 026 states. ADR 026 item 2 calls it "the
  only available check". It is available, but it does not discriminate. A superseding record is owed. It is not
  written: the interpretation, and what replaces the check, are mine to give.
- What the data does not show: that the spy step is wrong, or that it is right.

**Next.**
- Write the superseding ADR for ADR 024 role 2 and ADR 026 item 2 once I have settled my reading. [owed]
- `spy_fraction` is not frozen, so no `configs/models/pu_*.yml` exists yet.
- The cluster now holds a copy of `derived/` including `private/` (612 MB, `drwx------`, no Chemlex test
  split). Whether it stays is undecided.
- Run the validation read, with the naive arm beside the spy arm, as in (a).

---

## 2026-10-30 — The literature gave no value for `spy_fraction`; it said the spy step is a heuristic (the day's fourth entry)

**Context.** This is the fourth entry of today. Before choosing `spy_fraction` I asked for the literature on
PU learning without SCAR to be read. Two papers were read in full by an agent and written up as notes, which I
have not checked against the PDFs: `docs/literature/notes/bekker-2019-beyond-scar-propensity.md` and
`docs/literature/notes/kumar-2024-pulsnar-class-proportion-without-scar.md`. ADR 013 item 3 chose the spy
technique over estimating the class prior. ADR 019 established that SCAR fails here but named `e(x)`, SAR and
SNAR with no source.

**Done.**
- Read the two notes against ADR 013, 019 and 024.
- Checked each repository figure I cite against its record (ADR 008, 018, 020, 024; `docs/design/modeling.md`; the stage U entry).
- Wrote ADR 026. It supersedes nothing. I did not edit ADR 013, 019 or 024.

**Result.** No value for `spy_fraction`. Two findings.

Both principled routes out of SCAR need P and U to be separable. My sampler removes that on purpose.

| | figure | source |
|---|---|---|
| rank-AUC of literature frequency, acids | 0.5049 | stage U gate |
| rank-AUC of literature frequency, amines | 0.5095 | stage U gate |
| U pairs kept | 102,200 | stage U |
| literature-against-lab adversarial AUC, `morgan`, acids · amines | 0.859 · 0.879 | `scripts/counts/count_adversarial.py` |

Commands:

    uv run python scripts/unlabeled_literature.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --config configs/models/unlabeled_literature_k10.yml
    uv run python scripts/counts/count_adversarial.py <datasets root>

(The second takes its path argument as in ADR 020; I did not rerun either today. The values are those in the stage U entry and in ADR 018 and 020.)

- PULSNAR (Kumar and Lambert 2024) estimates α, the positive fraction among the unlabeled only, from `α_max = min(D_u_i / D_p_i)`. It needs the two densities distinguishable. If they nearly coincide α goes toward 1, and I could not tell that from "my matching worked".
- Bekker, Robberechts and Davis (2019) fit a propensity model by EM and say it "will work best if the classes are separable" (p. 9).
- Their U is not mine. They draw one sample and labelling acts on it (p. 2). I built 102,200 pairs around the published ones, so my U rows had probability zero of being labelled. Their weighted estimator is unbiased for the empirical risk on whatever set I hold (p. 5). That risk is under my sampler's marginal, not the plate's and not nature's. An EM on my tables would report my sampling design as publication propensity.

The size of the SCAR failure and the counterweight, both from Bekker et al., ROC-AUC, simulated bias (no command, authors' figures, via the note, Fig. 1b, p. 12):

| | SCAR-KM2 | SAR-EM | naive (U as negative) |
|---|---|---|---|
| diabetes | 0.500 | 0.659 | 0.632 |
| 20 Newsgroups | 0.603 | 0.891 | 0.859 |
| breast cancer | 0.971 | 0.983 | 0.992 |
| mushroom | 0.924 | 1.000 | 1.000 |

Naive beat SCAR-KM2 on 6 of 8 datasets. On four of the eight the whole question is worth under 0.05 AUC. The large wins are in two datasets.

SCAR-based α estimators usually underestimate for α of 15 % and above (Kumar and Lambert, § SNAR data, via the note). My α may be high:

| | figure | source |
|---|---|---|
| validation positive rate | 29.14 % of 2,615 | ADR 008; `docs/design/modeling.md` line 18 |
| PAYN unlabeled sets | 58–77 % positive | PAYN note, SI pp. S4–S6 |

No command for the last two rows: the first is from ADR 008's record, the second is the authors' figure via an agent note.

**Interpretation.**
- The spy step stays, and I now call it a heuristic for choosing reliable negatives, not an estimator. ADR 013 item 3 already said π was not honestly estimable. What is new is that the two methods built for the non-SCAR case both need the separability I removed.
- The failure Bekker et al. describe (p. 11) is a SCAR method choosing the wrong subspace to hit the right ratio. A spy threshold chooses how much of the space is reliably negative, so it could cut the wrong part while looking calibrated. Their data is simulated and not chemistry. I have not shown this happens here.
- The same paper says correcting the bias is often not worth much. The naive control of ADR 016 item 2 therefore stays, and is better motivated than when I wrote it.
- The 1,121 negatives of ADR 024 change standing. They were prudence. They are now the only check I have on the reliable-negative set.
- `spy_fraction` has to be measured. PAYN tuned 0.2 and 0.05 at P:U = 1:1 and mine is about 1:9.7. The research found nothing on how the threshold responds to that ratio. That is a statement about the search, which is not recorded in the repository.
- No code from either paper. Neither states a code licence in the paper. Reading a licence is not agreeing to a dependency.

**A correction from the same session.** The first reading of the recommender-systems literature on negative sampling had it that my sampler must be unusually rich in false negatives "by that literature's own logic". That does not follow, and the source was checked only after the claim was made. Hard negative sampling selects by **model score** — it takes what the model ranks highest, which is exactly why those items are often true positives; arXiv:2602.18759 names this the "False Negative Problem" and cites PinSage for it. My sampler matches on a **covariate**, the heavy-atom decile. Matching on size does not make a pair more likely to work; it makes it harder to tell apart **by size**. Those are different things. The closer analogy is the property-matched decoys of DUD-E, which the Chen note already covers (`docs/literature/notes/chen-2019-hidden-bias-dude.md`) — though that note's own wording is "closer to their control than to their failure", so reading it as "not hard-negative mining" is my inference and not Chen's sentence.

What that literature does give is the vocabulary and one clean decomposition: `y = o · r`, click equals exposure times relevance (Entropy 2025, 28(1):41, doi 10.3390/e28010041, CC BY 4.0, read through PMC12839574). For us that reads *published = someone tried and chose to report × it worked*. Both of those papers were read in this session — arXiv:2602.18759 as HTML, the Entropy one through PMC, where the fetch covered the first 100,000 of about 131,000 characters — but **neither has a literature note**, so they are session reading and not part of the record yet. Two further pointers were **not** read at all and are ids from the search alone: arXiv:2401.06452 (AutoML for PU learning, which treats the spy rate and tolerance as searched hyperparameters) and arXiv:1808.02180 (He et al., propensity falling with the probabilistic gap).

**Next.**
- Measure `spy_fraction` and the tolerance, and fix both before any Chemlex read, as ADR 023 fixed its split. Needs a count first; the sweep is not designed.
- Read the licence of both codebases at source. I will say separately whether I agree to either as a dependency.
- Open, not decided: α on the inventory grid (284,600 lab pairs, not marginal-matched; PULSNAR's support assumption is the trap); He et al., arXiv:1808.02180, for the propensity shape; whether SCAR can be tested (arXiv:2404.00145, pointed to in ADR 019). Nobody has read the first or the third.
- Check the two notes against the PDFs.

---

## 2026-10-30 — "44 % of P is never scored" was my error: every positive is scored once (the day's third entry)

**Context.** This is the third entry of today. ADR 023 says, as its headline, that about 44 % of P is never scored under the Setting-4 split, that "every positive is scored out of fold" becomes false, and that PAUC measures a subpopulation. I wrote that. When I explained the record I made it the headline, which went further than the drafting note did. ADR 023 also demanded eight counts before any code. I ran them today.

**Done.**
- Counted the scored and never-scored share of P at 3 × 3, at five partition seeds (20261030–20261034, nine cells each) and at 4 × 4. Then checked the zero with an independent fifteen-line computation.
- Compared scored against discarded P per cell, against a random-pair-subset null.
- Raked the test cells and measured what is left (ESS, zeroed rows, TVD, floor, key counts).
- Per-side sizes, base rate per cell, distinct fingerprints per candidate.
- The boosted tree at four budgets; the PSD checks in float64.
- Wrote ADR 025. I did not edit ADR 023 or `docs/design/modeling.md`.

**Result.** Commands:

    uv run python scratch/count_setting4_adr023.py
    uv run python scratch/count_setting4_adr023_extra.py
    uv run python scratch/count_tree_budget.py <seed> <stem>      # seeds 20261029-20261031 literature U, 20261029 both-sides control
    uv run python scratch/count_psd_kernels.py ~/University/Phd/Dataset/Datasets

Outputs are under `scratch/private/`.

The estimand (first two scripts):

| | measured |
|---|---|
| positives scored exactly once | 11,396 of 11,396 |
| never scored, 5 seeds and 4 × 4 | 0 |
| pairs discarded per cell | 0.4444 (= 4/9), range 0.4366 to 0.4593 |

The split is clean. Scored against discarded P, per cell:

| | median | range |
|---|---|---|
| CLES | 0.49–0.503 | 0.44–0.575 |
| KS | 0.04–0.07 | max 0.13 |
| null CLES (1/9 against 4/9 of P) | | 0.478–0.519 |
| null KS median | 0.02 | |

The raking is the real selection effect. 3.2 % of cell P pairs have no non-zero-weight U partner on a role (1,864 acid-side, 1,732 amine-side, of about 58,980). They are singletons and bigger: mean heavy atoms 19.6 against 18.4 (acid), 17.7 against 13.4 (amine).

Three figures of ADR 023 Context 4 were wrong, all optimistic (min / median / max over 45 sets):

| | ADR 023 | block | raked cell |
|---|---|---|---|
| U ESS | about 0.68 | 0.511 / 0.577 / 0.636 | 0.176 / 0.218 / 0.338 |
| U rows zeroed | 23–29 % | 21.2 / 25.7 / 30.5 % | 49.4 / 57.3 / 63.6 % |
| residual TVD | ≤ 0.0009 | ≤ 0.0011 | 0.011–0.063 acid, 0.013–0.051 amine |

The 0.68 had P in the numerator. The cell TVD has a floor, the share of P with no non-zero-weight U. Excess over the floor: at most 0.0074 (acid), 0 (amine). 2,000 raking passes instead of 200 change nothing to four decimals.

Bootstrap units after raking: cells 711 / 816 / 962 acids and 594 / 683 / 750 amines; blocks 2,637 / 2,843 / 2,999 and 2,159 / 2,287 / 2,448. ADR 023 cited 1,821 and 1,517, which are pre-raking.

Base rate per cell, P / (P + Σ raked U weight): 0.0882 / 0.0934 / 0.0970. On the ESS reading, 0.315 / 0.370 / 0.429.

Fingerprints per candidate inside the block (median): 438, 1,866, 3,573, 4,928, 5,740, 6,517, 6,879 for d = 0, 1, 2, 3, 4, 6, all. Strictly increasing in all 90 sets. No change to ADR 018 item 4.

Boosted tree (`count_tree_budget.py`): `morgan` is below `morgan_centre` at 120 and at 200 iterations in all four runs (0.008–0.017 at 120), mixed at 500, ahead at 1,500 in all four (0.005–0.026). `make_model` uses 200. The 120-iteration gaps are of the order of the fold SD (0.005–0.023). No paired fold differences were computed. Logistic regression on the same pool: 0.4780 and 0.4896.

PSD (`count_psd_kernels.py`, float64):

| | minimum eigenvalue |
|---|---|
| per-side Tanimoto, full sets, 4 cases | −6.4e-12 to −3.2e-15 (all at the floor) |
| Kronecker product, 12 samples | −3e-13 to +2.6e-2 |
| `min(k_A, k_B)`, d=0, n=1,000 | −0.21 to −0.28 |
| `min(k_A, k_B)`, d=all, n=4,000 | −7.83 to −7.97 (−2.5 % of λmax, 260–270 negatives) |

Known-answer controls passed (identity +1.000; `[[1,2],[2,1]]` −1.000; random 500×500 −16.98). Acid Gram rank at d=0 is about 258 (5,731 zero eigenvalues of 5,989); at d=all about 5,957.

**Interpretation.**
- The error was about a procedure and not a number. I counted that 44 % of pairs are discarded and did not ask what it is a fraction of. In ordinary *k*-fold nothing is discarded. Here each fold discards the mixed pairs for that fold, but the nine cells partition P, so every positive is tested once. What shrinks is the training set per fold, 4/9 instead of 8/9. The estimand does not change. The sentence for the paper is: each positive is scored once, by a model trained without its acid and without its amine.
- I caught it because ADR 023 asked for the count (its number 3). A claim about a procedure needs checking exactly as hard as a measured number does. I did not apply that to my own headline when I wrote it.
- The other three misses have a common cause: I carried a training-block measurement to the test cell. They are different objects. The cell is smaller, so the raking zeroes more of U and a floor appears that the block does not show.
- Because the cell TVD has a floor, a raw tolerance would measure singletons and not the raking. Luka's decision: block 0.002; cell, report the floor and set 0.01 on the excess over it (observed maximum 0.0074).
- The tree sentence changes from "underfits" to "its ordering depends on its budget". The 200 iterations in `make_model` sit in the inverting range, so the argument against the tree as instrument now rests on a printed number. It is still not paired and still not converged.
- A negative eigenvalue on a sample proves non-PSD. No negatives on a sample proves nothing. So the Kronecker form stands on the theorem and `min` is refuted by counterexample. The minimum stays K-NN-only.
- A trap: `score/baselines._side_similarity` is float32, whose rounding would show up as a negative eigenvalue. The next PSD check must build float64 Gram matrices.

**Next.**
- Add ADR 025 to the `Superseded by` field of ADR 023 (me, by hand).
- Put the corrected figures into the Setting-4 subsection of `docs/design/modeling.md`. Outstanding.
- Implement the Kronecker–Tanimoto kernel ridge fit; time one vec-trick product there, on the sizes in ADR 025 Context 6.
- ADR 023 number 9 (our fit against RLScore and a dense kernel, as a script) goes with the implementation.

---

## 2026-10-30 — Do the 1,121 literature negatives belong in training? No: they are an instrument (the day's second entry)

**Context.** This is the second entry of today. Reading that the 20 % cut-off had produced 1,121 pairs we know do not work, I asked how PAYN handles this, and whether it would be better to say "above 20 % is positive" and keep no negatives. Nothing was measured today for this entry. I read the PAYN note and checked the code. That is all of "Done".

**Done.**
- Read `docs/literature/notes/boser-2026-payn.md`. It is an agent summary I have not yet checked against the PDF line by line.
- Read `build_positives` and `build_reported` in `src/platepu/positives/build.py`. Nothing was run.
- Wrote ADR 024.

**Result.** These are readings, not measurements.

Counts, from the stage P run of 2026-10-29:

    uv run python scripts/positives.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --sources orderly --benchmark-labels ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/labels.parquet

| | n |
|---|---|
| positive | 11,396 |
| negative | 1,121 |
| total | 28,158 |

1,121 of 28,158 is 4 % (division of the two table values).

What the code does: `build_positives` writes P alone. The three labels live in `reported.parquet`. The docstring of `build_reported` names two purposes: stage U subtracts every reported pair, and the spy step reads the known negatives. So "no negatives in training" is already the design.

What PAYN does (note, page references as the note gives them):

| | PAYN |
|---|---|
| data | HTE, every well measured, true negatives known (p. 15069) |
| negatives | discarded on purpose, then rebuilt from U by spies (p. 15068–15069; SI p. S11) |
| spy rate / tolerance | 0.2 / 0.05 (SI p. S25) |
| RN yield | synthetic 0.0 % (SI p. S14) |
| class prior | not estimated (p. 15068–15069) |
| P:U | 1:1, excess discarded (SI pp. S11, S16) |
| "U = negative" baseline | lost to positives-only (SI p. S14) |
| RN false negatives, Stevens | about 50 % (SI p. S24) |

The one thing PAYN has that I do not: ground truth over U, so it can measure RN precision (p. 15071). My U is constructed.

**Interpretation.**
- The simplification I proposed would cost exactly one thing. Stage U would still subtract the 1,121, because it subtracts every reported pair whatever its label. What would go is role 2: using them to check the spy threshold. They are the only real failures I have, and they stand where PAYN's HTE truth stands.
- Reasons against training on them are in ADR 024 item 3, all from `uv run python scratch/count_2x2_control_levels.py`: 68 % and 63 % of reports missing temperature and time, and the spread of conditions. That last one I first wrote as `[n]`, because I had a figure in hand but no written source for it — and that placeholder is what saved it. Looking for the source, in that run's own saved output `scratch/private/control_levels_out.txt` line 116, I found that the number I remembered, 2,164, counts distinct keys among all **28,633 kept reports**, while the population my argument is about — the **12,517 observed pairs** — spans **1,531**. Right field, right file, wrong population. The distribution is the better argument anyway: one key holds 3,488 of those pairs and 849 keys hold a single pair, so the reported failures sit in a long tail of one-off conditions rather than beside the positives under a shared protocol.
- That same output confirms the `yield_kind` claim a second way, which I was not looking for: on every level of control, demanding that the four cells share `yield_kind` removes no design that demanding they share `time` had not already removed — 833 and 833, 522 and 522, 489 and 489. That is what a constant field does, and it is a cleaner demonstration than my grep for the literal string.
- Nothing is measured about checking the threshold or the model on these negatives. They are intended uses. The negatives are biased, so any precision I get from them is biased in a direction I cannot name.
- A mistake in my own notes: `docs/design/modeling.md` line 372 says the P:U question "goes to ADR 008". ADR 008 does not contain it. I noted this in ADR 024 and did not edit either file.

**Next.**
- Decide spy rate and tolerance, P:U 1:1 or full, the prior, and PAYN as a baseline. All four are open.
- Fix the dangling pointer: `docs/design/modeling.md` line 372 sends the P:U question to ADR 008, which never received it. Its line 372 also still gives ~1:242, which is the inventory U; the literature draw is 1:9.7 at line 635. Both want a pass, in their own commit.
- Count how many of the 1,121 would be lost if the negative rule were less strict.

---

## 2026-10-30 — The information axis is cut as a Setting-4 split, and RLScore stays a reference

**Context.** ADR 022 item 4 left the estimator of the information axis open. Yesterday I measured four things that say the axis as ADR 018 item 3 wrote it cannot be built as written: the acid-grouped folds test Setting 3, blocking reopens the frequency shortcut, and the probe I built to size the bias failed. The three scripts are in `scratch/` and not published, so the numbers are written out here and in ADR 023. Today I fixed the split, the raking, the estimator and the controls before any selection number exists. I also tried the authors' implementation, RLScore, to see whether it could be the estimator.

**Done.**
- Wrote ADR 023 and the subsection "The information axis — the Setting-4 protocol" in `docs/design/modeling.md`.
- Fixed the split at 3 × 3 before any selection number exists.
- Installed RLScore in an isolated throwaway environment outside the project, and ran `CGKronRLS` on a synthetic task.
- Corrected one sentence in `modeling.md`: `score` imports `features.blocks` and `io`, not nothing from `platepu`.

**Result.**

What the acid-grouped folds test.

    uv run python scratch/count_setting4_split.py

| | |
|---|---|
| test pairs with an amine seen in training, P and U, 5 folds, 5 CV seeds | 100 % |
| test pairs with both sides unseen | 0 |
| amine seen in a training positive, P / U | 68 % / 93 % |
| distinct amines / pairs | 4,658 / 113,596 |

What the 3 × 3 Setting-4 split leaves (20 partition seeds).

| | |
|---|---|
| pairs discarded | 44 % |
| training block | about 51,100 pairs |
| test cell | about 12,400 pairs |
| smallest test cell | 1,025 P, 9,776 U, 1,821 acids, 1,517 amines |
| 4 × 4: discarded / test cell | 37.5 % / about 7,000 pairs |
| 2 × 2: discarded | 50 % |

The frequency shortcut inside a block, and the raking.

    uv run python scratch/count_shortcut_probe.py

| | |
|---|---|
| rank-AUC of P above U by in-block frequency | 0.538–0.570 |
| by full-P frequency (stage gate: 0.5049 acid, 0.5095 amine) | 0.495–0.516 |
| marginal TVD before raking | 0.17–0.24 |
| marginal TVD after raking (200 passes) | ≤ 0.0009 |
| frequency rank-AUC after raking | 0.4999–0.5000 |
| block U pairs given weight 0 | 23–29 % |
| U effective sample size / nominal | about 0.68 |

    uv run python scratch/count_shortcut_probe_extra.py

| | |
|---|---|
| identity-only oracle, acid side, pair-level folds | 0.189 |
| shuffled labels, same folds | 0.498 |
| `d = all`, fitted in sample, reweighted arm (10,943 distinct fingerprints, 11,345 substrates) | 0.5001 |

The RLScore investigation. The install commands and the version output were not saved; I have the observations and not the logs, which is a gap.

| | |
|---|---|
| licence | MIT (Pahikkala and Airola, 2008–2016) |
| PyPI 0.8.1 on Python 3.13 | does not build, `longintrepr.h` |
| GitHub master on Python 3.13 | installs |
| `CGKronRLS` on SciPy 1.18.1 (project: SciPy 1.18.1, scikit-learn 1.9.1, numpy 2.5.3) | fails at runtime, `_xp` not set on `PairwiseKernelOperator` |
| `CGKronRLS` on SciPy 1.14.1 | runs |

A synthetic pure-interaction task: label = sign of one feature on each side multiplied, so no marginal signal. 3,000 pairs, 1,200 observed, 600 train, 600 test, seed 0. The Kronecker kernel there is the product of two linear per-side kernels.

I first ran this out of the session scratchpad, which would have left the two numbers citable but not reproducible — the mistake this whole day has been about. So the script now lives at `scratch/probe_kronecker_reference.py`, its docstring carries every step of building the reference environment, and it runs in either stack, computing whichever half that stack allows:

    $PROBE/.venv/bin/python scratch/probe_kronecker_reference.py   # the Kronecker half
    uv run python scratch/probe_kronecker_reference.py             # the additive half

| | AUC |
|---|---|
| `CGKronRLS`, Kronecker kernel | 0.9575 |
| logistic regression on the concatenated sides | 0.5658 |

The additive figure needed checking twice. In the reference environment scikit-learn 1.9.1 sits beside SciPy 1.14.1, which are not tuned to each other, and that half threw divide-by-zero and overflow warnings — so I re-read it in our own stack, where it is clean. Both give 0.5658, so the warnings did not move it. I would not have known that without looking.

**Interpretation.**
- The estimand changed, and that is the main result of the day. Under the 3 × 3 rule about 44 % of P is never scored, so "every positive is scored out of fold" in ADR 018 item 3 is false. The axis measures the Setting-4 subpopulation of P. I first wrote this down as a price. It is not a price. It changes what the number means, and the paper has to say it. Whether it is a sentence or a problem depends on a count I do not have: scored against discarded positives on literature frequency and heavy-atom count.
- The 0.5001 at `d = all` shows only that the one-sided marginal shortcut is gone. It does not show that U is clean, and the pairing is what the axis is meant to read. I also have nothing that shows the raking does not remove real pair signal while it removes marginal signal; zeroing 23–29 % of U is not neutral on the pair distribution. So the planted-interaction control is a gate and not a diagnostic.
- I rake the test cell as well as the training block. Otherwise the test cell keeps the 0.538–0.570 and the figure is partly a frequency reading. I have not measured the raking on a test cell. The 23–29 % and the 0.68 are from the training blocks.
- `λ` is fixed across the seven candidates, for the reason I gave against the Gaussian `γ`: otherwise there are seven instruments.
- Binarised Tanimoto, to keep one similarity in the project. I add the product beside the minimum in the model-free reading and do not touch the minimum, so ADR 020's 0.6843 stays.
- I corrected a claim of my own. I had said the boosted tree "already reported `morgan` below `morgan_centre` at 120 iterations". ADR 020 does not say that. Its 0.4780 against 0.4896 is the linear model, and the tree is there only as a 0.58–0.61 range. What ADR 020 does carry is that the tree underfits 4,096 sparse columns at 120 iterations, and the rejection rests on that alone. The per-candidate tree ordering has to be printed before I publish the clause.
- RLScore is not a dependency. Its licence is fine. The reason is the install and the SciPy contract. It needs GitHub master on Python 3.13 and then fails on our SciPy, and the fix would be a downgrade of a core library or a shim on a library I would then maintain. I write our own conjugate-gradient fit (about one module and one test module) and check it against RLScore in the isolated environment. The 0.9575 against 0.5658 reproduces ADR 020's claim in miniature. It is a synthetic control and not a result about our data.
- Two claims I use are not verified: that a product of PSD kernels is PSD and that Tanimoto on binary vectors is a kernel. If the Gram matrix has a negative eigenvalue the estimator clause fails.

**Next.**
- Counts first (CLAUDE.md §8), listed in ADR 023 Consequences: per-side counts in blocks and cells; the raked block and cell over 5 partition seeds, which also fix the TVD tolerance; the share of P never scored and how it differs from the scored; the tree's ordering of the seven candidates from `scripts/counts/count_block_ladder.py`; the minimum eigenvalue of the Gram matrices; one iteration's cost at n ≈ 51,100; the base rate per test cell.
- Put the synthetic probe into `scratch/` so the 0.9575 and 0.5658 can be regenerated.
- Open and not decided: where the code lives under `score/`, whether the protocol writes a table through `io`, whether the winner's stage F column is added before or after the Chemlex agreement check, whether the three scratch scripts are published (each hard-codes a path, ADR 021 item 2).
- The `Superseded by` lines of ADR 018 and ADR 019 still need a pointer to 023.

---

## 2026-10-29 — Can the interaction concordance index be the information axis? I counted: no

The day's third entry. The first two are below it and I do not edit them.

**Context.** I read Pahikkala et al. today (note: `docs/literature/notes/pahikkala-2025-interaction-concordance-index.md`). Their interaction concordance index works on a complete 2×2 design, two acids by two amines with all four outcomes observed. It ignores the per-side main effects, and Proposition 1 proves that an additively separable predictor scores exactly 0.5. Our information axis is plain ROC-AUC and has no such property. So I asked whether the measure can be computed on our data. Both counting scripts are in `scratch/` and not published, so the numbers are written out here and in ADR 022.

**Done.**
- Round one: counted complete 2×2 designs in the literature positives and negatives and in the Chemlex validation split, on flat keys. Checked the method against brute force on a hand-made example and on 70 random cells (seed 0).
- Round two: objection that a literature design mixes four papers. Counted the designs again at four levels of control.
- Wrote ADR 022 with the decision and the open items.

**Result.**

    uv run python scratch/count_complete_2x2_designs.py

| | literature | Chemlex validation |
|---|---|---|
| acids × amines | 6,138 × 5,015 | 94 × 112 |
| observed pairs | 12,365 | 2,611 |
| matrix density | 0.00040 | 0.248 |
| complete 2×2 designs | 10,495 | 505,865 |
| admissible, binary | 1,573 | 151,670 |
| fully crossed | 42 | 5,945 |
| admissible, continuous | 10,445 | 393,663 |

Literature observed pairs: 11,396 positive plus 1,121 negative, 12,365 after flat keys collapse 152 duplicates. A U row is a missing cell, so U contributes no design. Stereo keys move the counts by 4–7 % (literature) and 1–4 % (Chemlex).

    uv run python scratch/count_2x2_control_levels.py

| level of control | complete | admissible | fully crossed |
|---|---|---|---|
| none | 10,495 | 1,573 | 42 |
| same condition family (HATU/DIPEA/DMF) | 1,035 | 160 | 0 |
| same `condition_key` | 5,066 | 876 | 27 |
| same grant-week file (upper bound) | 3,395 | 597 | 21 |
| index gap ≤ 10 (proxy) | 2,977 | 543 | 17 |

The admissible share barely moves: 15.0 % baseline, 15.5 % family, 17.3 % `condition_key`, 17.6 % file.

Three findings.
- The document level cannot be measured. ORDerly has no patent id here. `source_document` is a grant-week block, 489 values, one `grant_date` each. So 597 is an upper bound and 543 an unvalidated proxy. Neighbouring reports at index gap 1 share agents and solvents 24 % of the time, a random pair in the same file 3.3 % (seed 0).
- The 597 designs come from 29 files. The largest holds 227, the top two about 65 %, 10 files hold one design each. 12 of the 21 crossed designs come from one group. 209 acid pairs hold the 597, 98 of them one design each. All of this is from `scratch/count_2x2_control_levels.py`, the command above — it is the only one of the three scripts that reads `extracted_from_file`, `grant_date`, `yield_kind` or `temperature`, so it is also the source of the 489 grant-week files, the 24 % against 3.3 % adjacency check, the 68 % and 63 % missing temperature and time, and the 5 × 43 and 23 × 11 group shapes. `scratch/count_complete_2x2_concentration.py` gave the baseline concentration instead: 937 acid pairs, 706 with one design, largest 144, over 485 acids and 286 amines.
- In HATU/DIPEA/DMF there are 160 admissible designs and 0 fully crossed.

Also: `yield_kind` reads "isolated" for every report with a yield, so yield comparability cannot be checked. 68 % of 28,633 kept reports have no temperature, 63 % no time.

**Interpretation.** The measure cannot be the P-versus-U axis. That is the first reason and the sharper one: U has no observed outcome, so there are no designs there, not too few. The second reason is inside the literature: the controlled subset is unmeasurable at the document level, concentrated, and has no unambiguous design in the condition I model. This is a negative result and I record it as one (ADR 022 items 1 and 2).

One lead, not a result. The surviving designs sit in what look like single-patent library tables: 5 acids × 43 amines (159 designs), and 23 acids × 11 amines over 93 cells at 37 % density (12 crossed designs). If that is right, patents hold small dense condition-controlled matrices, close to miniature HTE plates. I did not check the structures and these counts cannot.

Where the measure does fit is evaluation, on Chemlex validation and on the plate, where 151,670 admissible designs under one condition make it well estimated. I recommend that but have not decided it. It changes the pre-registration, so it has to be decided before the plate. ADR 022 item 3.

**Next.**
- Decide whether IC-index enters the evaluation (ADR 022 item 3), before the plate.
- Fix the estimator for the primary information axis before looking at any candidate's number (item 4). Candidates from the Viljanen note: Kronecker product pairwise kernel, Poly2D, Gaussian pairwise kernel, boosted tree with capacity.
- Decide whether `scratch/count_2x2_control_levels.py` is published. It would first need the §3 path fix from ADR 021 item 2.
- Unexplored: a real patent identifier from raw ORD or USPTO. Nobody has looked.

---

## 2026-10-29 — Where the validation overlap is removed: nowhere, and `leak_substrate` counted pairs

A second entry for the same day. It is a separate piece of work and it corrects a number in the entry below it, which I do not edit.

**Context.** data-guardian audited today's eight commits and raised one advisory it could not resolve. The stage F report lists overlaps between the positives and the Chemlex validation split (acid 17, amine 6, on stereo keys). The stage P report gives `leak_substrate = 215`. The guardian could not find the code that removes these overlaps from training. If the overlap were unhandled, every validation number measured so far would be contaminated. So I settled this before anything else.

**Done.**
- repo-scout traced every path through the code. I read `docs/design/` in parallel to compare intent with implementation.
- Read `src/platepu/positives/build.py` for what `leak_substrate` counts.
- Renamed the two keys: `leak_substrate` → `leak_pairs_one_side`, `leak_pair` → `leak_pairs_both_sides`.
- Regenerated the stage P report and checked that both tables are unchanged.
- Re-measured how many validation pairs have both substrates in P, against the rebuilt P.
- Wrote the rule into `docs/design/modeling.md`, new subsection under the stage F report, "The substrate overlap is reported and never removed". It is not restated here.

**Result.**

The answer to the guardian. There is no code path that filters P, the library, U, the feature table or the stage S pair assembly by membership in the validation split. Every row is kept and the overlap is only counted. This is intended.

Why. Dropping training rows because they appear in the validation set means reading the validation set to decide what may be trained on. The evaluation set then chooses the training set. That is leakage turned around, and harder to notice because it looks like caution. The design already said this for stage U ("Stage U must not … subtract the validation pairs from U — that last would use Chemlex labels to build training data"). It had never said it for P or F. That gap is why the guardian looked for code that should not exist.

What is enforced is validation against test. Validation is every labelled family row whose flat acid key and flat amine key are both absent from the test side. `scripts/benchmark_split.py` aborts if the two sides share one substrate (0 shared acids, 0 shared amines). Substrates shared between P and validation are a different thing and are allowed. The task is a pair, no validation pair is in P, and a real plate reuses known building blocks in new combinations.

What `leak_substrate` counts. It does not count substrates. `src/platepu/positives/build.py` builds a boolean mask over pairs and sums it. So 215 is the number of P pairs that share at least one substrate with Chemlex, and with all of Chemlex, test side included, not with the validation split. I read the name and not the code, and I reported 215 as substrates. The table "Chemlex leakage, substrates" in the entry below carries the same mistake. That entry stays as it is; this is the correction.

Stage P report with the new keys. Command:

    uv run python scripts/positives.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --sources orderly --benchmark-labels ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/labels.parquet

| key | n |
|---|---|
| `leak_pairs_one_side` (was `leak_substrate`) | 215 |
| `leak_pairs_both_sides` (was `leak_pair`) | 0 |

`positives.parquet` (12,023 rows across families) and `reported.parquet` (28,158 rows) are byte-identical to copies taken before the rename. Check: `pd.testing.assert_frame_equal` on each pair of files. The rename changed a name and nothing else.

Three implementations of "overlap" exist, and they answer three different questions. That is why 215 and 17 / 6 looked contradictory.

| where | key space | unit | measured against |
|---|---|---|---|
| stage F, `overlaps` | stereo | substrate keys | the family validation split |
| stage P, `leak_pairs_*` | flat | pairs | every labelled Chemlex row, test included |
| `scripts/unlabeled.py`, `share` / `pair_groups` | flat | pairs | the family validation split |

A worked case of the incomparability. At the class width, 21 of 94 validation acids are in P on flat keys, where stage F reports 17 on stereo keys. Flat keys merge stereoisomers, so a flat comparison can only match more. Both numbers are right.

The figure the paper needs: how many validation pairs have both substrates in P at all, read against the rebuilt P. Command:

    uv run python scripts/unlabeled.py amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

| width of P | both in P | one | neither |
|---|---|---|---|
| class, all conditions (what the model trains on) | 18 | 602 | 1,995 |
| HATU family | 0 | 28 | 2,587 |

Of 2,615 validation pairs. Flat-key substrate overlap at the class width (same command):

| | in P | of |
|---|---|---|
| validation acids | 21 | 94 |
| validation amines | 6 | 112 |

The design document had carried "50 of 2,615" since 2026-10-22. That was measured before the 20 % cut-off took P from 28,158 reported pairs to 11,396 positives. It is 18 now. The same rebuild moved the inventory U from 284,595 pairs to 284,600, and the lab pairs in P from 7 to 2, because a smaller P subtracts less (same command).

Gate after all of it:

    uv run ruff check . && uv run mypy src scripts && uv run pytest

`ruff check` clean, `mypy` 61 files clean, `pytest` 491 passed and 1 skipped.

**Interpretation.**

The overlap is a property of the data to report, not a defect to filter. The model is allowed to know a substrate. It is not allowed to know a validation pair, and it does not. No new ADR is needed. ADR 010 is Accepted and names the old keys, but it already states "The counts now mean distinct pairs", so the rename implements that record and does not reverse it. ADR 010 is left as it is. Its text now names keys that no longer exist, and this entry is the redirect, in the same spirit as ADR 011 item 3.

I renamed `leak_pair` too, although it never misled me. Fixing only the first key would move the trap, not remove it. A reader meeting `leak_pair` beside `leak_one_side` would reasonably assume one counts pairs and the other counts sides.

I considered merging the three overlap implementations into one function and decided against it. It would be tidier and would satisfy §5, but it would touch three stages and their reports and would not produce one new number. The protection is the table above, written into the design document, so that nobody puts two of these figures in one sentence.

The lesson of the day, and it has now happened four times. Today I wrote down a number that the command beside it would not reproduce: B8 at 0.7226 against 0.7221 (a transcription slip); the three descriptor tables in ADR 018 and the comparison in ADR 012 (both measured on a feature table that a rebuild replaced hours later); and now 215 read as molecules when the code counts pairs. Each time I caught it the same way, by running the published command again and not trusting the number beside it. I had treated "every number carries its command" as traceability, a way back to the source. It is a check, and it is worthless unless the command is actually re-run. A number with a command nobody re-runs is as reliable as a number with no command.

**Next.**
- The information axis for the block selection: PAUC with Owen's pigeonhole bootstrap (ADR 019 item 4), and wiring `score/axes.py` into `scripts/counts/count_adversarial.py`, which the consequences of ADR 018 record as outstanding.
- `CLAUDE.md` is 203 lines against its own limit of 200. Which rule goes is my call.
- The anchor ablation still owes its last step: a model trained on U against one trained on U2, scored on Chemlex validation. It cannot be done until stage S2 exists.

---

## 2026-10-29 — Yield cut-off at 20 %, stages P, U and F rebuilt, B8 implemented, and an anchor ablation that found nothing

Two days of work, one entry, because nothing was committed in between.

**Context.** I decided that a reaction works above 20 % yield. `min_yield_pct` had been left null for exactly this. Every table downstream of P depended on the old P, so they all had to be rebuilt. Reading Chen et al. then raised a worry: a model may read our construction of U and not the chemistry. I wanted a control for that, and I wanted the reading rule fixed before I measured.

**Done.**
- Set the cut-off in `configs/classes/amide_coupling.yml`. A yield outside (0, 100] is rejected with its own reason (`yield_out_of_range`), before the cut-off is applied. Without that, 453 pairs would enter P on a report above 100 %. The worst reading was 56,524,596, almost certainly a mass in the percent field.
- Added `reported.parquet`: every reported pair with its label. Stage U must subtract all of them, not only P.
- Rebuilt stage P, stage U and stage F.
- Implemented B8 as B2 on the centred block: one function with a block argument, not a second copy.
- Measured how much information the descriptors carry, and tried to compress `morgan` two ways.
- Wrote the anchor ablation: a second rule, `size_stratified_both_sides`, that replaces both sides of a pair from their own size deciles (`configs/models/unlabeled_both_sides_k10.yml`).
- Wrote ADR 020 from a measurement made on the way (below).

**Result.**

Stage P. Command:

    uv run python scripts/positives.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --sources orderly --benchmark-labels ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/labels.parquet

| | n |
|---|---|
| positive | 11,396 |
| negative | 1,121 |
| unlabeled | 15,641 |
| total | 28,158 |
| rejected, `yield_out_of_range` | 465 |
| rejected, `below_min_yield` | 1,141 |

| | before | after |
|---|---|---|
| Chemlex leakage, pairs | 1 | 0 |
| Chemlex leakage, substrates | 567 | 215 |
| HATU family | 1,177 | 627 |

Stage U on the smaller P. Command:

    uv run python scripts/unlabeled_literature.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --config configs/models/unlabeled_literature_k10.yml

| | value |
|---|---|
| pairs kept | 102,200 |
| draws | 110,585 |
| rejected | 3,375 |
| gate, acid | 0.5049 |
| gate, amine | 0.5095 |
| single-partner substrates | 67 % to 72.2 % |
| simulated null | 0.0718 to 0.0842 |

Stage F, rebuilt because `in_positives` still described the old P. Command (the stage scripts take `.../Datasets/derived`; the Chemlex benchmark lives under `.../Datasets/derived_samples`):

    uv run python scripts/features.py amide_coupling ~/University/Phd/Dataset/Datasets/derived \
        --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

| | before | after |
|---|---|---|
| substrates | 22,050 | 11,345 |
| adversarial problem, acids, lit : lab | 11,203 : 189 | 5,570 : 249 |

B-series after the rebuild. **These AUCs read the Chemlex validation labels. Unlike everything else in this entry, they are not label-free.** Two steps. First the score table:

    uv run python scripts/score_baselines.py amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived \
        --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

then `uv run python scripts/counts/count_baseline_aucs.py ~/University/Phd/Dataset/Datasets ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet` (it refuses any file not named `validation.parquet`).

| baseline | AUC | moved? |
|---|---|---|
| B4 | 0.7426 | no |
| B6 | 0.8221 | no |
| B7 | 0.5982 | no |
| B8 (new, at class width) | 0.7221 | not comparable |
| B8 (new, at family width) | 0.7247 | not comparable |

B8 had been quoted in accepted records at 0.7115 as the bar S2 must clear. `grep` found it in no source file.

Correction, written later the same day before anything was committed: that grep proved nothing, and the
conclusion I drew from it was wrong. 0.7115 does have a source — ADR 015 item 1 measured it from the
production path, `nearest_pair_scores` on `morgan_centre`, together with 0.6317 for B2 — and a measured
output is of course not a literal in `src/`. The right word is **superseded**, not unsourced: 0.7115 and
0.6317 are the pre-cut-off pair, 0.7221 and 0.632 are the same two after the rebuild. I have corrected
ADR 031 and ADR 030 and `modeling.md` to say so before they were committed. The lesson I actually earned
here is narrower than the one I wrote down: searching the code for a number only tells you whether someone
hard-coded it, never whether a command produced it.

I first wrote 0.7221 down as 0.7226. I caught it by re-running the published command before committing, which is the second transcription error of the day and the argument for publishing the command next to every number.

ADR 012 has a transcription error. It gives 0.730 and 0.776 for the nine descriptors from `count_adversarial.py`. Command: `uv run python scripts/counts/count_adversarial.py ~/University/Phd/Dataset/Datasets` (the Datasets root, without `derived`; the count scripts join it themselves).

On the **pre-cut-off** feature table, the one ADR 012 itself used:

| | ADR 012 | the command |
|---|---|---|
| nine descriptors, amines | 0.776 | 0.735 |
| `descriptors + size` (the row below) | — | 0.776 |

Acids and both `morgan` values matched exactly there, so on that table the slip is one row in ADR 012 and nothing more.

Then the 20 % cut-off rebuilt stage F to 11,345 substrates, and **none** of ADR 012's provenance figures reproduces any more:

| block | ADR 012 (pre-cut-off) | the command today |
|---|---|---|
| `morgan`, acid · amine | 0.864 · 0.870 | 0.859 · 0.879 |
| nine descriptors, acid · amine | 0.730 · 0.776 | 0.721 · 0.700 |

The amine descriptor figure moves most, 0.776 down to 0.700, and that one matters: ADR 012's argument is that the hand-written descriptors carry *more* provenance on amines than the rooted fingerprint does. On the rebuilt table they carry **less** — 0.700 against `morgan_centre`'s 0.733 — so the direction of that claim reverses. I am not editing ADR 012. Per ADR 018's consequences this goes into a further ADR once the provenance axis is published properly, and `score/axes.py` is the first half of that work.

I checked that the table is the cause and not my own refactor: `git show HEAD:scripts/counts/count_adversarial.py`, the committed version, run on the same table prints the same figures as the rewired script on every row.

The descriptor question. Commands: `uv run python scripts/counts/count_bit_frequency.py ~/University/Phd/Dataset/Datasets`, `uv run python scripts/counts/count_fold_width.py ~/University/Phd/Dataset/Datasets`, `uv run python scripts/counts/count_centre_distance.py ~/University/Phd/Dataset/Datasets`.

I first ran these three before the stage F rebuild, on 22,050 substrates, and re-ran them
on the rebuilt table before committing. All three shapes survived; every number moved.

| block | distinct fingerprints among 11,345 substrates | bits per substrate |
|---|---|---|
| `morgan_centre` | 615 | 3.0 |
| `morgan` | 10,943 | 34.2 |

| compression of the full fingerprint | distinct |
|---|---|
| frequency floor, any useful threshold | 10,943 |
| re-fold, width 32 | 10,697 |
| re-fold, width 8 | 62 |

| bonds from the reacting atom, 0 to 6 | distinct |
|---|---|
| | 615 · 2,613 · 5,229 · 7,474 · 8,862 · 10,263 · 10,943 |

The measurement behind ADR 020. Balanced pool, 3,000 positives against 3,000 unlabeled pairs, 5-fold. Command: `uv run python scripts/counts/count_block_ladder.py ~/University/Phd/Dataset/Datasets`.

| feature set | anchored U | unanchored control |
|---|---|---|
| frequency, both sides | 0.5640 | 0.5547 |
| size alone | 0.5011 | 0.5329 |
| the nine descriptors | 0.5843 | 0.6080 |
| `morgan_centre`, both sides | 0.4896 | 0.4915 |
| `morgan`, both sides | 0.4780 | 0.4616 |

Pipeline control. Command: `uv run python scripts/counts/count_pipeline_control.py ~/University/Phd/Dataset/Datasets`.

| literature against lab, `morgan` | this path | published script | shuffled folds |
|---|---|---|---|
| acids | 0.859 | 0.859 | 0.858 |
| amines | 0.879 | 0.879 | 0.882 |

Binarising the counts changes nothing (0.4896 stays 0.4896).

The anchor ablation. Commands:

    uv run python scripts/unlabeled_literature.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --config configs/models/unlabeled_both_sides_k10.yml
    uv run python scripts/counts/count_anchor_ablation.py ~/University/Phd/Dataset/Datasets

The nearest-neighbour method lives in the tracked module `src/platepu/score/pair_knn.py`, and the script that produced these numbers is `scripts/counts/count_anchor_ablation.py`.

| | anchored U | control |
|---|---|---|
| size correlation, pair sides | −0.363 | −0.358 |
| size correlation in P | −0.377 | |
| size correlation, the sampler ADR 015 rejected | | +0.003 |
| nearest-neighbour AUC, K = 5, `morgan_centre` | 0.5668 | 0.5596 |
| nearest-neighbour AUC, K = 5, `morgan` | 0.6867 | 0.6843 |

K = 1 loses everywhere, so Chen's two-cluster signature is absent.

**Interpretation.**
- The cut-off made P smaller and cleaner. Leakage to Chemlex went to 0 pairs. It also made the popularity shortcut worse (single-partner 67 % to 72.2 %), and the null rose with it. That is why the gate is a multiple of a null and not an absolute number.
- B4 to B7 did not move. That is the control that says the rebuild behaved.
- Resolution cannot trade bias against information: a frequency floor does nothing and re-folding is a cliff, not a slope. Only what the descriptor looks at can. Locality does it.
- Fingerprints at 0.5 on the balanced pool are correct, not broken. The model cannot represent the interaction, and the pairing is all that separates P from U. ADR 020 records this and the rule it gives.
- The anchor contributes nothing these probes can find. The reading rule was fixed before any measurement: every readout a comparison, never a level, and a difference below 0.05 not a difference. By that rule all differences above are noise. This does not prove the sampler is clean. It says these probes did not find a leak.

The part worth keeping, and it is not a number. Five times these two days I built an instrument that measured itself and not the data:
- a boosted tree too short for 4,096 columns;
- a linear model that cannot represent the interaction the task is made of;
- before those, a probe blind by construction;
- a criterion no correct sampler could meet;
- a classifier on one monotone feature.

Three times I was saved only because the value was impossible: a richer fingerprint cannot score below the poorer one contained in it, and a classifier cannot fall below chance on honestly split data. Twice I was saved by a control written in advance. Those two are the results I trust.

Each time the correct rule already existed somewhere in the project and I reached for a function that did not carry it. It is the same defect I removed in the morning, when four copies of "fingerprint column to matrix" became one. It came back twice before evening.

I also made two wrong diagnoses in a row for the same symptom, unshuffled folds and then raw counts. Both were guesses. What ended it was a control with a known answer, not a sixth fix.

**Next.**
- Publish the seven count scripts cited above under ADR 011 (decided at the end of the day; ADR 021 records it). Every command in this entry now names a tracked path, which closes the gap I had already found once in this file.
- Commit this, split by topic.
- The single Chemlex check the ablation plan still owes.
- Stage S2, with interaction capability as an elimination criterion (ADR 020). The bar to clear is the nearest-neighbour 0.6843 on `morgan`.

---

## 2026-10-28 — Stage U built: the unlabeled space for amide coupling, after five decision records written before it existed

**Context.** The first commit landed on 2026-10-23. Since then I planned the whole of stage S2 and locked it in five decision records, written before any of it existed. Once a model has been fitted, a choice about how to judge it is no longer a choice.

- **ADR 013** fixes the shape of U: drawn from literature substrates, P subtracted on flat keys, the spy technique, both fingerprints, B8 declared.
- **ADR 014** fixes the order methods are tried in. PAYN is primary, the others are secondary. A secondary that wins is a finding, not a substitution. It names `morgan_centre` the primary feature block.
- **ADR 015** replaced the sampler after measurement (below).
- **ADR 016** makes the spy step cross-fitted. It also turns off a hidden validation split that the learner would otherwise have enabled by itself above 10,000 rows.
- **ADR 017** demotes a probe from a gate to a diagnostic.

**Done.**
- Counted the class-wide cross-product and how often each molecule is reported.
- Found that matching per-role marginals is not enough, and replaced the sampler.
- Built stage U: `src/platepu/positives/unlabeled.py`, `scripts/unlabeled_literature.py`, `configs/models/unlabeled_literature_k10.yml`, and `tests/test_unlabeled_literature.py`, written first (47 tests collected now; see Result).
- Ran it on the real amide-coupling data.

**Result.**

The size of the space. Command:

    uv run python scripts/unlabeled_literature.py amide_coupling ~/University/Phd/Dataset/Datasets/derived \
        --config configs/models/unlabeled_literature_k10.yml

The roots differ on purpose: this script takes `.../Datasets/derived`, the count scripts below take `.../Datasets` and join `derived` themselves. Copying one root into the other command gives a missing-file error.

The table is read from the `positives` block of the report this command writes (`derived/unlabeled/amide_coupling/unlabeled_literature_k10.report.json`). Three rows are arithmetic on that block, not fields in it.

| | n | from the report |
|---|---|---|
| acids | 11,543 | `acids` |
| amines | 9,959 | `amines` |
| class-wide cross-product | 114,956,737 | 11,543 × 9,959 |
| positives | 28,158 | `pairs` |
| acids in exactly one reported pair | 67.4 % | 7,785 / 11,543 (`single_partner_acids`) |
| amines in exactly one reported pair | 67.3 % | 6,704 / 9,959 (`single_partner_amines`) |

U has to be sampled. A uniform draw would let a classifier separate P from U by how often a molecule is reported, not by whether the pair fits. That is the provenance problem of ADR 008 in a different feature.

The size finding. The literature is disassortative in size: a complex fragment is coupled to a simple building block. Command (section 1 of its output; the independent-draw rows are section 2):

    uv run python scripts/counts/count_u_probes.py ~/University/Phd/Dataset/Datasets

| | value |
|---|---|
| corr(size_acid, size_amine) in P | −0.388 |
| same in U, both sides drawn independently | +0.001 |
| classifier on the two heavy-atom counts, independent draw | 0.640 |
| B2 for comparison — not from this script, see below | 0.632 |
| B7 for comparison — not from this script, and from nothing committed | 0.598 |

B2 (0.632) is printed by `scripts/counts/count_b2_vs_b3.py`, under the heading "is B3's equal AUC at both P widths one vector or two?" (the line `B6 0.822 vs B2_class 0.632`):

    uv run python scripts/counts/count_b2_vs_b3.py ~/University/Phd/Dataset/Datasets

B7 (0.598) has no committed command. ADR 010 keeps metrics against a benchmark label out of the stage report, and only the B2-versus-B3 question got a published comparison script, so this AUC exists only in a run nobody can repeat.

The decile numbers I quoted here earlier (0.510 and −0.390) came from a prototype sampler; the checks table below carries the measured ones.

Stage U on the real data. Command:

    uv run python scripts/unlabeled_literature.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --config configs/models/unlabeled_literature_k10.yml

| | value |
|---|---|
| draws | 274,534 |
| pairs kept | 253,896 |
| rejected | 2.50 % |
| time | 2.6 s |
| substrates absent from U | 0 |

Checks on that run (same command; the diagnostics come from the script's report):

| check | role | value |
|---|---|---|
| rank-AUC of one side's raw literature frequency | gate | 0.5036 |
| joint popularity probe | diagnostic | 0.539 |
| joint size probe | diagnostic | 0.489 |
| U's size correlation | diagnostic | −0.373 (P: −0.388) |
| joint popularity probe on a uniformly drawn U | reference | 0.908 |

Tests. The agent that wrote them had first checked them against a throwaway reference sampler kept outside the repository. That caught two tolerances of its own that were wrong. The count now:

    uv run pytest tests/test_unlabeled_literature.py --collect-only

| | n |
|---|---|
| tests collected | 47 |
| of those, `def test_` functions | 40 (the rest are parametrised cases) |
| of those, written for the two defects below, before the fix | 4 |

**Interpretation.** I nearly stopped once the per-role marginals matched. That closes the popularity shortcut, but a model could reach 0.640 on two heavy-atom counts having learned no chemistry. The spy threshold would then pick as "reliable negatives" the pairs whose sides are similar in size, which is a publishing habit. Replacing one side at a time from the same decile removes that.

The part worth keeping: three times in this one verification I set up the instrument wrongly, not the thing being measured.

1. I first wrote the size probe as the sum of the two sides. The sum reads 0.498 even on a U I knew was broken, because anti-correlated sizes sum to about the same as uncorrelated ones. A probe that cannot fail is not a check.
2. I set "the popularity probe must read about 0.5" as a pass criterion. No correct sampler can meet it. A U whose joint structure matched P's in every respect would be P, so something must differ, and a classifier with enough features will find it. Closing the size axis only made the degree axis visible. Stratifying that would reveal a third and remove real chemistry each time. This is why ADR 017 makes it a diagnostic. The 0.908 on a uniform U is what gives the 0.539 its meaning.
3. I measured the gate with a classifier on one monotone feature. On this draw it returned 0.3758, an AUC below 0.5 on a feature whose own rank-AUC is 0.5036. Classes are at 1:9.7 and the distributions are nearly identical, so there was nothing to fit and it fitted fold noise. The gate is the rank-AUC of the feature itself. A model belongs only where a probe has more than one feature and cannot be ranked. (Command: the one above, section 4 of its output.)

Why the numbers moved. The first figures (+0.003, 0.377, 0.892, 0.538, 0.493) came from probes in `scratch/` that I have since deleted. The script published in `6a58b84` (ADR 011) is now the only instrument for the probes, and every probe figure here is one it prints. The other tables name their own command, the one exception being B7's AUC above, which has none. From here a number without a committed command counts as not reproduced. It is the same lesson as the 0.984 in ADR 008.

Each time I was about to conclude something about the data that was a property of the instrument. I wrote that into the design, not only the number.

**Two defects in commit `3c80ac7`.** I caught both just after it went in.

1. `_pools` raises `KeyError: nan` instead of a named error when `pd.qcut` cannot bin the sizes. This happens when every substrate of a role has the same heavy-atom count, or when a substrate in the feature table has a NaN `n_heavy_atoms`. The existing `missing` check does not catch the second case.
2. `subtract_p_on` is parsed into the config and never read. The keys are hard-coded in `SIDES`, so a config saying `key_stereo` would run and silently subtract on flat keys.

The fix is written and green, tests first (the 4 tests above failed before it). I am not making the key functional. Stereo subtraction is a case the data does not have (CLAUDE.md §8).

- `src/platepu/positives/unlabeled.py` gained a `SUBTRACT_ON = "key_flat"` constant.
- `unlabeled_pairs` refuses any other `subtract_p_on`, next to the existing `match` refusal.
- `_pools` has a guard that raises `ValueError` naming the role's column and how many substrates fell in no bin.
- That one check covers both causes, a constant heavy-atom count and a NaN `n_heavy_atoms`. This is why there is no separate branch for the missing-size case.

Gate after the fix:

| gate | result |
|---|---|
| `uv run ruff check .` | passed |
| `uv run ruff format --check .` | 124 files already formatted |
| `uv run mypy src scripts` | success, 51 source files |
| `uv run pytest` | 411 passed, 1 skipped |

This is the third time this month that a check turned out to be decorative, after "the gate was a docstring".

**Next.**
- Stage S2: the spy step and the first PU model.
- Still open, on purpose: the five known positives in the inventory U under flat keys, and the positives table still deduplicated on stereo keys.

---

## 2026-10-23 — Review and optimisation pass before the first commit: a yield filter that passed every missing yield, a faster B2, an ADR number that does not reproduce

**Context.** Nothing is committed yet. Before the first commit I ran four reviews in parallel: a full project code review, a silent-failure hunt, a performance review and a comment-accuracy review. This entry records what they found and what I changed.

**Done.**
- **Performance.** Baseline B2's reduction selected rows before columns and so built a 5,000 × 11,543 intermediate it never needed. It now selects the positive columns first. A reference-oracle test, `tests/test_score_baselines_oracle.py`, freezes the old reduction and asserts `np.array_equal`, not `allclose`.
- **Not taken.** A threaded variant would have reached 1.3 s. I left it out. It would be the only concurrency in the file that produces a published number. It would also read the CPU count, so the same code would behave differently on my laptop and on the cluster. That is hidden state (§5).
- **Yield filter.** It was `notna() & (yield < minimum)`, so a reaction with no recorded yield survived every cut-off. I added a rejection reason, `no_yield`, applied only when a cut-off is set.
- **Seven more silent failures closed, tests first** (16 failing tests before any code; no command for that count):
  1. The atom-mapper's output was matched to its input by position and never checked. A reordered output would have attached one reaction's mapping to another's hash permanently and invisibly.
  2. Cache part files were numbered from zero on every run, so a second source silently replaced the first.
  3. An all-failed shard was cached as "mapping failed" forever. The cache keys on the reaction hash and is never retried.
  4. `subprocess.run` discarded the child's stderr and had no timeout.
  5. An empty benchmark reported leakage as 0/0, indistinguishable from "checked, none found".
  6. A misspelled split value would have put every labelled row into validation while the seal looked intact.
  7. The labels report still averaged `positive_share` over the test side. I had believed this fixed the day before and had written a comment saying so.
- **Three blockers in my own work of 2026-10-22:**
  1. I moved `build_chemlex_like_fixtures.py` from `scratch/` into `scripts/counts/`. Its path depth broke (`parents[1]` where the new location needs `parents[2]`). The script that ADR 011 names as the evidence that no CC BY-NC-ND row is in the repository died before writing anything. That is the §9 promise unkept for the second time in one day.
  2. `scripts/counts/count_b2_vs_b3.py` still read the pre-ADR-009 benchmark path.
  3. Five known HATU-family positives sit in the unlabeled space under flat keys. U is subtracted from P on stereo keys, while our fingerprints are chirality-blind.
- **Stereo question, counted** (below).
- **Feature blocks measured on two axes** (below).
- **Re-ran the adversarial validation quoted in ADR 008 and 009** (below).

**Result.**

Stage S1, B2 reduction. Command: `uv run python scripts/score_baselines.py amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet`

| | before | after |
|---|---|---|
| time, stage S1 | 89.2 s | 23.9 s |
| peak memory | about 4.3 GB | about 0.2 GB |
| score rows | 2,872,100 | 2,872,100, byte-identical |

Byte-identity checked with `pd.testing.assert_frame_equal` on the old and new score tables.

Yield filter, positives of the amide-coupling class. Command: `uv run python scripts/positives.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --sources orderly --benchmark-labels ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/labels.parquet`

| cut-off | before | after |
|---|---|---|
| none | 28,158 | 28,158 |
| ≥ 10 % | 27,822 | 12,636 |
| ≥ 20 % | 27,033 | 11,843 |

In ORDerly 20,662 of 38,459 reactions (53.7 %) have no yield at all.

**Interpretation of the yield result.** A 20 % cut-off looked like it cost 4 % of the positives. It costs 58 %. This is the most consequential finding of the pass, and it is not about speed. `configs/classes/amide_coupling.yml` still has `min_yield_pct: null`, with the note that these sizes are reported before choosing. So this was exactly the number that was going to make that decision, and it was wrong.

Stereo collapse of class-wide pairs (`family == "all"`, 28,158 pairs). A group is a set of rows that share a flat pair key but differ on the stereo pair key. Command: `uv run python scratch/count_stereo_collapse.py` (no argument)

| | groups | rows | share |
|---|---|---|---|
| groups, all | 352 | 732 | 2.6 % of rows |
| size 2 | 325 | | |
| size 3 | 26 | | |
| size 4 | 1 | | |
| safe to merge | 200 | | 57 % of 352 |
| not safe to merge | 152 | | 43 % of 352 |

Safe to merge, 200 groups:
- 104: one record drawn flat, another with a wedge; partner achiral.
- 96: single assigned centre on the varying side (a true enantiomer pair); partner achiral.

Not safe to merge, 152 groups:
- 43: single R/S on the varying side, partner carries an assigned centre (diastereomeric pair).
- 40: two or more assigned centres on the varying side, partner achiral (epimers within one molecule).
- 19: flat-vs-wedge, partner carries an assigned centre.
- 18: multi-centre R/S, partner carries an assigned centre.
- 14: single R/S, partner has only unassigned centres.
- 7: flat-vs-wedge, partner has only unassigned centres.
- 7: E/Z only (cis/trans is not an enantiomer relationship).
- 4: both sides vary.

200 + 152 = 352.

My judgement, not a measurement: 21 of the 152 (the 14 and the 7 whose partner has only unassigned centres) are counted as not safe by my reading. The counting agent called them ambiguous or probably safe, which would give 145 not safe. An unassigned centre does not mean the molecule is achiral. It means it is chiral and was drawn flat. The partner is therefore chiral, a diastereomeric transition state is possible, and the symmetry argument that makes the other 200 safe does not apply.

HATU family: 7 groups, 14 rows, all of size 2, all symmetry-safe. None has chirality on both sides. Merging would take the family from 1,177 pairs to 1,170, and the class width from 28,158 to 27,778.

Two of the five leaking U pairs are not stereo at all. They are isotopologues: ¹³C-benzoic acid and d₅-benzoic acid against plain benzoic acid. The inventory seems to hold labelled analytical standards that probably should not be on a discovery plate.

Adversarial validation, which does not reproduce. ADR 008 and 009 quote 0.984 for the fingerprint and 0.559 for the hand descriptors. The re-run today gives the numbers below. Command: `uv run python scripts/counts/count_adversarial.py ~/University/Phd/Dataset/Datasets` (the dataset root is its one argument; the script moved from `scratch/` to `scripts/counts/` under ADR 011 because its numbers go into the paper).

| | fingerprint | hand descriptors |
|---|---|---|
| ADR 008 / 009 | 0.984 | 0.559 |
| re-run today | 0.864 / 0.870 | 0.730 / 0.776 |

On amines the hand-written descriptors carry more provenance than the rooted fingerprint. That is the opposite of what I had been saying. I could not trace why. The feature table was rebuilt under ADR 009, the old one was deleted, and nothing was committed. ADR 012 records the correction and the new framing.

Feature blocks on two axes. Command: `uv run python scratch/count_block_two_axes.py` (seed 20261022). The dataset root is hard-coded at line 61 of the script, so this command is correct only on my machine; on the cluster the root must be changed in the script first.

- The floor is size, at about 0.67, not chance. Literature molecules are genuinely bigger.
- ECFP4 is dominated. `morgan_centre` finds analogues better (0.711 against 0.632) and carries less provenance on both roles.
- ECFP4 wins only the supervised upper bound. That bound is fitted on the validation labels. It is a diagnostic, never a result.
- No block sits in the useful corner. `morgan_centre` is the most defensible compromise, not a win.
- The reimplementation reproduces B2 at 0.632 and B7 at 0.598 exactly. That is what makes the rest trustworthy.

No command exists for: the citation map, the 0-of-6 Chemlex fixture join, and the count of failing tests before a fix. They are the same gap as in the entries of 2026-10-22.

**Interpretation.** Three times in two days a discrepancy was unresolvable because there was no version to compare against: the rooted-fingerprint environment count that fell from 314 to 308, the journal entries a sweep had rewritten, and now 0.984. Each time the cause was the same. That is why this is the last entry before the first commit.

**Next.**
- Commit, in topic commits.
- Open, deliberately not done: the one-line fix for U on flat keys (proposed, not yet agreed).
- Open, deliberately not done: deduplicating P on flat keys (counted, left on stereo keys with the reason recorded).
- Open, deliberately not done: ADR 012 item 4, whether to declare a new baseline B8 on `morgan_centre`. It must be accepted or dropped before stage S2 runs, never after. B2 is pre-registered, and swapping its fingerprint now would be the selective choice the pre-registration exists to prevent.

---

## 2026-10-22 — Cleanup of redundant files; one finding recorded before deletion

**Context.** I asked for the repository to be cleaned of redundant files. A citation map showed that 15 of the 19 files in `scratch/` are cited from an ADR, the design doc, a config comment or this journal as the command that regenerates a number. They stay. There is no command for the citation map: an agent grepped `CLAUDE.md`, `README.md`, `LAB_JOURNAL.md`, `docs/`, `configs/`, `src/`, `scripts/`, `tests/` and `.claude/` for each `scratch/` filename and its stem. This is the third figure today with no script behind it, after the 0-of-6 fixture check and the 44 failing tests in the entry below. It is the same gap as the open question further down, seen from the other side. Three uncited scripts and one stale plan file go. My rule for the orphans: record the finding first, then delete the file.

**Done.**
- Ran `scratch/handcheck2.py` before deleting it. It asks how much `n_ewg_on_ring` changes when electron-withdrawing groups are counted over the union of all aromatic rings on the reacting nitrogen, instead of one arbitrarily chosen ring. Population: open literature positives, single-component, not in the library, not in validation.
- Deleted from `scratch/`: `handcheck.py`, `handcheck2.py`, `export_explainer_data.py`, `claude_code_plan_steps_1-3.md`.
- Deleted `tests/data/uspto_4rows.parquet` (no test loads it) and `graphify-out/` (knowledge-graph export from 2026-10-09, git-ignored, regenerable). Measured before deleting with `du -sh graphify-out/`: 3.7 MB in 119 files. `du -sh scratch/` gives 252 KB, so the stale export was about fifteen times the size of all the exploration scripts together.
- Deleted three published claude.ai pages: a project guide, a stage-S plan and an explainer. All three carried numbers that today superseded, and one pre-empted a decision that ADR 008 item 6 now writes differently. The deletions are irreversible. Three other project-related published pages are left alone, because I did not ask for them to go.

**Result.** I ran `uv run python scratch/handcheck2.py` (no arguments, from the repository root). The script is deleted in this same piece of work, so no command in this entry can regenerate the output. For this one finding the three rows below are the record, not a pointer to a script.

| diaryl amine | class | stored `n_ewg_on_ring` | single-ring counts |
|---|---|---|---|
| `COc1cc(Nc2ccccc2)cc(OC)c1OC` | aniline | 0 | [0, 0] |
| `O=S1c2ccccc2Nc2cc(Cl)ccc21` | aniline | 0 | [0, 0] |
| `Cc1cn(C)c2c1Nc1ccccc1NC2=O` | aniline | 1 | [0, 1] |

Total: 3 diaryl amines. Only the third differs between the union and a single ring.

What the deleted files held:
- `handcheck.py` was an eyeball check of alpha-halo acids, alpha-quaternary acids and diaryl amines in the private feature table. The fixes it led to (the `alpha_quaternary` halogen fix, the `alpha_vinyl` narrowing) are already in the 2026-10-21 entry. Nothing is lost.
- `export_explainer_data.py` only fed an explainer page that no longer exists. Every number it exported is printed by one of the cited counting scripts.
- `claude_code_plan_steps_1-3.md` was a pasted plan from 2026-10-09, superseded by `docs/design/rebuild.md`.

**Interpretation.** The union is the right definition: the result must not depend on an arbitrary choice of ring. The honest scale is 3 amines out of thousands, with 1 affected. It is a correctness point, not a modelling point. I should not spend more time on it.

**Open question, not decided.** All 15 cited scripts live in `scratch/`, which is git-ignored. Every number in the ADRs and in this journal therefore cites a command that does not exist in a fresh clone. ADR 005 requires the published work to rebuild from open sources alone. The sharpest case is `scratch/build_chemlex_like_fixtures.py`: CLAUDE.md §9 says that for Chemlex we publish only the code that rebuilds the tables from the original file, and that code cannot be published from where it sits. I have not decided what to do about it.

**Next.** Nothing is committed. The architecture review of dead code inside `src/` is still running.

---

## 2026-10-22 — Pre-commit audit: data-guardian BLOCK, a Chemlex mislabel, ADR 009

**Context.** Nothing had been committed in two days. Before asking about a commit I ran data-guardian over the whole working tree, 88 paths (`git status --short | wc -l`).

**Done.**
- **data-guardian returned BLOCK.** Most of the tree was clean. The three `tests/data` fixtures are hand-written: it joined `chemlex_like_6rows.parquet` against the raw `Chemlex_Acidamine_Wetlab_Data.xlsx` and printed only booleans. Against Chemlex's 11,669 rows it found:

  | fixture items in Chemlex | found |
  |---|---|
  | acid/amine pairs | 0 of 6 |
  | products | 0 of 6 |
  | acids | 0 of 6 |
  | amines | 0 of 6 |

  There is no script for this check yet. The numbers stand on this entry, not on a command. That is a gap: if a licence argument rests on it, it should become a test.

  `.claude/` holds no secret. The Chemlex split leaks nothing. Four HIGH findings stopped it:
  1. **Two holes in the licence guard** (`src/platepu/io.py`). The `private/` test was lexical: `root/private/../library/x.parquet` contains the word `private`, but the bytes land in `root/library/`, and a `private` symlink can point anywhere. The licence test was a deny-list naming `licensed` and `internal`, so a null licence, `"Internal"`, `"internal "` and any unrecognised value passed. Fixed, tests first: `_under_private` now resolves both paths, and the check is an allow-list that asks every value to be `open`.
  2. **A test-side label read.** `scripts/benchmark.py` published `both_unseen_test_positive_share`, the mean of the test labels, in a counting report. §6 says never tune on TEST. I removed it; only the row count is reported.
  3. **An append-only violation.** A sweep of `LAB_JOURNAL.md` removed "— Luka" from the two 2026-10-02 headings and deleted the line "**Next.** Jan reviews ADR 001 in PR #2". It also rewrote the status line of the Accepted ADR 001. data-guardian caught it before any commit. I restored all of it from `git show HEAD:LAB_JOURNAL.md`.
  4. **`.gitignore` was too broad.** `!tests/data/**` would have let a stray CSV or image in `tests/data/` be committed. Narrowed to `!tests/data/*.parquet`.
- **What I found myself, which was worse.** `src/platepu/ingest/chemlex.py` hard-coded `licence="open"` for Chemlex, which is CC BY-NC-ND 4.0. The guard reads the label, not the chemistry, so a wrong label disarms it for every path. Also, every `*.rejected.parquet`, the RXNMapper shards and the benchmark labels carry no licence column, so the guard never sees them.
- **ADR 009** (`docs/decisions/009-chemlex-is-noncommercial.md`, Accepted, supersedes ADR 004 in part). Four decisions:
  - a third licence value `noncommercial` for Chemlex;
  - `LICENSED_SOURCES` renamed `PRIVATE_SOURCES`, because all four of its readers mean "withhold from the open outputs";
  - the benchmark labels and the validation and test tables gain a licence column, so the guard protects them by content, not by path;
  - the existing Chemlex mappings in the open RXNMapper cache stay, as a recorded and accepted exception. I do not purge them.
- **Executed the same day, tests first.** 44 tests failed before I wrote any of the code. That number cannot be re-measured now: it was `uv run pytest -q` at a state where the tests existed and the code did not, and the same command now gives 329 passed. The licence precedence lived in two places and one copy did not know about `internal`. It is now one function, `io.strictest_licence`, ordered `internal`, `licensed`, `noncommercial`, `open`, called by both `features` and `positives`. No script writes a licence value any more: `features/substrate.py` and `scripts/score_baselines.py` read it from their input instead of stamping `open`.
- **CLAUDE.md.** §10 gained `score/` (it was missing, which §4 forbids). §9 gained the `noncommercial` taxonomy and the allow-list. §5 gained the list of agreed dependencies: rxnutils, scikit-learn, openpyxl, pyyaml.
- **Re-ran every stage** (commands below).

**Result.** Every stage reproduced exactly, with the licence as the only changed cell. I compared every other column against the pre-change tables.

| stage | rows | licence before → after |
|---|---|---|
| ingest | 11,669 records, 0 rejected | open → noncommercial |
| rsmi | 11,662, 7 rejected | open → noncommercial |
| mapped | 11,662, 0 failed | open → noncommercial |
| clean | 11,662, 0 rejected | open → noncommercial |
| classify | 9,370 amide couplings, 2,292 rejected | open → noncommercial |
| standardise | 9,370 | open → noncommercial |

| labels and split | value |
|---|---|
| labelled | 8,735 |
| positive | 28.1 % |
| validation | 2,615 |
| test | 1,313 |

Unchanged.

| stage F | value |
|---|---|
| substrates | 22,050, unchanged |
| moved `open` → `noncommercial` | 188 |
| `internal` | 1,067, unchanged (the strictest licence wins) |

The 188 substrates are those seen only in validation. That 188 is the size of the mislabel.

Commands:

    uv run python scripts/ingest.py chemlex ~/University/Phd/Dataset/Datasets/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx ~/University/Phd/Dataset/Datasets/derived
    uv run python scripts/rsmi.py chemlex ~/University/Phd/Dataset/Datasets/derived
    uv run python scripts/mapped.py chemlex --paths configs/paths/local.yml
    uv run python scripts/clean.py chemlex ~/University/Phd/Dataset/Datasets/derived_samples
    uv run python scripts/classify.py chemlex ~/University/Phd/Dataset/Datasets/derived_samples
    uv run python scripts/standardise.py chemlex ~/University/Phd/Dataset/Datasets/derived_samples
    uv run python scripts/benchmark.py chemlex ~/University/Phd/Dataset/Datasets/derived_samples ~/University/Phd/Dataset/Datasets/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx
    uv run python scripts/benchmark_split.py chemlex amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived_samples
    uv run python scripts/features.py amide_coupling ~/University/Phd/Dataset/Datasets/derived --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

CLAUDE.md length: `wc -l CLAUDE.md` prints 202. The file's own rule is under 200 lines.

**Stage S1 re-run.** It reproduced exactly.

| item | value |
|---|---|
| score rows | 2,872,100, same count as before |
| columns other than `licence` | identical, including every one of the 2,872,100 scores (`pd.testing.assert_frame_equal` on the common columns) |
| validation set licence | `open` → `noncommercial` |
| inventory licence | `internal`, unchanged |
| run time | 1 min 29 s |

    uv run python scripts/score_baselines.py amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived --validation ~/University/Phd/Dataset/Datasets/derived_samples/private/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet

This was the expected outcome, so on its own it is a weak check. The baselines read no licence column. A score could only have moved if something else had changed by accident. The value of the check is that nothing did.

**Interpretation.** Two things worth keeping.
- The guard reads a label, so a mislabel at the source disarms it everywhere at once. That is a stronger argument for the allow-list than any single rule: an allow-list refuses what it does not recognise instead of waving it through.
- Moving a table under `private/` is not protection unless the table carries its own licence. A path convention is exactly what hole 1 defeated.

**Honest notes.**
- I wrote code before tests twice today: the `shared_substrates` guard and `load_baselines_config`. chem-verifier covered both afterwards, which is not the same as tests first.
- The append-only violation came from my own brief to a subagent. I let a preference about how to write from now on be applied backwards to historical records.

**Next.** Nothing is committed; I have not asked for a commit. Open:
- whether `derived/chemlex_labels/` (52 KB, `du -sh ~/University/Phd/Dataset/Datasets/derived/chemlex_labels`; an orphan no current script writes) is deleted;
- the two CLAUDE.md lines: it is 202 lines against "under 200", and I have to decide what gives;
- a test for the `scripts/positives.py` open/private split, now that `chemlex` is in `PRIVATE_SOURCES`;
- then stage S2, the PU models, with U built from literature substrates.

---

## 2026-10-22 — Stage F and S1 built; acid subclasses added and removed; a larger, leak-free validation set; three confounds measured

**Context.** Yesterday ended with ADR 007 (acid subclasses, Accepted 2026-10-21) written and stage S agreed on paper. Today I wanted stage F finished with a rooted fingerprint, the eight baselines B0 to B7 run, and an answer to one question I could not yet answer: how much can a validation set of 53 amines tell me?

**Done.**
- **Stage F** (substrate features) built and tested: 10 descriptors, a whole-molecule Morgan count fingerprint (`morgan`) and a second one rooted at the reacting atom (`morgan_centre`). I had assumed the rooted bits were a subset of the whole-molecule bits. The tests disproved it. RDKit drops an environment whose bond set is contained in another, so the radius-2 environment of a terminal amine nitrogen is absent from the whole-molecule fingerprint. The tests now pin the real behaviour. The stage F report now also summarises `morgan_centre`.
- **Stage S1**, the eight baselines B0 to B7, built, run and reported (table below).
- **Acid subclasses added, counted, then removed the same day.** I wrote SMARTS for nine acid subclasses and counted the evidence (`uv run python scratch/count_subclass_evidence.py $D`). The data does not support them as features. ADR 008 (`docs/decisions/008-hand-written-chemistry-belongs-in-the-opponent.md`) supersedes item 3 of ADR 007, the acid subclasses, and item 5, the success rule; I removed them from `configs/classes/amide_coupling.yml`. B4 to B6 are defined on the amine only. One SMARTS bug worth remembering: `[CX3:1](=O)[OX2H1,OX1-]-c` attaches the substituent to the oxygen, not the carbon. It needs branch parentheses: `[CX3:1](=O)([OX2H1,OX1-])`. I caught it by testing 25 named acids.
- **The validation set was redefined.** Chemlex's own train side shared substrates with its test side as stereoisomers (5 acids, 1 amine, same flat key). Our fingerprints are chirality-blind, so that is a leak. Validation is now every labelled row in the family whose acid and amine appear nowhere in the test side, compared on the flat InChIKey. data-guardian BLOCKed until this was fixed.
- **Three confounds measured** (below).
- **Four review findings fixed** after chem-verifier wrote failing tests first: B2 and B3 raise on an empty positives table; `pair_features` refuses pairs whose `std_version` disagrees with the feature table; the split report records `shared_acids` and `shared_amines`; the stage F report summarises `morgan_centre`.
- **Two claims of mine retracted or corrected.** I had written that B2 beats B3 by 0.012. The bootstrap interval covers zero, so the claim is withdrawn. I had also said the validation set was too small to resolve anything. The paired half-width turned out to be 0.049, so that was too pessimistic.

**Result.** Validation set (`uv run python scripts/benchmark_split.py chemlex amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived_samples`):

| | old | new |
|---|---|---|
| labelled rows read in | | 8,883 |
| validation reactions | 1,725 | 2,615 |
| validation positive rate | 32.8 % | 29.14 % |
| test reactions | 1,313 | 1,313 |
| distinct amines | 53 | 113 stereo keys, 112 flat |
| distinct acids | | 95 stereo keys, 94 flat |
| shared acids / amines with test, flat keys | 5 / 1 (Chemlex train side) | 0 / 0 |
| old validation rows now excluded | | 150 |

The old set is not a subset of the new one. One acid pair and one amine pair collapse on the flat key; the flat counts are the ones that matter statistically.

S1 baselines on the new validation set (seed 20261021, `std_version` 2; P has 1,177 HATU pairs and 28,158 class pairs; 2,615 validation pairs and 284,595 inventory pairs scored, 2,872,100 rows out in 1 min 29 s (89.2 s wall, `/usr/bin/time -p`); `uv run python scripts/score_baselines.py amide_coupling HATU_DIPEA_DMF ~/University/Phd/Dataset/Datasets/derived --validation ~/University/Phd/Dataset/Datasets/derived_samples/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet`):

| model | AUC | distinct scores | largest tie |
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

The two B3 columns agree to three decimals although the score vectors differ (Spearman 0.414 between them; means 0.818 at HATU width and 1.213 at class width; `uv run python scratch/count_b2_vs_b3.py`, section `width_coincidence`). A coincidence, not a bug. Re-running the whole of S1 reproduced the previous table byte for byte (`pd.testing.assert_frame_equal` passed on the before and after parquet), which checks the seed.

Paired differences, Owen's pigeonhole bootstrap, 2,000 resamples, seed 20261022, whole acids and amines resampled by flat key (`uv run python scratch/count_b2_vs_b3.py`):

| difference | estimate | 95 % interval | ahead in |
|---|---|---|---|
| B2 class minus B3 class | +0.010 | [-0.070, +0.084] | 57.6 % |
| B2 HATU minus B3 HATU | -0.031 | [-0.109, +0.044] | 18.6 % |
| B6 minus B4 | +0.080 | [+0.037, +0.134] | 100 % |
| B6 minus B1 | +0.298 | [+0.204, +0.383] | 100.0 % |

Resampling amines alone gives a half-width of 0.083 for B6 minus B2; resampling acids alone gives 0.029 (same command).

The B5 and B6 figures differ from ADR 007 (0.775, 0.793). Those came from a two-descriptor steric variant; the implemented B5 uses `-b_n_heavy_at_2_bonds`. The two-descriptor variant of B5 gives 0.794 on the new set (`uv run python scratch/count_b2_vs_b3.py`).

Confound 1, provenance. Adversarial validation, 5-fold cross-validated ROC-AUC, literature substrates against lab substrates (`uv run python scratch/count_adversarial.py`):

| features | AUC |
|---|---|
| Morgan fingerprint | 0.984 |
| hand-written descriptors | 0.559 |

Confound 2, domain shift. Mean heavy atoms per pair: validation 38.66 (sd 11.83, median 37), inventory 23.73 (sd 7.12, median 22) (`uv run python scratch/count_stage_s_inputs.py`, section 4). The 41.4 I first carried was the old 1,725-row set.

Confound 3, statistical power: 53 amines became 113. A paired comparison resolves about 0.05 AUC (B6 minus B4, half-width 0.049, `uv run python scratch/count_b2_vs_b3.py`).

Gate: ruff, ruff format, mypy and pytest green, 263 passed, 1 skipped (`uv run ruff check . && uv run ruff format . && uv run mypy src && uv run pytest`).

**Interpretation.**
- B0 at 0.504 is the floor, as it should be.
- B2 against B3 is indistinguishable from zero. I cannot say whether knowing which acid went with which amine helps. Narrowing P to the HATU family hurts B2.
- The amine baselines beat popularity by +0.298, and B6 beats B4 by +0.080 with an interval that excludes zero. Chemistry on the amine does carry signal.
- A model that separates literature from lab substrates at 0.984 on fingerprints but 0.559 on descriptors can learn "looks like a patent molecule" instead of "reacts". Add the size gap, 38.66 against 23.73 heavy atoms, and fingerprints carry size too.
- The principle I settled on: hand-written chemistry may live in a baseline and in the reporting, never in the model's features. ADR 008 carries the reasoning.
- A PU model has to beat B6 (0.822) by about 0.05 before I call it better. Nothing is committed yet.

**Next.** ADR 008. Then stage S2, the PU models, with U built from literature substrates.

---

## 2026-10-21 — Acid subclasses, an electronic descriptor, and a success rule measured within a class

**Context.** Stage F was finished this morning (entry below) with four amine subclasses and nine reacting-centre descriptors. Before building stage S I wanted to know three things. Is the taxonomy chemically right? Are these the right features? How should a categorical class enter a PU model and its evaluation? Three Claude research agents searched the literature. Luka supplied two PDFs (Due-Hansen 2016, Zhang 2025) and two that were not what we were after.

**Done.**
- Three literature notes: `2026-10-21-subclasses-and-features-research.md`, `due-hansen-2016-difficult-amide-couplings.md`, `zhang-2025-amide-intermediate-knowledge.md`. They are agent summaries, not yet checked by Luka.
- Counted first, agreed the rule with Luka, then tests, then code (CLAUDE.md section 8).
- Nine acid subclasses in `configs/classes/amide_coupling.yml`. A tenth descriptor `n_ewg_on_ring` with its SMARTS in `configs/features.yml`. The subclass machinery was already generic, so the acid classes needed no new code.
- ADR 007 (Proposed). It supersedes ADR 006 in part, items 2 and 3. ADR 006 is untouched apart from its "Superseded by" line.
- A code review found three chemistry errors. All three are fixed before the run that counts.

**Result.** Acid classes over 11,787 acids (`uv run python scratch/count_subclass_evidence.py $D`):

| class | acids |
|---|---|
| aryl | 4,207 |
| alpha_heteroatom | 2,274 |
| heteroaryl_azine | 1,144 |
| alkyl | 982 |
| heteroaryl_pi_donor | 869 |
| alpha_tertiary | 807 |
| arylacetic | 483 |
| alpha_vinyl | 456 |
| alpha_quaternary | 419 |
| other | 146 |

Every named class holds at least 21 lab compounds. The counting that preceded this decision came from `uv run python scratch/count_subclass_candidates.py`; that script predates the heteroaromatic split, so its class names are not these.

Amine classes, same command (`uv run python scratch/count_subclass_evidence.py $D`):

| class | amines | of them in the lab library |
|---|---|---|
| aliphatic_primary | 3,934 | 184 |
| aliphatic_secondary | 2,926 | 72 |
| aniline | 2,592 | 232 |
| heteroaryl_amine | 699 | 41 |
| other | 53 | 9 |

Validation success by acid class (`uv run python scratch/count_subclass_evidence.py $D`):

| class | success | support (reactions / acids) |
|---|---|---|
| alpha_quaternary | 0.136 | 110 / 5 |
| alpha_heteroatom | 0.230 | 653 / 28 |
| alpha_vinyl | 0.276 | 58 / 2 |
| alkyl | 0.362 | 105 / 4 |
| heteroaryl_azine | 0.378 | 111 / 4 |
| aryl | 0.401 | 367 / 14 |
| heteroaryl_pi_donor | 0.470 | 202 / 8 |
| arylacetic | 0.517 | 1 acid |
| alpha_tertiary | 0.550 | 2 acids |

Zero-training ROC-AUC on the Chemlex HATU validation set (`uv run python scratch/count_subclass_evidence.py $D`):

| baseline | AUC |
|---|---|
| popularity | 0.54 |
| amine subclass | 0.713 |
| amine `n_heavy_at_2_bonds` alone | 0.711 |
| B5: subclass + topological sterics | 0.775 |
| B6: B5 + `n_ewg_on_ring` | 0.793 |

B5 and B6 were put together after I had looked at validation. They are optimistic. I write them down only because they raise the bar.

`n_ewg_on_ring` is non-zero for 1,761 of 21,991 substrates (`uv run python scratch/count_subclass_evidence.py $D`). Tests: 247 passed. The stage F re-run gives an identical table, 21,991 substrates in about 5 s.

The three errors the code review caught, each now pinned by a test in `tests/test_classify.py` or `tests/test_features.py` (no script produced them):
- The electronic descriptor searched only one aromatic neighbour. A diarylamine's value depended on atom order in the SMILES.
- `heteroaryl_alpha` lumped 869 pi-donor acids (2-furoic, 2-thenoic, indole-2-carboxylic) with 1,144 azine acids, whose ring nitrogen pulls the other way.
- `alpha_quaternary` counted halogens towards the degree. Trifluoroacetic acid was filed as sterically hindered.

I also narrowed `alpha_vinyl` to a C=C after the grid image (`uv run python scratch/grid_features.py`) showed an alpha-keto acid in it.

**Interpretation.**
- The acid side was the real gap. Haas (PNAS 2022) finds the acid largely sets the rate. The sharpest failures in Due-Hansen are acid-side, including arylacetic acids that fail through a suspected ketene route no descriptor can express.
- Cheap topological descriptors already match a 3D buried-volume descriptor on validation (0.711 against 0.733, the latter from `uv run python scratch/count_design_rule_proxy.py`). Sterics needs no conformers and no new dependency.
- The amine-class baseline scores exactly 0.5 inside a class. ADR 006's third condition therefore only asked the model to beat chance there. This is the main reason for ADR 007.
- Splitting the heteroaromatic acids showed the old single class was an average of two families, 0.378 against 0.470. A class that mixes opposite electronics is worse than no class. The same reason moved alpha-keto acids out of `alpha_vinyl` and halogenated ones out of `alpha_quaternary`.
- `n_ewg_on_ring` is the one descriptor validation cannot check. No validation aniline carries a nitro, nitrile, trifluoromethyl or sulfonyl group. The whole observed effect is three anilines with a ring carbonyl, 2.6 % success against 21.7 %. It stays in the table because the chemistry is settled and about 10 % of the lab amines carry such a group.
- We stay with Chemlex as the validation benchmark. Its label means "fast enough in 30 minutes at 30 °C", not "feasible". Due-Hansen report 17 % after four days at room temperature with HATU and DIPEA for a hindered acid with an aminothiazole.
- Not adopted: Zhang's replacement of the acid by its activated ester before featurisation. It helped a transformer but hurt a tree model on fingerprints. On our 69 validation acids it adds 27 bits that every product shares and raises the mean pairwise Tanimoto between acids from 0.145 to 0.384 (`scratch/count_subclass_evidence.py`).

**Next.** Stage S: baselines B0 to B6 from this table, then the PU models. Luka still has to accept ADR 007 item 4, the within-class success rule. One open point: the `.gitignore` rule `literature/**/*.pdf` is anchored at the repository root and does not cover `docs/literature/`. A paper PDF dropped there could be committed.

```bash
D=~/University/Phd/Dataset/Datasets
uv run python scratch/count_subclass_evidence.py $D
uv run python scratch/count_subclass_candidates.py
uv run python scratch/count_electronic_descriptor.py
uv run python scratch/count_design_rule_proxy.py
uv run python scripts/features.py amide_coupling $D/derived --validation $D/derived_samples/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet
uv run python scratch/grid_features.py
uv run ruff check . && uv run ruff format --check . && uv run mypy src && uv run pytest -q
```

---

## 2026-10-21 — Stage F: substrate features; std_version carried; amine subclasses anchored at the reacting N

**Context.** Stage F of ADR 006 (item 2) had one line in `docs/design/modeling.md`. I counted first, then agreed the rule with Luka (section "Stage F — features (agreed 2026-10-21)").

**Done.** Stage F (`src/platepu/features/substrate.py`, `scripts/features.py`). Before it, I fixed upstream: `std_version` was missing in positives, library and benchmark measurements. It is now carried; mixed values stop `build_positives` and stage F. I re-ran benchmark, split, positives, library and unlabeled. Amine subclasses moved into `configs/classes/amide_coupling.yml`, anchored at the reacting N. The 29 tautomer keys are handled in stage F, not in stage 6 (see Result).

**Result.** Counts before coding (`uv run python scratch/count_f_features.py $D`):

| | |
|---|---|
| distinct substrates by `key_stereo` (P ∪ library ∪ Chemlex validation) | 21,991 |
| acids / amines | 11,787 / 10,204 |
| substrates with 0 or 2+ reacting atoms | 0 |
| Morgan count maximum (fits uint8) | 51 |
| bits set on average / bits never set | 35.2 / 0 |

Half of the acid candidate descriptors were constant (degree, H count, ring of the carboxyl C). I dropped them.

Domain shift, same script:

| | P | library | validation |
|---|---|---|---|
| acid heavy atoms | 20.6 | 13.2 | 21.7 |
| amine heavy atoms | 17.3 | 10.6 | 19.8 |
| amine alpha sum of degrees | 3.3 | 3.2 | 4.6 |

The library substrates are smaller. The validation amines are more crowded.

Re-runs (commands below): every old column identical, only `std_version` added ("2"). Library and U also gained `licence`; the files on disk predated the ADR 004 change of 2026-10-20. Row counts unchanged:

| | rows |
|---|---|
| labels | 8,883 |
| validation | 1,725 |
| positives (all / HATU) | 28,158 / 1,177 (29,335 in total) |
| library | 529 + 538 |
| U | 284,595 |

Tautomers (`uv run python scratch/count_tautomers.py`, `scratch/count_tautomers_keepstereo.py`, 28,577 substrates): 29 `key_stereo` in positives carry two SMILES, because the InChIKey merges tautomers (2-hydroxypyridine/2-pyridone, 1H/2H-pyrazole). I first chose canonical tautomers in stage 6. RDKit `Canonicalize` with defaults removed stereo in about 3,200 substrates, drew wrong structures (indoline-2-carboxylate became an indole hemi-orthoester; odd DHPs, oxindoles, hydantoins) and took the amine role from 23 positive amines (27 fail the single-group rule). All of that to fix 29 keys; the overlap with validation did not change. Dead end, dropped. Instead stage F keeps the smallest SMILES per key and lists the keys in the report. Full run: 33 keys (29 within positives, 4 drawn differently in library vs positives). Stereo is not used by the model (Morgan without chirality); it stays in `key_stereo` for identity.

Subclasses (heteroaryl_amine, aniline, aliphatic_secondary, aliphatic_primary, else other):

| | n |
|---|---|
| positive amines changed by anchoring at the reacting N (of 9,973) | 821 |
| library / validation amines changed | 3 / 2 |
| amine-class AUC on validation, before / after anchoring | 0.707 / 0.713 |
| same AUC from the stage-F `subclass` column | 0.713 |
| P amines: aliphatic primary / secondary / aniline / heteroaryl / other | 3,873 / 2,892 / 2,474 / 678 / 42 |

"Other" in validation is N on P, Si or N+ (5 of 53), probably Chemlex designed negatives. Side observation for `classify`: `!$(N-[N,O])` excludes only aliphatic N, so an N-aminopyridinium passes the amine role. I did not change it.

Stage F full run: 21,991 rows in 4 s. Overlaps of keys:

| | P∩L | P∩V | L∩V |
|---|---|---|---|
| acid | 340 | 14 | 4 |
| amine | 336 | 4 | 6 |

A second run gives an identical table. I checked a grid image of 20 open positives-only substrates (R and alpha atoms sit on the right atoms) and 10 rows by hand. Tests: 194 passed, 1 skipped (RXNMapper environment). Review found no blockers; I added a guard so stage F refuses any file not named `validation.parquet`.

**Interpretation.** The table is small and fast, so stage S can read it directly. The library lies outside the P and validation range in size, so scores on the library are an extrapolation in size; how much that matters is for M2 (adversarial validation). Anchoring at the reacting N is the more honest definition of the subclass and helps a little (0.707 to 0.713). Canonical tautomers would fix 33 keys but damage more structures than that, so the smallest SMILES per key is enough for now.

**Next.** Stage S: baselines B0 to B4 from this table. Then stage E.

```bash
D=~/University/Phd/Dataset/Datasets
uv run python scratch/count_f_features.py $D
uv run python scratch/count_tautomers.py
uv run python scripts/benchmark.py chemlex $D/derived_samples $D/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx
uv run python scripts/benchmark_split.py chemlex amide_coupling HATU_DIPEA_DMF $D/derived_samples
uv run python scripts/positives.py amide_coupling $D/derived --sources orderly --benchmark-labels $D/derived_samples/benchmarks/chemlex/labels.parquet
uv run python scripts/library.py amide_coupling "$D/Export Inventory Aktuell - Group.xlsx" $D/derived
uv run python scripts/unlabeled.py amide_coupling HATU_DIPEA_DMF $D/derived --validation $D/derived_samples/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet
uv run python scripts/features.py amide_coupling $D/derived --validation $D/derived_samples/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet
uv run ruff check . && uv run ruff format --check . && uv run mypy src && uv run pytest -q
```

---

## 2026-10-20 — First model prototype: ADR 006, scikit-learn, source document in stage 1

**Context.** The literature review for the first model (note `docs/literature/notes/2026-10-20-first-model-findings.md`) led to ADR 006. I wanted splits of P by patent.

**Done.** ADR 006 (proposed): P at two widths, reacting-centre descriptors, success rule fixed before the first run. scikit-learn added. Stage 1 now keeps `source_document` (ORDerly's `extracted_from_file`; `None` for Chemlex), with a test on the fixture.

**Result.** ORDerly has no patent field. Counted on the full file (625,697 reactions):

| | |
|---|---|
| `extracted_from_file` values | 489 |
| reactions per value, median / max | 707 / 6,462 |
| grant years per value | 1 |
| HATU positives: files holding them / share in the 5 largest | 123 / 29 % |

Stage 1 re-run for full ORDerly, full Chemlex and the 2,000-row sample: all old columns identical, new column filled (ORDerly) or empty (Chemlex). 147 tests pass.

**Interpretation.** The key is a time block of the patent corpus, not a patent. A split by it is a coarse time split. I chose it over no document split (Luka, 2026-10-20) to test whether a model holds across time; it does not separate analogues from one patent.

**Next.** Baselines B0 to B4 and the evaluation harness (`docs/design/modeling.md`, "Stages of the prototype").

```bash
D=~/University/Phd/Dataset/Datasets
uv run python scripts/ingest.py orderly $D/orderly_condition_train.parquet $D/derived
uv run python scripts/ingest.py chemlex $D/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx $D/derived
uv run ruff check . && uv run ruff format --check . && uv run mypy src && uv run pytest -q
```

---

## 2026-10-20 — Open points from the review: no Chemlex in tests, internal licence, loud stage 6

**Context.** The review earlier today left six open points. I agreed to the internal licence (ADR 004)
and to keeping the prototype history private (ADR 005); the other four change no result.

**Done.**
- **Fixtures without Chemlex.** The 6 rows cut from the Chemlex file and the 6 Chemlex reactions in
  the mapped fixture are replaced by hand-written rows in Chemlex's layout with the same cases (two
  HATU drawings, EDCI, PyBrOP with PF6 as a cation, a disagreeing replicate pair). Their reactions
  are mapped for real with RXNMapper; the mis-mapped case is written by hand (N on the ketone C,
  4 dynamic bonds, `no_class`, as for the real row). Builder: `scratch/build_chemlex_like_fixtures.py`.
- **Stage 6 and benchmarks stop on a failed substrate** (`standardise.required`) instead of writing a
  null molecule. Counted first: 0 failures in full ORDerly stage 5 (38,459 reactions) and in full
  Chemlex (23,338 substrates), so there is no rejected table to build.
- **Licence `internal`** on the library, its rejected containers and U; `io.write_table` refuses
  `licensed` and `internal` rows outside `private/` (ADR 004).
- **RDKit's log** is no longer switched off at import. Data molecules are read inside `BlockLogs`.
  The switch also came from rdchiral, imported by rxnutils.chem, so substrates are now neutralised
  with RDKit's Uncharger directly, with the same steps as rxnutils' `neutralize_molecules`.
- **Condition text** has its inverse, `condition_from_text`, which the benchmark split uses.
- ADR 005: no history rewrite; the paper's code is published from a fresh repository. The 35 data
  files on `origin/main` come from ORD, HiTEA 2024, Merck 2025, Roche 2023, AZ ELN 2023, Dreher 2016
  and JNJ HTE 2024; none from Pistachio, Chemlex or the inventory.
- CLAUDE.md §9, `rebuild.md` (stage 6, principles, step 10), `modeling.md`, the guardian and
  verifier agents updated. 12 new tests (146 pass; ruff, format and mypy clean).

**Result.** Stages 5, 6, 7b, the split, 7a, library and U re-run against the baseline of this morning:
all 14 tables and 9 reports identical, except the new `licence` column in the three inventory
tables.

| | baseline | now |
|---|---|---|
| stage 5, full ORDerly | 168 s | 91 s |
| stage 6, full ORDerly | 46 s | 40 s |
| library: acids / amines / rejected containers | 529 / 538 / 8,723 | same |
| U / P HATU_DIPEA_DMF | 284,595 / 1,177 | same |

**Interpretation.** Nothing in the repository now holds Chemlex rows, and the inventory is guarded by
the same check as Pistachio. Still guarded by path only: the RXNMapper cache (ADR 004,
consequences), until Pistachio is mapped.

**Next.** Commit by topic when I decide to; then M0 baselines on the Chemlex validation set.

```bash
D=~/University/Phd/Dataset/Datasets
uv run python scratch/build_chemlex_like_fixtures.py ~/University/Phd/envs/rxnmapper/bin/python
R=$(mktemp -d); mkdir -p $R/orderly; ln -s $D/derived/orderly/4_clean.parquet $R/orderly/
uv run python scripts/classify.py orderly $R && uv run python scripts/standardise.py orderly $R
uv run python scripts/library.py amide_coupling "$D/Export Inventory Aktuell - Group.xlsx" $R
uv run ruff check . && uv run ruff format --check . && uv run mypy src && uv run pytest -q
```

---

## 2026-10-20 — Code review: one parse per reaction, one function per rule, docs match the code

**Context.** Before the model step (M0/M1, ADR 003) I reviewed `src/` and `scripts/` against CLAUDE.md
§5–§7 and fixed what changes no result. Anything that would change a result is listed as open below.

**Done.**
- Stage 5 parses each reaction once. It used to parse every rejected reaction a second time to find
  the reason, and 94 % of ORDerly is rejected there. An unreadable molecule is now a rejected row
  (`unparsable`) instead of a crash without a record id.
- One function per rule: `classify/groups.group_counts` (positives and the lab library),
  `standardise.in_family` (positives and the benchmark split), `standardise.condition_text`
  (benchmark labels and the stage-6 report), one `REJECTED_SCHEMA` in `io.py` instead of four.
- `standardize()` returns `no_inchikey` for a molecule RDKit writes no InChIKey for (a dummy atom
  `*`), instead of a result with an empty key that never matches.
- `scripts/classify.py` stops when it finds no class files (run outside the repository it rejected
  every row as `no_class` and exited 0); its report adds `reactions_matched`. The positives writer
  takes five parameters.
- 14 new tests, named after the cases (134 pass, ruff, format and mypy clean).
- Docs: `rebuild.md` (stage-5 reasons, largest fragment in stage 6, mapping function names, step 8
  status), `modeling.md` (new section "Model inputs" for library, U and validation/test, which were
  built before they were described), CLAUDE.md §5 import order, §6 `.yml`, §10 subpackages.

**Result.** Stages 5, 6, 7b, the split, 7a, library and U re-run with the old and the new code into two
fresh roots (inputs linked: full ORDerly stage 4, full Chemlex stages 1 and 4). All 14 tables and 9
reports are identical cell by cell; the classify report only gains `reactions_matched`.

| | before | after |
|---|---|---|
| stage 5, full ORDerly (625,630 reactions) | 168 s | 89 s |
| stage-5 rows / reactions matched | 38,459 / — | 38,459 / 38,454 |
| P all conditions / HATU_DIPEA_DMF | 28,158 / 1,177 | same |
| U | 284,595 | same |
| Chemlex labelled / positive; validation / test | 8,735 / 28.1 %; 1,725 / 1,313 | same |

**Interpretation.** The numbers of 2026-10-09 stand; the code now says the same thing as the docs.
Open, each a decision rather than a refactor:
- stage 6 writes no rejected table: a substrate that fails standardisation stays as a null row
  (count on the samples first, then decide whether it leaves the stage);
- inventory-derived tables have no `licence` column, so `write_table`'s guard does not see them; they
  are private by path only (ADR if the guard changes);
- `rdBase.DisableLog("rdApp.*")` runs on import in three modules and also hides RDKit's reason for an
  unparsable row;
- benchmark labels store the condition as `"A + B"` text and the split parses it back (a list column
  would change the labels schema);
- `origin/main` still tracks 24 prototype data files (e.g. `final_datasets/test.parquet`); their
  licence is unchecked.

**Next.** M0 baselines (random, popularity, nearest neighbour, additive, chemist rule) on the Chemlex
validation set, then M1 (P vs U, PAYN, bagging PU).

```bash
D=~/University/Phd/Dataset/Datasets
R=$(mktemp -d); mkdir -p $R/orderly; ln -s $D/derived/orderly/4_clean.parquet $R/orderly/
time uv run python scripts/classify.py orderly $R     # 89 s; compare $R/orderly/5_classified.parquet
                                                    # with $D/derived/orderly/5_classified.parquet
uv run ruff check . && uv run ruff format --check . && uv run mypy src && uv run pytest -q
```

---

## 2026-10-09 — Full ORDerly through the pipeline; P, U and how far they reach

**Context.** The first model needs P (ORDerly, HATU_DIPEA_DMF), U (lab pairs) and an idea of how much of
the lab and Chemlex substrate space P actually covers.

**Done.** Full ORDerly through stages 3–6 on the Mac (RXNMapper on CPU ~2.5 min per 10 k reactions,
63 shards, ~4 h; stage 4 ~31 min on one core). Positives (`scripts/positives.py`), then
`library/unlabeled.py` + `scripts/unlabeled.py`: U = lab acids × lab amines minus P, plus an overlap
report on stereo-agnostic keys. ADR 003 and `docs/design/modeling.md` written from the literature
(notes in `docs/literature/notes/`).

**Result.**

| | |
|---|---|
| mapped / mapping failed | 625,649 / 15 |
| amide couplings (true amines) | 38,459; 33,692 at 2 dynamic bonds |
| rejected for positives | dynamic bonds 4,767; several groups 5,059 |
| P pairs, all conditions / HATU_DIPEA_DMF | 28,158 / **1,177** (≥ 10 %: 1,145; ≥ 20 %: 1,099) |
| U (lab pairs not in P) | **284,595** (7 lab pairs are in P) |

Overlap (share of unique substrates found in P):

| | P HATU_DIPEA_DMF | P all conditions |
|---|---|---|
| lab acids (517) | 12 % | 71 % |
| lab amines (520) | 15 % | 65 % |
| validation acids (69) | 6 % | 25 % |
| validation amines (53) | 2 % | 8 % |
| validation pairs both / one / none in P | 2 / 125 / 1,598 | 28 / 514 / 1,183 |

Lab and Chemlex validation share almost no substrates (~1 %).

**Interpretation.** The narrow P covers few of the substrates we will score: 93 % of the validation pairs
have neither substrate in it, so the model has to generalise through structure, not recall. The same
class under any condition covers most lab substrates (65–71 %), which makes "P of the family vs P of the
whole class" the first narrowness comparison on validation. The yield cut-off removes at most 7 % of P.

**Next.** Stage M0 (baselines) and M1 (PU models) on Chemlex validation, per ADR 003.

```bash
D=~/University/Phd/Dataset/Datasets
uv run python scripts/positives.py amide_coupling $D/derived --sources orderly --benchmark-labels $D/derived_samples/benchmarks/chemlex/labels.parquet
uv run python scripts/unlabeled.py amide_coupling HATU_DIPEA_DMF $D/derived --validation $D/derived_samples/benchmarks/chemlex/HATU_DIPEA_DMF/validation.parquet
```

---

## 2026-10-09 — Narrow first: HATU/DIPEA/DMF to the end; lab library; Chemlex validation and test

**Context.** With Jan I decided to stay narrow: amide coupling (acid + true amine) under HATU + DIPEA +
DMF (extras allowed) taken to a validated model first, with the unlabeled space U built from the
substrates we have in the lab. P comes from ORDerly only in this round; the modeling approach is
researched before any model code.

**Done.**
- `standardize()`: substrates are reduced to their largest organic fragment (the inventory writes salts
  and `[H+]`; reactions never have multi-fragment SMILES, so the pipeline is unchanged), and a
  neutralisation that yields an unreadable SMILES now returns `neutralise_failed` instead of crashing
  (cyclopentadienides). `std_version` 2.
- `library/inventory.py`, `scripts/library.py`: the group's inventory export
  (`Datasets/Export Inventory Aktuell - Group.xlsx`, internal, outputs under `derived/private/`) as a
  substrate library: one row per compound with its role in the class.
- `benchmarks/split.py`, `scripts/benchmark_split.py`: Chemlex both-unseen `train` side = validation,
  `test` side = test (written to its own file, read only in the final evaluation).

**Result.** Samples unchanged after the standardisation change (ORDerly 141, Chemlex 9,370; labels
8,735 / 28.1 %). Inventory: 10,212 containers, 9,635 with a SMILES → **529 acids** (804 containers)
and **538 amines** (685 containers); rejected containers: no role 7,204, unparsable 621, no SMILES 577,
both roles 150, several groups 149, neutralisation failed 22. Chemlex HATU_DIPEA_DMF: validation 1,725
reactions (32.8 % positive), test 1,313; 3,139 labelled HATU reactions carry no both-unseen label and
are not used.

**Interpretation.** The lab offers ~285 k acid × amine pairs for this class. Whether the model can say
anything about them depends on how many lab substrates (and Chemlex substrates) are near the literature
positives: next entry, once full ORDerly is through the pipeline.

**Next.** Positives from full ORDerly; U = lab pairs minus P; overlap report; modeling research
(`docs/design/modeling.md`, ADR 003).

```bash
D=~/University/Phd/Dataset/Datasets
uv run python scripts/library.py amide_coupling "$D/Export Inventory Aktuell - Group.xlsx" $D/derived
uv run python scripts/benchmark_split.py chemlex amide_coupling HATU_DIPEA_DMF $D/derived_samples
```

---

## 2026-10-09 — Stage 7b: Chemlex labels with roles from Chemlex's own columns

**Context.** The test set must not depend on the mapper, and must use the same class definition and
the same standardisation as the positives.

**Done.** `benchmarks/measurements.py` (roles from `reactants[0]`/`[1]`, class checked with
`classify.fits_roles`, molecules through `standardize()`, a reaction = substrate keys + condition key),
the label rule moved to `configs/benchmarks/chemlex.yml`, `scripts/benchmark.py`. The mapping is only
checked (`n_mapped_in_class`). Deleted `scripts/chemlex_labels.py`, `configs/test_labels.yml` and
`evaluate/`.

**Result.** Old check (HATU, all N-nucleophiles): 8,454 rows and 28.3 % positive, as before; 7,898
reactions instead of 7,923, because two amines Chemlex writes as two SMILES of one molecule now merge
(a sulfonate and its acid; acarbose). Class amide_coupling on the full Chemlex:

| | reactions | labelled | positive |
|---|---|---|---|
| all conditions | 8,883 | 8,735 | 28.1 % |
| HATU + DIPEA + DMF | | 6,177 | 30.9 % |
| PyBOP + DIPEA + DMF | | 816 | 43.8 % |
| TCFH + NMI + DMF | | 795 | 11.5 % |
| both-unseen test, all conditions | | 1,942 | 39.2 % |

Statuses: single 8,398, all 0 % 191, all ≥ 10 % 146, inconsistent 148. Mapping check: 13 reactions not
confirmed by the mapping (6 mis-mapped, 7 PyBrOP rows never mapped), all kept.

**Interpretation.** These replace the 7,761 / 28.3 % HATU labels of the earlier entry (which mixed in
sulfonamides, amidines, thioamides, hydrazines and hydroxylamines). Chemlex's `one_unseen` split has a
small leak: acarbose drawn two ways counts as two amines, one in train and one in test (4 reactions);
those get no `one_unseen` label here. Results stay on the both-unseen split, which is not affected.

**Next.** Stage 7a, positives: condition families, filters (dynamic bonds, single reactive group,
yield cut-off), cross-source dedup, leakage flags.

```bash
D=~/University/Phd/Dataset/Datasets
uv run python scripts/benchmark.py chemlex $D/derived_samples $D/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx
```

---

## 2026-10-09 — Stage 6: standardise; exploration scripts retired

**Context.** Molecules need one form (substrates neutral, HATU drawings unified) and conditions one
key, the same for every source.

**Done.** `standardise/molecule.py` (`standardize`, `condition_key`; substrates neutralised with
rxnutils' `neutralize_molecules`, agents with synonyms from `configs/standardise.yml`),
`standardise/table.py` (condition key from the reagent side of the mapped reaction),
`scripts/standardise.py`. Check against the old result: the crude amide rule on full ORDerly with the
new `condition_key`. Then I deleted `explore_condition_bins.py`, `recount_condition_bins.py`,
`run_rxnutils.py`, their tests and `configs/rxnutils_std.yml` (last at commit `7161120`; the
2026-10-02 entries' commands run there).

**Result.** HATU + DIPEA | DMF = 1,376, then 547 (HBTU/TBTU + DIPEA | DMF), 387, 326, 301: identical to
2026-10-02. Samples: ORDerly 141 couplings, 62 with an empty condition key (51 report no agent or
solvent, 11 only HCl); Chemlex 9,370, top condition HATU + DIPEA + DMF with 6,765 rows (both drawings
now one key).

**Interpretation.** The new condition key reproduces the old bins exactly, so the rebuild changes the
roles (from the mapping) but not how conditions are compared. Couplings without reported conditions
can only enter class-level positives, not a condition family.

**Next.** Stage 7b: Chemlex labels from the standardised tables, roles from Chemlex's own columns.

```bash
R=~/University/Phd/Dataset/Datasets/derived_samples
for s in orderly chemlex; do uv run python scripts/standardise.py $s $R; done
```

---

## 2026-10-09 — Stage 5: generic class engine, amide coupling = acid + true amine

**Context.** Classes are YAML files (ADR 002); the engine must not know about acids or amines.

**Done.** `classify/engine.py`: a formed bond is a product bond between atoms of two different
reactants; a class matches when the bond joins role A's reacting atom (`:1` in its SMARTS) to role
B's. `configs/classes/amide_coupling.yml`, `scripts/classify.py`. Before fixing the amine SMARTS I
counted what Chemlex calls amines.

**Result.**

| | ORDerly sample | Chemlex |
|---|---|---|
| amide couplings (true amines) | 141 | 9,370 |
| … at 2 dynamic bonds | 121 | 9,356 |
| not this class: sulfonamides, amidines/guanidines, thioamides | — | 1,697 (33 compounds, 11 % ≥ 20 %) |
| not this class: hydrazines, hydroxylamines | 5 | 589 |

The old crude rule (137 couplings in the sample) counted 6 reactions that are not couplings (reductive
methylation with acetic acid as solvent, alkylation, Boc protection, oxadiazole and imide formation)
and missed acid + NH4+ → primary amide.

**Interpretation.** Chemlex's "Amine" column mixes N-nucleophiles. I decided the amine role is a true
amine only (no N on C=O/C=S/C=N/SO2/C#N, no N–N or N–O), for literature positives and benchmark alike;
the others are counted and could become their own classes. Benchmarks take their roles from their own
columns, so mapping errors (6 Chemlex rows) never remove test reactions; Chemlex labels must be
recomputed on 9,370 reactions (the 7,761 HATU labels of the earlier entry included the other
N-nucleophiles).

**Next.** Stage 6, standardise, in the pipeline; reproduce HATU + DIPEA | DMF = 1,376 on full ORDerly.

```bash
R=~/University/Phd/Dataset/Datasets/derived_samples
for s in orderly chemlex; do uv run python scripts/classify.py $s $R; done
```

---

## 2026-10-09 — Stages 2–4 on samples: reaction SMILES, RXNMapper cache, rxnutils clean

**Context.** Stage 1 was done; the next stages turn records into mapped, cleaned reactions with roles
from the mapping (ADR 002).

**Done.** Stage 2 (`reactions/smiles.py`): every molecule left of `>>`, canonical, unmapped, sorted;
sha1 as cache key. Mapping (`reactions/mapping.py`, `scripts/map_missing.py`, `map_shard.py`): missing
reactions as shards, RXNMapper through `python -m rxnutils.data.mapping` in its own env, results as
append-only cache parts. Stage 3 (`scripts/mapped.py`) joins the cache. Stage 4
(`reactions/clean.py`, `configs/clean.yml`): rxnutils actions in-process. Run on ORDerly `samples_2k`
and the full Chemlex in `Datasets/derived_samples/`.

**Result.**

| | ORDerly sample | Chemlex |
|---|---|---|
| stage 2 rejects (`unparsable`) | 0 (full file: 33) | 7 (PyBrOP's PF6) |
| unique reactions to map | 2,000 | 11,170 |
| mapping failures | 0 | 0 |
| mapping speed (CPU) | ~65/s | ~38/s |
| stage 4 rejects | 1 (`no_product`) | 0 |
| reactants after `reactants2reagents` | 1: 484, 2: 1,485, 3+: 30 | 2: all 11,662 |
| dynamic bonds | 2: 1,070 of 1,999 (all classes) | 2: 11,642; 1: 2; 4: 4; 6: 9; 10: 5 |

**Interpretation.** On the full Chemlex, RXNMapper gives acid + amine as the two reactants every time
and 99.8 % have exactly 2 dynamic bonds; the 20 others are mapping errors, kept (benchmark) and
counted. `remove_unsanitizable` did nothing after stage 2 and was left out. Stage 4 is slow (~150/s on
Chemlex, CGR via SDF), so it needs sharding on the cluster like the mapping.

**Next.** Stage 5, classify: `configs/classes/amide_coupling.yml`; reproduce 116/137 on the ORDerly
sample and 500/500 roles on Chemlex.

```bash
D=~/University/Phd/Dataset/Datasets; R=$D/derived_samples; P=configs/paths/local.yml
uv run python scripts/ingest.py orderly $D/samples_2k/orderly_condition.parquet $R
uv run python scripts/ingest.py chemlex $D/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx $R
for s in orderly chemlex; do uv run python scripts/rsmi.py $s $R; done
uv run python scripts/map_missing.py orderly chemlex --paths $P --shard-size 2000
for f in $R/cache/rxnmapper-0.4.3/todo/shard-*.parquet; do uv run python scripts/map_shard.py $f --paths $P; done
for s in orderly chemlex; do uv run python scripts/mapped.py $s --paths $P; uv run python scripts/clean.py $s $R; done
```

---

## 2026-10-09 — One pipeline for every source: RXNMapper, CGR check, stage 1

**Context.** More sources (ORD, USPTO, Pistachio, CHORISO, CJHIF) and classes (Buchwald–Hartwig next)
are coming; Chemlex and HiTEA are benchmarks only. I wanted every source to go through the same steps,
with only the adapter source-specific, so the atom mapping had to be the same for all of them.

**Done.** In a scratch run (scripts not kept; stages 3–5 of the new pipeline will reproduce the numbers)
I mapped reactions built from `ReactionRecord`s with RXNMapper 0.4.3 through rxnutils (separate
Python 3.12 env, `~/University/Phd/envs/rxnmapper`), then counted CGR dynamic bonds (rxnutils
`cgr_dynamic_bonds`: bonds formed + broken). I read Lin et al. 2022 (AAM benchmark) and Gimadiev et
al. 2021 (reaction curation). Decision: ADR 002 (`docs/decisions/002-one-pipeline-rxnmapper-cgr.md`);
architecture: `docs/design/rebuild.md`. Then stage 1: `record_id`, `source_rxn` (was `mapped_rxn`),
records ↔ parquet with an explicit schema, `platepu.io` (licence guard, stage report),
`scripts/ingest.py`.

**Result.**

| | Chemlex (500 random) | ORDerly sample (2,000) |
|---|---|---|
| mapping failures | 0 | 0 |
| speed (one CPU) | ~20 reactions/s | ~60 reactions/s |
| acid and amine identified | 500/500 | — |
| carboxyl C–N bond exactly right | 498/500 | — |
| same reactants as the source mapping | — | 1,835/2,000 (amide products 728/779) |
| dynamic bonds | 498 at 2; the 2 wrong at 4 | acid + amine → amide: 116 of 137 at 2 |

The 21 ORDerly couplings above 2 are coupling + ester hydrolysis or ketal removal in one step, imide
formation, data errors, Boc protections caught by the crude rule, a 2:1 bis-amide, and 2 RXNMapper
errors (the source mapping had 2). Stage 1 on the full files: ORDerly 625,697 records in 9.8 s,
Chemlex 11,669, 0 rejected; `source_id` is unique in the full ORDerly file.

**Interpretation.** RXNMapper is good enough on amide couplings to be the one mapper for every source,
and the dynamic-bond count catches both its errors and the reactions I do not want as positives
(multi-step, wrong class). Allowed value for amide coupling: exactly 2, applied to positives only;
benchmarks are never filtered by mapping. Lin 2022: 28 % of RXNMapper errors keep the same count; for
couplings these are wrong-atom choices among equal groups, which the single-reactive-group filter
removes.

**Next.** Stage 2: canonical reaction SMILES and hash (mapping cache key).

```bash
D=~/University/Phd/Dataset/Datasets
uv run python scripts/ingest.py orderly $D/orderly_condition_train.parquet $D/derived
uv run python scripts/ingest.py chemlex $D/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx $D/derived
```

---

## 2026-10-09 — Chemlex test set: adapter and test labels

**Context.** Chemlex (Zhong et al., *Nat. Commun.* 2025) is the held-out amide test set: 11,669
measured acid–amine couplings in DMF, failures included. Before any model, I need a tested reader and
one label per reaction I can trust.

**Done.** `ReactionRecord` got `yield_kind` (`"isolated"` for ORDerly, `"lcms_uv_ratio"` for
Chemlex) so the two kinds of number are never put on one scale. Chemlex adapter
`src/platepu/ingest/chemlex.py` (no chemistry; both HATU drawings kept as written); the three splits
live in a side table. Before writing the label code I counted the HATU replicates: of 101 conflicting
pairs, the median gap is 62 conversion points and 70 have one replicate at exactly 0 % (the reaction
worked once and not at all the other time), so a noise ceiling at the 20 % cut-off would describe the
wrong thing. Rule instead (`configs/test_labels.yml`, `src/platepu/evaluate/labels.py`): replicates
are kept only when all are 0 % or all are ≥ 10 %; kept reactions get the mean conversion, positive at
≥ 20 % (the paper's cut-off). Both HATU drawings count as one condition until Stage 2.

**Result.**

| | rows | reactions | positive |
|---|---|---|---|
| HATU, all | 8,454 | 7,923 | 28.7 % (rows) |
| HATU, labelled | | 7,761 | 28.3 % |
| HATU both-unseen test, raw | 1,509 | | 36.8 % (rows) |
| HATU both-unseen test, labelled | | 1,490 | 36.9 % |

HATU replicate groups (515): 189 all 0 %, 164 all ≥ 10 %, 162 inconsistent (removed). 7,408
reactions are measured once; their noise cannot be seen. The random split puts replicates of one
reaction on both sides in 221 HATU reactions; both stratified splits never do.

**Interpretation.** The replicate rule hardly moves the positive rate, but it removes 162 reactions
whose label would be a coin flip. Results will be reported on the both-unseen split (1,490 reactions,
36.9 % positive); the random split is leaky.

**Next.** Stage 2, `standardize()`: unify the HATU drawings so the explicit list in the script can go.

```bash
uv run python scripts/chemlex_labels.py ~/University/Phd/Dataset/Datasets/raw/Chemlex/Chemlex_Acidamine_Wetlab_Data.xlsx ~/University/Phd/Dataset/Datasets/derived/chemlex_labels
```

---

## 2026-10-02 — Decision: rxnutils is the standardisation layer — Luka

**Context.** The entry below left the standardisation tool open (rxnutils vs chython, planned as ADR 001).

**Done.** Decided to use rxnutils as the main standardisation tool for every source, without the
chython comparison; written up as `docs/decisions/001-rxnutils-standardisation.md`; work plan and open
questions in `docs/design/rebuild.md` updated.

**Result / interpretation.** Basis is the ORDerly run below: rxnutils left the condition-bin counts
unchanged and gave usable duplicate keys. Our own `standardize()` (stage 2) only fills its gaps
(covalent metal salts, substrate salt rules, tautomers).

**Next.** Jan reviews ADR 001 in PR #2; run the Pistachio sample through the same pipeline.

---

## 2026-10-02 — Amide-coupling condition bins in ORDerly, raw and after rxnutils — Luka

**Context.** Before building reagent-role assignment we need one number: how many amide couplings
ORDerly has under each exact condition combination (agents + solvents). Decision rule set in advance:
main bins with several hundred reactions → one bin can be one positive set, no roles needed; only tens
→ bins must be merged, and merging needs roles. Second question: does putting rxnutils (reaction
standardisation) in front change the count, and how many duplicates are there?

**Data.** ORDerly condition, train split: `~/University/Phd/Dataset/Datasets/orderly_condition_train.parquet`,
625,697 rows (test split not on disk). Salts are always split into separate agents (0 of 704,249 agent
values contain a dot); empty values are NaN; every molecule always gets the same role (0 molecules in
both agent and solvent columns); liquid bases (DIPEA, Et3N) are always filed as solvents.

**Done.**
- `scripts/explore_condition_bins.py`: crude amide rule (RDKit SMARTS, no atom mapping: carboxylic acid
  `[CX3](=O)[OX2H1]` + amine `[NX3;H2,H1;!$(NC=O);!$(NS=O)]` → product with `C(=O)[NX3]`; acid chlorides
  excluded); key = (sorted agents, sorted solvents) as ORDerly assigns them, SMILES canonicalised,
  atom maps stripped; counter-ions dropped from keys (Cl, [Cl-], PF6-, BF4-; so HBTU and TBTU share a key);
  reactions without agent or solvent excluded.
- rxnutils (reaction-utils 1.9.4) pipeline `configs/rxnutils_std.yml` run on all rows via
  `scripts/run_rxnutils.py` (reads ORDerly with `platepu.ingest.orderly.read_orderly`; rxnutils gets
  `row_id` + mapped reaction only; agents/solvents are joined back by `row_id`).
- `scripts/recount_condition_bins.py`: same rule and key on the raw ORDerly reactants and on the
  rxnutils reactants (after `reactants2reagents`); duplicates inside a bin removed by rxnutils `core_key`.

**Result.**

| step | raw | rxnutils |
|---|---|---|
| all rows | 625,697 | 625,697 |
| two reactants + product | 471,478 | 462,923 |
| amide coupling | 37,735 | 37,757 |
| binned | 15,985 | 15,990 |
| binned, duplicates removed (core_key) | 15,945 | 15,950 |

- Largest bin **HATU + DIPEA | DMF: 1,376 reactions, 1,375 after dedup.** Next: HBTU/TBTU + DIPEA | DMF
  547; HATU + DIPEA | DCM 387; EDC + HOBt | DMF 326; EDC | DCM 301. In the first run (before the
  counter-ion fix) there were 2,184 bins, 13 of them with ≥ 200 reactions, and the top 20 held 35 % of
  binned reactions.
- Duplicates: 40 inside bins (0.25 %). Whole file: 603,113 unique core_keys in 625,697 rows (3.6 % repeat
  a reaction, mostly under other conditions); 204 amide reactions appear under more than one key.
- rxnutils: `reactants2reagents` changed 65.3 % of rows; 206 rows had an unsanitizable molecule; 23 rows
  were left without a reactant (rejected with that reason). Top-20 bin sizes are identical raw vs rxnutils.
- 3,524 amide couplings have HCl as their only agent ("prepared analogously to Example X": the coupling
  reagent is in a referenced example ORDerly never read); 471 have only a base as "solvent".
- Runtime: the 15 s full count has no prefilter and no multiprocessing; RDKit parses only 370,996
  molecules for 471,478 reactions thanks to caching. rxnutils: 26 min on one core (`--max-workers` has
  no effect), 4.1 GB peak.

**Interpretation.**
- For HATU / DIPEA / DMF one bin is a positive set of ~1,375 literature reactions without any role
  assignment. Any other fixed condition gives ≤ ~550; using more of the literature needs merging.
- rxnutils does not change the exact-condition count. Its role changes come from atom mapping, and wrong
  mapping becomes a wrong role: 27 extra "amides" are acid counter-ions of salts (fumaric acid, TFA) kept
  as reactants; DMF stays a reactant when the mapper gives it the N of a record that lacks NH3; H2 in
  hydrogenations moves to reagents (hydrogens are never mapped).
- The amide rule misses acids written as carboxylate salts (1,159) and ammonium-written amines (92).

**Dependency change.** reaction-utils requires pandas < 3 and Python < 3.14, so the project moved to
pandas 2.3 (pandas-stubs 2.3) and `requires-python = ">=3.13,<3.14"`; all tests and mypy pass on 2.3.

**Reproduce.**
```
uv run python scripts/explore_condition_bins.py ~/University/Phd/Dataset/Datasets/orderly_condition_train.parquet
uv run python scripts/run_rxnutils.py ~/University/Phd/Dataset/Datasets/orderly_condition_train.parquet scratch/rxnutils/full
uv run python scripts/recount_condition_bins.py ~/University/Phd/Dataset/Datasets/orderly_condition_train.parquet scratch/rxnutils/full/rxnutils_out.tsv
```

**Next.** Decide the first plate condition (HATU / DIPEA / DMF is the only bin that clears the bar
without merging). Open: counter-ion acids as false amides; carboxylate/ammonium blind spots; whether the
~4,000 couplings with unrecorded conditions can be positives; final standardisation choice (rxnutils vs
chython) is still ADR 001 in `docs/design/rebuild.md`.


## 2026-11-10 — HATU-restricted literature PAYN development read

User authorized restriction to HATU/DIPEA/DMF P. Frozen brief in `scratch/payn_hatu_20261110/protocol.md`; private run `experiments_20261110/private/payn_hatu`. P 627→623 flat pairs; no U overlap. Same frozen U2611, evaluate2610/761 successes; original mask/settings/RN weight1. Five seeds use all623 HATU P; size control draws623 from all11261 P, no replacement. No time/temperature matching, extra agents allowed, family-specific max yields.

PAYN HATU hits96=38 (AUC .5679), size control48 (.6453), original48 (.5879). Primary HATU−size difference −10, paired 2000 acid×amine bootstrap95% [−39.39,+14.08]; HATU−original [−38.27,+18.77]. HATU P-only16 vs size-control39. HATU PAYN amine-matched expectation40.13, excess−2.13, within-amine AUC .4564. No demonstrated benefit from condition restriction; differences uncertain and spent-validation only.

15 synthetic tests pass. Independent full-U reproduction of30 prediction vectors and10 RN sets exact. Inputs/source frozen before fit, scores before one saved endpoint join. No test/HiTEA, tuning, RN.1 or promotion. Report and regeneration commands: private `payn_hatu/presentation/report-sl.md`.


## 2026-11-11 — Provisional 12-amine × 8-acid inventory matrix

User confirmed full model-selected96 matrix, replacing first-plate M/Q/R allocation. New design `docs/design/payn-matrix-pilot.md`; historical three-policy draft marked superseded. No retraining or endpoint reads. Frozen inventory mean scores, eligible U only, deterministic258-start alternating best-subset search. Selected8 acids/12 amines, all96 pairs eligible. Mean score75.1994 (uncalibrated), range70.6707–82.1210; valid upper-bound gap0.290639 score units/cell, no global-optimality claim. Per-seed optimizations share70–80 pairs with primary matrix.

Three synthetic optimizer tests pass including exhaustive small-grid checks, forbidden cells, negative scores and determinism. Ruff passes; post-refactor selection exactly reproduces frozen keys/objective, manifest verified. Compound identities and96 scores in external private `experiments_20261111/private/payn_matrix_12x8/report.md` and keyed Parquets. Logical matrix only, not dispensing positions: stock quantities, physical forms, assay and endpoint remain unconfirmed. This matrix has no random-policy comparator and does not by itself establish prospective enrichment.


## 2026-11-11 — Matched HATU PAYN local-descriptor experiment

Authorized scoped ADR036 experiment: same P623/U2611, five seeds/spies/settings and RN weight1; append22 local graph/charge/missingness columns to Morgan4094 for both stages. One unsupported sodium-containing amine charge retained as NaN plus flag; no structural or roster changes.

On the same2610/761 saved endpoints, PAYN hits96 38→49, AUC .568→.720. Paired2000 acid×amine bootstrap difference +11,95% [-4.12,+34.63]. P-only16→16; P-vs-U27→52 (+25,[+2.06,+45.51]). Random expectation27.99. Augmented PAYN amine-matched expectation57.88, excess−8.88, within-amine AUC .473 [.362,.587]: no demonstrated acid-ranking improvement or unique spy benefit. Spent-validation development result, no promotion or inventory refit.

Three feature tests and Ruff pass; original seed0 parity exact. Audit reproduced15 score vectors/five RN sets/thresholds exactly, with unchanged original P/spies/Morgan. Inputs/source and then scores frozen before saved endpoint join. Private report: experiments_20261111/private/payn_hatu_descriptors/presentation/report.md.

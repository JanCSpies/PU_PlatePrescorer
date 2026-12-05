# 054 — The project is pruned to data preparation, the spy method and the inventory transfer

- **Status:** Accepted, 2026-12-05
- **Supersedes:** ADR 016 item 2 (the naive arm), ADR 017 (the anchor ablation only; the gate and the sampler stand) and ADR 051 item 3 (the size control G), each in part, because no code is left behind them. ADR 008 item 6 is **not** resolved here, see Consequences. · **Superseded by:** **058** (the first of the three stale-input holes below: its mitigation, "never pass `journals`", cannot be followed, so a retired lane is now named with `--retired`) and **059** (which resolves the open question about ADR 008 item 6) and **060** (its third hole, the unread YAML key, is checked by the code)

ADRs 008, 016, 017, 018 and 051 are Accepted and are not rewritten (CLAUDE.md §8). Their own lines
`Superseded by:` are not edited by this record; I do that by hand.

## Context

The goal of the project is a method. It ingests literature reactions and their condition subclass, runs the
spy method, and for any laboratory predicts the best set of substrates to run. What matters is that the method
is robust, and that is why pruning and simplicity matter. In my words, from the day I decided it:

> Leave the models. For now the project is only data preparation, the spy method and the transfer to the
> inventory data. As lean as possible; more is less.
> The grand goal: build a method that ingests literature reaction data and condition subclass, runs the spy
> method, and for any laboratory predicts the best set of substrates to carry out. The goal is robustness of
> the method, so pruning and simplicity matter so much.

(Translated by me from my Slovenian.)

By the evening of 2026-12-04 the repository carried a lot that this goal does not use: a baseline ladder, a
model-arm comparison, a stage E that evaluated against five test sets, a second sampler for the unlabeled
space, and a lane for journal articles.

## Decision

1. **The project is data preparation, the spy method and the transfer to the group inventory**, ending in a
   ranked candidate list for a plate. Nothing that only compares models stays.
2. **Removed whole** (the full record is `scratch/prune_docs_20261205/CHANGELOG.md`; the 61 deleted files are
   in `scratch/prune_docs_20261205/deleted.txt`):
   - stage E, the evaluation package: `src/platepu/evaluate/`, `scripts/evaluate.py`, `configs/evaluate.yml`;
   - the S1 baseline stack: `score/baselines.py`, `axes.py`, `similarity.py`, `pair_knn.py`,
     `scripts/score_baselines.py`, `configs/models/baselines_*.yml`, and five count scripts;
   - the model-arm comparison: the naive arm, the size control G, every `pu_*_naive_*`, `pu_*_morgan` and
     `pu_*_morgan_centre` config. One arm is left, `score/pu_config.py::ARM = "pair_hgb_spy"`;
   - the second sampler: `size_stratified_both_sides`, the anchor ablation of ADR 017. One sampling rule is left,
     `size_stratified_one_side`;
   - the extra benchmarks: the adapters `ingest/aichemeco.py` and `ingest/bh_hte.py`, three benchmark configs,
     `benchmarks/split.py`, `scripts/benchmark_split.py`. `configs/benchmarks/chemlex.yml` is the one left
     (ADR 055 gives the reason);
   - the journals lane: `ingest/journals.py`, `ingest/resolved.py`, `scripts/journals_manifest.py`;
   - `excluded_dois`: the config field, the loader entry, `record_doi`, the `doi_removed` report key and the
     eight DOIs in `configs/classes/buchwald_hartwig.yml`. It matched nothing once the journals went, and with
     the BH test set gone it protected nothing.
3. **Stage F writes one fingerprint and the size.** The columns `morgan`, `morgan_centre`, `subclass`, the nine
   model descriptors and `in_validation` are gone. The live schema is the eleven columns of
   `features/substrate.py::TABLE_COLUMNS`. The amine `subclasses:` block of
   `configs/classes/amide_coupling.yml` is gone with them.
4. **`--benchmark-labels` is required for a class that has a test set and refused for one that has none.** Which
   classes have one is read from `configs/benchmarks/*.yml`, not from the operator's word. A class with no test
   set reports no leakage count at all, because a 0 would read as "checked, none found".

## Alternatives considered

- **Keep the baselines and the model arms for the paper's comparison.** Rejected. Each arm is code I have to
  keep correct, and the goal is a robust method, not a leaderboard. This costs me the comparison table. I accept
  that cost.

## Consequences

Size, from `scratch/prune_docs_20261205/CHANGELOG.md` and the gate run:

| | value |
|---|---:|
| files changed | 125 |
| lines deleted (about) | 16,000 |
| lines added (about) | 1,900 |
| files deleted | 61 |
| source modules (mypy) | 54 |
| tests passing | 1,527 |

Reproduce with `git diff --stat` on the working tree before the commit, and `uv run pytest`. Both were re-run
on 2026-12-05 after this record was drafted: **1,527 passed, 1 skipped** in 151 s, and `git diff --stat` then
read 138 files changed, 3,137 insertions and 16,129 deletions — more than the table above, because the table
was taken before today's ADRs and design-doc edits were written. The changelog's 1,509 is the count before the
anion rule's 18 tests were added (see the journal entry of 2026-12-05).

**Open question for me: ADR 008 item 6** — *resolved the same evening by ADR 059: the primary
within-amine test stands and moves to the single Chemlex read, the secondary test against B1 and B4 is
withdrawn openly, and the amine-class stratum becomes the heavy-atom decile. The paragraph below is
what I wrote before that decision.* Item 6 pre-registers the Chemlex test statistic against baselines B1
(popularity) and B4 (amine subclass). Both are deleted. **This record does not resolve that.** A pre-registration
cannot be quietly reinterpreted. I have to decide, in a new ADR and before the Chemlex test is read, one of:
restore B1 and B4 for that one test, or state openly that the pre-registered comparison is withdrawn and say
why. Until then the Chemlex test is not to be read.

**Orphaned decisions.** ADR 016 item 2 (the naive arm), ADR 017's anchor ablation and ADR 051 item 3 (the size
control G) have no code behind them any more. Their numbers were measured when they were written and are not
re-measured.

**Withdrawn numbers: the width grid of ADR 018.** The candidate widths in ADR 018 came from
`scripts/counts/count_fold_width.py`. That script folded a fingerprint with
`counts.reshape(rows, width, -1).sum(axis=2)`, which sums *adjacent* buckets. RDKit folds into `hash % fpSize`,
so bucket j must collect j, j + n, j + 2n. The correct form is `reshape(rows, -1, width).sum(axis=1)`.
Checked by hand:

| | bucket 1 | bucket 5 | after folding 8 to 4 bits |
|---|---:|---:|---|
| source counts | 3 | 2 | |
| the old script gave | | | 3 at bucket 0, 2 at bucket 2 |
| correct | | | 5 at bucket 1 |

Every row the script printed below the source width is wrong: bits used, mean set bits per molecule, distinct
fingerprints, share unique. The 2,048-wide row is right, because there the reshape is the identity. The script
is fixed and now checks divisibility. **I withdraw the sub-2,048 numbers of ADR 018 until they are re-measured**
(`uv run python scripts/counts/count_fold_width.py`, arguments as in the script's docstring; not yet re-run).
Nothing in the shipped pipeline depends on them, because every config uses 2,048.

**Three stale-input paths left to the operator, on purpose.** An independent review found four. I chose to close
one in code (ADR 056) and to leave these three to discipline:

1. ~~A run on a legacy root whose stage 3 report still names `journals` accepts `--sources journals` and pulls
   those records into training. Before the cluster re-run: **never pass `journals`.**~~ **Withdrawn and
   closed in code the same evening by ADR 058.** It was written backwards: `check_roster` raised unless
   every mapped source was given, so on the real root — whose roster does name `journals` — the *only*
   stage 7a run that started was the forbidden one. A retired lane is now named with `--retired`, its
   records are never read, and the reactions only it brought are dropped with a counted reason
   (measured: 13,150 amide and 5,182 BH stage-6 rows, 2.45 % and 1.68 %).
2. S2c's `check_current` compares only the `library` subset, so legacy draws that also hold a `validation` set
   pass, and the mean rank would publish validation scores. Before the re-run: **rename the orphaned draw
   folders on the cluster.**
3. Unknown keys in a YAML are silently ignored, so a restored `excluded_dois`, an old `subclasses` block or a
   removed feature section loads with its settings dropped. Before the re-run: **check by eye that no YAML
   still holds a key this record removed.**

The risk in leaving them is mine. A mistake on any of the three is silent.

**A BLOCK I had to fix before this record was final.** data-guardian refused the commit on the same
evening: making `scripts/library.py --test` optional, so that Buchwald-Hartwig could run without a test set,
let an amide run that omitted it put the **Chemlex test substrates into the plate frame** with no
`test_substrate` rejection and no error (ADR 047 item 2, CLAUDE.md §6). A chemist would have weighed out the
held-out test set. Fixed: `io.class_test_benchmarks` (beside `benchmark_labels`, which reads the same configs) is now the one place that answers "does this
class have a test set", read from `configs/benchmarks/` and never from what the operator typed, and both
`scripts/library.py` and `scripts/positives.py` require their test argument where one exists and refuse it
where none does. Both reports also name `test_benchmarks` explicitly, so "this class has no test set" is a
statement rather than the absence of one. Gate after the fix: **1,530 passed, 1 skipped**.

**Not done.** The cluster re-run from stage 7a, the candidate-list stage, and any commit.

## References

- `scratch/prune_docs_20261205/CHANGELOG.md`, `scratch/prune_docs_20261205/deleted.txt`.
- ADR 008 (item 6), 016 (item 2), 017, 018, 051 (item 3); ADR 055, 056, 057 of the same day.
- `docs/design/rebuild.md`, `docs/design/modeling.md`, both brought in line with the code on 2026-12-05.

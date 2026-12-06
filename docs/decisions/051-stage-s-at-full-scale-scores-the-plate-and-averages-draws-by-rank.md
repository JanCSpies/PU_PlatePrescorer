# 051 — Stage S at full scale: the plate is scored, draws are averaged by rank, a fitted size control must be beaten

- **Status:** Accepted, 2026-11-30 by Luka, **before any stage S validation read at full scale**
- **Superseded by:** 054 in part (item 3, the fitted size control G, removed 2026-12-05) and 056 (stage S now checks the stage F table against today's schema before the hashes are stamped), then 063 in part (items 1, 2 and 6: the space is fitted as U, and there are no draws to average)
- **Supersedes:** 011, 021 and 031 in part. Wherever they name `count_b2_vs_b3.py`,
  `count_baseline_aucs.py` or `count_pu_aucs.py` as a script published in the repository, the script
  is now published at commit `dccab9c`. Their numbers and commands stand at that commit. ADR 031 item 6
  (the `validation.parquet` file-name guard) is replaced by the name check of `io.benchmark_labels`;
  its items 1–5 and 7 hold for the full-scale read, with item 3's 2,615 pairs being the October set. ·
  **Superseded by:** —

ADRs 011, 021 and 031 are Accepted and are not rewritten (CLAUDE.md §8).

## Context

Stage S was built in October for amide only. It used one HATU family, two P widths, the Chemlex
validation split, a single literature-U file and an inventory U. Since then:
- P comes from all sources;
- U is eight draws (ADR 047);
- the plate frame is the group inventory (rebuild.md, "Library");
- each class has its own validation set (ADR 046);
- stage F has a per-class distance (ADR 050);
- Chemlex is a test.

Two designs were written independently (`scratch/stage_s_design_20261130/{claude,codex}/design.md`),
and two counts with compute pilots were run (`scratch/stage_s_counts_20261130/{claude,codex}/memo.md`).
They agree on the sizes:
- P ∩ U is 0 in every draw;
- amide has 1.36 M training rows per draw, BH 0.18 M;
- one naive fit on draw 0 takes 386 s and 91–93 GB for amide, and 78 s and 15–21 GB for BH, at 16
  threads.

ADR 047 left three things to be fixed before the first validation read:
- how the plate frame enters (item 2);
- how the draws are combined (item 3);
- what counts as beating the size-only baseline (item 9).

## Decision

1. **The plate is scored, never fitted.** The training U is literature only. The plate's structures
   are used label-free in stage F and in the ADR 050 distance. **If the model does not beat G, that is
   a negative result.** Fitting on the plate (ADR 035, ADR 047's fallback) is not on the list of what a
   validation set may decide (ADR 046 item 6), so it gets its own design and record before it runs.
2. **One fit per U draw, combined by mean rank.** The run uses `seed + i` for draw i; `config_sha256`
   stays the hash of the base config and the draw is a column. In each `score_set`, each draw's scores
   are ranked (average rank for ties) and the eight ranks are averaged equally. The spy arm cuts its
   reliable negatives per draw. S2a stamps the sha256 of the P, F and draw files it read, and S2b and the
   mean-rank step refuse any mismatch.
3. **The size control G is fitted.** It is the naive arm on the two heavy-atom counts (`model:
   pair_hgb_size`, `feature_block: size`), with the same draws, learner and weights. ADR 008 item 1
   already allows hand-written features in a baseline the model has to beat; what changes is that the
   score config accepts `size` for this one model and for no other.
4. **The spy arm beats G** when the paired pigeonhole 95 % interval of (spy − G) on the primary measure
   lies strictly above 0, per class. The naive arm is reported and decides nothing.
   - 2,000 replicates, seed 20261102 (ADR 031 item 5). Role-A and role-B flat keys are drawn with
     replacement, independently; a row's weight is the product of its keys' multiplicities, shared by
     both scores. Interval: 2.5th and 97.5th percentiles of the kept replicates.
   - **AIChemEco:** the conditions holding both outcomes on the full scored data are fixed once; the
     measure is the plain mean of the within-condition ROC-AUC over them. In a replicate, a condition
     left without both outcomes is skipped, and a replicate with no usable condition is discarded and
     counted.
   - **JACS.25:** the ROC-AUC over the scored pairs.
   - A fixed margin (+0.02 AUC) was considered and not chosen: the interval adapts to the size of the
     set, and AIChemEco's scored rows hold only 63 acids and 65 amines.
5. **Stage E is the only step that reads a validation label.** It lives in `src/platepu/evaluate/` and
   `scripts/evaluate.py`, with one weighted AUC and one pigeonhole resampler, and it reads `label` only
   after the score tables pass their checks. **ADR 008 item 6 still governs the test:** its pooled
   within-amine statistic and its interval against B1 and B4 are the primary of the one Chemlex read, on
   the frozen model. This record sets the validation measure only. ADR 008 item 7 is reported in E.
6. **The October count scripts leave HEAD.** These are `count_pu_aucs.py`, `count_within_amine_aucs.py`,
   `count_baseline_aucs.py` and `count_b2_vs_b3.py`, and also `scripts/unlabeled.py` with
   `library/unlabeled.py`, whose cross product moves to `library/pairs.py`. They work only on the
   October layout, and each is kept at `dccab9c`, as `reproduce_scores.py` is kept at `ca2f6da` (ADR 050).

## Alternatives not chosen

- **Plate pairs in the training U at zero target (ADR 035).** ADR 035 does not say how they would be
  combined with eight literature draws. It is the fallback, not the first run.
- **Mean rank formed separately in E and in the plate step.** That would be two copies of one rule.
- **A fixed AUC margin over G.** See item 4.
- **Keeping the count scripts in HEAD.** They cannot run on the new layout, and their tests would pin
  dead paths.

## Consequences

- Each class needs 8 × 9 fits: per draw 5 out-of-fold spy fits, one fit on all of P and U that
  scores U for the cut, the final spy fit, the naive fit and G.
  - Predicted at 16 threads, run one after another: about 74 minutes for BH and about 6.1 hours for
    amide. The amide out-of-fold peak (about 100 GB) is a prediction until one fold is measured.
  - With `pair_matrix` writing into one preallocated array, the amide naive, G and final fits (about
    56 GB) fit the 75 GB `CPU` cap; the amide out-of-fold fits do not and need `CPU_Express`.
- No October stage S number is comparable with these. They belong to the `morgan_near` d = 6 table,
  the Chemlex validation split and the HATU width.
- TACIT (ADR 044) gets its own design before it runs.

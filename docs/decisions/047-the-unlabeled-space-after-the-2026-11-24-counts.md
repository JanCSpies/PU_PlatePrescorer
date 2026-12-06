# 047 — The unlabeled space: literature for training, the plate frame as the target

- **Status:** Accepted, 2026-11-24 by Luka; the two items first left open were decided the same day (items 8 and 9)
- **Supersedes:** ADR 015 in part (item 2, in that a single draw is no longer enough) ·
  **Superseded by:** 062 in part (item 9's surface and margin, and the automatic reading of this
  record's closing remedy, after the validation layer was removed on 2026-12-05), then 063 in part
  (items 1, 3, 8 and 9, and the last sentence of item 2: U is the applicability space, and a
  benchmark's structures may be supplied to the model as U, its outcomes never)

ADRs 008, 013, 015, 016 and 029 are Accepted and are not rewritten (CLAUDE.md §8). This record keeps
their sampler and settles what the 2026-11-23 research and the 2026-11-24 counts changed.

## Context

Luka asked on 2026-11-23 how the unlabeled space should be designed. Two agents researched it
independently (`scratch/research_u_space_20261123/`), disagreed about the frame U should come from,
and Luka supplied the four papers the disagreement turned on. Three counts followed
(`scratch/u_space_counts_20261124/`, brief in the same folder). Four findings decide this record.

**1. The reporting-bias argument does not hold up, so it is not used.** Kato, Teshima and Honda
(ICLR 2019) show that under a selection bias the class posterior is not identifiable but a ranking
is, provided *invariance of order*: a more reactive combination must also be a more reported one.
Measured on our own literature, with CHORISO excluded, that association is absent:

| subset | pairs | Spearman, record count against median yield |
|---|---:|---:|
| amide, per source | 159,458 | +0.02 to +0.04 |
| BH, per source | — | +0.05 to +0.08 |
| BH with Pd and without Cu/Ni | 31,303 | −0.03 to +0.07 |

The pooled +0.17 reported first was a composition effect. CHORISO's `yield_pct` column has no
missing representation at all and 984,893 of 2,224,239 values are exactly 0.0, with the first,
tenth and twenty-fifth percentiles all 0.0; its upstream `train_public.tsv` has the same shape. It
encodes "no yield reported" as zero, so it is excluded from any yield analysis. The measurement runs
only over pairs that were reported at all, so it cannot refute the assumption, but it gives no
support for it either. **No claim in this project rests on popularity tracking reactivity.**

**2. Importance weighting from literature to the plate frame is not usable.** Sakai and Shimizu
(AAAI 2019) correct exactly this covariate shift with weights `w(x) = p_target(x) / p_train(x)`, and
warn that a peaked `w` silently discards data. Fitted per role, the effective sample size left of
the held-out literature is 0.03 % to 0.24 % (Codex) and 0.02 % to 6 % (Claude). The PUc risk is
therefore not available to us as published.

**3. The plate frame is a small-molecule corner of the literature frame, not a different space.**

| role | stock molecules also in the literature | median heavy atoms, literature → stock |
|---|---:|---|
| amide acid | 535 / 581 | 22 → 12 |
| amide amine | 510 / 573 | 20 → 10 |
| BH electrophile | 368 / 579 | 21 → 10 |
| BH amine | 374 / 449 | 17 → 10 |

The two frames separate at ROC-AUC 0.93–0.97, but **heavy-atom count alone separates them at
0.86–0.92**. The gap is mostly molecular size. Weights built on size alone leave 9 % to 21 %
effective sample size, which is usable where full-structure weights are not.

**4. A single draw of U is not stable.** Two independent draws agree on only 48 % of the top 96 for
amide and 20 % for BH; averaging 8 draws raises that to 69 % and 75 %.

## Decision

1. **The training unlabeled space is drawn from literature molecules**, by the ADR 015 sampler: keep
   one side of a known pair, replace the other, subtract every pair reported anywhere. Catalogue and
   stockroom molecules do not enter the training U. The measured separability of a catalogue frame
   (0.88–0.95 for the stockroom, 0.97–1.0 for ZINC) is the reason: a model can reach it by learning
   what a catalogue looks like.
2. **The plate frame enters as the target unlabeled set, never as a source of positives, and never
   for a benchmark.** Its substrate structures may be supplied, with no outcome of any kind. This is
   transductive use of our own plate and is declared as such in the paper (ADR 033, ADR 035).
   **Chemlex and JnJ25 substrates are never supplied this way.**
3. **Ten unlabeled pairs per positive, averaged over eight independent draws**, ranked by mean rank.
   This supersedes the part of ADR 015 item 2 that treated one draw as sufficient; the within-draw
   weighting of ADR 029 is unchanged and applies inside each draw.
4. **For Buchwald–Hartwig, a substrate enters P and U only with a single reactive site.** Without it
   a model can learn that "more sites" marks a positive. It costs positives: 26,043 pairs become
   18,028.
5. **The unit is the pair within a class.** Conditions do not enter the model yet: 63.7 % of amide
   and 64.8 % of BH condition strings occur exactly once, so a triple cannot be identified from this
   corpus.
6. **No propensity model.** Nothing in this corpus identifies a labelling propensity separately from
   reactivity, and finding 1 removes the argument that would have motivated one.
7. **One standardisation per class across P, U, plate and test**, by ADR 045 for BH.

## Decided later the same day: items 8 and 9

When this record was first written, Luka had not ruled on the two items below; they were listed
as open so that neither was adopted by default. Luka accepted both on 2026-11-24, after the record
was written and before it was committed. I record this here rather than silently rewriting the
section.

8. **Size matching.** U is drawn so that its heavy-atom distribution matches P's within each role,
   rather than uniformly within a stratum. The 8 draws of item 3 are each size-matched.
9. **A size-only baseline is a mandatory guard.** A model fitted on heavy-atom count alone is
   reported beside every real model, on every validation set of ADR 046. If the real model does not
   beat it there, the model has learned the shape of the unlabeled space rather than chemistry, and
   that is reported as the result. The number known in advance is 0.86–0.92 for separating the
   frames. The margin that counts as "beating it" is fixed in writing before the first validation
   read, not after.

## Consequences

- The paper cannot argue that literature popularity carries reactivity information. Any claim about
  the unlabeled space has to be earned on the validation sets of ADR 046.
- PUc importance weighting is off the table; if a correction towards the plate frame is wanted, it
  has to be the size-only form, which is item 8.
- Eight draws cost eight times the sampling and scoring, which is minutes at this size.
- The BH single-site rule removes 30 % of the BH pairs, and the loss is reported per substrate under
  stage 7a point 5.

## Strongest objection

Keeping U in the literature frame means the model is fitted against a denominator that is not the
space it will rank. Neves et al. (2026) did the opposite and succeeded: their prospective validation
drew from a virtual space of 12,252 aryl halides and 18,364 amines of commercial building blocks and
reached a 1.64-fold enrichment over their baseline. Their model, however, was trained on measured
failures, so the artefact this record guards against could not arise for them.

The objection is accepted as real and is the reason items 8 and 9 exist. If the real model
fails to beat the size-only baseline of item 9, this record is wrong and U moves to the
plate frame.

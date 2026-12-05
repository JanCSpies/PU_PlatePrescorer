# 046 — Each reaction class gets one open validation set and one test read once

- **Status:** Accepted, 2026-11-24 by Luka
- **Superseded by:** 055 (the validation layer has no dataset left: AIChemEco and JACS.25 were dropped on 2026-12-05) and **061** (the wording "agents never read the Chemlex test side" is replaced by what it protects: outcome columns, not substrate keys and structures)
- **Supersedes:** ADR 041 point 2, in part. ADR 041 says "the other seven sources are not read for
  testing", and that stays true: they are not a test. This record adds that one of them, JACS.25, is
  read as a validation set. ADR 041 is otherwise untouched and is not rewritten.

## Context

CLAUDE.md §1 states the validation route: validation split → held-out public HTE test, touched once
→ prospective plate. For amide couplings the middle step is Chemlex (ADR 010, ADR 041 by analogy);
for Buchwald–Hartwig it is JnJ25 (ADR 041). Both may be opened exactly once, on a frozen model.

The gap found on 2026-11-24 is that **neither class has a layer we may look at freely.** Every choice
agreed today — the unlabeled space, the number of draws, the single-reactive-site rule for BH — was
measured on amide literature. If Buchwald–Hartwig behaves differently, there is nowhere to find that
out: the only BH data with measured failures is the test, and opening it would end the test.

Two candidates appeared on the same day.

**For BH: JACS.25.** It already sits inside the file we hold,
`Datasets/raw/bh-hte-ood/BH_HTE_Curated_Dataset_v20260219.csv`, under the source name `Merck 2025`,
and ADR 041 excludes it from testing, so it is currently used for nothing. Counted 2026-11-24 from
the CSV's structure columns only, no `Yield` and no `labels`:

| | JACS.25 (`Merck 2025`) | JnJ25 (`JNJ HTE 2024`) |
|---|---:|---:|
| rows | 4,204 | 11,328 |
| distinct substrate pairs | 4,204 | 888 |
| aryl halides | 357 | 110 |
| amines | 348 | 68 |
| distinct condition sets | 1 | 1,137 |
| rows per pair | 1 | 4 to 672 |

The two share **no aryl halide (0 of 357), no amine (0 of 348) and no pair**. A validation read of
JACS.25 therefore cannot touch a substrate of the test.

**For amide: AIChemEco.** Reported in the TACIT preprint (doi:10.26434/chemrxiv.15011216/v1,
Section 3): 47,015 wells, 66 acids and 70 amines giving 632 acid–amine pairs, 94 combinations of
coupling reagent, additive and base, DMF throughout. Every model TACIT evaluated except its own sits
between 0.47 and 0.51 ROC-AUC there, because the outcome of a well depends mostly on the conditions
rather than on the pair. That makes it a poor test of a substrate-pair claim and a demanding place
to look for mistakes.

## Decision

1. **Each class has one open validation set and one test:**

   | class | validation, read as often as needed | test, read once on a frozen model |
   |---|---|---|
   | amide coupling | AIChemEco | Chemlex |
   | Buchwald–Hartwig | JACS.25 (`Merck 2025` in the bh-hte-ood CSV) | JnJ25 |

2. **JACS.25 is read only through the same adapter and label rule as the rest of bh-hte-ood**
   (ADR 041 points 1 and 3: the authors' 10 % binary label; a pair counts as successful if at least
   one of its conditions is successful). With one condition set per pair, that reduces to the single
   measurement.
3. **A failure means something different in the two BH sets, and this is recorded wherever a number
   is reported.** In JACS.25 a pair failed under *the* one condition set; in JnJ25 a pair failed under
   all of its 4 to 672 condition sets. The validation is therefore the stricter of the two, and a
   validation score is never quoted as an estimate of the test score.
4. **JACS.25 rows stay out of training,** as they already are: ADR 041 point 5 removes every reaction
   of all eight source papers by DOI.
5. **Before AIChemEco is read at all**, the InChIKey overlap of its acids and amines with Chemlex's
   is measured and reported, substrate keys only. **If the overlap is large, AIChemEco does not
   become the amide validation set** and the question returns to Luka. The same overlap report covers
   JACS.25 against JnJ25, where it is already measured as zero.
6. **What may be decided on a validation set is written into `docs/design/rebuild.md` before the
   first read.** Anything not on that list is not decided there.
7. **Every validation read is logged** in `LAB_JOURNAL.md` with its date and its reason, so that
   over-use is visible rather than inferred.
8. **No model is chosen on AIChemEco alone.** Because its outcome is driven by conditions and our
   claim is about substrates, it is used to detect mistakes, and any choice it suggests is confirmed
   on held-out amide literature before it is adopted.

## Consequences

- The BH design stops being a blind transfer from amide.
- JACS.25 is spent. If JnJ25 later turns out to be too small or too selected, there is no reserve of
  BH data with measured failures left, because ADR 041 keeps the remaining six sources out for
  reasons that have not changed.
- AIChemEco has to be obtained; it is not under `/mnt/datasets` as of 2026-11-24. Its licence and a
  pinned version must be recorded in the style of ADR 041 point 4 before it is used.
- `docs/design/rebuild.md` Stage 7b gains a rule per validation set, and CLAUDE.md §1 gains the word
  "validation set" per class.

## Strongest objection

JnJ25 was built by active learning (Neves et al. 2026, Fig. 2), in three rounds, so its chemistry was
chosen by a model's uncertainty. The two published statements of the round sizes disagree: the
supplementary workbook `43588_2026_1017_MOESM2_ESM.xlsx` gives 2,304, then 3,840, then 4,800, for a
total of 10,944, while the supplementary PDF (p. 9) gives 5,184 for the third round, for a total of
11,328. The second total is the JnJ25 row count of the pinned CSV, so the workbook appears to be the
stale one; neither number changes anything decided here. A
choice tuned on JACS.25, which was not selected that way, may not transfer to it at all, and we would
have spent JACS.25 for nothing.

This is accepted because the alternative is worse: without a validation layer the same choice is
transferred from amide chemistry instead, which is further away than another BH dataset, and the
transfer could never be checked at all.

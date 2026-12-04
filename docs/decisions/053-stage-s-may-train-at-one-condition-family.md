# 053 — A stage S run may be restricted to one condition family, to match the plate's single recipe

- **Status:** Accepted, 2026-12-04
- **Supersedes:** — (a scoped exception to 008 item 8; see Consequences) · **Superseded by:** —

ADR 008 is Accepted and is not rewritten (CLAUDE.md §8). Item 8 stands for every run that does not name a family.

## Context

The prospective plate runs all 96 wells under one recipe. The model is trained on positives pooled over every
condition. A pooled positive says "this pair worked under whatever the authors chose for it". The plate asks
"does it work under this one recipe". Restricting the training width to one condition family matches the two.

I chose the family from counts. Conditions were counted from stage 6 joined to the records
(`scratch/conditions_20261203/`). A condition is the stage-6 `condition_key`. A pair counts as worked if any
eligible record reaches the class cut-off. The literature hit rate is worked / (worked + below).

| | amide | Buchwald-Hartwig |
|---|---:|---:|
| distinct condition keys | 56,139 | 37,343 |
| keys with at least 50 pairs | 380 | 70 |
| labelled pairs | 168,847 | 25,031 |
| weighted mean hit rate | 0.9038 | 0.8606 |
| chosen family | `HATU + DIPEA + DMF` | `Xantphos + Cs2CO3` |
| labelled pairs in the family | 23,661 | 3,205 |
| hit rate of the family | 0.8706 | 0.8374 |
| below the mean by | 0.033 | 0.023 |
| positive pairs at condition width | 19,678 | 2,601 |
| positive pairs at class width | 133,006 | 18,385 |

The rule: among families with enough pairs, take the hit rate closest to the weighted mean from below, and prefer
the larger family. My criterion was an average or slightly below-average hit rate.

The literature hit rate measures substrate difficulty more than condition quality. This is counter-intuitive and
I write it down so I do not forget it. HATU is the reagent a chemist reaches for when the substrate is hard, so
its published hit rate is lower than EDC/HOBt's (0.9201), even though the literature calls HATU the stronger
reagent. A condition applied to hard substrates is the right one for this plate: it is where the choice of
substrate matters. A condition used only on easy substrates would leave the model nothing to discriminate.
Buchwald-Hartwig shows the same effect inverted. P(t-Bu)3 with sodium tert-butoxide has a hit rate of 0.9939 over
1,633 pairs. That is a ceiling with no discriminating power. I rejected it for that reason, and also for the
poor functional-group tolerance of a strong alkoxide base on a diverse panel.

**Feasibility, measured before this decision.** `scratch/bh_condition_20261204/one_draw.py` ran one real stage-U
draw at Buchwald-Hartwig condition width, with the production sampler and the production gate.

| | value |
|---|---:|
| substrates in the ten quantile size bins | 2,909 |
| unlabeled pairs produced | 22,585 |
| draws made | 24,774 |
| rejected as already reported | 1,236 |
| ADR 017 gate, rank-AUC electrophile | 0.5105 |
| ADR 017 gate, rank-AUC amine | 0.5135 |
| tolerance | 0.02 |

The gate passed. No positive substrate was absent from U. Amide was not tested this way. It has 7.5 times more
positives.

## Decision

1. **A stage S run may be restricted to one named condition family** instead of the whole reaction class.
2. **The family is named in `condition_families` in the class YAML** and selected by `p_width` in the stage-U and
   stage-S configs. The matching rule stays `in_family`: every member present, extras allowed.
3. **Chosen families.** Amide: `HATU_DIPEA_DMF`, which already exists. Buchwald-Hartwig: a new entry for
   Xantphos plus caesium carbonate.
4. **The baselines run at the same width as the model.** `scripts/score_baselines.py` reads `family == "all"` by a
   literal. That literal becomes a config field.
5. **ADR 051 stays the primary measure.** Any matched-condition figure is a declared secondary.

## Alternatives considered

- **Stay at class width.** Rejected. It is the mismatch this record exists to remove, and the plate's one recipe
  makes it the wrong training distribution.
- **Put the conditions into the model as features.** Rejected for now. The plate runs one condition, so the model
  never has to compare conditions. The primary measure of ADR 051 is a within-condition rank statistic that is
  insensitive to an additive condition effect.
- **Build the unlabeled space from real literature experiments with the yield masked, PAYN's own rule.**
  Rejected on arithmetic. Among literature pairs with a known outcome, 93.4 per cent for amide and 90.7 per cent
  for Buchwald-Hartwig are positive. That U would be almost entirely hidden positives, and the spy step would
  assign a yield of zero to real successes.

## Consequences

- **Risk.** This is a scoped exception to ADR 008 item 8. ADR 008 preferred class width on the evidence of an
  October measurement, in which narrowing to HATU width made baseline B2 worse. The same risk applies here. If
  both classes come back worse, the honest reading is that the condition restriction is a plate-level device and
  not a modelling improvement.
- Amide loses 85 per cent of its positives and Buchwald-Hartwig 86 per cent.
- At condition width without item 4, B1 and B2 would see 133,006 amide pairs while the model sees 19,678. That is
  unfair to the model. Item 4 removes it.
- Amide needs no stage 7a re-run, because its family rows are already in `positives.parquet`.
- Buchwald-Hartwig needs a stage 7a re-run. That run rewrites `positives.parquet`, whose **bytes** are stamped
  into every stage S score row through `score/bound.py`. The existing file must be moved aside and kept, not
  deleted, or the ADR 051 chain can no longer be verified. Content hashes such as `io.table_digest` will not
  detect the change, because the binding is on bytes.
- AIChemEco writes its condition as an identifier combination rather than as reagent SMILES, so `in_family` has
  nothing to match there. Any matched-condition check on that benchmark needs its own mapping in the benchmark
  config, and must not rebuild `labels.parquet`, whose bytes stage E snapshots.

## References

- ADR 008 item 8 (class width), ADR 017 (the U gate), ADR 051 (primary measure, bound bytes), ADR 052 (AIChemEco).
- `docs/design/rebuild.md`, stage U and stage S sections.
- Counts: `scratch/conditions_20261203/`; feasibility: `scratch/bh_condition_20261204/one_draw.py`.

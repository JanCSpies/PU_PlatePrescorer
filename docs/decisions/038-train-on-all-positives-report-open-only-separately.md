# 038 — Train on all positive pairs; report an open-only result separately

Accepted 2026-11-17 by Luka. Superseded by ADR 039 (2026-11-17).

## Context

Raw Pistachio JSON supplies the yields that the `.smi` export lacks. With those yields, ADR 037 gives
the following positive pairs (max usable yield ≥ 20 %):

| class | positive pairs | yield ≥ 20 % from an open source | yield only from Pistachio (licensed) |
|---|---:|---:|---:|
| BH (ADR 037) | 27,707 | 5,384 | 21,120 |
| amide (true-amine core) | 148,989 | 53,604 | 89,828 |

The remaining positive pairs have their only ≥ 20 % yield in a non-open, non-Pistachio source,
such as the journals. Numbers come from `LAB_JOURNAL.md`, 2026-11-17, and
`scratch/all_reactions_20261116/RESULTS.md`.

So most BH positives are licensed. CLAUDE.md §9 requires that everything the paper ships is
reproducible from open sources alone (ADR 005).

## Decision

1. **Primary model:** trained on all positive pairs, open and licensed (Pistachio, PUCDCO,
   journals). This is the model whose scores pick the prospective plate.
2. **Open-only model:** trained the same way on the pairs whose ≥ 20 % yield comes from an open
   source. The paper reports both side by side on the same validation and test reads. The open-only
   model is the result anyone can reproduce from the published code.
3. Licence rules are unchanged. The primary model, its training table, and its scores are derived
   from Pistachio, so they stay under `private/` and are never committed or published. The
   pre-plate freeze records their hash outside the repository (ADR 032). Only code and open-only
   artefacts are shipped.
4. The open/licensed split is decided per pair by the source of its qualifying yield. A pair is
   not open just because it is seen in an open source; that is why the `*_open_supported` counts in
   `summary.json` are not used for the split.

## Consequences

- Each training run happens twice: all pairs, then open only. That costs compute, not design work,
  because the pipeline and the U are the same.
- The paper states how much the licensed data adds: the difference between the two models.
- The prospective plate is picked by a model that readers cannot rebuild exactly. The open-only
  model's validation and test numbers are the reproducible evidence.

## Open

- The open-only model is not the plate-picking model. Its scores on the plate are reported, but they
  do not pick wells.
- PUCDCO's non-Pistachio part (CHORISO, ORD, USPTO, `crd`) has no stated licence of its own. It
  stays `licensed` until its lineage is checked.

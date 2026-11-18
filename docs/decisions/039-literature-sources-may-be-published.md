# 039 — The yield-bearing literature sources may be used and published

Accepted 2026-11-17 by Luka. Supersedes ADR 038. Superseded by ADR 040 (2026-11-17).

## Context

ADR 038 trained the primary model on all positive pairs. It kept everything derived from Pistachio
and the SI-gma journals under `private/`, and added an open-only model as the reproducible result.
The reason was that these sources were taken to be licensed for use but not for publication.

On 2026-11-17 Luka confirmed that the group may freely use **and publish** data derived from every
yield-bearing source:
- Pistachio raw JSON;
- USPTO (Lowe);
- CHORISO;
- ORDerly;
- the SI-gma journals (Org. Lett., OPRD, Springer/Nature, JACS).

No written reference (contract or agreement) was attached when this was decided.

Counts at the time (`LAB_JOURNAL.md`, 2026-11-17; `scratch/all_reactions_20261116/open_yield_pairs.py`):

| class | positive pairs | of those, open yield |
|---|---:|---:|
| BH (ADR 037) | 27,707 | 5,384 |
| amide | 148,989 | 53,604 |

## Decision

1. One model, trained on all positive pairs of these sources. It picks the prospective plate. Its
   training table, scores and results may be published with the paper.
2. The open-only model is no longer required. It may still be reported as an ablation (how much
   Pistachio and the journals add), but it no longer gates anything.
3. This covers only the sources listed above. Unchanged:
   - Chemlex stays `noncommercial` (CC BY-NC-ND, ADR 009) and is never published.
   - The group inventory stays `internal` (ADR 004).
   - Sources without a yield (PUCDCO, CJHIF merged, Pistachio `.smi`) are not covered.
4. Rows keep their source licence label for provenance. Being publishable is a rule per source,
   not a relabelling of rows.

## Follow-up (each its own change, with tests, before anything from these sources leaves `private/`)

- Add a written reference for the permission to this ADR. It is the evidence a reviewer or the
  journal may ask for.
- CLAUDE.md §9 and `io/tables.py` (`PRIVATE_SOURCES`, the `write_table` allow-list) still treat
  Pistachio as private. Changing them is a separate, guardian-checked commit. Until then, outputs
  stay under `private/` and nothing changes in the code.
- ADR 005's rule "reproducible from open sources alone" becomes "reproducible from the sources in
  item 1". The paper says which of them a reader needs a subscription for.

## Strongest objection

The permission is verbal. If it turns out to cover use but not redistribution, published tables
cannot be withdrawn. The follow-up keeps everything under `private/` until the written reference
is attached, so this risk only arises at publication.

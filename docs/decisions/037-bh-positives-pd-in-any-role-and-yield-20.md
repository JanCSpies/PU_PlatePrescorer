# 037 — BH positives: Pd recorded in any role, yield at least 20 %

Accepted 2026-11-16 by Luka.

## Context

The strict BH-v1 gate in `docs/design/bh-baseline.md` required Pd typed as **catalyst** in the same
step. On the saved 12 November occurrences, that gate leaves 331 positive pairs. Most sources do
not type reagent roles: patents and CJHIF list Pd as a reagent or in a pooled agent list. So the
gate measured how the source formats roles more than what chemistry happened.

I counted before deciding. Scope: graph-confirmed aryl Cl/Br/I + true amine (C-bound primary or
secondary), no Cu or Ni recorded, unique stereo-key pairs, `samples_2k` copies excluded.

| Pd evidence | pairs | pairs with max usable yield ≥ 20 % | electrophile SNAr-activated |
|---|---:|---:|---:|
| typed catalyst, same step | 340 | 331 | 16 % |
| Pd in another same-step role | 4,005 | 1,090 | 30 % |
| Pd only in a pooled agent list | 6,950 | 34 | 37 % |
| no Pd recorded | 47,886 | 10,952 | 80 % |

"SNAr-activated" is a rough substrate proxy (leaving group next to an aromatic N, or ortho/para to
a nitro group). It describes the substrate, not the mechanism. It is used for reporting only and is
never a filter.

Literature: Fitzner et al. (Chem. Sci. 2020, 10.1039/D0SC04074F) filter BH records by the presence
of a transition metal, because database roles are unreliable, and note that broad aryl C–N
retrieval includes SNAr. ORDerly (Wigh et al. 2024, 10.1021/acs.jcim.4c00292) shows that source
roles and derived roles disagree. PAYN (JACS 2026, 148, 15066) and Genheden et al. (Mol. Inf. 2022,
10.1002/minf.202100294) both put the success line at 20 % yield. The amide class already uses
`min_yield_pct: 20`, where a pair without a usable yield is not positive (decided 2026-10-28).

## Decision

1. **Primary BH positive pair:** graph-confirmed aryl Cl/Br/I + true amine; Pd recorded in **any
   role** of the same reaction record (tiers typed, other role or pooled list); no Cu/Ni recorded;
   max usable yield (0, 100] ≥ 20 %. On the saved occurrences: **1,404 pairs** (3,046 amines,
   4,394 halides in the Pd-any view before the yield rule). Tier 3 (pooled list) adds only 34 pairs
   with a yield, so the primary set is effectively tiers 1–2.
2. **Pre-registered sensitivity view:** the same pairs without the yield rule, minus the 95 pairs
   whose every usable yield is below 20 %: **8,788 pairs**. It is compared on validation only. The
   choice between the two is fixed before any test read.
3. **Not positive:** pairs with no Pd recorded (80 % SNAr-activated, mostly a different chemistry),
   pairs with Cu or Ni recorded, and the 95 reported failures. Reported failures do not go into
   U either.
4. **Unchanged:** nitrogen scope (true amines), leaving groups (Cl/Br/I), `training_approved=false`
   until licence/lineage clearance and the identity-only overlap check against every benchmark.
   Sulfonates, NH3, azoles, amides, vinyl electrophiles and ligand-only evidence each need their own
   count and ADR.
5. In the journal adapter, `BHValidator` now accepts Pd in any same-step participant role. Negated
   or residual Pd text ("Pd-free", "residual Pd 5 ppm") is still not evidence. The output column is
   renamed `pd_catalyst_supported` → `pd_supported`.

## Consequences

The positive set grows about fourfold (331 → 1,404) at a modest cost in substrate purity (16 % →
about 29 % SNAr-activated electrophiles in tiers 1–2). That share is reported per tier with every
model result. A ligand-only tier (phosphine recorded, Pd missing) looked worth up to 358 pairs, but
the text match also caught phosphate bases, so it is not counted here.

Regenerate every number:
`uv run python -I scratch/bh_collection_20261116/collection/build.py` (key `adr037` in
`scratch/bh_collection_20261116/collection/summary.json`). Input:
`scratch/all_dataset_classification_20261112/private/classified_occurrences.parquet`, sha256
`140c44fa92fa1e8aeb5eca7a6499b5a239e252f2afe991358f1cf76203d37186`. Before this view is used for
training, the counting has to move from scratch into `src/` with tests.

## Strongest objection

Pd recorded somewhere is not proof of a Pd-catalysed step. Some tier-2/3 records will be SNAr run
with Pd present, or will have an extraction error. The yield rule and the per-tier SNAr report limit
this, but cannot remove it.

# 048 — Size matching of U is reported, not gated

- **Status:** Accepted, 2026-11-27 by Luka
- **Supersedes:** ADR 047 item 8 in part (the sentence "The 8 draws of item 3 are each
  size-matched", read as a property each draw is held to). Item 8's sampler is kept. ·
  **Superseded by:** —

ADR 047 is Accepted and is not rewritten (CLAUDE.md §8). This record states what the full-scale
counts showed about item 8 and what Luka decided on them.

## Context

ADR 047 item 8 asks for U to be drawn so that its heavy-atom distribution matches P's within each
role. The sampler of ADR 015 does this by drawing a replacement from the decile of the substrate it
replaces, weighted by P frequency. On 2026-11-27 two agents ran it on the full-scale P (amide
133,006 pairs, BH 18,385), 8 seeds each, and agreed
(`scratch/stage_u_counts_20261127/{claude,codex}/memo.md`, `reconcile.md`):

- **Before subtraction** of reported pairs, the drawn sizes match P's within sampling noise: total
  variation below 0.65 times a simulated null, in both roles of both classes.
- **After subtraction** a residual remains. Total variation of kept U from P per role:
  0.005 / 0.014 (amide acid / amine), 0.016 / 0.020 (BH electrophile / amine). That is 1.7 to 5.0
  times the null. The amide amine side of U is about 0.25 heavy atoms larger on average.
- The residual comes from the subtraction itself. The pairs removed as already reported are
  popular, and popular substrates are small. Putting those draws back would put known reactions
  back into U, which ADR 013 and ADR 047 item 1 forbid.

## Decision

1. **The sampler stays as it is.** No finer size bins, no top-up loop, no reweighting.
2. **The size match is reported per draw and per role, never gated.** The stage report carries,
   for each draw, the size total variation per role and the size correlation of the two sides in P
   and in U (`docs/design/modeling.md`, "Stage U at full scale", item 4).
3. **The guard against a size shortcut is the size-only baseline of ADR 047 item 9**, measured on
   the validation sets. It is unchanged.

## Consequences

- A model can, in principle, use the residual size difference. Item 9's baseline is what tells
  whether it did.
- The stage gate stays the one of ADR 017: per-role popularity rank-AUC and marginal total
  variation against its null.

## Strongest objection

A gate fixed in advance (for example size total variation at most 0.03 per role) would pass every
draw measured today and would stop a later P whose subtraction removes more. It was offered as the
alternative and not chosen: no threshold exists that the data supports, and a number picked now
would be a tuned constant. If a later P shows a residual well above today's, that is a reason to
revisit this record.

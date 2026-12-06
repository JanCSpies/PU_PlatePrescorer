# 066 — Where the spies come from is a config choice, and both sources are computed

- **Status:** Accepted, 2026-12-06, by Luka: **the method draws its spies from all of P**
  (`spy_source: all`). He saw the comparison below first; no benchmark outcome had been read.
- **Supersedes:** — · **Superseded by:** —

ADR 063 is Accepted and is not rewritten (CLAUDE.md §8); this adds one config key to its model.

## Context

The spy step hides a fifth of the positives among the unlabeled pairs and calls "reliably negative"
every unlabeled pair that scores below 95 % of the hidden ones. In ADR 063 the spies are drawn from
all of P. Almost all of P is literature pairs whose substrates are not on our shelf, so a spy is
easy to tell from a shelf pair for a reason that is not chemistry, and the step then calls nearly
the whole shelf negative. The alternative is to hide only positives that are themselves pairs of
the space: those look like the unlabeled pairs in every respect except that they are known to work.

## What I counted

Stage S on the space `library`, jobs 509357–509365 (`all`) and 509761, 509762 (`in_grid`); the
comparison is `scratch/spy_sources_20261206/compare.py`. No outcome is involved.

| | amide, `all` | amide, `in_grid` | BH, `all` | BH, `in_grid` |
|---|---:|---:|---:|---:|
| spies | 24,774 | 463 | 3,464 | 129 |
| threshold | 0.208 | 0.026 | 0.079 | 0.0046 |
| unlabeled pairs called reliably negative | 98.3 % | 31.5 % | 99.1 % | 62.6 % |
| in-grid spies above the threshold | 29.7 % | 95.0 % | 39.5 % | 95.3 % |
| Spearman of the two rankings | 0.947 | | 0.957 | |
| best 96 pairs shared / best 1,000 shared | 0 / 150 | | 64 / 505 | |
| model plate: wells shared (bottles A, B) | 2 (2, 1) | | 36 (4, 9) | |
| rank the other source gives this model plate | 0.983 | 0.976 | 0.996 | 0.989 |

With `all`, 70 % (amide) and 60 % (BH) of the known shelf positives fall below the line that is
supposed to mark negatives: the threshold is set by provenance. With `in_grid` the threshold does
what it says, and a third to two thirds of the shelf is used as negatives instead of nearly all.
The two rankings still agree over the whole shelf (0.95) and each rates the other's plate in the
top 2.5 %; they disagree at the very top, which is all a plate sees: the amide plates share 2 of 96
wells.

## Decision

1. `spy_source` is a required key of a model config: `all` or `in_grid`. Code reads it and refuses
   anything else; nothing is a default.
2. `in_grid` refuses to run when the space holds too few positives for one spy. With the HATU
   width (148 in-grid pairs, 29 spies) and the Xantphos width (25 pairs, 5 spies) the threshold
   would rest on a handful of pairs, so `in_grid` exists today only at class width
   (`configs/models/pu_spy_grid.yml`).
3. **The method is `all`.** The three production configs (`pu_spy.yml`, `pu_spy_hatu.yml`,
   `pu_spy_xantphos.yml`) are the method; the plates and the one read of ADR 064 use them. The
   reason is that it is the one source that runs at every width and on every space: the HATU and
   Xantphos models and the Chemlex space have too few in-grid positives or none.
4. `pu_spy_grid.yml` stays as the recorded comparison. It picks no plate that is run and is not
   read against Chemlex. The choice was made before the read and is not revisited after it.

## Alternatives considered

- **A second model plate from `in_grid` for amides.** It would let the experiment say which top
  is better, for 96 more reactions. I recommended it; Luka chose the single method.
- **Switch to `in_grid`.** It is the cleaner construction. It loses because the
  HATU model, the primary one of ADR 064, cannot use it with 29 spies, and on the Chemlex space no
  positive is in the grid at all (0 in-grid spies), so the read could not use it either.
- **Keep `all` and drop the key.** Then the report would keep saying 98 % reliable negatives with
  no way to show what that number is made of.

## Consequences

- `SpyConfig.spy_source`; `pick_spies` draws among candidates; four model configs.
- The spy report names its source.

## Strongest objection

Nothing label-free can say which ranking is better: they are two opinions, and the numbers above
only show that `in_grid` is the more honest construction of a negative. On the Chemlex space the
question is empty, because no spy can be in the grid, so the rehearsal cannot settle it. Only a
plate could, and we do not run one for `in_grid`. So the paper has to say plainly that with `all`
nearly every unlabeled pair is a negative: the model is in effect P against the whole space, and
the spy step changes little.

## References

- ADR 063, ADR 064, ADR 065. Liu, B. et al. *ICML* 2002 (the spy technique).

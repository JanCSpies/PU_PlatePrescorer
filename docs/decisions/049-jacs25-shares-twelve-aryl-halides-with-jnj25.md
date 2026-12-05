# 049 — JACS.25 shares twelve aryl halides with JnJ25; those rows are not scored

- **Status:** Accepted, 2026-11-27 by Luka
- **Supersedes:** ADR 046 in part: the sentence of its Context that JACS.25 and JnJ25 "share **no
  aryl halide (0 of 357), no amine (0 of 348) and no pair**", and the conclusion drawn from it, that
  "a validation read of JACS.25 therefore cannot touch a substrate of the test". The rest of ADR 046
  stands. · **Superseded by:** 052 in part (the rule now covers every validation set); 055 (JACS.25 left the pipeline on 2026-12-05, so the rule has nothing to apply to)

ADR 046 is Accepted and is not rewritten (CLAUDE.md §8).

## Context

The 2026-11-24 count behind ADR 046 compared the substrate SMILES of the two sources as written.
JACS.25 writes its SMILES in a different, non-canonical style, so the same molecule did not match.
On 2026-11-27 two agents counted again independently, through the class's own standardisation
(`bh-mol-v2`) and by InChIKey (`scratch/jacs25_counts_20261127/{claude,codex}/memo.md`), and agree:

| JACS.25 against JnJ25 | shared |
|---|---:|
| aryl halides | 12 of 357 |
| amines | 0 of 348 |
| pairs | 0 of 4,204 |
| JACS.25 rows with a shared aryl halide | 436 of 4,204 |

CLAUDE.md §6 asks that evaluation keeps test substrates unseen. Choices made on JACS.25 (ADR 046's
list in `docs/design/rebuild.md`) could favour exactly the twelve aryl halides that JnJ25 tests.

## Decision

1. **JACS.25 rows whose aryl halide or amine is a JnJ25 substrate stay in the label table, flagged
   `shares_test_substrate`, and are not scored.** The comparison is on flat InChIKey per role, the
   identity the fingerprints see. Today that is the 436 rows above; the validation is scored on the
   rest.
2. **Overlaps between evaluation sets are counted by key, never by string,** as every other identity
   in this project is (CLAUDE.md §6).

## Consequences

- The BH validation set loses about 10 % of its rows. It keeps 357 − 12 aryl halides and all 348
  amines.
- JnJ25 is untouched: no test row is read for this beyond its structure keys.

## Strongest objection

Twelve aryl halides in 436 rows of a 4,204-row validation set are a small lever, and dropping them
from scoring costs real data for a risk that may never materialise. Kept, they would be reported as
an overlap and nothing more. The rule of §6 is simple to keep and hard to audit once broken, so the
rows are flagged and the count of what was left out is reported with every validation number.

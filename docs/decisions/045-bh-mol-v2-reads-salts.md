# 045 — BH substrate standardisation `bh-mol-v2` reads salts

- **Status:** Accepted, 2026-11-24 by Luka
- **Supersedes:** nothing. It replaces the `std_version` string `bh-mol-v1` with `bh-mol-v2` for
  Buchwald–Hartwig substrates; `bh-mol-v1` stays in the code history and in every table already
  written with it.

## Context

CLAUDE.md §6 requires one standardisation for P, U and TEST, and every row to carry its
`std_version`. For Buchwald–Hartwig that rule is not met today: `bh-mol-v1` is applied to the
literature positives, while the unlabeled space, the plate frame and the test set never go through
it (noted by Luka 2026-11-23). Before the BH model can be fitted, all four have to pass through the
same function, so the function has to accept what all four contain.

`bh-mol-v1` keeps whole, connected graphs and whole charges. A molecule written as a salt is two
fragments, so v1 cannot tell which fragment is the substrate and refuses the row with
`fragment_ambiguous`. The literature almost always writes the free base, but a stockroom writes what
was bought, and amines are bought as hydrochlorides.

Counted 2026-11-24 by two independent agents on
`/mnt/datasets/stockroom/inventory_resolved_smiles.csv`
(`scratch/u_space_counts_20261124/{claude,codex}/memo.md`, count C):

| | Claude | Codex |
|---|---|---|
| BH role rows in the stockroom | 1,316 | 1,323 |
| refused by `bh-mol-v1` | 104 (7.9 %) | 111 (8.4 %) |
| refusal reason | all `fragment_ambiguous` | all `fragment_ambiguous` |
| recovered by stripping the counter-ion and neutralising | 98 of 104 | 89 of 111 |

The two totals differ because the agents enumerate and deduplicate role rows differently; Codex
tried six definitions and reproduced none at exactly 104. The disagreement is in the counting rule,
not in the chemistry: both find the same population, nearly all of it hydrochloride salts, and both
find the unrecoverable remainder to be metal complexes. The refusals are concentrated in one role —
77 of Claude's 104 are amines, which is 13.7 % of the stockroom's amine rows.

The cost on the literature side is small. Across the BH rows of `reactions/5_classified`:

| | Claude | Codex |
|---|---|---|
| distinct BH substrate strings | 129,026 | 129,026 |
| canonical SMILES changes | 369 | 26 comparable-string changes |
| InChIKey changes | 19 | 25 |
| ordered pairs that merge | 15 of 207,755 | 12 of 215,003 |
| pairs that split | 0 | 0 |
| pairs that merge among the stage-7 candidates | 0 | not measured |

Codex recommended keeping v1 for the first plate and dropping the refused forms from the eligible
frame. Luka chose v2.

## Decision

1. **`bh-mol-v2` replaces `bh-mol-v1`** as the `std_version` of
   `configs/classes/buchwald_hartwig.yml`, and is applied to literature positives, the unlabeled
   space, the plate frame and the test set alike.
2. **What v2 adds to v1, and nothing more.** Strip a counter-ion fragment when it is on an
   explicit allowlist in the class YAML; deprotonate a formal +1 nitrogen that still carries a
   hydrogen; and **use the result only when exactly one fragment is left and it is electrically
   neutral**. Otherwise fall back to v1's answer: a single fragment is accepted as written, several
   fragments are refused as `fragment_ambiguous`.
   - The allowlist carries the spellings the data really uses. Hydrogen chloride appears as `Cl`,
     as `[H+].[Cl-]` and as a neutral `[Cl]`; an acid that an amine is sold as appears both
     neutral and as its anion, because a salt drawn with `[NH3+]` must write the anion.
   - Atom maps are ignored when matching the allowlist: stage 6 reads the product out of the
     mapped reaction, so the same chloride arrives as `[Cl-]` and as `[Cl-:90]`.
   - An allowlist entry RDKit cannot read stops the load. A typo would otherwise match nothing and
     silently refuse every salt it was meant to recover.
3. **The neutrality condition is what keeps v2 honest**, and it gives the property the whole record
   rests on: **v2 accepts everything v1 accepts, and everything it adds is a neutral molecule.**
   There is no largest-fragment fallback, no blanket neutralisation and no stripping of metal
   fragments. In particular:
   - a metal salt written as separate ions, `[Pd+2].[Cl-].[Cl-]`, is refused rather than reduced to
     a bare `[Pd+2]`; the same complex drawn as one connected graph is accepted, as v1 accepts it;
   - an alkali salt of an acid is refused, because stripping the cation would leave a carboxylate
     and give a second `key_stereo` to a substrate we also hold as the free acid. Alkali cations
     are therefore not on the allowlist at all;
   - a zwitterion and a permanent cation are returned exactly as written, because deprotonating
     them would not end in a neutral molecule.
   - **Known limit:** a quaternary ammonium salt, such as an aryl trimethylammonium electrophile,
     is refused. It is a real if uncommon BH substrate, v1 refused it too, and the stockroom count
     found none, so no branch was written for it.
   - **Known limit:** a hydrogen written as an explicit neighbour atom, as deuterium is, is not
     counted, so a per-deuterated ammonium stays protonated and falls back to v1.
4. **The refusal count is defined by the implementation, not by this record.** The code states how a
   role row is enumerated and deduplicated, the tests pin that definition, and the number is then
   re-derived and written into the stage report. Neither 104 nor 111 is adopted as a target.
5. **Before the switch is used anywhere:** re-run the InChIKey overlap report against every benchmark
   (stage 7a point 4), because a merge changes pair identity and therefore the overlap.

## Consequences

- The plate frame grows: Claude measures the strict BH frame going from 884 to 963 rows. That
  figure was measured before the neutrality condition of point 3 and before alkali cations left
  the allowlist, so the real gain is smaller; point 4 is why no number here is a target.
- 12 to 15 literature pairs merge. No pair splits, and no pair among the stage-7 candidates changes,
  so the positives are effectively untouched.
- Six or so stockroom molecules remain refused. They are metal complexes, not salts, and they are
  dropped from the eligible frame with the reason recorded, not silently.
- `src/platepu/standardise/bh.py` keeps one public standardiser; `bh_run.py` is retired as planned in
  `docs/design/rebuild.md`, Stage 6.

## Strongest objection

Codex's: a merge is a real change of identity, and switching the key of a substrate used for
training, for the unlabeled space and for leakage accounting at the same time means every one of
those has to be re-derived together. If any of them is re-derived at a different time from the
others, two tables will silently disagree about what a molecule is.

This is accepted because the measured migration is tiny, because point 5 forces the overlap report
to be re-run, and because the alternative — keeping v1 and dropping 8 % of the stockroom — loses a
whole stratum of the plate frame, namely the amine salts, which are the most commonly bought form.

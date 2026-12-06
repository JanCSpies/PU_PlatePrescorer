# 065 — The plate is a matrix, picked in one pass per starting bottle

- **Status:** Accepted, 2026-12-06, by Luka, with the third plate of item 6. The code exists and
  runs; **no plate is frozen**. The spy source is fixed (ADR 066: all of P). Jan has not seen this
  rule yet.
- **Supersedes:** — · **Superseded by:** —

## Context

Jan's fourth step: compare the hit rate of a model-picked plate with a random-picked one, both from
U. In the laboratory a 96-well plate is a full matrix, 8 role-A bottles × 12 role-B bottles, because
a row shares one stock solution and a column another (`docs/design/hatu-plate-condition-proposal.md`).
The best 96 pairs of a ranking are not a matrix, so a rule is needed that turns a ranking into one.

## What I counted first

Label-free, on the three rankings of our shelf that existed (`scratch/plate_20261206/plate_rules.py`
on Reaction; "rank" is a pair's percentile among the unlabeled pairs, 1 is best):

| rule | amide, HATU | BH, all | BH, Xantphos |
|---|---|---|---|
| the best 96 pairs (not a plate) | 96 acids × 3 amines | 68 × 3 | 56 × 42 |
| best 8 and best 12 by their mean score | 0.980, 1 known well | 0.806, 18 known | 0.910, 8 known |
| **one pass from every role-B bottle** | **0.9957, 0 known** | **0.9933, 0** | **0.9958, 0** |
| iterate to a fixed point from every bottle | 0.9957 | 0.9935 | 0.9961 |
| 1,000 random plates, mean (central 95 %) | 0.50 (0.33–0.66) | 0.50 (0.32–0.67) | 0.50 (0.31–0.68) |

A row-plus-column model explains 0.91 of the rank variance, so most of the ranking is "which
bottles", and a good matrix exists. Picking by mean score fails for a reason that has nothing to do
with chemistry: the bottles with the best means are the ones whose pairs are already reported, and
those wells are not ours to test.

What the model plates hold (`scratch/plate_20261206/look.py`):

| | model plate | random plate |
|---|---|---|
| amide, HATU: literature rows per acid / per amine (median) | 84 / 26 | 2 / 8 |
| amide, class width | 38 / 70 | 2 / 8 |
| BH, class width: per halide / per amine | 4 / 70 | 0 / 1 |
| BH, Xantphos | 16 / 12 | 0 / 1 |
| bottles never seen in P, of 20 (amide HATU) | 1 | 5 |

## Decision

1. **Shape and seed are config** (`configs/plate.yml`: `n_a: 8`, `n_b: 12`, `seed`). Another plate
   format is another value.
2. **Utility.** A pair's utility is its percentile rank among the unlabeled pairs. A known pair
   (in P, or reported for the class) has utility 0: it may sit on the plate, it buys nothing.
3. **One bottle per compound.** Selection is over the first stereo key of every flat key. Two
   stereoisomers get the same score, and a plate with both spends a row on one compound.
4. **The model plate.** For every role-B bottle in turn: take the 8 role-A bottles that rank best
   with it, then the 12 role-B bottles that rank best with those eight. Keep the matrix with the
   largest summed utility; among equals the first in key order. No iteration, no random start.
5. **The random plate.** 8 role-A and 12 role-B bottles drawn uniformly without replacement from
   the same bottles, with the config's seed. One draw. It does not depend on the model, so every
   model config of a class gets the same random plate.
6. **The popularity plate.** A third plate that uses no model. Every unlabeled pair gets the score
   (positive pairs of its role-A compound + 1) × (positive pairs of its role-B compound + 1),
   counted on flat keys in the positives of the model's width; the plate is then picked by item 4
   from that ranking. It is the plate counting alone would pick, and it answers the strongest
   objection below: if the model plate beats it, the model knows more than "popular bottles work".
   I first built the plainer rule, the 8 and 12 most used bottles. Counted on the six rankings it
   is not a usable control: 35 to 81 of its 96 wells are pairs already known, so only 15 to 61
   wells would be new experiments. The rule above has no known well on any of the six.
7. **Known wells stay and do not count.** In every arm a known well keeps its place, carries its
   reason and no score, and is left out of the hit rate.
8. **What is written:** `private/plates/<class>/<space>/<stem>.parquet`, one row per well for the
   three arms (`arm`, `well`, the keys, the two SMILES, `score`, `known_reason`, `std_version`,
   `licence`), and a report with the hashes of its inputs and of the table.

What the three plates hold after item 6 (`scratch/spy_sources_20261206/compare.py`, 2026-12-06;
positive pairs per bottle are medians, role A / role B; "model's rank" is the mean percentile the
model gives the plate's wells):

| ranking | model plate | popularity plate | random plate | model's rank of the popularity plate |
|---|---|---|---|---:|
| amide, class width | 35 / 61 | 124 / 238 | 2 / 5 | 0.853 |
| amide, HATU | 16 / 2 | 29 / 40 | 0 / 0 | 0.847 |
| BH, class width | 4 / 66 | 44 / 32 | 0 / 0 | 0.973 |
| BH, Xantphos | 2 / 0 | 11 / 5 | 0 / 0 | 0.956 |

The model and popularity plates share no well on five of the six rankings and two on BH Xantphos.
The popularity plate is also the smallest molecules: 7.6 and 6.2 heavy atoms per amide bottle
against 17.6 and 10.6 on the model plate.

## Alternatives considered

- **The 8 and 12 most used bottles as the popularity plate.** Rejected on the counts in item 6.

- **Best substrates by mean score.** Simplest; rejected on the counts above.
- **Iterating to a fixed point.** Gains at most 0.0003 in mean rank and adds a stopping rule.
- **The best pairs with a cap per substrate.** Leaves holes: not a matrix.
- **Many random plates.** Better statistics, but each is 96 reactions. One is what Jan described;
  the report says where the model plate sits among 1,000 random ones on the label-free rank.

## Consequences

- New code: `score/plate.py` (pure), `scripts/plate.py`, `configs/plate.yml`.
- The hit-rate comparison itself is not code yet: it needs the measured wells, which do not exist.

## Strongest objection

The table of what the plates hold. The model plate is made of the bottles the literature uses most:
a median of 84 literature rows per acid against 2 on the random plate. A higher hit rate on such a
plate would show that popular building blocks couple well, which a chemist knows without a model.
The random arm does not control for this; the popularity plate of item 6 does. What remains open
is the cost: three plates are 288 reactions per class, and the model itself rates the popularity
plate high (0.85 for amides, 0.97 for BH), so on BH the two plates may well hit equally often and
the experiment would then say the model adds little over counting. That is a result worth having,
but Jan should know it is a likely one before the wells are run.

## References

- ADR 062 item 8, ADR 063. Jan's message of 2026-12-05 (quoted in ADR 063).

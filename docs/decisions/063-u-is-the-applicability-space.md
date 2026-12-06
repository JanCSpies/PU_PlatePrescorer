# 063 — The unlabeled space is the applicability space, and a space is an input

- **Status:** Accepted, 2026-12-06 by Luka, for items 1 to 4 and 9. Items 5 to 8 were settled the same
  day while the code was rewritten, under his instruction to carry the refactor through; they are
  listed apart so that he can overrule any of them.
- **Supersedes:** ADR 008 item 4, ADR 015 (the sampler), ADR 017 (the gate), ADR 029 (the draw
  weights), ADR 047 items 1, 3, 8 and 9 and the last sentence of its item 2, ADR 051 items 1, 2 and 6,
  ADR 062 items 1 to 7, and the "only function" sentence of ADR 061 item 4.
  · **Superseded by:** —

Those records are Accepted and are not rewritten (CLAUDE.md §8). Each gets a `Superseded by:` pointer
and nothing else.

## Context

Until today the model was fitted against an unlabeled space built from literature molecules (ADR 047),
and our inventory was only scored. I asked Jan how he had pictured it. His answer, 2026-12-05:

> 1. we assemble/have P from literature data
> 2. we then assemble U as our applicability space. Aka the reaction we could potentially run or are
>    interested in. We do this by the cross product of all reactants from our inventory
> 3. we train a PU model on this. Can be a spy model but also other options may make sense
> 4. we evaluate the model by comparing the hit rate of a random picked substrate plate vs a model
>    picked substrate plate. So we pick from our Unlabeled space

That is simpler than what I had built, and it is the design the project was meant to have. Three
further things I decided the same day:

- Chemlex can stay as the amide test, but we have to be careful with its conditions.
- The sentence of ADR 047 item 2 that says Chemlex substrates are never supplied to the model as U is
  replaced: structures may be supplied, an outcome never.
- The method has to be robust, because other inventories and more reaction classes will be added.

## What I measured before the code was written

No benchmark outcome was read for any number here. Run on Reaction, on the tables of the 2026-12-05
re-run, `p_width: all`, with our inventory as the space.

**1. With U as the inventory grid, a spy drawn from all of P does not look like the pairs hidden in
U.** `scratch/jan_design_20261206/spy_source.py`, jobs 508342 and 508343:

| | amide | Buchwald–Hartwig |
|---|---:|---:|
| P pairs | 128,382 | 17,668 |
| U pairs (grid minus P) | 254,083 | 215,566 |
| P pairs that lie in the grid | 2,442 | 652 |
| mean heavy atoms of a pair: P / P in the grid / U | 35.6 / 20.1 / 23.3 | 34.9 / 18.2 / 21.5 |
| **spies from all of P**: rank-AUC of spies over U | 0.993 | 0.995 |
| … share of U called reliably negative | 98.5 % | 98.6 % |
| … share of the in-grid spies at or above the threshold | 29.7 % | 44.6 % |
| **spies from the grid only**: rank-AUC of spies over U | 0.772 | 0.816 |
| … share of U called reliably negative | 27.0 % | 31.8 % |

A literature pair and a shelf pair are told apart almost perfectly, so the threshold cut from literature
spies sits far above the grid. Nearly all of U becomes a reliable negative, and most known positives
made of shelf molecules would have been called negative as well. The final model is then, in effect,
P against the whole grid.

**2. The choice of spies decides the plate.** The same script, the top of the final ranking of U:

| final model fitted against | amide: top 96 is | BH: top 96 is |
|---|---|---|
| all of U (no spies) | 88 acids × 8 amines, 15.0 heavy atoms | 63 halides × 15 amines, 19.4 |
| reliable negatives, spies from all of P | 96 acids × 2 amines, 13.8 | 68 halides × 2 amines, 19.9 |
| reliable negatives, spies from the grid | 16 acids × 49 amines, 22.4 | 66 halides × 10 amines, 19.6 |

| top-96 pairs shared | amide | BH |
|---|---:|---:|
| spies from all of P against no spies | 56 | 64 |
| spies from all of P against spies from the grid | **0** | 42 |

Over the whole of U the three rankings agree (Spearman 0.91 to 0.97). At the top, where a plate is
picked, they do not. Inside U no score follows molecular size (Spearman −0.03 to −0.13).

**3. Chemlex as a space** (`scratch/jan_design_20261206/chemlex_space.py`, keys and the condition
column only): 260 acids × 180 amines = 46,800 grid pairs, of which 6,374 were measured. Of its 8,883
reactions, 6,312 ran with HATU, DIPEA and DMF and the rest with four other reagent sets. Six pairs of
the literature P lie in that grid (two at the HATU width) and none of them was measured. So there is
no pair leakage, and there are not enough in-grid positives to cut a threshold from.

## Decision

1. **U is the applicability space.** For a laboratory, U is every role-A substrate with every role-B
   substrate it has, minus the pairs already reported. The literature-built U, its sampler, its eight
   draws, its gate, the draw weights and the mean rank over draws are deleted.
2. **A space is an input.** A space is one table of substrates (`role`, `key_stereo`, `key_flat`,
   `smiles`, `std_version`, `licence`) at `private/spaces/<class>/<space>.parquet`. Stage F and stage S
   take its name on the command line. `scripts/library.py --space NAME` writes one from an inventory;
   `scripts/benchmark.py` writes one from a benchmark's structures. A second inventory or a new
   reaction class is a new table, not new code.
3. **One run does the stage**: `scripts/score.py CLASS ROOT --space NAME --config …` hides the spies,
   scores every row out of fold, cuts the threshold, fits P against the reliable negatives and writes
   one score per unlabeled pair, with the known pairs as rejected rows and one report.
4. **Chemlex is the rehearsal of the plate.** The same code and config rank Chemlex's own grid. Its
   structures enter the fit as U. Its outcomes are read once, by a separate step, under a rule written
   before the read (ADR 059 is revised for that before it happens). The rehearsal tests the procedure,
   not the model that ranks our shelf: that model has a different U.
5. **A pair anybody reported is not unlabeled.** A grid pair in this run's P leaves U as `pair_in_p`;
   a pair reported for the class but not in this run's P (another condition family, a low or missing
   yield) leaves as `pair_reported`. Matching is on flat keys. This is the only leakage rule and it is
   the same for every space. It also settles the narrow widths: a pair that worked with another
   reagent is not offered to the model as a negative for HATU.
6. **The spies are drawn from all of P**, 20 % of it, as before. Finding 1 says this threshold is
   nearly empty of meaning on our shelf, and finding 3 says the alternative cannot run on Chemlex. I
   keep the rule that runs on every space and I report the weakness in every run:
   `in_grid_spy_recall` and `reliable_negative_share`. `score.spy.pick_spies` is the one function that
   decides who the spies are.
7. **P is one row per flat pair in the fit.** The fingerprints do not see stereochemistry, so two
   stereoisomers of a pair in two folds would let a spy be scored by a model that saw its twin.
8. **Kept as they were**: the refusal of test substrates from our inventory (a well with a Chemlex
   substrate would be a measurement of the test side before the one read); out-of-fold scoring; the
   learner and its two written-out parameters; the stage F check of ADR 056. **Dropped**: the
   in-sample second scoring, the config keys that named a choice with one legal value (`model`,
   `learner`, `feature_block`, `spy_scoring`, `unlabeled`, `negatives`), and the hash columns that
   bound S2a to S2b; the report records the sha256 of the four input files instead.
9. **The test is the plate** (ADR 062 item 8, unchanged). Everything in the report is a diagnostic.

## Alternatives considered

- **Keep the literature U (ADR 047).** It protects the fit from learning what a shelf looks like, at
  the price of fitting against a space the model never ranks, and of about 10,000 lines. Jan's design
  is the one the paper describes, and I decided the plate is the judge.
- **Spies only from the pairs in the grid.** The threshold then sits inside the grid (27 % and 32 % of
  U), and the top of the amide ranking stops being two amines. It needs enough positives in the grid:
  our shelf has 2,442 and 652, Chemlex has 6. A method that changes its rule with the space cannot be
  rehearsed on Chemlex. **This is the open question I take to Jan**, with finding 2.
- **No spies at all**, P against all of U. It is the simplest model, and finding 1 says the spy step
  is close to it already. Kept out because the spy step is the method we set out to test.
- **Deduplicate the grid on flat keys.** Rejected: two stereoisomers on the shelf are two bottles, and
  a plate is made of bottles. They get the same score.

## Consequences

- 33 files and about 10,000 lines leave the repository. `src/platepu/score/` is four modules.
- The contrast the model is fitted on is now literature against shelf. ADR 047 measured that the two
  separate at 0.93 to 0.97; finding 1 confirms it at the level of pairs. The score inside the grid is
  what remains after that, and only the plate can say whether it is chemistry.
- ADR 062's controls D1 to D3 were written for a U of eight literature draws and for in-grid positives
  held out of the fit. They no longer describe the pipeline. Its item 8 stands.
- The P to U ratio changes from 1:10 to about 1:2 for amide and 1:12 for BH at class width.
- The stage holds P and the whole grid in memory, 32 kB a pair. Our grids need about 12 GB and 7 GB. A
  grid above a few million pairs will need U to be sampled for the fits; that is not built, because no
  space needs it yet.
- `scripts/counts/count_u_probes.py`, which ADR 011 and ADR 021 listed as publishable, is deleted with
  the space it probed. Its numbers stay in ADR 017 and the journal; rebuilding them means restoring it
  from commit `b56d7e6`.

## Strongest objection

Finding 2. A method whose plate changes completely with a choice nobody can check without outcomes is
not yet a method. With spies from all of P the amide top 96 is every acid paired with two amines, which
reads as "these two amines are in many papers", not as chemistry. I accept the objection. It is why the
plate has a random arm, why the report carries the in-grid recall, and why the spy source goes to Jan
before any plate is frozen.

## References

- Liu, B.; Lee, W. S.; Yu, P. S.; Li, X. Partially supervised classification of text documents.
  *ICML* 2002 (the spy technique).
- Elkan, C.; Noto, K. Learning classifiers from only positive and unlabeled data. *KDD* 2008 (P against
  all of U ranks correctly only when labelling is at random).
- Bekker, J.; Davis, J. Learning from positive and unlabeled data: a survey. *Mach. Learn.* 2020, 109,
  719 (what fails when it is not).
- Phillips, S. J. et al. Sample selection bias and presence-only distribution models. *Ecol. Appl.*
  2009, 19, 181 (the background should come from the space one predicts on).
- ADR 047, ADR 051, ADR 055, ADR 056, ADR 059, ADR 061, ADR 062.

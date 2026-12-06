# 062 — The size-only guard lost its surface: three label-free controls take its place

- **Status:** Accepted, 2026-12-05 by Luka, **before the Chemlex test side was read** and before any
  of these controls was fitted. He decided the point the drafts disagreed on: a control that fires
  does not change the design, because **the real test is the HTE plate** (item 8).
- **Supersedes:** ADR 047 item 9 in part — its surface (the ADR 046 validation sets), its margin
  (left open) and the automatic reading of its remedy. Everything else of ADR 047 stands verbatim.
  · **Superseded by:** 063 in part (items 1 to 7: the controls D1 to D3 were written for a U of
  eight literature draws, which no longer exists; item 8, the plate is the test, stands)

ADR 047 is Accepted and is not rewritten (CLAUDE.md §8). This record says what its item 9 means now
that the sets it named are gone.

## Context

ADR 047 item 9 is the only pre-registered condition in this project under which the design of the
unlabeled space U would change:

> A model fitted on heavy-atom count alone is reported beside every real model, on every validation
> set of ADR 046. If the real model does not beat it there, the model has learned the shape of the
> unlabeled space rather than chemistry […] The margin that counts as "beating it" is fixed in
> writing before the first validation read, not after.

and ADR 047 closes: *"If the real model fails to beat the size-only baseline of item 9, this record is
wrong and U moves to the plate frame."*

On 2026-12-05 that test became unexecutable, in four steps taken the same day, and no record noticed:

| what item 9 needs | what happened | record |
|---|---|---|
| "every validation set of ADR 046" | the validation layer has no dataset left | 055 |
| a stage that computes a metric against labels | `src/platepu/evaluate/` deleted | 054 |
| the fitted size-only arm (control G) | deleted with the model-arm comparison | 051 item 3, 054 |
| a second look to act on | Chemlex is read **once**, at the end, and nothing changes in response | 059, 061 |

`docs/design/modeling.md:1121` already admits it in writing — item 9 is *"retired 2026-12-05 with G,
so nothing guards this item now"* — but left the consequence open. A pre-registered condition that
quietly loses its test is worse than never having written one, so the replacement is decided here,
before the single Chemlex read, exactly as ADR 054 required for ADR 008 item 6.

**The replacement has to be label-free.** ADR 059 keeps a size-only ranking beside the primary
statistic at the Chemlex read, and that is right, but it is a report line and not a guard: the model
is frozen by then and ADR 061 item 1 forbids any decision informed by a number computed there. A
guard must be able to change the design, so it runs before that read and opens no outcome column.

**A second hole, found while writing this.** The pair shuffle was never built. It has been design
since 2026-10-23 (`modeling.md`, Stage U, verification item 4) and ADR 017 item 1 lists it among the
diagnostics that are *"reported and never pass/fail"*; `grep` over `src/` finds no permutation
anywhere, only `KFold(shuffle=True)` in `score/pu_fit.py:123`. The project has been claiming a
control it does not have. Item 4 below closes that.

## The label-free numbers this record is built on

| quantity | value | source |
|---|---:|---|
| amide grid, flat keys; P at width `all`; **H** (flat / stereo) | 483 × 501 = 241,983; 128,382; **2,442 / 1,811** | counted 2026-12-05, below |
| BH grid, flat keys; P at width `all`; **H** (flat / stereo) | 502 × 416 = 208,832; 17,668; **652 / 636** | same |
| substrates H covers (amide acid, amine / BH electrophile, amine) | 354, 315 / 159, 111 | same |
| most pairs of H under one substrate (same order) | 83, 109 / 28, 55 | same |
| median heavy atoms, **in H** against the rest of P (amide acid, amine) | 11 vs 22, 9 vs 19 | same |
| median heavy atoms, in H against the rest of P (BH electrophile, amine) | 9 vs 20, 9 vs 17 | same |
| median `n_reports` of a pair, **in H against the rest of P** | amide **2 vs 2**, BH **1 vs 2** | same |
| `first_year` present, in H / in the rest of P | amide 1,552 of 2,442 and 108,582 of 125,940; BH 312 of 652 and 16,312 of 17,016 | same |
| literature vs stock frames separate at | ROC-AUC 0.93–0.97 | ADR 047 finding 3 |
| **heavy-atom count alone separates them at** | **0.86–0.92** | ADR 047 finding 3 |
| median heavy atoms, literature → stock (acid, amine) | 22 → 12, 20 → 10 | ADR 047 finding 3 |
| effective sample size left, size-only weights / logistic weights | 9–21 % / 0.02–0.15 % | `scratch/u_space_counts_20261124/claude/memo.md:70`; ADR 047 finding 2 reports the range as 0.03–0.24 % and 0.02–6 % across two independent counts |
| Spearman, a pair's record count against its median yield (amide, 159,458 pairs) | +0.02 to +0.04 | ADR 047 finding 1 |
| top-96 agreement, two independent draws / two 8-draw means (amide, BH) | 48 %, 20 % / 69 %, 75 % | ADR 047 finding 4 |
| probe on one side's frequency / both sides' frequencies / both sides' sizes | 0.497 / 0.597 / 0.536 | ADR 017 |
| acids, amines in exactly one reported pair (class-wide) | 67.4 %, 67.3 % | ADR 013 |
| spy settings in force | `spy_fraction: 0.20`, `spy_recall: 0.95`, `spy_scoring: out_of_fold`, `n_folds: 5` | `configs/models/pu_spy_morgan_near.yml` |

Two numbers that are **not** used here, each for a reason:

- The 2026-11-10 pilot's 231 in-grid pairs on a 513 × 519 grid (ADR 035). Different P, different
  feature mask, and those pairs were removed from U, so the saved ranking answers a different
  question. It is the historical figure, not this record's surface.
- ADR 015's **1.11 %** is the chance that a *drawn* pair is already a known positive, i.e. before
  subtraction, and it exists to justify dropping rejected draws rather than topping them up. It is
  **not** a contamination floor of the retained U, and I had it wrong until an independent draft
  caught it. The latent-positive rate inside U after subtraction is unmeasured.

Every row above was counted **after** the 2026-12-05 re-run of stages 7a, the library, U and F
(cluster jobs 504016 to 504023), on today's P: 128,382 amide and 17,668 BH pairs at width `all`,
from 524,581 and 302,495 stage-6 rows, with 13,150 and 5,182 rows reached only through the retired
lane (ADR 058). Reproduce with

    PYTHONPATH=src .venv/bin/python scratch/adr062_counts_20261205/count_in_grid.py ROOT

The grid is counted in **flat** keys, the unit the model sees (ADR 013 item 2): 483 × 501, not the
495 × 519 rows of the library table, which are stereo. The superseded 2026-11-30 figures were
257,895 and 211,792 pairs with 2,922 and 756 in P; the amide grid shrank and H grew by a sixth,
because that count was taken before the metal-salt and anion rules and before the retired lane.

## Decision

### 1. The pairs are frozen before any fit

Per class I freeze P, the eligible inventory grid G, their intersection H (the in-grid positives),
the standardisation version, the features, the draw seeds and the folds. The unit is the ordered
pair of role-specific flat keys, as everywhere else (ADR 013 item 2).

H is removed from positive training, from spy selection, and from the frequency and provenance
counts. **H stays in the ranked grid and stays eligible for an ordinary unlabeled draw**, against the
sampler's default of subtracting every reported pair on flat keys (ADR 015 item 1), because an
unreported-but-reactive pair is what the deployed model actually faces. That costs one argument on
the stage U sampler and nothing else. Every grid row is scored by fits that did not see it.

### 2. The size-only twin is fitted, not sorted

Beside every real model I fit **the same pipeline** — same learner settings, spies, folds, draw
weights, eight draws, mean rank — on nothing but the two role-specific heavy-atom counts. Item 9's
0.86–0.92 stays as the number known in advance. Without this twin every control below measures
molecular size, which is the one thing ADR 047 finding 3 says the two frames differ in most.

### 3. D1 — in-grid positive recovery, the replacement for item 9's margin

Rank the whole grid under both arms and report, for H: median grid percentile, recall at 96, recall
in the top 1 %, with denominator |H| and midranks for ties.

**Written in advance, reported and not gated: the median over H of each pair's own (real percentile − size-only percentile) is at least
5 percentile points**, with an Owen pigeonhole bootstrap on flat keys (as ADR 059) excluding zero.
The comparison is **paired per pair**, not median against median, because the two arms rank the same
pairs and the paired difference is the quantity with the smaller variance.

The bootstrap has enough to resample for amide — 2,442 pairs over 354 acids and 315 amines, the
busiest substrate carrying 83 and 109 of them — and little for BH: 652 pairs over 159 electrophiles
and 111 amines, with one amine carrying 55, which is 8.4 % of H. The BH interval will be wide, and
that width is the result rather than a reason to widen the bar.

The two tail recalls are **reported and are not the gate**: a random top 96 holds
96 × 2,442 / 241,983 ≈ **0.97** in-grid positives in expectation for amide and
96 × 652 / 208,832 ≈ **0.30** for BH, so the tails are far too sparse to carry a decision.

**What makes this test easy, measured rather than asserted.** H is the small-molecule corner of P:
median 11 heavy atoms against 22 for the rest of P on the amide acid side, 9 against 19 on the amine
side, 9 against 20 and 9 against 17 for BH. That is the whole of it — and it is exactly the axis the
size-only twin of item 2 controls for, which is why the twin is not optional here.

**And one caveat I had to withdraw.** Two independent drafts of this record, and my own brief for
them, said H is also the *most published* corner of P. It is not: the median `n_reports` of a pair
in H is **2 against 2** for amide and **1 against 2** for BH, i.e. indistinguishable or lower. A
substrate in stock may well have more distinct partners in the literature — that is a different
quantity and it is not measured here — but these pairs are not more reported than the rest. The
claim is dropped rather than softened.

Nothing about *unpublished* positives follows from passing D1, however it goes.

### 4. D1b — does the spy threshold travel?

In each draw the S2a threshold is set from **off-grid** literature spies scored out of fold, then
applied to the grid rows those same fold models scored, on the S2a score scale. Report
`at-or-above / |H|` per draw for both arms.

**Written in advance, reported and not gated: the real arm's mean across the eight draws is at least 90 %**, five points below the
configured 95 % recall, the allowance being for the frame change and nothing else. Calibrating the
threshold on H itself is refused: at `spy_fraction: 0.20` that is `floor(|H| × 0.20)` spies — 46 on
the pilot's 231, about 584 on today's expected H — and a transfer test that sets its own cutoff tests
nothing. This is the step ADR 017 names as the one place a residual joint signal is not protected
against (`score/pu.py:50`).

### 5. D2 — the pair shuffle, finally implemented

Within each training fold, permute P's partners by swapping the amine ends of two edges, preserving
every substrate's exact partner count and rejecting duplicate edges, grid positives and collisions
with the fixed U draw. Freeze the seeds, report the share of edges changed, refit both stages.

**Precondition: at least 90 % of edges must change**, or the control is uninterpretable.
**Written in advance, reported and not gated: top-96 agreement between the real 8-draw mean rank and the shuffled one is below the
pipeline's own reproducibility**, 69 % amide and 75 % BH (ADR 047 finding 4). Agreement at or above
its own noise floor means the observed pairings contribute nothing and the model is a single-substrate
scorer. This is the only direct test of *why* U is frequency-matched at all, and it needs no
benchmark, no hold-out and no new column.

### 6. D3 — a provenance control

Per substrate, four columns with no fingerprint in them: inventory membership, heavy-atom percentile
within its role's inventory, distinct literature-record count, year of first appearance — all from
training-side occurrences only, with zero records and a missing year represented explicitly. Fit the
same learner on those alone and rank the same grid. All four exist already (`n_reports` and
`first_year` in `positives/build.py`, `n_heavy_atoms` and library membership in stage F), so this is
a join. CHORISO and Chemlex write `year = None`, so the year column's coverage is counted and
reported before it is used.

**Written in advance, reported and not gated: Spearman against the real ranking below 0.90 and top-96 Jaccard below 0.60** — 0.60 on two
sets of 96 is 72 shared wells. Both are reported whichever way they fall.

`first_year` is the weak column and the coverage says so: it is present for 1,552 of H's 2,442 amide
pairs and only **312 of its 652 BH pairs**, against 86 % and 96 % over the rest of P, because
CHORISO and Chemlex records carry no year. So D3 runs on three usable columns for BH wherever the
year is missing, and the control is reported with that coverage beside it rather than silently
imputed. The bars are deliberately
permissive: size alone separates the frames at 0.86–0.92, so a provenance vector that contains a size
percentile will correlate with any correct model by construction, and a strict bar would fire on a
model that is working. What this control can show is the strong case — that the recorded covariates
reproduce the shortlist at the resolution we act on. Precedent: Blevins & Quigley, where fingerprints
identify the author among 1,815 classes at 60 % top-5 under scaffold splitting.

### 7. Where they run, and what they may not touch

All four are scripts under `scripts/counts/` (ADR 011, ADR 021), reading the tables stages F, U and
S2 already write and writing one report each through `platepu.io`. They read the inventory grid,
which since ADR 047 item 2 and ADR 050 holds no Chemlex test substrate. **No benchmark outcome
column, and no statistic of one, enters any of them** (ADR 061 item 1). Their bars live in this
record and not in a YAML, because a number in a config can be edited after the result is seen and a
pre-registration cannot.

### 8. These are diagnostics, not gates. The test is the plate

**Luka's decision, 2026-12-05:** a control that fires does not change the design. The pre-registered
*decision* moves to the prospective HTE plate — model-picked against random, frozen before a well
runs — and nothing before it is allowed to stand in for that.

This follows ADR 017, whose title is the rule: *a probe is a diagnostic, not a gate.* The reason is
the same one ADR 017 gave for the joint probes, and it is stronger here. ADR 047's remedy was
conditioned on losing to a size-only baseline **on labelled data**. None of these four controls is
labelled, so none can show that a plate-frame U would do *better* — only that today's is not as good
as claimed. Acting on an unlabeled proxy would be choosing a design on a number that cannot rank the
designs. ADR 047 finding 1 makes the point concrete: the stockroom frame separates at 0.88–0.95 and
ZINC at 0.97–1.0, so a frame swap trades this shortcut for a worse one.

So, concretely:

- **Every one of D1, D1b, D2 and D3 is reported with its number beside the size-only twin's, whatever
  it says**, in the run report and in the paper. A control that fires is a published negative result
  (CLAUDE.md §8), not a stop.
- **The numbers in items 3 to 6 stay written here in advance** even though they gate nothing. Their
  job is now interpretive: they stop me explaining whatever comes out as the thing I expected. A
  number chosen after the result is not a number.
- **Nothing is relabelled or withheld automatically.** If D2 shows the model is a single-substrate
  scorer, that is in the paper beside the plate result, and the plate decides what the method is
  worth. If D1b shows the spy threshold does not transfer, the same.
- **ADR 047's closing condition is retired, not re-pointed at a proxy.** The prospective plate is
  what can move U to the plate frame, because it is the only labelled evidence that compares the two
  designs rather than doubting one of them. A future frame change still needs its own record and its
  own freeze (ADR 051).
- **Chemlex is never used to break a tie or choose a repair** (ADR 061 item 1).

**The risk I am taking, stated once.** With no gate, a broken design can reach a plate. Ninety-six
wells of a chemist's week are the cost of being wrong, and the controls run before the plate
precisely so that we see the warning first — we simply act on it with judgement instead of
automatically. The mitigation is that all four are reported before any substrate is weighed out, so
nothing is discovered afterwards.

## Alternatives considered

- **Restore a validation set and stage E so item 9 runs as written.** Rejected: ADR 055 removed those
  sets because their substrates do not move in the literature's chemical space, and stage E plus
  control G is code resurrected for one comparison — the cost ADR 059 already refused.
- **Run item 9 only at the Chemlex read.** Rejected: the model is frozen there and ADR 061 forbids
  acting on the number. ADR 059 item 3 already keeps it as a report line.
- **Declare item 9 void.** Rejected for the reason ADR 054 gave: a pre-registration cannot be quietly
  reinterpreted, and this one named the condition under which the project's central design choice
  would be wrong.
- **Keep a literature-built U with no guard at all.** The strongest published case for it is Phillips
  et al.: in presence-only modelling — formally our problem, a case-control design with contaminated
  controls — a background drawn from the same collecting group's own occurrences improved average
  performance for *every* method tested across 226 species, most where collecting bias was strongest.
  Rejected as a reason to skip the controls: that argument is about inheriting bias in the
  *marginals*, and nothing in it demonstrates shared collection bias at the **pair** level, which is
  the only thing our U claims to supply.
- **Assume the bias only costs calibration.** Fithian & Hastie show it enters as a biased intercept
  under a log link, which would leave the ranking intact — the best argument against bothering. But
  that holds for an observation probability that does not vary with the substrate, and ADR 047
  finding 1 found no support for Kato's invariance of order in our own data (+0.02 to +0.08).
- **Switch to importance-weighted PU AUC maximisation** (Kumagai et al., ICML 2025): a ranking
  objective, importance-weighted literature P, the target grid as unlabeled test data. This is the
  method that would be formally correct here, and I name it as that rather than pretend the choice
  was unconstrained. Rejected because its weights are degenerate on our data — 0.02–0.15 % effective
  sample size under structure weights, 9–21 % under size-only. Effective sample size diagnoses that
  estimation problem; it neither establishes nor refutes the conditional invariance the method needs.

## Consequences

- The project has a guard again, and it runs **before** the Chemlex read instead of after it, which
  item 9 could not do even when its sets existed.
- Four count scripts and one hold-out argument to the stage U sampler are the new code.
- BH gains its only quantitative guard. It has had no test set since ADR 055, so these are the only
  numbers between its model and the plate.
- `modeling.md` loses its "nothing guards this item now", and ADR 047 gains a `Superseded by:`
  pointer, both in the same commit as this record.
- Passing says nothing about unpublished positives, about the plate hit rate, or about feasibility
  under our assay. Chemistry and publication practice can covary in both directions: Gao et al. found
  real reactivity information in which substrates appear together in scope tables, which is also a
  demonstration that a good P-against-U score can be fitted from reporting patterns alone. So a good
  score does not by itself distinguish the two hypotheses, and a literature note on that paper is
  owed.
- A spy recall calibrated on published positives transfers to hidden positives only insofar as the
  published spies represent them. Publication that depends on the features violates SCAR, which is
  what the spy threshold assumes.

## References

- ADR 047 (items 2, 3, 8, 9 and its four findings), ADR 046 and 055 (the validation layer and its
  removal), ADR 054 (the pruning, stage E, control G), ADR 051 (the draw and the frame), ADR 059 (the
  pre-registered Chemlex read), ADR 061 (what "never read the test side" forbids), ADR 013, 015 and
  017 (the sampler and its probes), ADR 035 (the 2026-11-10 pilot), ADR 050 (the two libraries),
  ADR 011 and 021 (published count scripts).
- `docs/design/modeling.md`, "Stage U", "Stage U at full scale", "Stage S at full scale";
  `configs/models/pu_spy_morgan_near.yml`; `src/platepu/score/pu.py:50`;
  `src/platepu/positives/build.py`.
- Phillips, Dudík, Elith, Graham, Lehmann, Leathwick & Ferrier, *Ecol. Appl.* **2009**, *19*,
  181–197, doi:10.1890/07-2153.1 — the strongest published argument for a literature-built U.
- Fithian & Hastie, *Ann. Appl. Stat.* **2013**, *7*, 1917–1939, doi:10.1214/13-AOAS667 — the bias as
  a biased intercept; the best argument on the other side.
- Chen, Cruz, Schrodi *et al.*, *PLoS ONE* **2019**, *14*(8), e0220113, doi:10.1371/journal.pone.0220113
  — DUD-E: property-matched decoys still leave a ligand-only shortcut above AUC 0.9.
- Sundar & Colwell, *J. Chem. Inf. Model.* **2020**, *60*, 56–62, doi:10.1021/acs.jcim.9b00415 —
  debiasing can *reduce* accuracy on genuinely distant sets; matching must be capped.
- Sakai & Shimizu, AAAI **2019**, *33*, 4838–4845, doi:10.1609/aaai.v33i01.33014838 — positive-only
  covariate shift; the naive swap to the target unlabeled set is biased.
- Kumagai, Iwata, Takahashi & Fujiwara, "Positive-unlabeled AUC Maximization under Covariate Shift",
  ICML **2025**, PMLR *267* — the method whose precondition our effective-sample-size counts fail.
- Bekker & Davis, *Mach. Learn.* **2020**, *109*, 719–760, doi:10.1007/s10994-020-05877-5; Bekker,
  Robberechts & Davis, ECML PKDD **2019**, arXiv:1809.03207 — the spy threshold is a SCAR device.
- Kato, Teshima & Honda, ICLR **2019** — invariance of order, which ADR 047 finding 1 did not find.
- Gao, Raghavan, Shprints & Coley, *J. Am. Chem. Soc.* **2025**, *147*, 8959–8968, also
  arXiv:2402.16882 — publication bias and reactivity by contrastive learning; note owed.
- Blevins & Quigley, "Clever Hans in Chemistry", arXiv:2512.20924 — the precedent for D3.

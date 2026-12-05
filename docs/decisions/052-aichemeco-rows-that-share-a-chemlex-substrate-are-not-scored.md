# 052 — AIChemEco rows that share a Chemlex substrate are not scored

- **Status:** Accepted, 2026-11-30 by Luka, on ADR 046's stereo count (3 acids), before any stage S
  validation read at full scale; the flat counts below were made on 2026-12-01 and did not change it
- **Supersedes:** 049 in part: its rule, written for JACS.25 against JnJ25, now covers every validation set
  against its class's test · **Superseded by:** 055 (AIChemEco left the pipeline on 2026-12-05: 96 % of it is already in P)

## Context

ADR 049 flags the JACS.25 rows whose aryl halide or amine is a JnJ25 substrate (`shares_test_substrate`) and
leaves them out of scoring, because a choice made on the validation set could favour exactly the substrates the
test reads. AIChemEco, the amide validation set, had no such rule. The overlap was measured once for ADR 046
point 5 (3 of 66 acids, 0 of 70 amines, stereo keys), judged small, and the rows stayed scored. The review of
the stage S design (`scratch/stage_s_review_20261130/codex/review.md`, item 5) pointed out that the two classes
then follow different rules.

Counted independently by two agents on 2026-12-01 (`scratch/aichemeco_test_overlap_20261130/{claude,codex}/`),
from structure columns only (`key_*_flat`, `key_*_stereo`, `std_version`, plus AIChemEco's `in_class`, `scored`
and `condition`; no outcome column of either table). The two counts agree on every number:

| | count |
|---|---:|
| Chemlex distinct flat keys, acid / amine | 260 / 180 |
| AIChemEco scored acids that are Chemlex acids, flat (stereo) | 4 of 63 (3) |
| AIChemEco scored amines that are Chemlex amines, flat (stereo) | 1 of 65 (0) |
| cross-role matches | 0 |
| scored rows flagged | 1,518 of 42,845 |
| scored pairs flagged | 21 of 581 |
| conditions touched | 94 of 95 |
| after the cut: scored rows, pairs, acids, amines, conditions | 41,327, 560, 59, 64, 95 |

The flat comparison finds one acid and one amine more than the stereo one. The amine is 3-methylmorpholine,
which matches only after its stereocentre is dropped.

## Decision

1. **ADR 049's rule applies to every validation set against its class's test.** A validation row whose role-A
   or role-B substrate has the flat InChIKey of a test substrate of the same role is flagged
   `shares_test_substrate` and is not scored. It stays in the label table. For AIChemEco the test is Chemlex.
2. **The test keys are read as stage L reads them:** `io.benchmark_labels(root, test, class, "test")`, columns
   `key_a_flat`, `key_b_flat` and `std_version` only, with the same `std_version` as the validation set or a
   stop. The test set is named in the validation set's YAML (`test: chemlex`). JACS.25 keeps reading JnJ25 from
   the same pinned bytes, as ADR 049 built it.
3. **Every validation number carries the count of rows left out** (1,518 for AIChemEco, 436 for JACS.25).

## Consequences

- AIChemEco loses 3.5 % of its scored rows and 21 pairs. All 95 conditions keep scored rows. The scored set has
  59 acids and 64 amines.
- `scripts/benchmark.py` is re-run for AIChemEco. The stage F table needs no rebuild: it holds features for the
  old scored rows, a superset of the new ones, and the ADR 050 distance is set on the library, not on validation.
- The ADR 051 table quoting 581 pairs and 63 / 65 substrates describes the scored set before this cut.

## Strongest objection

Four acids and one amine are a small lever, and the cut touches 94 of 95 conditions. Kept, they would only be
reported. The rule is kept for the reason ADR 049 gives: it is easy to keep and hard to audit once broken, and one
rule for both classes is easier to state in the paper than two.

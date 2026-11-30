# 050 — The `morgan_near` distance is set per class, by the ADR 030 rule, on the library it scores

- **Status:** Accepted, 2026-11-30 by Luka
- **Supersedes:** ADR 030 in part: the value "amide coupling gets 6" and its single global `distance` in
  `configs/features.yml`. The rule of ADR 030 stands unchanged. · **Superseded by:** —

ADR 030 is Accepted and is not rewritten (CLAUDE.md §8).

## Context

ADR 030 chose the distance of `morgan_near` by a label-free rule: on the set the model will score,
take the smallest distance whose share of uniquely resolved pairs is within 5 points of the best. On
the October amide library (284,600 candidate pairs) that rule gave 6 (89.1 % against a best of 91.0 %).

Two things changed:
- **The amide library was rebuilt** from the group inventory export (2026-11-27): 495 acids × 521
  amines, 257,895 pairs. The 51 Chemlex test substrates are no longer in it.
- **BH got a library** (496 electrophiles × 427 amines, 211,792 pairs) and needs a distance of its own.

Two agents applied the rule to these libraries independently, and their counts agree to the pair
(`scratch/stage_f_counts_20261130/{claude,codex}/memo.md`). The table gives the share of uniquely
resolved candidate pairs:

| d | amide (257,895) | BH (211,792) |
|---|---:|---:|
| 3 | 67.5 % | 79.4 % |
| 4 | 81.9 % | **90.1 %** |
| 5 | **86.5 %** | 93.4 % |
| 6 | 88.7 % | 93.9 % |
| whole molecule | 90.6 % | 93.9 % |

The thresholds are amide 85.6 % and BH 88.9 %.

## Decision

1. **The distance is a per-class value**, read from `configs/features.yml` as a map from class name to
   bonds. A class with no entry stops stage F; there is no default.
2. **amide_coupling: 5, buchwald_hartwig: 4**, by the ADR 030 rule applied unchanged to the libraries
   above.
3. **The rule wins over the old number.** Amide clears its threshold at d = 5 by only 0.9 points.
   Keeping 6 would have kept the amide block comparable with the October measurements. Luka chose to
   apply the pre-agreed rule as written instead (2026-11-30).
4. **No outcome was read to choose these values.** The rule uses library structures only.

## Consequences

- The amide `morgan_near` block changes. Every stage S figure measured on the October block (d = 6)
  belongs to that block and is not comparable with a rebuild. The stage S rerun says so.
- `scripts/counts/reproduce_scores.py` and its test are removed (Luka, 2026-11-30). On 2026-11-07, at
  commit `ca2f6da`, they showed that the frozen October tables rebuild 10 of 10. That proof belongs
  to that commit. Today's F (named validation set, distance 5) cannot rebuild those tables, so the
  October state is checked by running the script at `ca2f6da`. A freeze of the new state gets its
  own check.
- When a library changes again, the rule is re-applied, and an ADR records the new value.
- Commands: `scratch/stage_f_counts_20261130/claude/count_distance.py` and
  `scratch/stage_f_counts_20261130/codex/` (see each memo for the rerun line).

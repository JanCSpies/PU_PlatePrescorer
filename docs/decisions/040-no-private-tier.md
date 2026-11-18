# 040 — No private tier: every source is free to use

Accepted 2026-11-17 by Luka. Supersedes ADR 039. Changes ADR 004 and ADR 009 as stated below.

## Context

ADR 039 freed the yield-bearing literature sources for use and publication, and kept Chemlex and the
group inventory restricted. On the same day Luka decided that nothing in this project needs to be
restricted: none of the sources needs a `private/` folder.

These sources are free to use:
- Pistachio;
- the SI-gma journals;
- USPTO, CHORISO and ORDerly;
- the group inventory;
- Chemlex, a public dataset.

## Decision

1. There is no private tier. Outputs of every source go to the normal output root. Nothing has to
   live under `private/`, and the licence guard no longer blocks Pistachio, inventory or Chemlex
   rows.
2. Every source may be used freely for training, validation, testing and the prospective plate.
3. One rule stays at publication, because it comes from Chemlex's own public licence (CC BY-NC-ND
   4.0, Zhong et al., Nat. Commun. 2025) and not from us. Tables derived from Chemlex (labels,
   splits) are published as the code that rebuilds them from the original file, not as files.
   Readers download Chemlex themselves, so nothing is withheld from them.
4. Unchanged rules:
   - Data files are never committed to git (CLAUDE.md §4). Published data goes to a data archive
     such as Zenodo.
   - The held-out test is read once and never tuned on.
   - Rows keep their `licence` label for provenance.

## Follow-up (one change with tests, data-guardian checked)

- CLAUDE.md §9: rewrite to this ADR.
- `io/tables.py`: `PRIVATE_SOURCES`, the `write_table` allow-list and `strictest_licence`;
  `io/paths.py`: the `private/` routing; `scripts/positives.py` and `scripts/map_missing.py`, which
  split by `PRIVATE_SOURCES`.
- `.claude/agents/data-guardian.md` and the pre-commit hook: drop the licence checks, keep the
  data-file and evaluation-set checks.
- Existing outputs under `private/` (Mac and Reaction) can stay where they are. New runs write to
  the normal root.

## Strongest objection

Pistachio and the journals were cleared verbally, with no written reference attached (ADR 039).
If that permission later turns out narrower, files already placed in a public archive cannot be
withdrawn. The risk only arises at publication, not now.

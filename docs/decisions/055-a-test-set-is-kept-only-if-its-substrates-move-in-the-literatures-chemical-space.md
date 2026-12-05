# 055 — A test set is kept only if its substrates move in the literature's chemical space

- **Status:** Accepted, 2026-12-05
- **Supersedes:** ADR 041 (the BH test set), ADR 046 (the validation layer), ADR 049 and ADR 052, each on the point that it names a dataset now removed. · **Superseded by:** —

ADRs 041, 046, 049 and 052 are Accepted and are not rewritten (CLAUDE.md §8). Their own lines `Superseded by:`
are not edited by this record; I do that by hand.

## Context

A test set is useful only if the substrates in it look like the ones the model is trained on. If they do not,
a score on it says how the model extrapolates, and that is not what the plate asks. My rule, in my words:

> Test sets stay only if their data move largely in the same chemical space as the literature set.

## Measurement

Nearest-neighbour Tanimoto similarity, Morgan radius 2, 2,048 bits, of each set's substrates against the
literature positives P. The control is 1,000 random P substrates measured against the rest of P: it shows what
"inside the space" looks like for P itself.

| set | share already in P (exact) | share with NN >= 0.6 | P-vs-P control |
|---|---:|---:|---:|
| Chemlex acid | 59.6 % | 0.862 | 0.745 |
| Chemlex amine | 26.7 % | 0.394 | 0.695 |
| JACS.25, JnJ25 | 6-12 % | 0.18-0.24 | not measured |
| AIChemEco | 96 % | not measured | not measured |
| the inventory | closest of all | not stated in the changelog | not measured |

Command: `scratch/chemspace_20261205/space.py`, submitted by `scratch/chemspace_20261205/run.sbatch` on the
cluster, job 503389. The inventory row is the changelog's wording; I have not re-read the figure.

Chemlex acids sit above the control. Chemlex amines sit below it (0.394 against 0.695). I judged the set as a
whole, not each side, and I note here that the amine side is the weaker of the two.

## Decision

1. **Chemlex stays** as the amide test set (`configs/benchmarks/chemlex.yml`, `split: test`), read once on a
   frozen model.
2. **JnJ25 and JACS.25 go.** Only 6-12 % of their substrates are already in P and few have a near neighbour
   there. They test extrapolation.
3. **AIChemEco goes.** 96 % of it is already in P. It measures nothing new.
4. **Buchwald-Hartwig now has no test set.** JnJ25 was its test set (ADR 041) and is gone. BH is validated
   prospectively, on a plate, and nowhere else. I cannot score a frozen BH model on held-out public data.
5. The adapters `ingest/bh_hte.py` and `ingest/aichemeco.py`, their configs, `benchmarks/split.py` and
   `scripts/benchmark_split.py` are deleted (ADR 054).

## Alternatives considered

- **Keep AIChemEco as a second amide read.** Rejected. With 96 % already in P, a good score would mostly show
  that the model remembers.
- **Drop Chemlex too.** Rejected. It is the one public set that sits in the space on the acid side, and it is
  the only held-out public read the amide class has left.

## Consequences

- **The price is the BH evidence.** Without a test set, a BH claim in the paper rests on one prospective plate.
  If that plate is small or noisy, BH has no second leg.
- **Earlier ADRs left without a dataset**, superseded on that point only:

| ADR | what it named | now |
|---|---|---|
| 041 | JnJ25 as the BH test set | no BH test set |
| 046 | one validation set per class | no validation layer; Chemlex is the one test |
| 049 | JACS.25 shares twelve aryl halides with JnJ25 | both sets gone |
| 052 | AIChemEco rows that share a Chemlex substrate are not scored | AIChemEco gone |

- ADR 008 item 6 (the Chemlex test statistic against B1 and B4) is still open, see ADR 054.
- Stage 7a refuses `--benchmark-labels` for BH, and reports no leakage count for it.

## References

- `scratch/chemspace_20261205/space.py`, `run.sbatch`; `scratch/prune_docs_20261205/CHANGELOG.md`.
- ADR 041, 046, 049, 052, 054.
- `docs/design/rebuild.md`, "Stage 7b — benchmark labels".

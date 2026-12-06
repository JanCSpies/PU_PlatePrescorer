# 061 — What "never read the test side" forbids

- **Status:** Accepted, 2026-12-05
- **Supersedes:** the wording of CLAUDE.md §11 ("Agents never read the Chemlex test side") and
  ADR 046's reading of it, by saying precisely what is forbidden. · **Superseded by:** 063 in part
  (the "only function" sentence of item 4: `scripts/benchmark.py` also writes the benchmark's
  structures as a space, and the stages after it read that table)

## Context

CLAUDE.md §11 ends: **"Agents never read the Chemlex test side (ADR 046)."** That sentence has been
the project's strongest rule, and on 2026-12-05 it stopped being decidable.

ADR 055 keeps a held-out test only where the benchmark's substrates **move in the literature's
chemical space**. Answering that question means measuring nearest-neighbour Tanimoto similarity
between the benchmark's substrates and P — that is, computing fingerprints of Chemlex substrate
**structures**. It cannot be answered without looking at them. So the rule as written forbids the
measurement that another accepted record requires, and data-guardian flagged exactly that the same
evening.

Two other live guards are in the same position, and always were:

- `scripts/library.py` refuses a bottle whose flat InChIKey is a test substrate, so a chemist cannot
  weigh out the held-out set (ADR 047 item 2). It must read the test substrates' keys.
- Stage 7a counts the overlap between P and the test set (CLAUDE.md §6, no leakage). It must read
  them too.

The rule was never meant to forbid these. What it is for is the thing that actually destroys a
held-out test: knowing, before the pre-registered read, **which reactions worked**.

## Decision

The rule is stated by what it protects.

### 1. Forbidden, by me and by every agent, until the single pre-registered read

- Any **outcome column** of a benchmark table: the yield, the measured label, the reaction status,
  the replicate counts behind them — anything from which "this well worked" can be recovered.
- Any **statistic** computed from such a column: a positive rate, a per-substrate success rate, a
  class balance, a correlation, an AUC, a plot.
- Any **decision** informed by one, which includes tuning a threshold, choosing a feature block, a
  distance, a sampler, a config or a baseline. ADR 030's label-free rule and ADR 018's label-free
  axes exist for this reason and are unchanged.

### 2. Permitted, and in two places required

- **Substrate identity and structure**: `key_stereo`, `key_flat`, the SMILES. Reading them is what
  makes the leakage count and the plate-frame refusal possible, and a leakage count is the opposite
  of leakage.
- **The split's own shape**: how many reactions and how many substrates each side has, which is
  provenance, not outcome.
- **Fingerprints and any label-free measurement over those structures**, which is what ADR 055's
  chemical-space rule needs.

### 3. "The test side" means the whole benchmark table, not one of its splits

Chemlex carries its own `both_unseen` column with a `test` value, and that is **not** the line this
record draws. Since ADR 055 the whole Chemlex table is our one held-out test set; its authors' split
was made for their own model, not ours. So an outcome column is an outcome column whichever row it
sits in, and a statistic over the rows Chemlex calls non-test is as forbidden as one over the rest.

The pre-registered statistic of ADR 059 is computed **once**, on that table, with its outcome
columns, at the end. Nothing before it forms a statistic from an outcome column, and nothing after it
is changed in response to what it says.

The first draft of this record said instead "nothing before it reads an outcome column", which
contradicted item 4 below; data-guardian blocked the commit over exactly that, and over a statistic
that was still being written. Both are settled here and in the code.

### 4. Where this is enforced

- `benchmarks/keys.py::role_keys` is the only function outside `scripts/benchmark.py` that opens a
  benchmark label table, and it names its columns: the two flat keys and `std_version`. Its
  docstring already says why.
- **`scripts/benchmark.py` is the one stage allowed to open the outcome columns**, because its whole
  job is to turn them into the label table: without it there is no test set to hold out. It is the
  single exception to item 1, and it is bounded — it writes the table, and its report counts rows,
  reactions and labels and **nothing about them**. No model reads its output except through
  `role_keys`.

  Two statistics of the labels were still being written when this record was drafted:
  `positive_share_outside_test` and a `positive_share` per condition for the top five conditions,
  both means of the `label` column over the rows Chemlex's own split calls non-test (added as a
  *fix* on 2026-10-22, when that split still looked like the line that mattered). Under item 3 they
  are test-side outcomes published early. **Both are deleted**, the printed console line no longer
  carries the share, and the `status` counter merges `all_zero` with `all_above_min` into
  `replicates_agree`, because the difference between those two is the direction of the outcome.
  Pinned by `tests/test_benchmark_script.py::test_labels_report_writes_no_statistic_of_the_labels`,
  which also asserts that no report key contains "share" or "positive".
- An agent's brief says which of the two lists above applies. An agent that needs a number from the
  test side's outcomes does not get the task.

### 5. The ADR 055 measurement was permitted

It read Chemlex substrate structures and computed Morgan fingerprints and nearest-neighbour
similarities against P. No outcome column was opened, no label was touched, and the decision it fed —
whether a benchmark's substrates are in P's chemical space — is label-free by construction. It is
recorded here as permitted rather than quietly left ambiguous.

## Alternatives considered

- **Keep the absolute wording and drop the ADR 055 measurement.** Rejected: then ADR 055's rule
  ("a test set stays only where its substrates move in the literature's space") has no way of being
  applied, and the choice of which benchmarks to keep becomes an assertion.
- **Keep the absolute wording and make an exception for me but not for agents.** Rejected as
  self-serving and unenforceable. The risk is in what is read, not in who reads it, and anything I
  may read I will end up telling an agent.
- **Seal the test side behind a password or a separate machine.** Rejected as theatre: the table has
  to be readable by the library stage on every run.

## Consequences

- CLAUDE.md §11's sentence is replaced by a pointer to this record, in the same commit as this file.
- The old positive shares are gone from the stage report, so any number quoted from a `labels.report.json`
  written before today cannot be reproduced. The one such number in the design docs is the validation
  side's 29.14 % in `docs/design/modeling.md`, which belongs to a validation layer that no longer
  exists (ADR 055) and is marked retired there.
- A data-guardian audit now has a decidable question — "was an outcome column opened?" — instead of
  one that two accepted ADRs answer differently.
- The leakage count and the `test_substrate` refusal are explicitly blessed rather than tolerated.
- If a future benchmark's licence forbids reading even its structures, the ADR 055 rule cannot be
  applied to it, and it does not become a test set. No such case today: Chemlex is the only one, and
  its CC BY-NC-ND licence permits reading (it forbids redistribution, which §9 handles).

## References

- ADR 046 (a validation layer per class, which the old wording came from), ADR 047 item 2 (test
  substrates are refused from the plate frame), ADR 055 (the chemical-space rule for keeping a test
  set), ADR 059 (the one pre-registered read), ADR 030 and ADR 018 (label-free choices).
- CLAUDE.md §6 (no leakage), §9 (the Chemlex licence), §11 (the agent table).

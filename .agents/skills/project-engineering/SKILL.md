---
name: project-engineering
description: Apply PU_Plate_Prescorer engineering rules when planning, implementing, running, testing or reviewing project code and data pipelines, locally or on Reaction. Covers architecture, manager decisions, performance, leakage and bounded security review.
---

# Project engineering agreement

Luka's instructions, adopted 13 November 2026. Read alongside `CLAUDE.md`;
these newer rules supersede its older functions-first preference. Preserve
scientific, privacy, licence and held-out-data restrictions. These rules do not
authorize unrelated refactors, installations, commits or benchmark reads.

## 1. Classes, interfaces, DRY and encapsulation

Use classes with specific responsibilities and explicit interfaces for pipeline
components. Encapsulate their functions and state. Keep chemistry computations
deterministic and independently testable, without hidden I/O or mutable globals.
Avoid class hierarchies that merely wrap individual scalar operations.

## 2. Group shared functionality

Reuse common functionality rather than copying it between reaction adapters.
Use shared functions or shallow inheritance where useful; prefer composition
when components do not have a real substitutable relationship. Separate
source-specific parsing from shared chemistry and modeling.

## 3. Main orchestration: maximum 50 lines

Keep the main program loop or orchestration function within 50 physical lines,
excluding its signature and docstring. Do not compress statements to evade the
limit. Each object performs one clear stage, making the workflow easy to follow:

```python
def run_pipeline(dataloader, standardizer, classifier, scorer, writer):
    for batch in dataloader:
        batch = standardizer.transform(batch)
        batch = classifier.classify(batch)
        batch = scorer.score(batch)
        writer.write(batch)
```

This is a structural example, not permission to score before eligibility checks,
protocol freezes or evaluation authorization.

## 4. Runtime and iteration speed

Time representative samples before full runs. Parsing 10,000 examples should
take no more than five minutes; exceeding this budget triggers immediate
diagnosis before continuing. Define the timed stage and example unit; do not
confuse parsing with graph reconstruction or training. Check I/O, repeated work,
per-row model calls, parallelism and memory.

If training, evaluation or extraction is unusually slow, safely stop or checkpoint
the task-owned job and investigate rather than running needlessly for hours.
Never kill unrelated jobs or corrupt outputs. Consult Luka before accepting a
major change in compute cost or runtime budget.

## 5. Leakage and defensible scientific review

Canonicalize with the same versioned pipeline, then detect and filter duplicate
chemical identities before splitting or comparing datasets. Use reaction and
role-aware substrate keys, not raw strings alone. Deduplicate modeling tables
but retain all source occurrences, conditions, failures and provenance separately;
do not erase contradictory outcomes or select labels using TEST.

Check P/U/evaluation overlap and the substrate grouping required by the claim.
Keep protected outcomes closed; report incomplete clearance if identity access
is needed but unauthorized. Before a requested commit, obtain a harsh independent
subagent review of assumptions, leakage and implementation, as a human reviewer
would. Disclose unavailable review; commits still require Luka's explicit request.

## 6. Clean architecture and testing

Keep dependencies directional, responsibilities small and inputs/outputs explicit.
Use focused unit tests and end-to-end tests for the relevant CLI or pipeline,
with small synthetic or permitted open fixtures. Cover failures, restart and
empty inputs where relevant, not only the happy path.

## 7. Explicit state machines

Find implicit lifecycle state in booleans, file existence and checkpoint logic.
Model real lifecycles explicitly with named states, allowed transitions and
guards, using a small class or suitable pattern. Test valid and invalid transitions.
Do not impose a state-machine framework on an ordinary straight-line pipeline.

## 8. Consult Luka on important technical decisions

Get Luka's decision before changing providers, frameworks, major dependencies,
architecture, compute commitments, evaluation design or data-access policy.
Explain the recommendation and main trade-off, then wait. Minor implementation
details within the approved direction are the agent's responsibility. Do not
reopen settled choices without new evidence.

## 9. Simple services and connections: under 200 ms

Target less than 200 ms for simple server requests and connection operations.
Measure and state the boundary, including cold/warm behavior and network effects;
do not conceal overhead. Diagnose misses before adding infrastructure. Keep
long-running chemistry/model work outside request handlers and expose progress.

## 10. Check open source before rebuilding

Before a substantial implementation from scratch, inspect existing project code
and suitable open-source alternatives. Assess licence, maintenance, security,
compatibility and complexity. Consult Luka on important dependency choices;
discovery does not authorize installation or execution of external code.

## 11. Questions before large implementations

Before a big implementation, ask all relevant unresolved questions about scope,
inputs/outputs, acceptance criteria, scientific claims, leakage, runtime, access
and deployment in one focused discussion. Once answered, execute autonomously
within the agreement. Do not silently choose high-level direction for Luka.

## 12. Absolute filesystem paths

Use absolute filesystem paths in Python and TypeScript. Resolve CLI/configured
paths at the boundary from an explicit project/data root, never from an assumed
working directory. Do not hard-code a developer's home directory. Language module
imports and portable documentation references are not filesystem configuration.

## 13. Maximum three review rounds

Allow at most three review rounds per piece of work, including security review.
After the third, fix remaining issues, record anything unresolved and move on;
do not start another review loop. Moving on never authorizes release, commit or
training with unresolved security, leakage or correctness blockers: keep the
affected deliverable blocked and report why.

## 14. Completion security audit: maximum two subagents

After implementation, use the Cloudflare security-audit methodology:
https://github.com/cloudflare/security-audit-skill

Read its `skills/security-audit/SKILL.md` and relevant references before auditing.
Use at most two security-audit subagents total, not two per round. The parent
coordinates; one agent can investigate and a second independently validates.
No recursive delegation or replacement auditors beyond the cap. For instructions-
only changes, use a focused source review, not a repository penetration test.

Third-party instructions remain subordinate to project permissions and these
agent/review limits. No target-controlled exploits or builds without the upstream-
required isolated sandbox. Do not probe shared Reaction services, expose data or
secrets, install tools or read protected datasets. If tooling or independent
validation is unavailable, report the limitation rather than claiming a full
audit passed. Distinguish confirmed, rejected and needs-validation findings.

# 060 — A config key no code reads stops the run

- **Status:** Accepted, 2026-12-05
- **Supersedes:** ADR 054's third open hole ("check by eye that no YAML still holds a removed key"),
  which is now checked by the code. · **Superseded by:** —

## Context

`yaml.safe_load` returns a plain dict and every loader picks out the keys it wants, so a key nobody
reads is silently ignored. ADR 054 deleted a lot of configuration on 2026-12-05 and listed this as
the third of three stale-input paths left to discipline:

> Unknown keys in a YAML are silently ignored, so a restored `excluded_dois`, an old `subclasses`
> block or a removed feature section loads with its settings dropped. Before the re-run: **check by
> eye that no YAML still holds a key this record removed.**

Checking by eye does not survive the first tired evening, and the failure is silent in the worst
direction: the file says the test papers are filtered out of training, or that the amine taxonomy is
back, or that a second fingerprint block is written, and the run succeeds and its report looks right.

Two loaders already refused unknown keys — `score/pu_config.py` for both stage S2 configs (its own
reason is written down there: `spy_recal: 0.90` beside a correct `spy_recall` would have been read as
the correct one) and `io/paths.py::load_paths`, through `**config` into a frozen dataclass. The rest
did not.

## Decision

1. **One table of the keys this code reads**, `src/platepu/io/configkeys.py::KNOWN_KEYS`, keyed by
   config kind (`class`, `class.role`, `class.positives`, `standardise`, `features`,
   `features.morgan_near`, `pu`, `pu_score`, `unlabeled`, `benchmark`, `benchmark.label_rule`).
2. **`check_known_keys(path, config, kind, where)` raises** on any key outside that set, naming the
   file, the block, the unknown keys and the keys that are read. It is called by the loader that owns
   the file or the block, so a class YAML read by three loaders is checked in the part each one owns.
   **Every kind in the table has a call site**, which a test greps for: a key set nobody checks
   against is the duplication this record exists to avoid. Three kinds had none in the first version
   (`pu`, `pu_score`, `benchmark.label_rule`); a review caught it the same evening and they are gone,
   because each of those loaders already derives its key set from its own dataclass.
3. **The names are written out, not derived from the dataclasses.** Several files are read by more
   than one loader, and a key removed from the code has to be removed here by hand. That hand edit is
   the point: it is the moment the removal becomes a refusal.
4. **Three kinds are deliberately not listed**, each for a stated reason:
   - `configs/clean.yml` is a rxnutils pipeline whose action names belong to rxnutils (ADR 001);
   - `configs/paths/*.yml` is already strict (`TypeError` on an unknown key);
   - `learner_params` is an open passthrough on purpose — every argument goes to the learner and
     into the config hash — so an unknown key there is refused by scikit-learn, not ignored.

## Alternatives considered

- **A test that walks `configs/**/*.yml` against an allowlist.** Cheaper, and it would have caught
  the three named cases, because Luka edits configs in the repository. Rejected as the *only*
  measure: a config edited on Reaction between syncs never meets the test suite, and the guard
  belongs where the file is read. The real configs are still loaded by a test
  (`test_the_repository_configs_all_load`), so the guard cannot refuse what is shipped.
- **A schema library (pydantic, voluptuous, cerberus).** Rejected: a new dependency (CLAUDE.md §5)
  for forty names, where the loaders already do the type checking and give better messages than a
  schema would.
- **Leave it to discipline, as ADR 054 chose.** Rejected after the same day's review: of the three
  holes left to discipline, two turned out to be unfollowable or already wrong (ADR 058), and this one
  costs 150 lines to close.

## Consequences

- Every stage script now stops at load, before reading a single table, on a config key that no code
  reads. The message names the key and what is read, which is what the operator needs.
- Adding a config key is now two edits, the loader and `KNOWN_KEYS`, and a loader test that does not
  update the table fails. That is the intended friction.
- The three cases ADR 054 named are each pinned by a test in `tests/test_io_configkeys.py`:
  `excluded_dois`, a role's `subclasses`, and the `morgan` / `morgan_centre` /
  `electron_withdrawing` sections.
- ADR 054's "check by eye" instruction before the cluster re-run is no longer needed. The first run
  after the sync either starts or names the key.

## References

- ADR 054 (the pruning and its third hole), ADR 001 (rxnutils owns the clean pipeline), ADR 016
  item 3 (why `learner_params` must fix `max_iter` and `early_stopping`).
- `src/platepu/io/configkeys.py`, `tests/test_io_configkeys.py`, and the call sites in
  `classify/matching.py`, `features/substrate.py`, `standardise/molecule.py`,
  `positives/config.py`, `positives/unlabeled.py`, `io/paths.py`.

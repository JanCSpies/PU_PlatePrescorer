# 032 — What a frozen read records, and what it cannot claim

- **Status:** Accepted, 2026-11-06, written with the code it describes; no freeze has been run yet
- **Supersedes:** — · **Superseded by:** —

## Context

Before anyone writes to the data roots again, I want a record of exactly what is on disk. Until now the
only evidence of what a read used has been a report beside each table and my memory of the order things
were run in, and the journal entry on the stage S2 read shows how little that holds. Two different
questions were hiding in the word "same":

1. **Are these still the same files?** Asked of everything, including a held-out test split.
2. **Did a rebuild reproduce this table?** Asked of a table a stage is allowed to read.

The first has a byte answer. The second does not: a table written twice can differ in every byte while
saying the same thing, through chunking, list layout, dictionary encoding or the metadata pandas stamps
on it. A byte hash would call that a difference, and a person would learn to ignore it.

## Decision

### 1. A freeze records files by bytes, and nothing else

`scripts/counts/freeze_manifest.py` takes one or more roots and an output path, and writes one JSON
document: for each root every file's path relative to the root, its size and the SHA-256 of its bytes,
with the root's totals; the grand totals; the git commit, from the same helper `write_report` uses; and
a UTC time. It prints counts, total bytes and the document's own SHA-256, and nothing about any file.

**Why Parquet is never parsed.** The tree holds the Chemlex test split, which nobody may read. Hashing
its bytes tells me whether the file moved and tells me nothing of what it says; opening its rows, even
to count them, is a read. So `file_manifest` opens every file the same way, as a stream of bytes, and
its module imports no table reader. A test hands it a file named `.parquet` that is not Parquet, with
every reader replaced by one that fails.

**Nothing is excluded.** Not `.DS_Store` either. A Finder file that moved is one named, harmless line in
a later comparison, while a skip list is a place where something could hide.

**It fails rather than skips.** A symlink, an unreadable file or folder, something that is neither file
nor folder, and a file that changes while it is hashed all stop the run and leave no document. `os.walk`
and `Path.rglob` would have passed over an unreadable folder in silence.

### 2. It refuses to run in a state it could not describe

Before hashing anything, so a refused run leaves no partial work: a tree without a clean commit, overlapping roots
(a file counted twice falsifies the total), an output that exists, an output in a missing folder, and an
output inside a root. The last is tested by file identity, so a symlink, `..` and a case-insensitive
file system do not get past it, and `root_2` is not mistaken for a folder inside `root`.

There is no `--allow-dirty`. The tests choose the commit by replacing `git_commit` in the script's
module, which a person at a terminal cannot do. An option would turn the refusal into a suggestion.

### 3. A rebuild is compared by content digest, never on the test side

`table_digest(table, sort_by)` answers the second question. It is a separate tool because it does the
one thing the manifest must not: it reads every row. **It therefore never runs on the Chemlex test side
or on HiTEA.** For those the byte hash is all there is, and that is enough, since nothing rebuilds them.

| | byte hash (`file_manifest`) | content digest (`table_digest`) |
|---|---|---|
| question | are these the same files? | did a rebuild reproduce this table? |
| opens rows | never | every row |
| may run on the test side | yes | no |
| same after re-writing an unchanged table | not necessarily | yes |

The digest is one SHA-256 over: a format tag, the row count, then for each column in name order its name,
its logical class, its validity and its values, with rows in the order the key gives.

- **The same across** row order, column order, chunking, metadata, nullability and layout within a class:
  fixed or variable lists, `string` or `large_string`, dictionary or plain, integer or float width.
  Layout is what the `morgan_near` rebuild of 2026-11-03 changed, so a digest that moved on it would have
  been no help at all. A width counts as layout because a value that fits both is one value; float32 and
  float64 `0.1` are different numbers, and they do differ.
- **Different for** any value, null position, column name or class (bool, integer, float, string, binary,
  null, or a list of these).
- **Boundaries.** Every piece fed to the hash follows its own length, so `["ab", "c"]` and `["a", "bc"]`
  differ at every level, and no value can slide across a column boundary.
- **Null against NaN: different.** Null says no value was computed, NaN that one was computed and is
  undefined. A model that starts returning one where it returned the other has changed.
- **-0.0 against 0.0: different,** although `==` calls them equal. Other bits mean another path through
  the arithmetic. A false alarm can be looked at; a hidden difference cannot.
- **All NaNs count as one.** This is the only collision made on purpose: payload bits vary by library
  and say nothing to anyone reading the table.
- **Bytes under a null do not count.** Arrow lets them be anything, so nulls are filled before hashing.

**The key must be proved.** The digest stands on a row order, so `sort_by` has to identify every row, and
a repeat raises rather than leaving the order to chance. A key column may not hold a null, which
identifies nothing, nor have a type without exact identity: `0.0` and `-0.0` sort as equal yet group
apart, and NaN is not equal to itself.

**Other types are refused by name:** timestamp, decimal, struct, map and list view. I found none named
in the stage code, and refusing costs one clear error if that changes. List view has a further reason:
pyarrow 25 casts `list_view` to `large_list` with wrong values and no error, which I saw on
`[[1], [2]]` becoming `[[1], []]`.

### 4. What a freeze cannot claim

A freeze says *these bytes were here at this time*. It does not say *these bytes fed that read*.

Each file is checked only while it is hashed, so two files written during a walk could be recorded in
states that never coexisted. The order therefore is: make the roots read-only first, then write the
manifest. Only then is *at this time* true of the whole tree.

The known case: `derived/private/features/amide_coupling/substrates.parquet` was rebuilt on 2026-11-03,
after the six score tables of 2026-11-02, and those were not rewritten (journal, the entry on the
corrected interval). So the feature table a freeze hashes today is not the file that fed the read, and
**a freeze cannot claim to hold every input of that read.** The old file is gone. By code reading the
change is the stored type only, and that remains a reading of the code rather than a measurement. Had a
digest of the old table been recorded, this would be one comparison; it cannot be done after the fact.

I record this here, in words, because the manifest itself will not show it. It holds no modification
times: I kept to path, size and hash, and a time survives no copy. Whether to add them is an open
question for the first real freeze.

### 5. The commit hook stops what `.gitignore` only discourages

`.gitignore` stops an accident and `git add -f` walks past it. `scripts/hooks/pre-commit` judges what is
about to be committed, with the standard library alone: data, images, logs, notebooks, model files, and
anything in `private/`, `scratch/` or a cache folder, at any depth and in any case, also behind compression suffixes (`.csv.gz.zst`). A tar archive and an unnamed run output such as `result.bin` get through; the hook lists kinds of file and cannot know every name.
The one exception mirrors `!tests/data/*.parquet` exactly: one level, at the top of the repository.
Anything under `tests/data/` over 100,000 bytes is refused, measured on the staged blob and not on the
working copy. A removed file is not judged, since taking data out must not be blocked by the rule that
says it should not be there.

Beyond the list in CLAUDE.md §4 I added `.xlsx` and `.xls`, because the raw Chemlex file is a workbook,
and PDFs, which `.gitignore` already covers.

## Consequences

- **The hook does nothing until installed**, once per clone, by hand: `git config core.hooksPath scripts/hooks`.
  This has not been done yet.
- **No freeze has been run.** Everything above has been checked on synthetic trees and tables only.
- The document names files under `private/` and hashes them, without holding a row. It is a run output
  and stays outside the repository. The hook does not block `*.json`, so this rests on the rule and on
  the next freeze refusing the tree such a file would dirty.
- `platepu.io` is now a package (`tables`, `paths`, `report`, `manifest`, `digest`). Every name it offered stays
  importable from `platepu.io`. One helper was renamed, `_git_commit` to `git_commit`, because a script
  now uses it.
- A pinned literal in `tests/test_table_digest.py` fails if the format moves, whether by my hand or a
  pyarrow upgrade. The format tag changes with it, so an old digest cannot pass for a real mismatch.

Command:

    uv run python scripts/counts/freeze_manifest.py ROOT [ROOT ...] OUTPUT

## Alternatives rejected

- **Compare rebuilds by file hash.** One tool instead of two, and a false alarm on every re-write.
- **Read Parquet footers in the manifest, for row counts.** A footer is cheap but it is still opening the
  test split, and "only the metadata" is how a rule starts to erode.
- **A per-row hash, combined by sum or XOR, needing no key.** It would accept duplicate rows, and hashing
  each row in Python builds ten million objects. Sorting by a proved key and hashing whole columns
  took 8 to 13 seconds on 10,000,000 synthetic rows here (`table_digest`, six columns, peak 6.4 GB,
  including the table itself and a shuffled copy; measured once with a throwaway script).
- **Skip `.DS_Store`, and record that it was skipped.** More code to protect against a harmless line.
- **Treat all integer widths as different classes.** A rebuild through pandas may change a width and no
  value. That is layout, and the requirement here is about what the table says.

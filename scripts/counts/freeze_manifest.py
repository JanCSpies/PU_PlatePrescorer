"""Record exactly what lies under the data roots, before anyone writes to them again (ADR 032).

Writes one JSON document: every file of every root by path, size and the SHA-256 of its bytes, with
the totals, the git commit and a UTC time. It hashes bytes and never parses a table, so it may walk a
tree holding a held-out test split. It prints counts, total bytes and the document's own hash, and
nothing about any file. The document holds file names, so like every run output it stays outside the
repository.

It refuses, before hashing anything: a tree without a clean commit, roots that overlap, an output that
exists, an output in a missing folder, and an output inside a root. No option turns a refusal off. The
tests choose the commit by replacing ``git_commit`` in this module; a person at a terminal cannot.

Usage:
    uv run python scripts/counts/freeze_manifest.py ROOT [ROOT ...] OUTPUT
"""

import argparse
import json
from collections.abc import Sequence
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from platepu.io import file_manifest, git_commit, sha256


def _lies_within(folder: Path, root: Path) -> bool:
    """Is this existing folder ``root`` or below it, by file identity rather than by spelling?

    ``samefile`` sees through a symlink, ``..`` and a case-insensitive file system; comparing strings
    sees through none of them, and ``root_2`` would pass for a folder inside ``root``.
    """
    resolved = folder.resolve()
    return any(ancestor.samefile(root) for ancestor in (resolved, *resolved.parents))


def _refuse_bad_roots(roots: Sequence[Path]) -> None:
    """A root that is no folder, or two that overlap: a file counted twice falsifies the total."""
    for root in roots:
        if not root.is_dir():
            raise SystemExit(f"not a folder: {root}")
    for index, root in enumerate(roots):
        for other in roots[index + 1 :]:
            if _lies_within(root, other) or _lies_within(other, root):
                raise SystemExit(f"roots overlap: {root} and {other}")


def _refuse_bad_output(roots: Sequence[Path], output: Path) -> None:
    """An output that exists, has nowhere to go, or would be part of what it describes."""
    if output.exists() or output.is_symlink():
        raise SystemExit(f"the output exists and is not overwritten: {output}")
    if not output.parent.is_dir():
        raise SystemExit(f"the output's folder does not exist: {output.parent}")
    for root in roots:
        if _lies_within(output.parent, root):
            raise SystemExit(f"the output is inside a root it would describe: {output}")


def _root_document(root: Path) -> dict[str, Any]:
    """One root's entries and totals."""
    entries = file_manifest(root)
    return {
        "root": str(root.resolve()),
        "n_files": len(entries),
        "total_bytes": sum(entry.size for entry in entries),
        "entries": [asdict(entry) for entry in entries],
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Refuse or hash, then write the document once and print what it adds up to."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("roots", type=Path, nargs="+", help="folders to record")
    parser.add_argument("output", type=Path, help="the JSON document; must not exist")
    args = parser.parse_args(argv)
    roots = [root.expanduser() for root in args.roots]
    output = args.output.expanduser()

    commit = git_commit()
    if commit is None or commit.endswith("-dirty"):
        raise SystemExit(f"a freeze needs a clean git commit; this tree has: {commit}")
    _refuse_bad_roots(roots)
    _refuse_bad_output(roots, output)
    documents = [_root_document(root) for root in roots]
    n_files = sum(document["n_files"] for document in documents)
    total_bytes = sum(document["total_bytes"] for document in documents)
    frozen = {
        "git_commit": commit,
        "written_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "n_files": n_files,
        "total_bytes": total_bytes,
        "roots": documents,
    }
    # ASCII escapes keep a file name that is not valid UTF-8 writable. "x": the check above is out of
    # date once hashing has run; only the open itself can refuse without a race.
    with output.open("x", encoding="utf-8") as stream:
        stream.write(json.dumps(frozen, indent=2, ensure_ascii=True) + "\n")
    for index, document in enumerate(documents):
        print(
            f"root {index}: {document['n_files']:,} files, {document['total_bytes']:,} bytes"
        )
    print(f"total: {n_files:,} files, {total_bytes:,} bytes")
    print(f"manifest sha256: {sha256(output)}")


if __name__ == "__main__":
    main()

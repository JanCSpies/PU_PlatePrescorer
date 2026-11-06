"""Are these still the same files? A folder's files by their bytes (ADR 032).

It looks only at bytes and imports no table reader, because the tree holds a held-out test split whose
rows nobody may read.
"""

import hashlib
import os
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class FileEntry:
    """One file under a root: path relative to it, bytes read, and the SHA-256 of those bytes."""

    path: str
    size: int
    sha256: str


def file_manifest(root: Path) -> list[FileEntry]:
    """Every file under ``root``, sorted by path, hashed in a stream and never parsed.

    Nothing is excluded, not even ``.DS_Store``: a Finder file that moved is one named, harmless line
    in a comparison, while a skip list is a place where something could hide.

    Raises:
        ValueError: a symlink, ``root`` included, since its target lies outside what was asked about
            and could count a file twice; anything neither file nor folder; a file that changed
            while it was hashed.
        OSError: something cannot be read, or ``root`` is missing. ``os.walk`` and ``Path.rglob``
            pass over an unreadable folder in silence; ``os.scandir`` does not.
    """
    if root.is_symlink():
        raise ValueError(f"the root is a symlink: {root}")
    entries = [_file_entry(path, root) for path in _files_under(root)]
    return sorted(entries, key=lambda entry: entry.path)


def _files_under(folder: Path) -> Iterator[Path]:
    """Every regular file below ``folder``; anything else stops the walk."""
    with os.scandir(folder) as children:
        for child in children:
            if child.is_symlink():
                raise ValueError(f"symlink in a frozen tree: {child.path}")
            if child.is_dir(follow_symlinks=False):
                yield from _files_under(Path(child.path))
            elif child.is_file(follow_symlinks=False):
                yield Path(child.path)
            else:
                raise ValueError(f"neither file nor folder: {child.path}")


def _file_entry(path: Path, root: Path) -> FileEntry:
    """Hash one file, refusing a result that describes no state the file was ever in."""
    with path.open("rb") as stream:
        before = os.fstat(stream.fileno())
        digest = hashlib.file_digest(stream, "sha256")
        after = os.fstat(stream.fileno())
        size = stream.tell()
    if (
        not before.st_size == size == after.st_size
        or before.st_mtime_ns != after.st_mtime_ns
    ):
        raise ValueError(f"changed while it was being hashed: {path}")
    return FileEntry(path.relative_to(root).as_posix(), size, digest.hexdigest())

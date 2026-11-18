"""Everything that touches a file: stage tables, paths, reports and the freeze manifest.

The lowest layer of the package (CLAUDE.md §5): it imports no pipeline stage. Callers import from
``platepu.io``; the modules below are how the code is cut, not a second public address.
"""

from platepu.io.digest import table_digest
from platepu.io.manifest import FileEntry, file_manifest
from platepu.io.paths import Paths, load_paths, source_dir
from platepu.io.report import PACKAGES, git_commit, sha256, write_report
from platepu.io.tables import (
    LICENCE_PRECEDENCE,
    OPEN_LICENCE,
    PRIVATE_SOURCES,
    REJECTED_SCHEMA,
    read_table,
    strictest_licence,
    write_parts,
    write_table,
)

__all__ = [
    "LICENCE_PRECEDENCE",
    "OPEN_LICENCE",
    "PACKAGES",
    "PRIVATE_SOURCES",
    "REJECTED_SCHEMA",
    "FileEntry",
    "Paths",
    "file_manifest",
    "git_commit",
    "load_paths",
    "read_table",
    "sha256",
    "source_dir",
    "strictest_licence",
    "table_digest",
    "write_parts",
    "write_report",
    "write_table",
]

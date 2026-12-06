"""Everything that touches a file: stage tables, paths, reports and the freeze manifest.

The lowest layer of the package (CLAUDE.md §5): it imports no pipeline stage. Callers import from
``platepu.io``; the modules below are how the code is cut, not a second public address.
"""

from platepu.io.configkeys import KNOWN_KEYS, check_known_keys
from platepu.io.digest import table_digest
from platepu.io.manifest import FileEntry, file_manifest
from platepu.io.parts import (
    PART_GLOB,
    common_configs,
    discard_unfinished,
    file_identity,
    one_writer,
    rejected_path,
    report_path,
    same_hashes,
)
from platepu.io.paths import (
    Paths,
    benchmark_labels,
    class_test_benchmarks,
    load_paths,
    source_dir,
    space_path,
)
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
    "KNOWN_KEYS",
    "LICENCE_PRECEDENCE",
    "OPEN_LICENCE",
    "PACKAGES",
    "PART_GLOB",
    "PRIVATE_SOURCES",
    "REJECTED_SCHEMA",
    "FileEntry",
    "Paths",
    "benchmark_labels",
    "check_known_keys",
    "class_test_benchmarks",
    "common_configs",
    "discard_unfinished",
    "file_identity",
    "file_manifest",
    "git_commit",
    "load_paths",
    "one_writer",
    "read_table",
    "rejected_path",
    "report_path",
    "same_hashes",
    "sha256",
    "source_dir",
    "space_path",
    "strictest_licence",
    "table_digest",
    "write_parts",
    "write_report",
    "write_table",
]

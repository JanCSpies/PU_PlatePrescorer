"""Everything that touches a file: stage tables, paths, reports and the freeze manifest.

The lowest layer of the package (CLAUDE.md §5): it imports no pipeline stage. Callers import from
``platepu.io``; the modules below are how the code is cut, not a second public address.
"""

from platepu.io.configkeys import KNOWN_KEYS, check_known_keys
from platepu.io.digest import table_digest
from platepu.io.manifest import FileEntry, file_manifest
from platepu.io.parts import (
    PART_GLOB,
    checked_parts,
    common_configs,
    discard_unfinished,
    file_identity,
    input_state,
    one_writer,
    rejected_path,
    report_path,
    same_hashes,
    sum_counts,
)
from platepu.io.paths import (
    Paths,
    benchmark_labels,
    class_test_benchmarks,
    evaluation_path,
    features_path,
    load_paths,
    plates_path,
    positives_path,
    reported_path,
    scores_path,
    source_dir,
    space_path,
)
from platepu.io.report import (
    PACKAGES,
    check_same_inputs,
    git_commit,
    sha256,
    vouched_report,
    write_report,
)
from platepu.io.tables import (
    LICENCE_PRECEDENCE,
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
    "PACKAGES",
    "PART_GLOB",
    "PRIVATE_SOURCES",
    "REJECTED_SCHEMA",
    "FileEntry",
    "Paths",
    "benchmark_labels",
    "check_known_keys",
    "check_same_inputs",
    "checked_parts",
    "class_test_benchmarks",
    "common_configs",
    "discard_unfinished",
    "evaluation_path",
    "features_path",
    "file_identity",
    "file_manifest",
    "git_commit",
    "input_state",
    "load_paths",
    "one_writer",
    "plates_path",
    "positives_path",
    "read_table",
    "rejected_path",
    "report_path",
    "reported_path",
    "same_hashes",
    "scores_path",
    "sha256",
    "source_dir",
    "space_path",
    "strictest_licence",
    "sum_counts",
    "table_digest",
    "vouched_report",
    "write_parts",
    "write_report",
    "write_table",
]

"""Where a machine keeps its outputs: the paths file, one source's stage tables, a benchmark's labels."""

import re
from dataclasses import dataclass
from pathlib import Path

import yaml

from platepu.io.tables import PRIVATE_SOURCES


@dataclass(frozen=True)
class Paths:
    """Machine-specific paths from ``configs/paths/<machine>.yml``.

    Attributes:
        root: Output root for stage tables and mapping caches.
        rxnmapper_python: Interpreter of the separate RXNMapper environment (ADR 002).
        mapper_batch_size: Reactions per RXNMapper call.
    """

    root: Path
    rxnmapper_python: Path
    mapper_batch_size: int


def load_paths(path: Path) -> Paths:
    """Read a paths file; ``~`` is expanded. A missing key raises KeyError, an unknown one TypeError."""
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    return Paths(
        root=Path(config.pop("root")).expanduser(),
        rxnmapper_python=Path(config.pop("rxnmapper_python")).expanduser(),
        **config,
    )


def source_dir(root: Path, source: str) -> Path:
    """Folder for one source's stage tables; a private source goes under ``<root>/private/``."""
    return root / "private" / source if source in PRIVATE_SOURCES else root / source


def benchmark_labels(root: Path, benchmark: str, class_name: str, split: str) -> Path:
    """The label table of ``benchmark``, once its YAML says ``class_name`` and ``split``.

    The set is named rather than given as a path, so a test set cannot be passed where a validation
    set is meant: ``configs/benchmarks/<benchmark>.yml`` (relative to the working folder, as every
    stage script reads ``configs/``) must agree on both.

    Raises:
        ValueError: The name is not a plain benchmark name (a path could point the YAML check and
            the table at two different sets), or the benchmark belongs to another class or is not
            a ``split`` set.
    """
    if not re.fullmatch(r"[a-z0-9_]+", benchmark):
        raise ValueError(f"not a benchmark name: {benchmark!r}")
    config = yaml.safe_load(
        Path(f"configs/benchmarks/{benchmark}.yml").read_text(encoding="utf-8")
    )
    if config["class"] != class_name or config.get("split") != split:
        raise ValueError(
            f"{benchmark} is a {config.get('split')!r} set of {config['class']}, "
            f"not the {split} set of {class_name}"
        )
    return root / "private" / "benchmarks" / benchmark / "labels.parquet"

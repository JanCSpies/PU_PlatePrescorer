"""Where a machine keeps its outputs: the paths file, and the folder of one source's stage tables."""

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

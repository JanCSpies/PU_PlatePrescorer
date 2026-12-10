"""Where a machine keeps its outputs: the paths file, a source's stage tables, a space and its results."""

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
        rxnmapper_python: Interpreter of the separate RXNMapper environment.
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


def space_path(root: Path, class_name: str, space: str) -> Path:
    """The substrate table of the space ``space`` for one class.

    A space lists substrates a laboratory can use. Reading and writing stages share this path
    rule for every inventory and reaction class.

    Raises:
        ValueError: ``space`` is not a plain name. A path could point two stages at two tables.
    """
    return (
        root / "private" / "spaces" / class_name / f"{_plain(space, 'space')}.parquet"
    )


def _plain(name: str, what: str) -> str:
    """``name``, once it is a plain name and not a path that could point two stages apart."""
    if not re.fullmatch(r"[a-z0-9_]+", name):
        raise ValueError(
            f"not a {what} name: {name!r}; use lower-case letters, digits and underscores"
        )
    return name


def positives_path(root: Path, class_name: str) -> Path:
    """Stage 7a's positives of one class; ``reported_path`` is the table written beside it."""
    return root / "positives" / class_name / "positives.parquet"


def reported_path(root: Path, class_name: str) -> Path:
    """Every pair anybody reported for the class, positive or not (stage 7a)."""
    return root / "positives" / class_name / "reported.parquet"


def features_path(root: Path, class_name: str, space: str) -> Path:
    """The stage F table of one space."""
    name = _plain(space, "space")
    return root / "private" / "features" / class_name / f"{name}.parquet"


def scores_path(root: Path, class_name: str, space: str, stem: str) -> Path:
    """The stage S table of one space under the model config ``<stem>.yml``."""
    folder = root / "private" / "scores" / class_name / _plain(space, "space")
    return folder / f"{_plain(stem, 'model config')}.parquet"


def plates_path(root: Path, class_name: str, space: str, stem: str) -> Path:
    """The plates picked from the stage S table of the same space and model config."""
    folder = root / "private" / "plates" / class_name / _plain(space, "space")
    return folder / f"{_plain(stem, 'model config')}.parquet"


def plate_results_path(root: Path, class_name: str, space: str, stem: str) -> Path:
    """The read of one frozen plate's measured wells: a report, no table of rows."""
    folder = root / "private" / "plate_results" / class_name / _plain(space, "space")
    return folder / f"{_plain(stem, 'model config')}.report.json"

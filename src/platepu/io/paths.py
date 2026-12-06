"""Where a machine keeps its outputs: the paths file, a source's stage tables, a benchmark's labels, a space."""

import re
from dataclasses import dataclass
from pathlib import Path

import yaml

from platepu.io.configkeys import check_known_keys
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


BENCHMARK_CONFIGS = Path("configs/benchmarks")
# The one split a benchmark config may declare. Any other word is refused rather than read as "not
# the test set": `split: Test` would otherwise make a class look as if it had no test set, and two
# stages act on that answer (``class_test_benchmarks``). The validation layer left on 2026-12-05.
SPLITS = frozenset({"test"})


def class_test_benchmarks(class_name: str) -> list[str]:
    """Names of the test benchmarks of one class, read from ``configs/benchmarks/``.

    The one place that answers "does this class have a test set", so the answer cannot differ
    between the stage that refuses those substrates from the plate frame (``scripts/library.py``)
    and the stage that counts the overlap with them (``scripts/positives.py``). It is read from the
    configs and never from the operator's word: making ``--test`` merely optional let an amide run
    without it put Chemlex test substrates into the frame with no rejection and no error, which
    data-guardian blocked on 2026-12-05 (ADR 047 item 2, CLAUDE.md §6).

    It refuses every answer it cannot derive, because an empty list means "this class has no test
    set" and two stages act on that: a renamed folder, a mistyped ``split: Test`` or a config
    without a ``split`` key would otherwise read as a checked answer. An independent review found
    that hole on 2026-12-05, the same day the function was written.

    Since 2026-12-05 the amide class has one test benchmark (Chemlex) and Buchwald-Hartwig has none:
    JnJ25 left the pipeline because its substrates do not move in the same chemical space as the
    literature positives (ADR 055).

    Raises:
        ValueError: ``configs/benchmarks/`` is missing or holds no YAML, so there is nothing to
            derive the answer from; or a config declares a ``split`` outside ``SPLITS``.
        KeyError: a benchmark config has no ``class`` or no ``split`` key, either of which would
            make the answer silently wrong for every class.
    """
    stray = sorted(BENCHMARK_CONFIGS.glob("*.yaml"))
    if stray:
        # `.yml` everywhere else in configs/, so a `.yaml` file would be read by nothing and its
        # benchmark would look as if it did not exist (data-guardian advisory, 2026-12-05).
        raise ValueError(
            f"{stray} end in .yaml; every config in this project ends in .yml, so these are read "
            "by nothing and their benchmarks would look as if they were not declared"
        )
    paths = sorted(BENCHMARK_CONFIGS.glob("*.yml"))
    if not paths:
        raise ValueError(
            f"no benchmark config under {BENCHMARK_CONFIGS.resolve()}: the answer to "
            f"'does {class_name} have a test set' cannot be derived, and an empty one would read "
            "as 'checked, none found'"
        )
    found = []
    for path in paths:
        config = yaml.safe_load(path.read_text(encoding="utf-8"))
        check_known_keys(path, config, "benchmark")
        if config["split"] not in SPLITS:
            raise ValueError(
                f"{path}: split is {config['split']!r}, not one of {sorted(SPLITS)}; a word the "
                "configs do not use would read as 'not the test set' and leave a class looking as "
                "if it had none"
            )
        declared = Path(f"configs/classes/{config['class']}.yml")
        if not declared.exists():
            # A misspelled class never matches any class, so every class reads as "no test set".
            raise ValueError(
                f"{path}: class is {config['class']!r}, but there is no class config at {declared}"
            )
        if config["class"] == class_name and config["split"] == "test":
            found.append(str(config["name"]))
    return found


def benchmark_labels(root: Path, benchmark: str, class_name: str) -> Path:
    """The label table of ``benchmark``, once its YAML says it is the test set of ``class_name``.

    The set is named rather than given as a path, so no other table can be passed in its place:
    ``configs/benchmarks/<benchmark>.yml`` (relative to the working folder, as every stage script
    reads ``configs/``) must agree.

    Raises:
        ValueError: The name is not a plain benchmark name (a path could point the YAML check and
            the table at two different sets), or the benchmark is not the test set of the class.
    """
    if not re.fullmatch(r"[a-z0-9_]+", benchmark):
        raise ValueError(f"not a benchmark name: {benchmark!r}")
    config_path = Path(f"configs/benchmarks/{benchmark}.yml")
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    check_known_keys(config_path, config, "benchmark")
    if config["class"] != class_name or config.get("split") != "test":
        raise ValueError(
            f"{benchmark} is a {config.get('split')!r} set of {config['class']}, "
            f"not the test set of {class_name}"
        )
    return root / "private" / "benchmarks" / benchmark / "labels.parquet"


def space_path(root: Path, class_name: str, space: str) -> Path:
    """The substrate table of the space ``space`` for one class (docs/design/modeling.md, "A space").

    A space is the list of substrates a laboratory can reach: an inventory, or the substrates of
    an HTE data set. Every space lives under one rule, so a new inventory or a new reaction class
    needs no code here. The one place that turns a space name into a path: the stages that write
    a space and the stages that read one cannot disagree.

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


def evaluation_path(root: Path, benchmark: str, stem: str) -> Path:
    """The panel of the one read of a benchmark under one model config (ADR 064)."""
    folder = root / "private" / "evaluation" / _plain(benchmark, "benchmark")
    return folder / f"{_plain(stem, 'model config')}.parquet"

"""Binding a stage S2 table to the exact input files it was made from (ADR 051 item 2).

S2a cuts reliable negatives from P, F and one U draw; S2b fits on them. If any of the three files
changed in between -- a rebuilt P, a stage F at another distance, another draw -- S2b would fit new
inputs against old negatives and nothing would say so. S2a therefore stamps the sha256 of the three
files' bytes on its rows, and S2b and the mean-rank step refuse a table whose stamps differ.
"""

from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import yaml

from platepu.io import sha256

HASH_COLUMNS = ("positives_sha256", "features_sha256", "unlabeled_sha256")


def unlabeled_draw_path(root: Path, name: str, stem: str, draw: int) -> Path:
    """Where stage U wrote draw ``draw`` of the unlabeled table ``stem`` (modeling.md, item 3)."""
    return root / "unlabeled" / name / stem / f"draw-{draw}.parquet"


def unlabeled_draws(stem: str) -> int:
    """How many draws the stage U table ``stem`` has: ``draws`` in ``configs/models/<stem>.yml``.

    Read from the stage U config, the one place the number lives, so S1 and S2c cannot disagree.

    Raises:
        ValueError: the config is missing, naming its path, or ``draws`` is not a whole number of
            at least 1.
    """
    path = Path(f"configs/models/{stem}.yml")
    if not path.exists():
        raise ValueError(f"no stage U config for {stem!r} at {path}")
    draws = yaml.safe_load(path.read_text(encoding="utf-8")).get("draws")
    if isinstance(draws, bool) or not isinstance(draws, int) or draws < 1:
        raise ValueError(
            f"{path}: draws must be a whole number of at least 1, not {draws!r}"
        )
    return draws


def input_hashes(positives: Path, features: Path, unlabeled: Path) -> dict[str, str]:
    """The sha256 of the P, F and U-draw files, under the column names the tables carry."""
    paths = (positives, features, unlabeled)
    for path in paths:
        if not path.exists():
            raise ValueError(f"an input of the run is missing: no file at {path}")
    return {
        column: sha256(path) for column, path in zip(HASH_COLUMNS, paths, strict=True)
    }


def check_bound(
    table: pd.DataFrame, hashes: dict[str, str], draw: int, what: str
) -> None:
    """Refuse ``table`` unless it was made from exactly these files and this draw.

    Raises:
        ValueError: a hash column holds more than one value or another file's hash, or ``draw``
            is not exactly this draw; the message names the column and ``what`` was checked.
    """
    for column in HASH_COLUMNS:
        found = sorted(set(table[column]))
        if found != [hashes[column]]:
            raise ValueError(
                f"{what}: {column} is {found}, but the file read now hashes to "
                f"{hashes[column]!r}; it was made from other inputs, re-run stage S2a"
            )
    draws = sorted(set(table["draw"]))
    if draws != [draw]:
        raise ValueError(f"{what}: draw is {draws}, not [{draw}]")


@dataclass(frozen=True)
class Draw:
    """One U draw of one class under ``root``: every path a stage S2 run reads or writes.

    One record so that S2a, which writes the negatives, and S2b, which reads them, cannot spell
    the layout two ways (modeling.md, "Stage S at full scale", items 3 and 14).
    """

    root: Path
    name: str
    draw: int

    def __post_init__(self) -> None:
        """A draw is a stage U file index, 0 or more."""
        if self.draw < 0:
            raise ValueError(f"draw must be 0 or more, not {self.draw}")

    @property
    def positives(self) -> Path:
        """The class's positives table."""
        return self.root / "positives" / self.name / "positives.parquet"

    @property
    def features(self) -> Path:
        """The stage F substrate table."""
        return self.root / "private" / "features" / self.name / "substrates.parquet"

    def unlabeled(self, stem: str) -> Path:
        """This draw of the stage U table ``stem``."""
        return unlabeled_draw_path(self.root, self.name, stem, self.draw)

    def negatives(self, stem: str) -> Path:
        """The S2a negatives of config ``stem`` for this draw."""
        return (
            self.root / "pu" / self.name / stem / f"draw-{self.draw}.negatives.parquet"
        )

    def scores(self, stem: str) -> Path:
        """The S2b scores of config ``stem`` for this draw."""
        name = f"draw-{self.draw}.parquet"
        return self.root / "private" / "scores" / self.name / stem / name

    def stamp(self, unlabeled_stem: str) -> dict[str, int | str]:
        """The draw and the sha256 of the P, F and U-draw files, as the rows carry them.

        Raises:
            ValueError: the U draw file is missing, naming its path.
        """
        unlabeled = self.unlabeled(unlabeled_stem)
        if not unlabeled.exists():
            raise ValueError(
                f"draw {self.draw} of {unlabeled_stem!r} is missing: no file at {unlabeled}"
            )
        return {
            "draw": self.draw,
            **input_hashes(self.positives, self.features, unlabeled),
        }

    def verify(self, stamp: dict[str, int | str], unlabeled_stem: str) -> None:
        """Refuse a run whose inputs changed between the stamp and the end of its reads.

        The stamp is taken before the tables are read and checked again after, so the hashes on
        the rows are those of the bytes the run actually read.

        Raises:
            ValueError: a file's hash differs from the stamp, naming the column.
        """
        now = self.stamp(unlabeled_stem)
        changed = [column for column in HASH_COLUMNS if now[column] != stamp[column]]
        if changed:
            raise ValueError(f"{changed}: changed while the run read it; run it again")

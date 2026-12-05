"""Binding a stage S2 table to the exact input files it was made from (ADR 051 item 2).

S2a cuts reliable negatives from P, F and one U draw; S2b fits on them. If any of the three files
changed in between -- a rebuilt P, a stage F at another distance, another draw -- S2b would fit new
inputs against old negatives and nothing would say so. S2a therefore stamps the sha256 of the three
files' bytes on its rows, and S2b and the mean-rank step refuse a table whose stamps differ.

The stamps bind the run to the bytes it read, which is not the same as the bytes being the right
ones. ``check_feature_table`` closes that: it refuses a stage F table this code did not write,
before either sub-step reads a row of it. Agreed with Luka on 2026-12-05, after the pruning of
stage F left a schema a column check could no longer tell apart from the old one.
"""

import json
from dataclasses import asdict, dataclass
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

from platepu.features.substrate import TABLE_COLUMNS, FeatureConfig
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


def check_feature_table(path: Path, config: FeatureConfig) -> None:
    """Refuse a stage F table that today's stage F would not have written.

    Three faults, each of which a run would otherwise carry silently into ``features_sha256``:

    1. **Another schema.** The scoring steps read the columns they need by name, so a table from
       before a schema change passes a subset check with its extra columns intact. The set must be
       exactly ``TABLE_COLUMNS``; both the missing and the unexpected names are reported, because
       they mean different things -- a stage F that is too old against one that is too new.
    2. **Another fingerprint width.** The column is a fixed-size list, so the width is in the
       schema and is compared with ``near_bits`` without reading a row.
    3. **Other feature settings.** Neither the radius nor the distance leaves a trace in the table:
       a stage F run at radius 3 or at another distance writes the same eleven columns and the same
       2,048-wide list, with different numbers in it. That is the one fault no amount of column
       checking can see. Stage F therefore records the whole ``FeatureConfig`` as ``features`` in
       the report beside the table, and this compares the **whole block**, field by field, with the
       config the run itself read -- so a field added to ``FeatureConfig`` later is covered without
       touching this function. A report that is missing, unreadable, or without that block is a
       fault of the same kind: it is the only record of what the fingerprints mean. The check was
       the distance alone until an independent review on 2026-12-05 pointed out that a changed
       radius slipped through it.

    Args:
        path: The stage F table (``Draw.features``).
        config: ``configs/features.yml`` for this class, as the run reads it.

    Raises:
        ValueError: the file is missing; its columns are not exactly today's; the fingerprint is
            not a fixed-size list of ``near_bits``; the report beside it is missing, unreadable or
            records other feature settings. Every message names the path and ends in the stage to
            re-run.
    """
    if not path.exists():
        raise ValueError(f"the feature table is missing: no file at {path}")
    schema = pq.read_schema(path)
    missing = [name for name in TABLE_COLUMNS if name not in schema.names]
    unexpected = [name for name in schema.names if name not in TABLE_COLUMNS]
    if missing or unexpected:
        raise ValueError(
            f"{path} is not a stage F table of this code: missing column(s) {missing}, "
            f"unexpected column(s) {unexpected}; re-run stage F"
        )
    field = schema.field("morgan_near").type
    width = field.list_size if pa.types.is_fixed_size_list(field) else None
    if width != config.near_bits:
        raise ValueError(
            f"{path} holds a morgan_near of width {width}, not the configured "
            f"{config.near_bits}; re-run stage F"
        )
    report_path = path.with_suffix(".report.json")
    if not report_path.exists():
        raise ValueError(
            f"the stage F report is missing at {report_path}, and it is the only record of the "
            "feature settings the table was built at; re-run stage F"
        )
    try:
        report = json.loads(report_path.read_text(encoding="utf-8"))
        written = report["features"]
    except (json.JSONDecodeError, TypeError, KeyError) as error:
        # The promise of this function is one message per fault, each ending in the stage to re-run.
        # A half-written or hand-edited report would otherwise surface as a JSONDecodeError or an
        # AttributeError from `report["..."]` on a list, neither of which names stage F.
        raise ValueError(
            f"{report_path} does not record the feature settings ({error}); re-run stage F"
        ) from error
    wanted = asdict(config)
    if written != wanted:
        raise ValueError(
            f"{path} was built with the feature settings {written!r}, not the configured "
            f"{wanted!r}; re-run stage F"
        )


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

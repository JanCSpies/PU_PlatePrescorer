"""Tests for scripts/score.py::check_feature_table, the guard on the stage F table (ADR 056, ADR 063).

Written 2026-12-06 before the code and moved on the same day, after an independent review, to the
contract in which the guard takes one mapping ``wanted`` (class, space, feature settings, the hashes
of the positives and of the space, the hash of the class config) and the report beside the table must
hold each key with an equal value. The tables are two invented substrate rows of today's schema; the
hashes are made-up 64-character strings. Since the second audit (2026-12-06) the report must also
vouch for the table's bytes (``table_sha256``); ``write_report_beside`` adds it.
"""

import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from score import check_feature_table

from platepu.features.substrate import TABLE_COLUMNS, FeatureConfig
from platepu.io import sha256

FEATURES = FeatureConfig(near_radius=2, near_bits=2048, near_distance=5)
WANTED: dict[str, Any] = {
    "class": "amide_coupling",
    "space": "library",
    "features": asdict(FEATURES),
    "inputs_sha256": {"positives": "a" * 64, "space": "b" * 64},
    "class_config_sha256": "c" * 64,
}


def stage_f_table(
    path: Path,
    width: int = 2048,
    extra: dict[str, int] | None = None,
    fingerprint_type: pa.DataType | None = None,
    fixed_size: bool = True,
) -> None:
    """A stage F table of today's schema (two substrates), and the report that matches ``WANTED``."""
    n_rows = 2
    fingerprint_type = fingerprint_type or pa.uint8()
    columns: dict[str, Any] = {
        name: pa.array([f"{name}{i}" for i in range(n_rows)]) for name in TABLE_COLUMNS
    }
    columns["n_smiles"] = pa.array([1] * n_rows, pa.int16())
    columns["n_heavy_atoms"] = pa.array([5] * n_rows, pa.int16())
    columns["in_positives"] = pa.array([True] * n_rows)
    columns["in_space"] = pa.array([True] * n_rows)
    counts = pa.array([0] * (n_rows * width), fingerprint_type)
    if fixed_size:
        columns["morgan_near"] = pa.FixedSizeListArray.from_arrays(counts, width)
    else:
        rows = [[0] * width] * n_rows
        columns["morgan_near"] = pa.array(rows, pa.list_(fingerprint_type))
    for name, value in (extra or {}).items():
        columns[name] = pa.array([value] * n_rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table(columns), path)
    write_report_beside(path, WANTED)


def write_report_beside(path: Path, report: Any) -> None:
    """The report as given; a dict also gets the ``table_sha256`` of the table beside it, as stage F
    writes it, so that a test changes one field and the hash of the bytes is not the reason."""
    if isinstance(report, str):
        text = report
    else:
        text = json.dumps({"table_sha256": sha256(path)} | report)
    path.with_suffix(".report.json").write_text(text, encoding="utf-8")


def test_a_stage_f_table_of_this_code_passes(tmp_path: Path) -> None:
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    check_feature_table(path, WANTED)


def test_a_missing_stage_f_table_is_refused_naming_the_path(tmp_path: Path) -> None:
    path = tmp_path / "library.parquet"
    with pytest.raises(ValueError, match="run stage F") as raised:
        check_feature_table(path, WANTED)
    assert str(path) in str(raised.value)


def test_a_stage_f_table_with_a_column_of_the_old_schema_is_refused(
    tmp_path: Path,
) -> None:
    """Stage F's old column ``in_library`` is still a column the table must not have."""
    path = tmp_path / "library.parquet"
    stage_f_table(path, extra={"in_library": True})
    with pytest.raises(ValueError, match="re-run stage F") as raised:
        check_feature_table(path, WANTED)
    assert "in_library" in str(raised.value)


def test_a_1024_wide_fingerprint_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "library.parquet"
    stage_f_table(path, width=1024)
    with pytest.raises(ValueError, match="re-run stage F"):
        check_feature_table(path, WANTED)


def test_a_float_fingerprint_of_the_right_width_is_refused(tmp_path: Path) -> None:
    """2048 float32 values per row: the width fits, the type is not the uint8 counts stage F writes."""
    path = tmp_path / "library.parquet"
    stage_f_table(path, fingerprint_type=pa.float32())
    with pytest.raises(ValueError, match="uint8") as raised:
        check_feature_table(path, WANTED)
    assert "re-run stage F" in str(raised.value)


def test_a_variable_length_fingerprint_list_is_refused(tmp_path: Path) -> None:
    """The type stage F wrote until 2026-11-03: its width is not enforced by the schema."""
    path = tmp_path / "library.parquet"
    stage_f_table(path, fixed_size=False)
    with pytest.raises(ValueError, match="uint8"):
        check_feature_table(path, WANTED)


def test_a_stage_f_table_without_its_report_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    path.with_suffix(".report.json").unlink()
    with pytest.raises(ValueError, match="re-run stage F"):
        check_feature_table(path, WANTED)


@pytest.mark.parametrize(
    "text", ["{not json", "[5]", '{"space": "library"}', '{"class": "amide_coupling"}']
)
def test_a_report_that_cannot_be_read_as_stage_f_writes_it_is_refused(
    tmp_path: Path, text: str
) -> None:
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    write_report_beside(path, text)
    with pytest.raises(ValueError, match="re-run stage F"):
        check_feature_table(path, WANTED)


@pytest.mark.parametrize("key", sorted(WANTED))
def test_a_report_that_lacks_one_wanted_key_is_refused_naming_the_keys(
    tmp_path: Path, key: str
) -> None:
    """A report written before a key existed (the hashes came on 2026-12-06) proves nothing."""
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    write_report_beside(path, {k: v for k, v in WANTED.items() if k != key})
    with pytest.raises(ValueError, match="re-run stage F") as raised:
        check_feature_table(path, WANTED)
    assert key in str(raised.value)


@pytest.mark.parametrize("field", ["near_radius", "near_bits", "near_distance"])
def test_a_table_built_with_other_feature_settings_is_refused(
    tmp_path: Path, field: str
) -> None:
    """Each leaves the schema and the width alone while changing every fingerprint."""
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    settings = asdict(FEATURES) | {field: asdict(FEATURES)[field] + 1}
    write_report_beside(path, WANTED | {"features": settings})
    with pytest.raises(ValueError, match="re-run stage F") as raised:
        check_feature_table(path, WANTED)
    assert "features" in str(raised.value)


def test_a_table_built_for_another_space_is_refused(tmp_path: Path) -> None:
    """Same schema, same settings, but the report says chemlex: its rows are another laboratory's."""
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    write_report_beside(path, WANTED | {"space": "chemlex"})
    with pytest.raises(ValueError, match="re-run stage F") as raised:
        check_feature_table(path, WANTED)
    assert "space" in str(raised.value)


def test_a_table_built_for_another_class_is_refused(tmp_path: Path) -> None:
    """A Buchwald-Hartwig table under the amide run's name has the same schema and the same width."""
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    write_report_beside(path, WANTED | {"class": "buchwald_hartwig"})
    with pytest.raises(ValueError, match="re-run stage F") as raised:
        check_feature_table(path, WANTED)
    assert "'class'" in str(raised.value)
    assert "buchwald_hartwig" in str(raised.value)


def test_a_table_built_from_other_positives_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    changed = WANTED["inputs_sha256"] | {"positives": "d" * 64}
    write_report_beside(path, WANTED | {"inputs_sha256": changed})
    with pytest.raises(ValueError, match="re-run stage F") as raised:
        check_feature_table(path, WANTED)
    assert "inputs_sha256" in str(raised.value)


def test_a_table_built_from_another_space_table_is_refused(tmp_path: Path) -> None:
    """Same space name, but the substrate table was rewritten after stage F ran."""
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    changed = WANTED["inputs_sha256"] | {"space": "d" * 64}
    write_report_beside(path, WANTED | {"inputs_sha256": changed})
    with pytest.raises(ValueError, match="inputs_sha256"):
        check_feature_table(path, WANTED)


def test_a_table_built_under_another_class_config_is_refused(tmp_path: Path) -> None:
    """The roles or the single-site rule changed: the table has the same columns and other rows."""
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    write_report_beside(path, WANTED | {"class_config_sha256": "d" * 64})
    with pytest.raises(ValueError, match="class_config_sha256") as raised:
        check_feature_table(path, WANTED)
    assert "re-run stage F" in str(raised.value)


def test_a_report_that_does_not_hash_its_table_is_refused(tmp_path: Path) -> None:
    """A report of stage F before it recorded ``table_sha256``: the fields agree, the bytes are
    unvouched."""
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    write_report_beside(path, WANTED)
    report = json.loads(path.with_suffix(".report.json").read_text(encoding="utf-8"))
    del report["table_sha256"]
    path.with_suffix(".report.json").write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="re-run stage F"):
        check_feature_table(path, WANTED)


def test_a_table_replaced_by_one_of_the_same_schema_but_other_bytes_is_refused(
    tmp_path: Path,
) -> None:
    """One row fewer, same columns and widths, and a report whose every other field still agrees."""
    path = tmp_path / "library.parquet"
    stage_f_table(path)
    table = pq.read_table(path)
    pq.write_table(table.slice(1), path)
    assert pq.read_schema(path).equals(table.schema)
    with pytest.raises(ValueError, match="re-run stage F"):
        check_feature_table(path, WANTED)

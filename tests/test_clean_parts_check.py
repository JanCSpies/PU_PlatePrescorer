"""Stage-4 literature parts: a late null and inconsistent parts (rebuild.md, "Stage 4", "At full scale").

Written independently by the codex agent on 2026-11-19; cases tests/test_clean_full_scale.py already pins
were dropped, these were kept.
"""

import json
from collections import Counter
from pathlib import Path

import clean
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from rxnutils.pipeline.base import global_apply

from platepu.reactions.clean import clean_table, load_pipeline

ROOT = Path(__file__).resolve().parents[1]
COMPUTED = [
    "clean_rsmi",
    "n_reactants",
    "n_reagents",
    "n_products",
    "n_unmapped_product_atoms",
    "n_widow_product_atoms",
    "n_dynamic_bonds",
]
NO_PRODUCT_ID = "orderly:267359"


@pytest.fixture
def mapped_source(monkeypatch: pytest.MonkeyPatch) -> pa.Table:
    """Preserve all 12 mapped strings but give the two shared-hash rows distinct keys."""
    monkeypatch.chdir(ROOT)
    monkeypatch.setattr(global_apply, "max_workers", 1)
    table = pq.read_table(ROOT / "tests/data/mapped_12rows.parquet")
    hashes = table["rsmi_hash"].to_pylist()
    seen: set[str] = set()
    for index, key in enumerate(hashes):
        if key in seen:
            hashes[index] = f"{key}-fixture-{index}"
        seen.add(hashes[index])
    assert len(seen) == table.num_rows == 12
    return table.set_column(
        table.schema.get_field_index("rsmi_hash"), "rsmi_hash", [hashes]
    )


def _literature(source: pa.Table) -> pa.Table:
    """Build the four-column stage-3 handoff without any source provenance."""
    return pa.table(
        {
            "rsmi_hash": source["rsmi_hash"],
            "rsmi": ["fixture"] * source.num_rows,
            "mapped_rsmi": source["mapped_rsmi"],
            "confidence": [0.9] * source.num_rows,
        }
    )


def _write_input(root: Path, mapped: pa.Table) -> None:
    path = root / "reactions/3_mapped.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(mapped, path)


def _task(root: Path, task: int, rows: int = 5) -> None:
    clean.main(["--reactions", str(root), "--task", str(task), "--rows", str(rows)])


def _part(root: Path, task: int, suffix: str = ".parquet") -> Path:
    return root / "reactions/4_clean" / f"part-{task:05d}{suffix}"


def _check(root: Path) -> None:
    clean.main(["--reactions", str(root), "--check"])


def _source_clean(source: pa.Table) -> tuple[pa.Table, pa.Table]:
    return clean_table(source, load_pipeline(ROOT / "configs/clean.yml"))


def _with_null_mapping(table: pa.Table, index: int) -> pa.Table:
    values = table["mapped_rsmi"].to_pylist()
    values[index] = None
    return table.set_column(
        table.schema.get_field_index("mapped_rsmi"), "mapped_rsmi", [values]
    )


def test_null_mapping_in_later_batch_writes_nothing(
    tmp_path: Path, mapped_source: pa.Table, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A bad mapping after valid rows must not leave a published or partial task output."""
    _write_input(tmp_path, _with_null_mapping(_literature(mapped_source), 4))
    monkeypatch.setattr(clean, "BATCH_ROWS", 2, raising=False)
    with pytest.raises(ValueError, match="mapped_rsmi"):
        _task(tmp_path, 0)
    assert {
        path
        for path in tmp_path.rglob("*")
        if path.is_file() and path.suffix != ".lock"
    } == {tmp_path / "reactions/3_mapped.parquet"}


@pytest.mark.parametrize(
    "damage", ["wrong-total", "duplicate-kept-rejected", "missing-hash"]
)
def test_check_rejects_inconsistent_parts(
    tmp_path: Path, mapped_source: pa.Table, damage: str
) -> None:
    """Validate count, uniqueness across parts and tables, and input coverage, not just totals."""
    _write_input(tmp_path, _literature(mapped_source))
    kept, rejected = _source_clean(mapped_source)
    kept = kept.select(["rsmi_hash", *COMPUTED])
    hashes = dict(
        zip(
            mapped_source["record_id"].to_pylist(),
            mapped_source["rsmi_hash"].to_pylist(),
            strict=True,
        )
    )
    reject_key = hashes[NO_PRODUCT_ID]
    if damage == "wrong-total":
        kept = pa.concat_tables([kept, kept.slice(0, 1)])
        kept_hashes = [*kept["rsmi_hash"].to_pylist()[:-1], "extra-hash"]
        kept = kept.set_column(0, "rsmi_hash", [kept_hashes])
    elif damage == "duplicate-kept-rejected":
        reject_key = kept["rsmi_hash"][-1].as_py()
    else:
        reject_key = "foreign-hash"
    rejected = rejected.set_column(0, "record_id", [[reject_key]])
    _part(tmp_path, 0).parent.mkdir()
    for task, part in enumerate((kept.slice(0, 4), kept.slice(4))):
        rejects = rejected if task == 0 else rejected.slice(0, 0)
        pq.write_table(part, _part(tmp_path, task))
        pq.write_table(rejects, _part(tmp_path, task, ".rejected.parquet"))
        _part(tmp_path, task, ".report.json").write_text(
            json.dumps(
                {
                    "rows_in": part.num_rows + rejects.num_rows,
                    "rows_out": part.num_rows,
                    "rejected": dict(Counter(rejects["reason"].to_pylist())),
                    "configs": {},
                }
            ),
            encoding="utf-8",
        )
    with pytest.raises(ValueError):
        _check(tmp_path)

"""Journal adapter: the SI-gma ``resolved.json`` files, listed in a manifest, as ``ReactionRecord``s.

The manifest (one row per file, written by ``scripts/journals_manifest.py``) fixes which files
are read and their sha256; ``ResolvedSourceAdapter`` reads each file. Under ADR 040 no file is
held, and ``licence`` is a label. The reasons are in docs/design/rebuild.md, "journals".
"""

import hashlib
import json
import logging
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import Any

import pandas as pd

from platepu.ingest.record import Part, RejectedRow
from platepu.ingest.resolved import ResolvedMetadata, ResolvedSourceAdapter

logger = logging.getLogger(__name__)

SOURCE = "journals"


def document_id(path: Path, source_pdf: str | None) -> str:
    """``<doi>|<si_stem>``: one DOI can have several SI files, so the stem keeps them apart.

    The DOI is the first component of ``path``, then of ``source_pdf``, that starts with
    ``10.`` and contains ``_``; its first ``_`` stands for ``/``.

    Raises:
        ValueError: If neither path holds a DOI (it was found for every file on 2026-11-18).
    """
    parts = list(path.parts) + list(Path(source_pdf or "").parts)
    doi = next((part for part in parts if part.startswith("10.") and "_" in part), None)
    if doi is None:
        raise ValueError(f"no DOI in {path} or its source_pdf {source_pdf!r}")
    si_stem = path.name.split(".pathway")[0]
    return f"{doi.replace('_', '/', 1)}|{si_stem}"


def manifest_rows(paths: Iterable[Path]) -> list[dict[str, Any]]:
    """One manifest row per ``resolved.json`` file; copies under ``superseded/`` are skipped."""
    rows = []
    for path in paths:
        if "superseded" in path.parts:
            continue
        payload = path.read_bytes()
        document = json.loads(payload)
        if not isinstance(document, dict):
            raise TypeError(f"{path}: a resolved.json file must hold a JSON object")
        rows.append(
            {
                "document_id": document_id(path, document.get("source_pdf")),
                "path": str(path.absolute()),
                "licence": "licensed",
                "held": False,
                "artifact_sha256": hashlib.sha256(payload).hexdigest(),
                "has_reactions": isinstance(document.get("reactions"), list),
            }
        )
    return rows


def iter_journals(manifest: Path) -> Iterator[Part]:
    """Yield the records and rejected rows of each manifest row, in manifest order.

    A file without a reactions list is not opened: it gives one rejected row
    ``no reactions list``, keyed by its ``document_id``.
    """
    adapter = ResolvedSourceAdapter()
    for row in pd.read_parquet(manifest).to_dict(orient="records"):
        if not row["has_reactions"]:
            yield [], [RejectedRow(SOURCE, row["document_id"], "no reactions list")]
            continue
        metadata = ResolvedMetadata(
            source=SOURCE,
            document_id=row["document_id"],
            licence=row["licence"],
            held=bool(row["held"]),
            evaluation_lineage_flag=None,
            artifact_sha256=row["artifact_sha256"],
        )
        try:
            batch = adapter.read(Path(row["path"]), metadata)
        except (TypeError, ValueError) as error:
            error.add_note(f"while reading {row['path']}")
            raise
        rejected = [
            RejectedRow(
                SOURCE, item["record_id"].removeprefix(f"{SOURCE}:"), item["reason"]
            )
            for item in batch.rejected
        ]
        yield list(batch.records), rejected

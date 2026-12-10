"""Journal adapter: the SI-gma ``resolved.json`` files, listed in a manifest, as records.

SI-gma is our group's automated extraction of reactions from journal supporting information. The
manifest (one row per file, ``scripts/journals_manifest.py``) fixes which files are read and their
sha256. Each step of an entry is one record; the adapter does no chemistry beyond reading roles
and splitting each SMILES into fragments with the splitter every adapter uses.
"""

import hashlib
import json
import logging
import math
from collections import Counter
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import Any, Final

from platepu.ingest.record import Part, ReactionRecord, RejectedRow, fragments
from platepu.io import read_table

logger = logging.getLogger(__name__)

SOURCE = "journals"
LICENCE: Final = "licensed"
FILES_PER_PART = (
    1000  # files per written part: one part per file would give 43,828 row groups
)
MANIFEST_COLUMNS = ["document_id", "path", "artifact_sha256", "has_reactions"]

SUBSTRATE_ROLES = frozenset({"reactant", "substrate"})
AGENT_ROLES = frozenset({"reagent", "catalyst", "base", "ligand", "additive"})
SOLVENT_ROLES = frozenset({"solvent"})
KNOWN_ROLES = SUBSTRATE_ROLES | AGENT_ROLES | SOLVENT_ROLES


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
    """One manifest row per ``resolved.json`` file; copies under ``superseded/`` are skipped.

    Raises:
        ValueError: A file is listed twice, or two files are the same document, file name and
            bytes; either would give two records one ``record_id``.
    """
    rows: list[dict[str, Any]] = []
    seen: set[tuple[str, ...]] = set()
    for path in paths:
        if "superseded" in path.parts:
            continue
        payload = path.resolve().read_bytes()
        document = unique_json(payload)
        if not isinstance(document, dict):
            raise TypeError(f"{path}: a resolved.json file must hold a JSON object")
        row = {
            "document_id": document_id(path, document.get("source_pdf")),
            "path": str(path.resolve()),
            "artifact_sha256": hashlib.sha256(payload).hexdigest(),
            "has_reactions": isinstance(document.get("reactions"), list),
        }
        keys: set[tuple[str, ...]] = {
            ("path", str(row["path"])),
            (str(row["document_id"]), path.name, str(row["artifact_sha256"])),
        }
        if keys & seen:
            raise ValueError(f"{path} is listed twice or copies another listed file")
        seen |= keys
        rows.append(row)
    return rows


def iter_journals(manifest: Path) -> Iterator[Part]:
    """Yield the records and rejected rows of the manifest's files, ``FILES_PER_PART`` at a time.

    Every file is checked against its pinned sha256 before it is parsed. Non-substrate
    participants without a structure are dropped, as other adapters drop them, and counted per
    role in one log line, so the run shows how many there were.
    """
    rows = read_table(manifest, MANIFEST_COLUMNS, "journals manifest")
    missing: Counter[str] = Counter()
    records: list[ReactionRecord] = []
    rejected: list[RejectedRow] = []
    for number, row in enumerate(rows.to_dict(orient="records"), start=1):
        try:
            part = read_resolved(
                Path(row["path"]), row["document_id"], row["artifact_sha256"], missing
            )
        except (TypeError, ValueError) as error:
            error.add_note(f"while reading {row['path']}")
            raise
        records.extend(part[0])
        rejected.extend(part[1])
        if number % FILES_PER_PART == 0:
            yield records, rejected
            records, rejected = [], []
    if records or rejected:
        yield records, rejected
    counts = " ".join(f"{role}={n}" for role, n in sorted(missing.items()))
    logger.info("participants without a structure, dropped: %s", counts or "none")


def read_resolved(
    path: Path, document: str, sha256: str, missing: Counter[str]
) -> Part:
    """One file's steps as records, and the rest, each with its reason.

    Raises:
        ValueError: The file's bytes are not the ones the manifest pinned (checked before the
            JSON is parsed), or the JSON repeats a key.
        TypeError: An entry, its steps or a step is malformed.
    """
    payload = path.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    if digest != sha256:
        raise ValueError("the file changed since the manifest; JSON was not parsed")
    document_json = unique_json(payload)
    entries = (
        document_json.get("reactions") if isinstance(document_json, dict) else None
    )
    file_id = f"{document}:{path.name}"
    if not isinstance(entries, list):
        return [], [RejectedRow(SOURCE, file_id, "no reactions list")]
    if not entries:
        return [], [RejectedRow(SOURCE, file_id, "empty reactions list")]
    records: list[ReactionRecord] = []
    rejected: list[RejectedRow] = []
    for entry_index, entry in enumerate(entries):
        prefix = f"{file_id}:{digest}:{entry_index}"
        steps = entry_steps(entry)
        if steps is None:
            rejected.append(RejectedRow(SOURCE, f"{prefix}:0", "entry_without_steps"))
            continue
        for step_index, step in enumerate(steps):
            source_id, reason = f"{prefix}:{step_index}", step_reason(step)
            if reason:
                rejected.append(RejectedRow(SOURCE, source_id, reason))
            else:
                records.append(step_record(step, source_id, document, missing))
    return records, rejected


def entry_steps(entry: Any) -> list[Any] | None:
    """An entry's steps, or ``None`` when it has none (missing, null or an empty list).

    Raises:
        TypeError: The entry is not an object, or its steps are neither a list nor null.
    """
    if not isinstance(entry, dict):
        raise TypeError("a resolved entry must be an object")
    steps = entry.get("steps")
    if steps is not None and not isinstance(steps, list):
        raise TypeError("a resolved entry's steps must be a list or null")
    return steps or None


def step_reason(step: Any) -> str | None:
    """Why a step is not a record, or ``None`` when it is one.

    A ``.`` rejects nothing: a salt is split into fragments, as every adapter does, and the
    shared stages decide what the fragments are.

    Raises:
        TypeError: The step, a participant or a product is not an object with a string or
            null SMILES (a null step inside a steps list included).
    """
    if not isinstance(step, dict):
        raise TypeError("a resolved step must be an object")
    participants, products = step.get("participants"), step.get("products")
    if not isinstance(participants, list) or not isinstance(products, list):
        return "missing_participants_or_products"
    if not all(is_item(item) for item in [*participants, *products]):
        raise TypeError(
            "participants and products must be objects with string or null SMILES"
        )
    if any(item.get("role") not in KNOWN_ROLES for item in participants):
        return "unknown_participant_role"
    if len(products) != 1:
        return "ambiguous_or_missing_product"
    substrates = [item for item in participants if item["role"] in SUBSTRATE_ROLES]
    if len(substrates) < 2:
        return "missing_substrates"
    # A catalyst with no structure could be Cu or Ni, which the BH metal gate must see (decided
    # 2026-12-09; 51,186 of 1,017,643 records, 16 BH and 35 amide P pairs).
    if any(
        item["role"] == "catalyst" and not has_smiles(item) for item in participants
    ):
        return "catalyst_without_structure"
    if not all(has_smiles(item) for item in [*substrates, products[0]]):
        return "missing_structure"
    return None


def step_record(
    step: dict[str, Any], source_id: str, document: str, missing: Counter[str]
) -> ReactionRecord:
    """The record of a step that ``step_reason`` accepted; roles decide the reaction's sides."""
    participants, product = step["participants"], step["products"][0]
    missing.update(
        item["role"]
        for item in participants
        if item["role"] not in SUBSTRATE_ROLES and not has_smiles(item)
    )
    yield_pct = numeric_percent(product)
    return ReactionRecord(
        source=SOURCE,
        source_id=source_id,
        licence=LICENCE,
        reactants=smiles_of(participants, SUBSTRATE_ROLES),
        agents=smiles_of(participants, AGENT_ROLES),
        solvents=smiles_of(participants, SOLVENT_ROLES),
        products=fragments(product["smiles"]),
        yield_pct=yield_pct,
        source_document=document,
        source_rxn=None,
        temperature_c=None,
        reaction_time_h=None,
        yield_kind="isolated" if yield_pct is not None else None,
        year=None,
    )


def numeric_percent(product: dict[str, Any]) -> float | None:
    """A finite number in ``%`` or ``percent``; text, another unit, a bool or a huge int is None."""
    value, unit = product.get("yield_value"), product.get("yield_unit")
    if not isinstance(unit, str) or unit not in {"%", "percent"}:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        percent = float(value)
    except OverflowError:  # an integer beyond any float is no yield
        return None
    return percent if math.isfinite(percent) else None


def is_item(item: Any) -> bool:
    """A participant or product object whose ``smiles`` is a string or null."""
    return isinstance(item, dict) and isinstance(item.get("smiles"), (str, type(None)))


def has_smiles(item: dict[str, Any]) -> bool:
    """A participant or product whose SMILES gives at least one fragment."""
    smiles = item.get("smiles")
    return isinstance(smiles, str) and bool(fragments(smiles))


def smiles_of(
    participants: list[dict[str, Any]], roles: frozenset[str]
) -> tuple[str, ...]:
    """The SMILES fragments of the participants with one of ``roles``, in the file's order."""
    return tuple(
        part
        for item in participants
        if item.get("role") in roles and has_smiles(item)
        for part in fragments(item["smiles"])
    )


def unique_json(payload: bytes) -> Any:
    """Parse JSON and refuse a repeated key rather than silently keep the last value.

    Raises:
        ValueError: A key is repeated in one object.
    """

    def object_from_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    return json.loads(payload, object_pairs_hook=object_from_pairs)

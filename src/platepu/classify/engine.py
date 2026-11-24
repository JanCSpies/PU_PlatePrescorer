"""Stage 5 table: one row per (reaction, class match); dynamic bonds are recorded, not filtered.

The rules and the match of one reaction live in ``classify/matching.py``, the exact-product check in
``classify/graph.py``. Their public names stay importable from here.
"""

from collections.abc import Sequence

import pyarrow as pa
from rdkit import Chem, rdBase

from platepu.classify.graph import formed_bond_status, product_graph_status
from platepu.classify.matching import (
    ClassRule,
    Subclass,
    classify_reaction,
    load_class,
    match_reaction,
    parse_smarts,
)
from platepu.io import REJECTED_SCHEMA

__all__ = [
    "CLASSIFIED_SCHEMA",
    "ClassRule",
    "Subclass",
    "classified_schema",
    "classify_table",
    "fits_roles",
    "load_class",
    "match_reaction",
    "parse_smarts",
]

NOT_CHECKED = "not_checked"


def classified_schema(ids: Sequence[str]) -> pa.Schema:
    """The stage-5 schema with the given identity columns first."""
    return pa.schema(
        [
            *((name, pa.string()) for name in ids),
            ("class", pa.string()),
            ("substrate_a", pa.string()),
            ("substrate_b", pa.string()),
            ("n_reactants", pa.int64()),
            ("n_products", pa.int64()),
            ("n_dynamic_bonds", pa.int64()),
            ("clean_rsmi", pa.string()),
            ("graph_status", pa.string()),
        ]
    )


CLASSIFIED_SCHEMA = classified_schema(("record_id", "licence"))


def fits_roles(substrate_a: str, substrate_b: str, rule: ClassRule) -> bool:
    """Whether two given molecules can play the class's roles (benchmarks: roles from their columns).

    Used where the roles are known without a mapping, so a mapping error never changes the answer.
    """
    with (
        rdBase.BlockLogs()
    ):  # an unreadable benchmark molecule is "not in class", not a log line
        mol_a, mol_b = Chem.MolFromSmiles(substrate_a), Chem.MolFromSmiles(substrate_b)
    if mol_a is None or mol_b is None:
        return False
    return mol_a.HasSubstructMatch(rule.pattern_a) and mol_b.HasSubstructMatch(
        rule.pattern_b
    )


def classify_table(
    cleaned: pa.Table,
    rules: Sequence[ClassRule],
    ids: Sequence[str] = ("record_id", "licence"),
) -> tuple[pa.Table, pa.Table]:
    """Stage 5: one row per (reaction, class match).

    Rejects, with the first reason that applies: ``unparsable`` (a molecule RDKit cannot read),
    ``no_formed_bond`` (no bond between atoms of two reactant molecules; includes one-substrate and
    intramolecular reactions), ``no_class`` (a formed bond no class fits). ``graph_status`` is
    recorded for classes with a product check and never rejects a row.

    Args:
        cleaned: The stage-4 table.
        rules: The classes.
        ids: Identity columns kept; the first is the reject key.
    """
    schema = classified_schema(ids)
    rule_by_name = {rule.name: rule for rule in rules}
    rows, rejected = [], []
    for row in cleaned.to_pylist():
        reason, matches = classify_reaction(row["clean_rsmi"], rules)
        if reason:
            rejected.append({"record_id": row[ids[0]], "reason": reason})
        for name, substrate_a, substrate_b in matches:
            rows.append(
                {
                    **{key: row[key] for key in schema.names if key in row},
                    "class": name,
                    "substrate_a": substrate_a,
                    "substrate_b": substrate_b,
                    "graph_status": _graph_status(
                        row["clean_rsmi"], rule_by_name[name]
                    ),
                }
            )
    return (
        pa.Table.from_pylist(rows, schema=schema),
        pa.Table.from_pylist(rejected, schema=REJECTED_SCHEMA),
    )


def _graph_status(clean_rsmi: str, rule: ClassRule) -> str:
    """The product check the class asks for; ``not_checked`` when it asks for none."""
    if rule.exact_product_check:
        return product_graph_status(clean_rsmi, rule)
    if rule.formed_bond_smarts is not None:
        return formed_bond_status(clean_rsmi, rule)
    return NOT_CHECKED

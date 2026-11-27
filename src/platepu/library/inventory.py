"""The group's chemical inventory as a substrate library for one reaction class.

The export (``Export Inventory Aktuell - Group.xlsx``) has two rows above the header; one row is one
container. Counted 2026-10-09: 10,212 containers, 9,635 with a SMILES; barcodes are not unique, so a
container is identified by its row. SMILES often carry counter-ions and ``[H+]``; each class's own
substrate policy reads them (the default reduces to the neutral largest fragment; ``bh-mol-v2``
strips listed counter-ions and refuses what is left ambiguous, ADR 045). Internal group data: every
output row carries ``licence = "internal"`` as a provenance label (ADR 004, ADR 040).
"""

from pathlib import Path

import pandas as pd

from platepu.classify.engine import ClassRule
from platepu.classify.groups import group_counts, role_of_counts
from platepu.standardise.molecule import StdConfig
from platepu.standardise.table import Policy, substrate_policy

# Licence of every table built from the inventory (ADR 004).
INTERNAL = "internal"

COLUMNS = {
    "stereo-SMILES": "smiles",
    "Name": "name",
    "CAS-Nr.": "cas",
    "Barcode": "barcode",
    "Menge": "amount",
}


def read_inventory(path: Path) -> pd.DataFrame:
    """One row per container: ``container_id`` (row number), smiles, name, cas, barcode, amount."""
    table = pd.read_excel(path, header=2, usecols=list(COLUMNS)).rename(columns=COLUMNS)
    table.insert(0, "container_id", [str(index) for index in table.index])
    return table[["container_id", *COLUMNS.values()]]


def library_table(
    inventory: pd.DataFrame,
    rule: ClassRule,
    std: StdConfig,
    test_keys: dict[str, frozenset[str]],
    validation_keys: dict[str, frozenset[str]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compounds usable as one of the class's roles, and the containers that are not.

    docs/design/rebuild.md, "Library, the plate frame". Molecules go through the class's own
    substrate policy (``bh-mol-v2`` for BH), and a compound plays a role only with one reactive site
    (``single_site_role``). Reasons for rejected containers: ``no_smiles``, the policy's reasons,
    ``no_role``, ``both_roles``, ``multiple_groups``, and ``test_substrate`` for a compound whose
    flat key is a test substrate of its role (ADR 047 item 2).

    Args:
        inventory: One row per container, as ``read_inventory`` returns it.
        rule: The class.
        std: The standardisation config.
        test_keys: Role -> flat InChIKeys of the class's test substrates; refused.
        validation_keys: Role -> flat InChIKeys of its validation substrates; flagged, kept.

    Returns:
        One row per compound (by ``key_stereo``): role, smiles, keys, number and ids of containers,
        first name and CAS, ``in_validation``; and the rejected containers with a reason. Both
        carry ``licence``.

    Raises:
        ValueError: ``test_keys`` or ``validation_keys`` do not name exactly the class's roles.
    """
    roles = {rule.role_a, rule.role_b}
    for name, keys in (("test_keys", test_keys), ("validation_keys", validation_keys)):
        if set(keys) != roles:
            # A missing role would let its test substrates into the frame without a word.
            raise ValueError(f"{name} must name exactly the roles {sorted(roles)}")
    policy = substrate_policy(rule, std)
    records = inventory.to_dict(orient="records")
    rows = [
        _container({str(k): v for k, v in row.items()}, rule, policy) for row in records
    ]
    table = pd.DataFrame(rows)
    in_test = [
        role is not None and key in test_keys[role]
        for role, key in zip(table["role"], table["key_flat"], strict=True)
    ]
    table.loc[in_test, "reason"] = "test_substrate"
    usable = table[table["reason"] == ""]
    compounds = (
        usable.groupby("key_stereo", sort=False)
        .agg(
            role=("role", "first"),
            smiles=("std_smiles", "first"),
            key_flat=("key_flat", "first"),
            n_containers=("container_id", "size"),
            container_ids=("container_id", list),
            name=("name", "first"),
            cas=("cas", "first"),
            std_version=("std_version", "first"),  # one policy per run
        )
        .reset_index()
    )
    compounds = compounds.assign(
        in_validation=[
            key in validation_keys[role]
            for role, key in zip(compounds["role"], compounds["key_flat"], strict=True)
        ],
        licence=INTERNAL,
    )
    rejected = table.loc[table["reason"] != "", ["container_id", "reason"]]
    return compounds, rejected.reset_index(drop=True).assign(licence=INTERNAL)


def _container(
    row: dict[str, object], rule: ClassRule, policy: Policy
) -> dict[str, object]:
    """Standardise one container's SMILES and give it a role, or a reason why not."""
    out = {
        **row,
        "std_smiles": None,
        "key_stereo": None,
        "key_flat": None,
        "role": None,
        "std_version": None,
    }
    if not isinstance(row["smiles"], str):
        return out | {"reason": "no_smiles"}
    result = policy(row["smiles"])
    if result.smiles is None:
        return out | {"reason": result.reason}
    counts = group_counts(result.smiles, rule)
    role = role_of_counts(counts, rule)
    reason = "" if role else _role_problem(*counts)
    return out | {
        "std_smiles": result.smiles,
        "key_stereo": result.key_stereo,
        "key_flat": result.key_flat,
        "role": role,
        "std_version": result.std_version,
        "reason": reason,
    }


def _role_problem(groups_a: int, groups_b: int) -> str:
    """Why a molecule cannot play exactly one role; called only when ``role_of_counts`` is None."""
    if groups_a == 0 and groups_b == 0:
        return "no_role"
    if groups_a > 0 and groups_b > 0:
        return "both_roles"
    return "multiple_groups"

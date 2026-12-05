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
from rdkit import Chem

from platepu.classify.engine import ClassRule
from platepu.classify.groups import group_counts, role_of_counts
from platepu.standardise.molecule import StdConfig, dropped_elements
from platepu.standardise.table import Policy, substrate_policy

# Licence of every table built from the inventory (ADR 004).
INTERNAL = "internal"
# Carbon and nitrogen: the elements whose borne charge makes a bottle a base or an organometallic
# reagent rather than a substrate (``anionic_substrate``).
ANION_ELEMENTS = frozenset({6, 7})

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
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compounds usable as one of the class's roles, and the containers that are not.

    docs/design/rebuild.md, "Library, the plate frame". Molecules go through the class's own
    substrate policy (``bh-mol-v2`` for BH), and a compound plays a role only with one reactive site
    (``single_site_role``). Reasons for rejected containers: ``no_smiles``, the policy's reasons,
    ``metal_salt`` for a bottle whose dropped counter-ion holds an element outside
    ``std.droppable_elements`` (counted 2026-12-04: 48 containers of the amide class, none of BH,
    whose policy refuses a salt itself), ``anionic_substrate`` for a base or organometallic reagent
    held as an ion pair (counted 2026-12-05: 89 containers, 15 of them in the amide frame and none
    in BH's; no compound loses the frame, see ``anionic_substrate``), ``no_role``, ``both_roles``,
    ``multiple_groups``, and
    ``test_substrate`` for a compound whose flat key is a test substrate of its role (ADR 047
    item 2).

    Args:
        inventory: One row per container, as ``read_inventory`` returns it.
        rule: The class.
        std: The standardisation config.
        test_keys: Role -> flat InChIKeys of the class's test substrates; refused. A validation
            set was flagged here too until 2026-12-05, when the validation sets left the pipeline.

    Returns:
        One row per compound (by ``key_stereo``): role, smiles, keys, number and ids of containers,
        first name and CAS; and the rejected containers with a reason. Both carry ``licence``.

    Raises:
        ValueError: ``test_keys`` does not name exactly the class's roles.
    """
    roles = {rule.role_a, rule.role_b}
    if set(test_keys) != roles:
        # A missing role would let its test substrates into the frame without a word.
        raise ValueError(f"test_keys must name exactly the roles {sorted(roles)}")
    policy = substrate_policy(rule, std)
    records = inventory.to_dict(orient="records")
    rows = [
        _container({str(k): v for k, v in row.items()}, rule, policy, std)
        for row in records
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
    compounds = compounds.assign(licence=INTERNAL)
    rejected = table.loc[table["reason"] != "", ["container_id", "reason"]]
    return compounds, rejected.reset_index(drop=True).assign(licence=INTERNAL)


def _container(
    row: dict[str, object], rule: ClassRule, policy: Policy, std: StdConfig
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
    if dropped_elements(row["smiles"], result.smiles) - std.droppable_elements:
        # Before the role: the reason must say what is wrong with the bottle, and a metal salt
        # whose organic part happens to carry no reactive group is still the wrong bottle.
        return out | {"reason": "metal_salt"}
    if anionic_substrate(row["smiles"]):
        # After `metal_salt`, so a bottle that is both keeps the reason that names the metal; the
        # 48 metal salts counted on 2026-12-04 are unchanged.
        return out | {"reason": "anionic_substrate"}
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


def anionic_substrate(smiles: str) -> bool:
    """Is this bottle a base or an organometallic reagent rather than a substrate?

    The inventory holds strong bases and organometallics as ion pairs: sodium amide
    ``[NH2-].[Na+]``, lithium dimethylamide ``[Li+].C[N-]C``, LiHMDS, LDA, n-BuLi, the Grignards,
    sodium cyclopentadienide, potassium cyanide, sodium azide. The substrate policy strips the
    counter-ion and neutralises what is left, so sodium amide arrives as ``N``, which no later stage
    can tell from a bottle of ammonia, and lithium dimethylamide arrives as dimethylamine. They are
    reagents, and a plate frame built from them would ask a chemist to weigh out a base as if it
    were an amine. Luka decided on 2026-12-05 to refuse them here.

    The test is the charge **borne by the carbon and nitrogen** of a fragment of the source SMILES:
    a fragment whose C and N atoms carry a negative charge in sum is an anion that needs a
    counter-ion. Three families are deliberately left alone, and each is a measured case, not a
    guess (``scratch/anion_rule_20261205/``, run on 9,635 containers with a SMILES):

    - **A charge on oxygen.** Sodium benzoate must still become benzoic acid; its C and N carry
      nothing. That is the behaviour the library wants.
    - **A neutral molecule drawn with charge separation.** An isocyanide ``[C-]#[N+]R`` sums to
      zero over C and N, as do TosMIC, the isocyanoacetates, TMS-azide and TMS-diazomethane. The
      cruder test -- any C or N atom with a negative charge -- refuses 101 containers against 89,
      and the 12 extra are exactly these. Both remove the same 5 compounds from the amide frame and
      the same 0 from BH, so the only difference is a false reason on 12 bottles, which a chemist
      reads in the rejected table.
    - **A carboxylate salt that also holds a charge-separated group**, ``[O-]C(=O)C[N+]#[C-]``: net
      negative, but on oxygen, and its C and N sum to zero. It is the sodium salt of a usable acid.

    What it cannot see is a bottle drawn covalently, ``CCCC[Li]``, where no atom carries a charge.
    The inventory has 6 such containers and **none of them reaches either plate frame**, so there is
    no second rule for them (CLAUDE.md §8); the number is written down so it can be re-counted.

    Args:
        smiles: The container's **source** SMILES. It has to be the source: standardisation
            neutralises the molecule, and afterwards sodium amide is indistinguishable from ammonia.

    Returns:
        True for a bottle to refuse. An unreadable SMILES is False: the policy rejects it on its own
        and with a better reason.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    for fragment in Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False):
        borne = sum(
            atom.GetFormalCharge()
            for atom in fragment.GetAtoms()
            if atom.GetAtomicNum() in ANION_ELEMENTS
        )
        if borne < 0:
            return True
    return False


def _role_problem(groups_a: int, groups_b: int) -> str:
    """Why a molecule cannot play exactly one role; called only when ``role_of_counts`` is None."""
    if groups_a == 0 and groups_b == 0:
        return "no_role"
    if groups_a > 0 and groups_b > 0:
        return "both_roles"
    return "multiple_groups"

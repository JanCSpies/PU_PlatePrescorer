"""Stage 6 table: standardised substrates, product, condition key and reagent elements.

The rules are in ``docs/design/rebuild.md``, "Stage 6 at full scale" (agreed 2026-11-24). Two of
them shape this module. A row whose substrate or product cannot be standardised is written to a
rejected table and the stage continues, because 399 amide and 7,516 BH rows of the full corpus fail
and stopping would mean never reaching the rest. And the substrate policy comes from the class, not
from one global config: Buchwald–Hartwig keeps charges and connected graphs (``bh-mol-v2``, ADR
045), amide couplings take the largest organic fragment and neutralise it.
"""

from collections.abc import Callable, Mapping, Sequence

import pyarrow as pa

from platepu.classify.matching import ClassRule
from platepu.ingest.record import reaction_fields
from platepu.standardise.bh import BHStandardiser
from platepu.standardise.molecule import (
    StdConfig,
    StdResult,
    condition_key,
    reagent_elements,
    standardize,
)

# Which molecule of a reaction failed; the first failing one names the reject reason.
ROLES = ("substrate_a", "substrate_b", "product")

Policy = Callable[[str], StdResult]


def standardised_schema(ids: Sequence[str]) -> pa.Schema:
    """The stage-6 schema with the given identity columns first."""
    return pa.schema(
        [
            *((name, pa.string()) for name in ids),
            ("class", pa.string()),
            ("substrate_a", pa.string()),
            ("key_a_stereo", pa.string()),
            ("key_a_flat", pa.string()),
            ("substrate_b", pa.string()),
            ("key_b_stereo", pa.string()),
            ("key_b_flat", pa.string()),
            ("product", pa.string()),
            ("key_product_stereo", pa.string()),
            ("condition_key", pa.list_(pa.string())),
            ("reagent_elements", pa.list_(pa.string())),
            ("n_reactants", pa.int64()),
            ("n_products", pa.int64()),
            ("n_dynamic_bonds", pa.int64()),
            ("clean_rsmi", pa.string()),
            ("graph_status", pa.string()),
            ("std_version", pa.string()),
        ]
    )


STANDARDISED_SCHEMA = standardised_schema(("record_id", "licence"))


def rejected_schema(id_name: str) -> pa.Schema:
    """The stage-6 rejected table: which row failed, in which class, and which molecules of it.

    The class is a column because stage 5 writes one row per (reaction, class match): without it
    two rejects of the same reaction under two classes are indistinguishable, and the histogram in
    the report cannot be read per class.
    """
    return pa.schema(
        [(id_name, pa.string()), ("class", pa.string()), ("reason", pa.string())]
    )


def substrate_policy(rule: ClassRule, config: StdConfig) -> Policy:
    """The substrate standardiser this class asks for in its YAML.

    Raises:
        ValueError: on a ``std_version`` nothing implements. Guessing a policy would standardise P,
            U and TEST differently without saying so, which CLAUDE.md §6 forbids.
    """
    version = rule.std_version
    # The named policies are tested first: were the default tested first, a class and
    # configs/standardise.yml sharing a version string would silently take the default policy,
    # with its largest-fragment fallback and blanket neutralisation, under the class's name.
    if version in ("bh-mol-v1", "bh-mol-v2"):
        standardiser = BHStandardiser(version, rule.counter_ions)
        return standardiser.transform
    if not version or version == config.std_version:
        return lambda smiles: standardize(smiles, "substrate", config)
    raise ValueError(f"{rule.name}: no standardiser for std_version {version}")


def standardise_table(
    classified: pa.Table,
    config: StdConfig,
    rules: Mapping[str, ClassRule],
    ids: Sequence[str] = ("record_id", "licence"),
) -> tuple[pa.Table, pa.Table]:
    """Standardise each classified reaction; return the table and the rejected rows.

    Substrates and the product go through the class's own policy. The condition key is built from
    the reagent side of the mapped reaction (ADR 002) and is null when a reagent cannot be read;
    ``reagent_elements`` reads the same side as written, so the element rule of stage 7a can see a
    palladium the key drops as a counter-ion or loses to an unreadable neighbour.

    Raises:
        ValueError: if a row names a class with no rule, or a rule names an unknown policy. Both
            would silently change what the stage means.
    """
    policies = {name: substrate_policy(rule, config) for name, rule in rules.items()}
    rows, rejected = [], []
    for row in classified.to_pylist():
        identity = {name: row[name] for name in ids}
        name = row["class"]
        if name not in policies:
            raise ValueError(f"{identity}: no class rule for {name}")
        molecules, reason = _standardise_molecules(row, policies[name])
        if reason is not None:
            rejected.append({ids[0]: row[ids[0]], "class": name, "reason": reason})
            continue
        rows.append({**identity, **row_values(row, molecules, config)})
    return (
        pa.Table.from_pylist(rows, schema=standardised_schema(ids)),
        pa.Table.from_pylist(rejected, schema=rejected_schema(ids[0])),
    )


def row_values(
    row: Mapping[str, object], molecules: Mapping[str, StdResult], config: StdConfig
) -> dict[str, object]:
    """One standardised row, without its identity columns."""
    _, reagents, _ = reaction_fields(str(row["clean_rsmi"]))
    a, b, product = (molecules[role] for role in ROLES)
    condition = condition_key(reagents.split(".") if reagents else (), (), config)
    return {
        "class": row["class"],
        "substrate_a": a.smiles,
        "key_a_stereo": a.key_stereo,
        "key_a_flat": a.key_flat,
        "substrate_b": b.smiles,
        "key_b_stereo": b.key_stereo,
        "key_b_flat": b.key_flat,
        "product": product.smiles,
        "key_product_stereo": product.key_stereo,
        "condition_key": list(condition) if condition is not None else None,
        "reagent_elements": reagent_elements(reagents),
        **{key: row[key] for key in ("n_reactants", "n_products", "n_dynamic_bonds")},
        **{key: row[key] for key in ("clean_rsmi", "graph_status")},
        "std_version": a.std_version,
    }


def _standardise_molecules(
    row: Mapping[str, object], policy: Policy
) -> tuple[dict[str, StdResult], str | None]:
    """The three molecules of one reaction, or the reasons the failing ones give.

    The product is the product side of ``clean_rsmi``: stage 5 keeps reactions with one product,
    but a product written with a ``.`` is two molecules and has no single standardised form.

    Every role is tried, and the reason names all of them (``product_fragment_ambiguous`` or
    ``substrate_b_unparsable+product_fragment_ambiguous``). Stopping at the first failure would
    file a row with a salt substrate *and* a dotted product under the substrate alone, and the
    7,516-row count that the rejects rule rests on could not be re-derived from the report.
    """
    _, _, products = reaction_fields(str(row["clean_rsmi"]))
    given = {"substrate_a": row["substrate_a"], "substrate_b": row["substrate_b"]}
    molecules: dict[str, StdResult] = {}
    reasons: list[str] = []
    for role in ROLES:
        smiles = str(products if role == "product" else given[role])
        result = policy(smiles)
        if result.smiles is None:
            reasons.append(f"{role}_{result.reason}")
        else:
            molecules[role] = result
    return molecules, "+".join(reasons) if reasons else None

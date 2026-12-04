# Bounded BH baseline

> Retired on 2026-12-04 under ADR 045: `bh_run.py`, `bh_cache.py`, `scripts/bh_baseline.py` and `BHValidator` are deleted. I keep this file as the record of the BH-v1 pilot (ADR 037 cites it); the code is in git history.

## Authorised server mapping pilot — 16 November 2026

Luka authorised an isolated RXNMapper 0.4.3 environment/model installation on Reaction
and fresh mappings for at most 1,000 document-screened occurrences and 1,000 distinct
canonical mapping inputs when compatible historical cache provenance is unavailable.
Reuse `rsmi_table`, `to_map`, `map_reactions` and the existing isolated `rxnmapper`
wrapper; do not alter the amide pipeline or manufacture provenance for old cache parts.
Keep fresh caches private and separate. Pin mapper dependencies and hash the installed
model, mapper script, canonicaliser, configurations and source artifacts before mapping.

Freeze a metadata-screened OPRD selection before source interpretation. Check article-level
holds, known titles, explicit false lineage flags and artifact hashes first. Inspect permitted
step metadata for HTE/screening/benchmark provenance before submitting structures; uncertain
documents remain quarantined. This automated screen is not manual paper verification.
Start with the smallest document and inspect schema keys/types before adapting it. Record
schema mismatches as blocked, never infer structures, procedures, yields or missing roles.
No held-out identities/outcomes, old cache rows, training approval or fitting are authorised.

Use a first mapping smoke batch of at most 16 reactions in Slurm, CPU-only, with an external
five-minute job limit, bounded threads and measured cold-start/model runtime. Diagnose timeout
or systemic failures before expanding. Retain the existing >5% failure guard for batches of
at least 20 rows. Time parsing separately with the existing 300-second diagnostic limit.
The 1,000 limit is a ceiling, not a required sample size. Publish new output generations only,
with exhaustive disposition accounting, immutable source evidence and a manifest written last.
Environment provisioning is not a successful mapping or chemistry-validation result.

Implemented 14 November 2026. Synthetic validation only: not an approved training dataset,
server deployment or replacement for the amide pipeline.

## Scope

Aryl/heteroaryl Cl/Br/I and carbon-bound primary/secondary amines. Reuse canonical reaction
SMILES, read-only cached mappings and existing rxnutils cleaning. Full mapped-product equality
must confirm one C–halogen loss/C–N formation; the dynamic-bond count is diagnostic, not the
substitute for that check. Multiple sites are allowed if the mapped product selects one change.
No new dependency, name resolver, mapper invocation, chemistry repair or condition recommender.

`bh-mol-v1` retains connected graphs, charges, stereo and isotopes through existing key primitives,
with no amide synonyms/counter-ion removal. Disconnected substrates/products are review rejects,
not largest-fragment selections. Amide v2 stays unchanged. Raw conditions remain in step evidence.

Candidate eligibility requires structural match, Pd recorded in any same-step role (ADR 037;
was: typed as catalyst), no Cu/Ni evidence, no failure/template and numeric percentage yield in [20, 100]. Names are recorded
evidence, not independently verified mechanisms. Every row has `training_approved=false`;
every manifest has `evaluation_clearance=not_performed`. Licence/lineage clearance and authorised
identity-only overlap checks must precede training. No benchmark identities/outcomes are read.
No modelling pair table, P/U split or fit is produced. All repeated/contradictory occurrences
remain separate; full and conservative flat keys support the existing downstream dedup/leakage
stage, not a claim that those checks have run.

## Source contract

One resolved JSON with `reactions`, explicit `steps`, `participants` and exactly one step-local
`products` entry. No entry-product fallback, procedure inheritance or missing-structure inference.
Participant roles: reactant, substrate, catalyst, reagent, base, ligand, additive, solvent.
Unknown roles, missing structures and ambiguous products retain reasons; malformed schemas abort.
Numeric text, fractions and non-finite values are not percentage yields. Raw units/types stay
in evidence; `ReactionRecord.yield_kind` is unknown, not assumed isolated. Real-source yield-type
semantics still need checking in a permitted pilot.

Explicit external document-clearance metadata must contain:

```json
{
  "source": "journal_resolved",
  "document_id": "the-cleared-document-identifier",
  "licence": "noncommercial",
  "held": false,
  "evaluation_lineage_flag": null,
  "artifact_sha256": "<exact lowercase source SHA-256>"
}
```

`held` is checked before source reads; the digest before JSON parsing. Duplicate JSON keys abort,
including in metadata. Unknown rights use `licensed`, never `open`. Clearance is operator-attested,
not signed: a hash binds a decision to bytes but cannot validate that decision. This adapter does
not discover journals or replace the document hold-list process.

Outputs retain parsed entry/step JSON, source path, SHA-256 and entry/step locators. Parsed JSON
is not byte-identical source text; keep original artifacts immutable externally. Occurrence IDs
include document, artifact basename/hash and positional locators. Resolution metadata, unresolved
names and other source fields remain available inside the parsed evidence.

## Cache contract

Supply a subset of existing `CACHE_SCHEMA` rows (`rsmi_hash`, `rsmi`, `mapped_rsmi`, `confidence`)
and separately reviewed compatibility metadata:

```json
{
  "cache_sha256": "<exact supplied cache Parquet SHA-256>",
  "rdkit_version": "<exact runtime version>",
  "canonicalizer_sha256": "<SHA-256 of imported platepu/reactions/smiles.py>",
  "compatibility_approved": true,
  "mapper_version": "<verified upstream mapper version>",
  "model_identity": "<verified upstream model identity>"
}
```

Do not manufacture missing historical mapper/model metadata or approve compatibility merely
because hashes match. Old caches lacking provenance need separate review. The code checks hashes,
exact canonical inputs, conflicting duplicates and unchanged source graphs in mapped payloads.
Missing/failed mappings remain dispositions and are never retried. The code cannot prove which
mapper/model originally produced an entry.

## Invocation (future authorised pilot only)

All paths are absolute. Run only after source clearance and cache-compatibility approval:

```sh
/absolute/project/.venv/bin/python /absolute/project/scripts/bh_baseline.py \
  --project-root /absolute/project \
  --data-root /absolute/derived \
  --input /absolute/source/document.resolved.json \
  --metadata /absolute/clearance/document.json \
  --cache /absolute/cache/reviewed-subset.parquet \
  --cache-metadata /absolute/cache/compatibility.json \
  --output /absolute/derived/private/bh-pilot-new
```

Limits: 10,000 step dispositions/64 MiB source, cache subset 50,000 rows/128 MiB. Source parsing
is timed separately; >300 seconds aborts before chemistry. These are bounded diagnostics, not
a streaming scheduler or hard watchdog. Output must be new/private; no implicit resume/overwrite.
`occurrences.parquet` has a stable schema even when empty/all-rejected. `manifest.json` is published
last, with source/cache/code/config hashes, actual dependency versions, stage timings and output
hash. The CLI requires a fresh process without preloaded project modules. It snapshots source
before project imports, imports eagerly using an empty temporary bytecode-cache prefix with
bytecode writes disabled, then compares snapshots immediately after imports and after processing.
Import settings are restored even on failure. Imports must belong to the checkout; detected
code/config changes abort. This is a single-operator reproducibility guard, not protection against
adversarial concurrent source replacement. Manifest-last publication is not a claim of NFS crash
durability.

## Verification boundaries

Synthetic tests cover the actual rxnutils flow, Cl/Br/I, multiple sites, nitrogen scope, salts,
stereo/isotopes, product/role conflicts, Pd/Cu/Ni, templates, contradictory outcomes, cache handling,
artifact binding, empty output and CLI publication. Existing amide-stage tests run unchanged.
Real-source schema/experimental evidence need a permitted small pilot; extractor agreement and
graph consistency do not verify a paper. No server process, protected data, mapper or fit is used.

Security review follows the Cloudflare skill in focused source-only guidance mode, with at most
two independent agents/three review rounds. Ordinary synthetic correctness tests are not sandboxed
vulnerability reproduction. No dynamic security-audit or penetration-test pass is claimed.

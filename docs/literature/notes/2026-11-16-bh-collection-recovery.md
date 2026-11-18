# BH collection recovery and release check — 16 November 2026

Status: research and execution handoff, not a new positive-label protocol.
No corpus rows, held benchmarks, mapping caches or evaluation outcomes were read
for this note. No chemistry implementation or server job was changed.

## What the independent checks establish

Claude's metadata discovery reports 43,525 active resolved files on Reaction,
matching the 13 November inventory by path, size and mtime. That is not a fresh
content-hash verification, nor proof that every recorded reaction was recovered.
The 30 held documents stay closed. Twelve unsupported-schema files need adapter
coverage rather than silent exclusion. Local migrated copies include truncated
sources and overlapping samples; their union is not a complete corpus.

Source: `scratch/bh_collection_20261116/claude/REPORT.md`.

GPT's independent code inspection found that the historical
`bh_consistent_auto` view requires rank-1, explicitly typed Pd catalyst evidence.
Legacy source agents are typically represented by other evidence tiers. A zero
in that view is therefore not evidence that the source has no aryl aminations.
Yield is not used by that particular historical view; it is also not the complete
BH-v1 eligibility gate. The actual source-wise missing-field distribution still
needs measurement.

Code: `scratch/all_dataset_classification_20261112/reconcile.py`, especially
`prepare()` and `summarize()`; `scratch/two_class_enrichment_20261112/legacy/scan.py`.

## Existing aggregate evidence, not fresh extraction results

I read only the saved `scratch/all_dataset_classification_20261112/summary.json`.
It reports the following historical counts:

| Historical view | Occurrences | Unique stereo-key substrate pairs |
|---|---:|---:|
| All nitrogen aryl amination | 193,865 | 72,352 |
| True-amine aryl amination | 159,281 | 59,056 |
| Any recorded Pd tier, all nitrogen, without recorded Cu/Ni | 30,870 | 11,381 |
| Any recorded Pd tier, true amines, without recorded Cu/Ni | 26,046 | 9,384 |

These are overlapping views, not additive sources. They are not counts for the
full server corpus and not newly verified BH reactions or approved positives.
Two occurrences in each broad aryl view have unresolved identity. Previously
reported tier-normalisation/provenance defects affect interpretation; do not
freeze training or infer source completeness from this summary. Pair identity
here is the historical stereo-key definition, not a newly accepted modelling rule.

## Minimal recovery sequence

1. Reuse the saved occurrences and broad aryl-amination views first. Produce a
   private, versioned collection/report stratified by source, nitrogen family,
   leaving group, Pd tier, competing metals, match level and reported outcome.
   Missing Pd, missing yield and non-catalyst role labels do not discard leads.
2. Keep three explicit evidence levels, not three pipelines: source-reported or
   structure-incomplete leads; graph-confirmed aryl C–N substitutions; existing
   strict BH candidates. Do not force incomplete leads to pass product equality
   merely to be retained. Only the graph-confirmed level makes a graph claim.
3. Preserve every occurrence and contradictory endpoint. Deduplicate derived
   modelling identities separately; do not double-count full files plus samples,
   local OPRD plus server OPRD, or ORD copies of a separately released dataset.
4. Diagnose existing rejects and schema/role losses before adding new chemistry.
   Existing aromatic/sulfonate/nitrogen-family support should be reused. Vinyl,
   fluoride and other unsupported scope remain explicitly outside the current
   graph-confirmed screen until counted and agreed, rather than silently lost.
5. Reuse compatible mapped stages and the mapping-free graph reconstruction
   already implemented. Do not remap 43,525 files. The existing fresh-mapping cap
   is unchanged. Keep amide outputs and strict BH-v1 eligibility unchanged.
6. Publish counts only after inventory, occurrence accounting, evidence joins,
   deduplication and manifest checks. Unknown licence/lineage stays private and
   unapproved; held documents are not reopened to improve recall.

This is a recovery/view task first, not a new standardisation framework. Timing
must distinguish parsing from graph checks; diagnose parsing above 300 seconds
per 10,000 examples before launching a corpus run.

## Correction: publicly released BH data does exist

Saebi et al., *On the use of real-world datasets for reaction yield prediction*,
Chemical Science **14** (2023), 4997–5005, DOI **10.1039/D2SC06041H**, reports a
781-reaction AstraZeneca BH ELN dataset. Its Data availability section explicitly
states release through NSF C-CAS GitHub and deposition in ORD. This is distinct
from the unavailable Genheden context dataset; do not generalise one paper's
proprietary-data statement to every AstraZeneca BH dataset.

- Primary full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC10189898/
- Byte-preserved repository JATS XML archived at
  `/Users/lukapraprotnik/University/Phd/PU_memos/papers/saebi_2023_d2sc06041h_fulltext.xml`.
- SHA-256: `e6392aa66b4236df1a17b895f662f8cc523c124dc3f3f877025b0d44643df606`.
- Targeted review: abstract, dataset description and Data availability, not a
  complete methods/SI audit. Publisher article PDF and SI downloads returned 403;
  neither PDF was archived or reviewed in this check.
- No dataset rows were downloaded. The paper establishes public availability,
  not independently verified dataset redistribution rights or training clearance.

Neves et al.'s Zenodo release metadata explicitly includes Saebi among its source
references. Therefore the released ELN set is a **lineage-review source**, not a
new independent training pool to import automatically. Public availability does
not override held-out restrictions. Deduplicate any authorised future import
against ORD and other sources before counting additional reactions.

Metadata-only checks:
https://zenodo.org/records/17634928 (17 November 2025 release) and
https://zenodo.org/records/19636649 (17 April 2026 release). The latter describes
approximately 27,500 combined BH reactions; this is the depositor's count, not our
measurement. Neither dataset file was opened or deserialised. These releases are
not additive. Their description as an HTE collection does not establish that
every component source is HTE: constituent-source lineage must be retained.

The blanket statement that no public curated BH dataset exists is withdrawn.
The narrower unresolved question is how much independent, licence-cleared,
non-evaluation literature evidence these sources add to the project's existing
corpora. No additional eligible-positive count has been established here.

## Strongest objection

Broadening collection can recover records without improving usable training
coverage. Ar–N substitution can be SNAr or another metal-mediated process, and
public datasets can duplicate existing or protected evaluation sources. Keep
potential records, but never relabel their missing evidence as confirmed BH.

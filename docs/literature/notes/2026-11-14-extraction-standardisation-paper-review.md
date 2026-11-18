# Usefulness of the supplied extraction and reaction-curation papers

Reviewed 14 November 2026. Research synthesis only: no chemistry policy,
implementation, dataset eligibility or benchmark access changed.

**Subsequent access update:** Fitzner, Liu and Gimadiev SI were later supplied
on the same date. See the [supplement addendum](2026-11-14-supplement-methods-addendum.md)
for findings and corrections. Missing-SI statements below describe the earlier
review's evidence boundary, not current availability.

## Scope and evidence

Seven articles and three supporting-information PDFs supplied by Luka were
reviewed, focusing on methods, evaluation and limitations relevant to BH and
acid–amine amidation. This is not a claim that every reference, supplementary
plot or chemical drawing was individually checked. GPT reviewed extraction
methods and project integration; an independent Claude review covered Gimadiev,
Fitzner, Liu and Genheden. Its recommendations were checked against the papers,
not adopted automatically. Genheden SI Figure S1 was also rendered and inspected
by the parent reviewer; Claude's text-only pass had not read that image.

Originals, page-preserving text derivatives and import hashes are under:
`/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/`.
Filenames below refer to that directory. Page references are **PDF pages**, not
journal page numbers. The supplied Fitzner PDF is an accepted manuscript with
a cover sheet; manuscript pagination is one page behind PDF pagination.

## Overall verdict

**These papers are useful and complementary, but none is a ready-made protocol
that validates our Gemini-resolved corpus or establishes training positives.**

- **Extraction evidence:** OpenChemIE and Ai explain where figure/text/table
  linking and structured-language extraction fail.
- **Reusable data architecture:** ORDerly and Gimadiev support explicit stages,
  reaction-aware curation and auditable representations.
- **BH-specific curation:** Fitzner is the most directly applicable source;
  Genheden explains why reaction identity and experimental context must differ.
- **Amidation and model credibility:** Liu provides a relevant narrow chemical
  scope and shows why literature yield prediction remains difficult.

The recommended implementation direction remains a source adapter into the
existing reaction/rxnutils pipeline, with a BH-specific versioned policy and
occurrence-level evidence. No replacement extraction framework is justified by
this review alone.

## 1. Fitzner et al. — most useful for BH-specific curation

*What can reaction databases teach us about Buchwald–Hartwig cross-couplings?*
(2020), DOI `10.1039/D0SC04074F`.
Source: `fitzner_bh_2020_article_user.pdf`, principally PDF pp. 2–4 and conclusions.

**Reported method.** The study combines Reaxys, SciFinder and USPTO, starts with
broad retrieval, filters for single-step/two-reactant/one-product records with
structures, filters transition metals, then cleans roles, ligands, structures
and duplicates. Reacting-site assignment is described separately afterwards.
It also excludes records with no detected ligand or multiple candidate ligands;
this selection should not be copied automatically. The broad retrieval includes
non-BH chemistry such as SNAr: the retrieved pool is not the final BH set. Reagents
are not reliably typed as ligand/base/solvent in the databases. Lookup tables and
chemical rules repair roles; unrecognised species remain generic reagents.
Pd–P bonds are severed to recover ligands, and precatalysts are grouped for the
analysis. The final reported set has 62,011 cleaned unique reactions, not 62,011
unique substrate pairs. Its late duplicate key includes electrophile, nucleophile,
product, solvent, base and ligand, but not all experimental variables (PDF p. 3).

**Reuse.** Separate broad aryl C–N retrieval from BH evidence; retain explicit
reacting-site validation and source roles; represent free ligands and bound
precatalysts without discarding the original structure. Maintain separate keys
for occurrence, transformation, substrate pair and condition context.

**Do not copy blindly.** Their analytical BH scope is broader than the proposed
true-amine-only view; BH nitrogen scope remains undecided in the cross-class
proposal and must not silently inherit amide exclusions. Grouping precatalysts
or breaking metal bonds is a derived
view, not permission to overwrite catalyst evidence. Their context duplicate key
can merge experiments with different time, temperature or scale; keep those
occurrences. Keep ligand parse failures as unresolved context rather than
silently treating the experiment as metal-free.

**Limitation.** Methods SI is missing, so the precise retrieval queries, lookup
tables and full role/transformation rules cannot yet be reconstructed from the
supplied manuscript alone. This paper supports a process, not mechanism proof
for an individual source record.

## 2. ORDerly — most useful for the adapter and cleaning boundary

Wigh et al. (2024), DOI `10.1021/acs.jcim.4c00292`.
Sources: `orderly_2024_article_user.pdf`, PDF pp. 2–5;
`orderly_2024_si_user.pdf`, PDF pp. 3–9.

**Reported method.** Extraction and configurable cleaning are separate.
Atom contribution distinguishes reactants from spectators, with special cases;
source roles and reaction-string roles can disagree. Name resolution uses
dictionaries and manual checks. The SI documents traps such as a name token
that happens to parse as a chemically different SMILES. Salt ions can inflate
component counts. Missing temperature is not automatically room temperature.
The optional consistent-yield filter checks numerical consistency but can keep
records with missing yield; it is not a positive-label rule.

**Reuse.** A thin source adapter, explicit missing values, configurable stage
counts, source-versus-derived roles and task-specific duplicate grouping. Keep
name text separately from asserted SMILES; a successful RDKit parse does not
prove the intended identity. Preserve unresolved catalyst/ligand names for BH.

**Do not copy blindly.** Rare-species filters, a maximum number of agents or
solvents, and replacement/deletion of unresolved names are task/model choices,
not chemical-validity criteria. They can remove precisely the uncommon BH
conditions we need. Random splits are not sufficient evidence of prospective
substrate generalisation. Deduplicate model identities before splitting without
deleting the occurrence/evidence table.

**Project fit.** Reuse `ReactionRecord` and the existing rxnutils stage rather
than installing a parallel cleaning stack. Preserve a sidecar keyed to the
source occurrence because the current record contract does not express all
page/table/step/resolution evidence. The article's runtime is evidence for its
own extraction/cleaning implementation, not a speed guarantee for our mapping
or graph reconstruction.

## 3. Gimadiev et al. — useful reaction-aware standardisation principles

*Reaction Data Curation I: Chemical Structures and Transformations
Standardization* (2021), DOI `10.1002/minf.202100119`.
Source: `gimadiev_curation_2021_article_user.pdf`, PDF pp. 2–12.

**Reported method.** The conceptual framework distinguishes structures,
transformations, conditions and endpoints; **Part I covers the first two**, not
a complete yield/conditions protocol. It explicitly warns that generic
drug-discovery salt stripping, inorganic removal and neutralisation can destroy
reaction equations. Organometallic representation causes substantial problems.
The selected curation includes lossy operations such as isotope/stereo removal,
salt splitting and rejection of invalid-valence records. The reported large-scale
application uses a simplified pipeline without atom mapping; do not equate every
conceptual step with a demonstrated mapped workflow.

**Reuse.** Distinguish molecular representation from transformation identity;
record transformations and rejection reasons; keep raw input. Handle molecules
separately and do not assume a substrate parent-selection policy is suitable for
Pd complexes, bases or additives.

**Do not copy blindly.** Preserve stereo and isotope information in exact
identity, with separate conservative leakage keys. A malformed catalyst graph
should create uncertain context, not automatically an invalid substrate graph.
Conversely, preserving a malformed catalyst string does not certify BH
eligibility. Universal uncharging is not justified for permanent charges,
zwitterions or N-oxides. Salt splitting alone does not decide which fragment is
the intended substrate.

**Project fit.** Keep amide and BH condition policies distinct while reusing
tested parsing/key primitives. Apply the same relevant molecular identity policy
to P, virtual U and permitted evaluation identities. SI and the conditions/
endpoints companion paper were not supplied; no conclusions here depend on
their unseen methods.

## 4. OpenChemIE — most useful for auditing PDF extraction provenance

Fan et al. (2024), DOI `10.1021/acs.jcim.4c00572`.
Sources: `openchemie_2024_article_user.pdf`, PDF pp. 7–10;
`openchemie_2024_si_user.pdf`, PDF pp. 5 and 7.

**Reported method.** The system links reaction figures, table rows and textual
compound labels. R-group completion can infer reactants from templates and
products. These reconstructed graphs are not necessarily printed substrate
evidence. PDF segmentation, table alignment, structure recognition and reaction
assembly are separate failure points.

**Important evaluation distinction.** The article reports 79.1% precision in an
annotated reaction-diagram task requiring all reactants/products to match;
a separate Reaxys comparison reports 64.3% correct predictions under a softer
matching definition; the fully automatic PDF variant reports 46.0% on its own
prediction set (PDF p. 9). These are different tasks and denominators, not a
single error funnel or estimates of our Gemini extraction accuracy.

**Reuse.** Store source page, region/label/table-row/step linkage when available.
Distinguish printed structures, name-resolved structures, image recognition and
template/model reconstruction. Audit errors by stage, including the earliest
failure. Check full product/component consistency, not merely a favourable
substructure match. Prefer accessible structured source text over PDF parsing
where it preserves evidence.

**Do not copy blindly.** No need to re-extract the entire server corpus or deploy
OpenChemIE now. Its model results and relaxed matching are not validation of our
records. Source-resolved graph agreement is not independent publication checking.

## 5. Ai et al. — useful field-level validation, not an accuracy certificate

*Extracting structured data from organic synthesis procedures using a fine-tuned
large language model* (2024), DOI `10.1039/D4DD00091A`.
Source: `ai_structured_extraction_2024_article_user.pdf`, PDF pp. 3–5 and 7–8.

**Reported method.** Procedure text is translated into an ORD-like structure.
Evaluation distinguishes messages/fields and additions, omissions and altered
values. Some reference fields are implicit or calculated rather than explicit
in the source procedure. The reported 99.6% JSON validity is after syntax repair,
not chemical correctness. Product-message accuracy is lower than condition
accuracy, and relaxed product equivalence differs from exact message equality.
Out-of-domain performance deteriorates. The authors recommend expert validation.

**Reuse.** Validate product identity, substrate identity, catalyst identity/role,
yield value/type/unit and experiment linkage separately. Store whether a field
was explicit, inferred, calculated or unknown, with its raw supporting text.
Valid schema and plausible prose cannot establish correct chemistry.

**Do not copy blindly.** Do not promote model-assigned catalyst roles or repaired
JSON to verified evidence. An average extraction score cannot determine whether
a particular C–N record is BH. Training another extractor is not required for
the current standardisation work. Ai SI was not supplied; this assessment rests
on the article's documented methods/evaluation.

## 6. Genheden et al. — useful separation of reaction and context

*Prediction of the Chemical Context for Buchwald–Hartwig Coupling Reactions*
(2022), DOI `10.1002/minf.202100294`.
Sources: `genheden_bh_2022_article_user.pdf`, PDF pp. 2–4 and 7–8;
`genheden_bh_2022_si_user.pdf`, PDF pp. 2–3, including the rendered Fig. S1.

**Reported method.** Single-product ELN variations are filtered by yield and
then limited to the top 30 contexts. Mapping helps identify non-contributing
reagents; curated lists assign bases, ligands and catalysts. The single-label
view keeps the highest-yield variation, while the multi-label view uses reaction
fingerprint/context combinations. Temporal performance is substantially below
random-split performance. The SI diagram clarifies these branches but does not
supply a complete independently reproducible extraction recipe. The article
uses a ≥20% threshold while the diagram says >20%; neither overrides project
policy.

**Reuse.** One substrate pair can have many condition-dependent observations.
Keep all occurrences and distinguish context prediction from substrate
reactivity. Include a temporal/generalisation audit where permitted and relevant.

**Do not copy blindly.** Do not keep only the best yield, restrict to popular
contexts, or use hashed reaction fingerprints as exact chemical identity keys.
Pd/Pt-containing species or curated-list assignments are not by themselves
mechanistic proof. Private ELN data and unavailable lists limit exact dataset
reproduction; they do not make the whole method unusable.

**Project fit.** A literature success under some context is not evidence of
success under our fixed plate conditions. Any-condition pair eligibility and
condition-specific eligibility must remain different views.

## 7. Liu, Moroz & Isayev — useful amidation scope and modelling caution

*The challenge of balancing model sensitivity and robustness in predicting yields:
a benchmarking study of amide coupling reactions* (2023),
DOI `10.1039/D3SC03902A`.
Source: `liu_amide_2023_article_user.pdf`, PDF pp. 2–3 and 7–9.

**Reported method.** The literature set contains 41,239 Reaxys acid–amine
couplings restricted to EDC/DCC/DIC carbodiimide chemistry and the nominal
acid + amine → amide + water transformation (PDF p. 2). This is not a HATU
dataset or the entire amidation universe. Yields are taken as recorded across
scales; context is collected where possible. Models that perform well on a small
BH HTE set perform much worse on diverse literature amidation.

**Reuse.** Define the intended chemistry explicitly; keep reagents/context and
endpoint provenance; retain differing yields for the same nominal reaction.
Small structural changes and operational differences can produce real yield
variation. Do not label all disagreements extraction errors.

**Critical caveat.** The paper identifies reactivity cliffs and uncertain
observations and reports better performance after removing them (PDF pp. 7–8).
Thus it does examine an effect of dataset selection; saying that none of these
papers tests curation effects would be incorrect. However, removing difficult
observations changes the prediction problem. We must not discard rows because
our model predicts them badly or use protected outcomes to decide cleaning.
The missing SI prevents a detailed audit of the identification/removal procedure
and its relationship to splitting; no test-editing allegation is established.

**Project fit.** Preserve the already configured amide ≥20% and reactive-group
rules rather than reopening them on this paper's authority. Do not silently
transfer them to BH. Neither carbodiimide results nor HTE yield-regression
performance establish HATU-plate or BH PU-ranking performance.

## Minimal proposed protocol informed by these papers

This is a recommendation for the next implementation discussion, not approval
to change chemistry, protected-data access or shared amide outputs.

1. **Freeze sources and permissions.** Identify file/document/experiment/step,
   source hash, licence and quarantine status before content-dependent processing.
   Unknown/restricted licences remain private; graph correctness cannot repair
   absent rights or unknown benchmark lineage.
2. **Adapt without rewriting evidence.** Feed the existing source contract and
   keep an occurrence-keyed sidecar for original strings, structures, resolution
   methods, condition roles, source locators and raw endpoint/type/unit evidence.
   Missing assay type stays unknown, not assumed isolated yield. In particular,
   review the current literature isolated-yield assumption in
   `src/platepu/ingest/record.py` before extending it to resolved SI.
3. **Reuse reaction processing.** Existing canonicalisation, authorised compatible
   mapping-cache reuse and rxnutils cleaning remain separate from evidence.
   Mapping non-contributors does not prove catalytic roles. Do not enable
   blanket desalting/neutralisation of catalysts and bases.
4. **Classify chemistry on original graphs.** Check the intended bond formation,
   corresponding leaving-group/acyl-donor change, reacting sites and complete
   product consistency. Keep broad aryl-amination candidates apart from BH;
   do not pool Cu/Ni into BH. Keep nitrogen categories explicit until BH scope
   is agreed rather than silently importing amide exclusions.
5. **Assess same-occurrence evidence.** Combine substrates, product, Pd evidence,
   outcome and context only within the source experiment/step. Unknown catalyst,
   failed extraction or ambiguous product is not an experimental negative.
   Preserve review/reject reasons rather than silently deleting evidence.
6. **Standardise with an explicit identity policy.** Preserve original, graph and
   standardised forms; scope BH conditions separately from amide. Use exact
   identity and conservative leakage grouping for their different purposes.
   Apply the same relevant substrate policy to P/U/evaluation, with ambiguous
   parent selection quarantined. No universal neutral-parent rule is adopted.
7. **Derive modelling views, not replacement histories.** Deduplicate ordered
   pairs/context views, retain all source supports and contradictory endpoints,
   check authorised overlap and document lineage, and inspect P/U source-
   representation shortcuts. Never infer benchmark clearance from pair dedup
   alone. Missing clearance remains explicit.
8. **Validate before scale.** Synthetic graph/role/context/salt tests and a small
   independently source-checked sample precede a bounded timed pilot. Report
   per-stage coverage, errors and unresolved fractions. A second model agreeing
   on the same inferred structures is not an independent source check.

## What remains unavailable and why it matters

1. **Fitzner methods SI** (`10.1039/D0SC04074F`, indexed as
   `d0sc04074f7.pdf`): exact BH queries, role dictionaries and detailed curation.
2. **Liu extraction/curation SI** (`10.1039/D3SC03902A`): exact reaction retrieval,
   curation and cliff/uncertainty selection. Highest priority for reproducing the
   amidation protocol rather than merely learning its scope.
3. **Gimadiev SI** (`10.1002/minf.202100119`): implementation-level curation detail.
   Its separate conditions/endpoints treatment is not covered by Part I.
4. **Ai SI** (`10.1039/D4DD00091A`): additional extraction/training/evaluation
   details, secondary priority for the current adapter work.

No supplied PDF is inaccessible. Missing supplements are explicitly not treated
as read. Public availability of a methods paper does not grant redistribution
rights to its commercial/private source reactions.

## Strongest objection and next decision

The major unresolved problem is **evidence quality, not a missing standardiser**.
A perfectly reproducible pipeline can faithfully standardise a wrongly resolved
structure, attach a catalyst from another experiment, or learn publication/source
bias instead of plate reactivity. None of these papers validates our Gemini
corpus or demonstrates that literature P plus virtual U improves this project's
prospective plate ranking.

Next: obtain the priority Fitzner/Liu SI, then freeze a minimal source-evidence
schema and BH scope/eligibility policy with Luka before implementation. Do not
delay all schema/provenance work solely because optional supplements are absent.

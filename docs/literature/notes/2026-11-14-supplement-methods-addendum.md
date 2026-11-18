# Newly supplied methods supplements: extraction and standardisation addendum

14 November 2026. Supplements to the
[article review](2026-11-14-extraction-standardisation-paper-review.md).
This note supersedes its missing-SI statements for Fitzner, Liu and Gimadiev;
the earlier note is retained as a dated assessment. No implementation, chemistry
eligibility, benchmark access or modelling policy changed.

## Archive and review scope

All 12 supplied paths were accessible. Ten new distinct files were archived:
four SI PDFs and six interactive HTML supplements. The two additional article
downloads are byte-identical to the previously archived Fitzner and Liu PDFs;
their source paths are recorded without creating duplicate archived copies.
Downloads originals were not modified. Each source/archive SHA-256 was checked.

Archive:
`/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/`.
Provenance: `user_supplied_supplements_manifest_20261114.json` in that directory.
All filenames below refer to this archive. Page numbers are PDF pages.

The parent reviewed methods text and rendered image-only material, notably
Fitzner's query diagram, Liu's reaction-centre algorithm and Gimadiev's invalid
reaction example. This is targeted methods review, not inspection of every
example, ranking table or interactive observation. HTML inspection was static:
titles and script dependencies only, without executing embedded JavaScript or
using the embedded observations for training/evaluation. An independent Claude
review of Fitzner/Gimadiev SI has been reconciled. Its principal corrections
(ligand-selection exclusions, pipeline ordering and unsettled BH nitrogen scope)
were checked against the article and current project proposal. No chemistry
datasets were processed by either reviewer.

## 1. Fitzner BH SI: useful broad queries, not an executable classifier

DOI `10.1039/D0SC04074F`.
`d0sc04074f7_suppl.pdf`, 24 pages.

### Newly established from the SI

- **PDF p. 3, Fig. S1:** fifteen drawn Reaxys queries. The three electrophile
  columns depict halide, triflate and tosylate query families; the nitrogen query
  rows extend beyond primary/secondary carbon-bound amines to other nitrogen
  patterns, including imine and ammonia-like queries. The diagram contains
  atom correspondences; it is broader than a true-amine-only dataset definition.
  The main article's downstream metal/transformation filters are still needed.
  Exact Reaxys query-bond semantics are not defined in the diagram; do not infer
  a complete aromatic/vinyl or halogen inclusion rule from the drawing alone.
- **PDF p. 4, Fig. S2:** reagent-role normalisation is checked using the
  Szymkiewicz–Simpson overlap coefficient, intersection size divided by the
  smaller set size. Reduced overlap between normalised reagent classes is a
  bookkeeping consistency check, not independent proof that roles are correct
  in every experiment. A valid chemical can have different roles in different
  occurrences; zero global overlap is not our required invariant.
- **PDF p. 16, Fig. S15:** precatalyst-class frequencies and temporal/yield
  summaries are analytical views, not a prescriptive catalyst identity policy.
- **PDF p. 17:** interactive cheatsheets recommend top combinations from
  historical observations after a minimum-support choice. A blank tile means
  no available data for that combination, not a failed reaction.

### Reuse and limits

Use the drawn query families to design a broad candidate-retrieval screen and
synthetic coverage cases. Keep halide/sulfonate and nitrogen categories explicit.
Tosylate appearing here is evidence of the paper's search scope, **not approval
to expand our BH-v1 leaving-group policy**. Translate any adopted query into
tested machine-readable rules rather than treating the diagram as ready code.

The SI does not supply a complete executable classifier, exact exported query
objects, full role-resolution dictionaries or occurrence-level raw source data.
Its query broadness reinforces the distinction between aryl C–N candidates and
BH-amine eligibility. Historical median yields/top conditions are association
summaries, not controlled treatment effects or transferable plate rankings.

### Corrections to the earlier article summary

The main article (PDF p. 3) applies the single-step/two-reactant/one-product and
missing-structure filters before metal filtering, role cleaning, ligand
extraction, molecular cleaning and late deduplication. Reacting-site assignment
is discussed separately afterwards; the earlier summary should not be read as
an exact stage order. The article explicitly discards records with no detected
ligand (0.9%) or multiple possible ligands (7.9%). These are consequential
selection choices, not just molecular clean-up. Our recommendation is to retain
those occurrences and their unresolved/multi-ligand evidence rather than adopt
this exclusion automatically.

The current cross-class proposal leaves **BH nitrogen scope to be decided**.
True-amine-only BH is a proposed narrower view from earlier audits, not a settled
cross-class rule inherited from amide. Count nitrogen categories separately and
obtain Luka's scope decision before setting labels. In addition, the accepted
manuscript's footnote [29] refers to SI Figs. S13–S18, whereas this supplied SI
ends at S15; it should not be navigated as a perfectly matched figure-numbered
version. Keep the versions distinct.

## 2. Liu main SI: a concrete product-reconstruction cross-check

DOI `10.1039/D3SC03902A`.
`d3sc03902a1_suppl.pdf`, 18 pages.

- **PDF p. 2:** Reaxys Quick Search/MarvinJS generic reaction templates retrieve
  approximately 195,800 carbodiimide amidation records; refinement gives 41,239.
  Reaxys IDs are said to be available in the authors' code repository. This short
  section does **not** enumerate every filtering rule responsible for that
  reduction. Availability of IDs is not a source-data redistribution licence.
- **PDF pp. 3–4:** O-acylisourea intermediates are generated by SMARTS mapping
  for EDC/DIC/DCC chemistry. These are computed intermediates, not experimental
  observations. They do not establish HATU chemistry.
- **PDF p. 4, Algorithm 1, visually inspected:** consider product C–N bonds,
  break a candidate bond, reconstruct pseudo-acid/pseudo-amine, and test graph
  isomorphism against the supplied substrates. The pseudocode also compares
  atom-neighbourhood graphs to identify reactive atoms. The text names NetworkX
  for connectivity isomorphism.

**Directly useful:** this gives an independent literature precedent for checking
whether the recorded product decomposes into the asserted acid and amine, rather
than accepting an amide substructure or a model-assigned class label. Reuse the
invariant, not necessarily their implementation or another dependency.

**Not yet a production validator:** the displayed pseudocode leaves restoration
details, graph attributes, multiple equivalent matches, aromaticity/stereo and
ambiguous sites incompletely specified. Connectivity equality alone does not
establish exact stereochemical identity or source correctness. Enumerate and
report ambiguity; do not accept the first convenient bond without safeguards.
Keep the existing original-graph checks and compare the full intended product.

### A particularly important negative-data warning

**PDF p. 16, Table S4:** the paper's artificial negatives are created by setting
the acid or amine fingerprint to all zeros and assigning zero yield. This models
an absent reactant in feature space; it is **not** an experimentally failed pair
and **not** a chemically valid virtual pair with unknown outcome.

Do not import those negatives, their zero-yield labels or their feature
construction into our PU dataset. The reported augmentation comparison addresses
that artificial setup, not whether virtual-U PU learning works. The per-amine
90/10 split on the same page also does not establish held-out-acid or prospective
substrate generalisation.

## 3. Liu second SI: yield disagreement is not an extraction-error rule

`d3sc03902a2_suppl.pdf`, 7 pages, same article DOI.

- **PDF p. 2:** reaction-fingerprint cosine similarity >0.90 and yield difference
  >30 percentage points define the described cliff criterion. The SI reports
  6,365 cliffs. The precise count unit should not be silently converted into
  unique substrate pairs or experiments.
- **PDF p. 6:** the same acid, amine and product, with yields differing by at
  least 30 percentage points, defines uncertain-yield records; catalyst is shared
  but experimental context can differ. The SI reports 649 such reactions.

These provide useful **descriptive conflict/cliff flags**, not automatic rejection
rules. Same substrates/product do not imply identical experiment, assay, scale,
time or workup. A real low-yield occurrence must not be erased because a related
record has high yield. The main article reports an improved metric after removing
cliffs/uncertain records, but these supplied SI do not settle the full chronology
of selection versus train/test splitting. No allegation of protected-test editing
is established here. Our protocol should not select cleaning rules using test
outcomes or model residuals.

## 4. Gimadiev SI: illustrative examples, not a missing full pipeline

DOI `10.1002/minf.202100119`.
`minf202100119-sup-0001-misc_information.pdf`, 3 PDF pages (cover plus two pages).

- **PDF p. 2, Fig. S1:** several nonstandard azide representations, with the
  authors' stated CGRtools standard form. This concerns representation
  normalisation, not our BH/amide chemical scope or a hazard label.
- **PDF p. 3, Fig. S2, visually inspected:** a badly parsed USPTO reaction combines
  unchanged species from process/separation prose. Removing species unchanged
  across the arrow leaves no reactants, so the record is discarded.

Useful synthetic regression ideas are equivalent functional-group encodings and
an apparent reaction with no actual transformation. The three-page supplement
does **not** contain a complete rule catalogue, source code, salt policy, metal
policy or conditions/endpoints protocol. Its arrival resolves an access gap,
not all implementation questions. Do not infer a laboratory safety assessment
from these graph-validity checks.

## 5. Six Fitzner HTML supplements

Static titles, in supplied filename order:

1. `d0sc04074f1_suppl.html`: ePhile/nPhile Cheatsheet.
2. `d0sc04074f2_suppl.html`: Buchwald-Hartwig Rare Ligand Explorer.
3. `d0sc04074f3_suppl.html`: Pre-Catalyst Matrix Explorer.
4. `d0sc04074f4_suppl.html`: Reactant Matrix Explorer.
5. `d0sc04074f5_suppl.html`: Reagent Matrix Explorer.
6. `d0sc04074f6_suppl.html`: Explorative Matrices.

They reference remote Bokeh 1.4.0 scripts; some also reference widgets/tables.
Original HTML bytes are retained. Offline rendering has not been verified and
may require those dependencies. No scripts were executed, dependencies installed
or interactive results treated as reviewed. The SI describes their intended use;
their current static inspection does not independently validate any suggestion.
They are contextual literature artifacts, not automatically ingestible training
data or a new condition-selection policy.

## What changes in our next protocol discussion

1. Add Liu-style product disconnection/reconstruction as a documented invariant
   and synthetic-test source; do not add NetworkX or replace existing chemistry
   machinery merely because it appears in the paper.
2. Keep broad aryl-amination search scope separate from the proposed narrower
   BH-amine view. Decide nitrogen scope and any additional sulfonates explicitly
   with Luka after a scoped count; do not silently reuse amide exclusions.
3. Preserve raw catalyst/ligand/context and source occurrences; role exclusivity,
   historical medians or missing tiles must not manufacture labels.
4. Preserve contradictory endpoints and keep virtual U chemically real and
   unlabeled. No zero-fingerprint synthetic negatives, outcome-selected cleaning
   or arbitrary best-yield collapse.
5. The received SI close the three priority access gaps. Ai SI and any separate
   conditions/endpoints companion treatment remain unreviewed/unprovided; the
   supplied SI still do not resolve every implementation choice.

**Strongest objection:** a structurally consistent reconstructed reaction can
still be a wrong source extraction. These supplements strengthen auditable
checks; they do not independently certify the server corpus, mechanism, safety,
licensing, evaluation lineage or prospective PU benefit.

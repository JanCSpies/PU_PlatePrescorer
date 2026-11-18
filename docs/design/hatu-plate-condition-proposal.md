# Literature-grounded HATU plate conditions

2026-11-11. Proposed common recipe, not an accepted or executed assay protocol.
User prioritizes similar conditions and practical common stocks; stock access is broad.
No models refitted, no scores changed, no Chemlex/test/HiTEA outcomes read.

## Recommendation

Use acid:amine:HATU:DIPEA = 1:1.2:1.5:3 in DMF, 25 °C, 2 h after amine addition,
with 0.10 M final acid concentration as a **proposed stock-dispensing adaptation**.
This is based on the complete Mudasani et al. procedure below at 0.20 M, not an
assertion that this exact adapted combination is the modal literature recipe.
25 °C operationalizes reported ambient temperature; it is not an exact reported setting.
The lower concentration can change rate and conversion. If straightforward common
stocks support 0.20 M, retaining the published concentration is the closer replication;
do not silently choose a different concentration for individual wells.

Keep acid/HATU/DIPEA addition followed promptly by amine, as in that source, without
an added long preactivation. Define and record the actual delay per dispensing batch
before execution; the source does not specify it. Keep HATU and base stocks separate
until dispensing. Preparing HATU solution fresh on the run day is an operational
proposal, not a measured shelf-life claim. Mixing, sealing, quench and assay details
still need the lab's hardware-specific specification.

## Actual training-source audit

All 627 HATU-family positive stereo-pair rows originate from ORDerly; these collapse
to 623 flat pairs in the frozen diagnostic. Their 627 linked source records all have
nonempty procedure text. They span 97 ORD dataset identifiers, which are NOT 97
verified independent publications. Links were checked by exact ORDerly index and
source dataset ID. No reaction success outcomes beyond the pre-existing literature
metadata were needed for this audit.

Temperature available: 457/627; time: 418/627; both: 335/627. The most frequent joint
numeric setting is 25 °C/8 h (88 records). This is NOT an experimentally established
8-hour optimum: the importer preserves ORDerly conventions mapping room temperature
to 25 °C and overnight to 8 h. 239 procedure strings mention overnight. Of the 457
recorded temperatures, 419 equal 25 °C. These are extraction statistics, not independent
recipe-frequency estimates or measured settings. The adapter also assigns yield_kind
`isolated` whenever a yield exists, so that field is not independently verified yield provenance.

The complete recipe mode has NOT been determined. Equivalents, solvent volumes,
addition order, multi-stage times, salt forms and linked general procedures require
manual interpretation; independent marginal modes must not be combined. Representative
procedures below were selected for completeness and relevant coupling chemistry, not
for their reported yields. All 627 texts were recovered, but not all were manually curated.

## Procedures checked

1. **Mudasani et al., Bioorg. Med. Chem. 2025, 121, 118116**, p.3, general synthesis
   of 3a–3i. Acid/amine/HATU/DIPEA 1/1.2/1.5/3; DMF 0.2 M; ambient temperature,
   2 h. Amine added to the acid/reagent/base solution; no timed activation is specified.
   This is an external precedent, not a verified member of the training records.
   Scope is a medicinal-chemistry series, not a validation of our full substrate matrix.
   [Paper](https://doi.org/10.1016/j.bmc.2025.118116).
2. **Training record orderly:438351**, corresponding passage in **EP1989188B1 §0254**
   and US7829713. Boc-glycine plus a substituted piperazine: acid/amine/HATU/DIPEA
   1/1/1.1/1 from stated mmol; 0.2 mmol acid in 1 mL DMF; room temperature, 2 h;
   combine substrates, then base, then HATU. The concentration is nominal from stated
   DMF volume, not corrected for every liquid addition. PDF text extraction corrupts
   the micro symbol in DIPEA volume; mmol and US HTML avoid interpreting it as millilitres.
   [Patent](https://patents.google.com/patent/US7829713).
3. **Training record orderly:352274**, matching **EP2763990B1 §0271**:
   Boc-D-cyclopropylglycine and azetidine-carbonitrile hydrochloride; stated mmol imply
   approximately 1/1.60/1.10/2.96 acid/amine/HATU/DIPEA; 2.32 mmol acid in 10 mL DMF;
   base then HATU added to substrates; room temperature overnight, exact hours unspecified.
   This supports the relevance of salt/base accounting and direct coupling of a chiral
   protected acid, not demonstrated stereoretention in our experiment.
   [Patent PDF](https://patentimages.storage.googleapis.com/43/cc/77/083d6e05941a4c/EP2763990B1.pdf).
4. **US20160362408A1, general procedure 2:** acid 1; amine 1.2–1.5; HATU 1.2–1.3;
   DIPEA 3–4; DMF about 0.2 M based on acid; room temperature overnight. This is a
   supporting range, not an exact recipe or a confirmed training-record link.
   [Patent](https://patents.google.com/patent/US20160362408A1/en).

## Concrete stock arithmetic — proposed 10 µmol / 100 µL cell

These concentrations are preparation targets, NOT measured solubilities.
All stocks in DMF; total final volume includes every stock and added solvent.

| Addition | Stock target | Volume | Amount | Equivalents |
|---|---:|---:|---:|---:|
| Acid | 0.50 M | 20 µL | 10 µmol | 1.0 |
| HATU | 0.50 M | 30 µL | 15 µmol | 1.5 |
| DIPEA | 1.50 M | 20 µL | 30 µmol | 3.0 |
| Amine, free-base equivalent | 0.60 M | 20 µL | 12 µmol | 1.2 |
| DMF make-up | — | 10 µL | — | — |

Total100 µL; acid0.10 M. This requires eight acid stocks, twelve amine stocks and
one stock each of HATU/base, not 96 separately formulated recipes. Before dead volume
or controls, each acid serves12 cells (120 µmol), each amine8 (96 µmol); shared totals:
HATU1.44 mmol and DIPEA2.88 mmol across96 cells. Actual quantities must include
pipetting losses/dead volume after hardware is known.

If substrate stocks cannot reach these concentrations, reduce the common final
concentration with a new documented recipe or reformulate uniformly before the freeze.
Do not substitute DMSO in a few wells and still call solvent conditions identical.
HATU0.50 M corresponds to about190 mg/mL; actual dissolution must be checked.

## Compatibility with the selected matrix

The frozen standardized representatives include seven Boc-protected amino acids
among eight acids, six with specified stereochemistry, plus amino-ester and piperazine
partners. This motivates avoiding an invented prolonged activation interval and
monitoring stereochemical integrity where relevant. Product-mass LC-MS does not
measure epimerization; a stereoretention claim needs a suitable chiral assay.

Neutralized standardized SMILES do NOT establish the stock bottle's salt form.
Prefer confirmed free-base stocks for the literal 3-equivalent base recipe. If an amine
is supplied as a hydrochloride or other acid salt, first decide/document a common
free-base preparation or an explicit neutralization correction. For a mono-HCl amine
at1.2equiv, neutralizing the salt alone consumes1.2equiv base. Such a correction must
be recorded separately; fixed nominal base is not fixed available base. Do not infer
salt stoichiometry from a parent-only graph. This is a specific preparation dependency,
not a request to constrain the lab's broad inventory.

## Analytical endpoint and remaining execution details

Recommended measurement: confirmed target product plus quantitative assay yield
relative to limiting acid, using a lab-validated internal-standard/calibration method.
Proposed binary endpoint: assay yield >=20%; keep the continuous response. This is
not yet accepted or executable without the analytical method. Uncalibrated UV area%
is not molar yield, and different selected products need not have equal UV response.
If validated quantitative yield is unavailable, name the actual response and freeze
its threshold explicitly instead of relabelling area% as yield.

The literature's precipitation/purification work-up is not a universal plate quench.
Specify a quench/dilution compatible with the lab's instrument that demonstrably stops
reaction and preserves analytes; confirm it with controls outside the96 slots. Fix
mixing, sealing, dispense timing, final salt handling and analytical failure/retest rules.
No physical well map or wetlab execution has occurred. No model or substrate selection
is changed by this proposal. A two-hour endpoint tests this fixed recipe, not eventual
success after arbitrary optimization; its departure from overnight records is explicit.

## Evidence and regeneration

PDFs/text/source URLs and SHA256 are archived externally in
`/Users/lukapraprotnik/University/Phd/PU_memos/papers/hatu_conditions_20261111/`.
Local extraction script and numerical audit are in
`scratch/hatu_plate_conditions_20261111/`; private report artifacts are in
`experiments_20261111/private/hatu_plate_conditions/`.

Strongest objection: the convenient 0.10 M adaptation is not an exact reproduction of
the chosen 0.20 M source, and this source has narrower chemistry than our matrix.
Neither source counts nor a successful precedent establishes that this is optimal
for all96 reactions. Treat it as one defensible common starting protocol.

## Analytical update, 2026-11-11

User agreed to plan around the Glorius GC–MS/Polyarc-FID/pyGecko workflow. See `payn-gc-polyarc-compatibility.md`: product-specific response curves are unnecessary under that workflow, while transfer/recovery and identification still need qualification. Existing proposed yield threshold is not yet an accepted assay endpoint.

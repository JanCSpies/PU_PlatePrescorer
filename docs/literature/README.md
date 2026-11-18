# Project literature register

Register every paper used for or supplied to this project here or in a linked
note. Keep original articles/SI outside the repository, with source provenance
and SHA-256 hashes; track only our notes and bibliographic/access records.
Availability does not mean the methods have been reviewed or adopted.

## Reaction extraction and two-class standardisation

Collection, checked 14 November 2026:
`/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/`.

- [Methods synthesis and access details](/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/README.md).
- [Paper catalogue](/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/catalog.json).
- [Web retrieval provenance and hashes](/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/retrieval.json).
- [User-supplied originals, source paths and verified hashes](/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/user_supplied_manifest.json).
- [Usefulness review: extraction, BH/amidation curation and standardisation](notes/2026-11-14-extraction-standardisation-paper-review.md).
- [Dated archive review record](/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/review_20261114.json) (supersedes import-time review status, not import provenance).
- [New supplement methods and corrections](notes/2026-11-14-supplement-methods-addendum.md).
- [Supplement import provenance and hashes](/Users/lukapraprotnik/University/Phd/PU_memos/papers/extraction_protocol_20261114/user_supplied_supplements_manifest_20261114.json).

### Supplied by Luka on 14 November 2026

Ten PDFs were copied from Downloads without moving or modifying the originals.
Every PDF parsed successfully; first pages were checked for identity. None was
byte-identical to an existing PDF in this collection. Different versions are
retained, not merged. A targeted methods/evaluation review of all ten supplied
PDFs is complete in the linked usefulness note; this does not certify extracted
datasets or mean every figure/reference was checked. Genheden SI Figure S1 was
rendered and inspected. No methods have been adopted solely by registering them.
Archive filenames below are relative to the absolute collection directory above.

| Paper | DOI | Project relevance | Archived user-supplied PDFs |
|---|---|---|---|
| Fitzner et al. (2020), *What can reaction databases teach us about Buchwald–Hartwig cross-couplings?* | `10.1039/D0SC04074F` | BH retrieval, reaction-site classification and role cleaning | `fitzner_bh_2020_article_user.pdf` — accepted manuscript, 12 pages; `d0sc04074f7_suppl.pdf` — SI, 24 pages; six HTML supplements; see addendum |
| Liu, Moroz & Isayev (2023), *The challenge of balancing model sensitivity and robustness in predicting yields: a benchmarking study of amide coupling reactions* | `10.1039/D3SC03902A` | Carbodiimide-mediated acid–amine dataset curation | `liu_amide_2023_article_user.pdf` — article, 12 pages; `d3sc03902a1_suppl.pdf` — SI, 18 pages; `d3sc03902a2_suppl.pdf` — SI examples, 7 pages |
| Genheden et al. (2022), *Prediction of the Chemical Context for Buchwald–Hartwig Coupling Reactions* | `10.1002/minf.202100294` | BH conditions and occurrence/context identity | `genheden_bh_2022_article_user.pdf` — article, 9 pages; `genheden_bh_2022_si_user.pdf` — SI, 3 pages |
| Wigh et al. (2024), *ORDerly: Data Sets and Benchmarks for Chemical Reaction Data* | `10.1021/acs.jcim.4c00292` | Shared extraction/cleaning, roles and leakage | `orderly_2024_article_user.pdf` — article, 9 pages; `orderly_2024_si_user.pdf` — SI, 40 pages |
| Ai et al. (2024), *Extracting structured data from organic synthesis procedures using a fine-tuned large language model* | `10.1039/D4DD00091A` | Procedure-to-ORD extraction and field-level evaluation | `ai_structured_extraction_2024_article_user.pdf` — article, 10 pages |
| Fan et al. (2024), *OpenChemIE: An Information Extraction Toolkit for Chemistry Literature* | `10.1021/acs.jcim.4c00572` | Text/figure/table integration and cross-modal linking | `openchemie_2024_article_user.pdf` — published article, 14 pages; `openchemie_2024_si_user.pdf` — SI, 8 pages; earlier preprint retained separately |
| Gimadiev et al. (2021), *Reaction Data Curation I: Chemical Structures and Transformations Standardization* | `10.1002/minf.202100119` | Structure/transformation standardisation; conditions/endpoints outside Part I | `gimadiev_curation_2021_article_user.pdf` — article, 16 pages; `minf202100119-sup-0001-misc_information.pdf` — SI, 3 pages; targeted methods review complete |

### Server pilot source — 16 November 2026

`10.1021/op100154d`, *Overcoming the challenges of solid bridging and constriction
during Pd-catalyzed C–N bond formation in microreactors*: selected as the smallest
metadata-screened OPRD source for a two-occurrence BH mapping smoke test. This is
an input-source registration, not a methods-paper recommendation or a manual
full-text review. Article/PDF/SI originals have not been retrieved or archived
in the paper collection during this pilot; authors/version remain unverified.
Only the existing server-resolved SI JSON schema and an automated step-metadata
screen were inspected. Source is private/noncommercial (ledger: CC BY-NC 4.0).
The preserved extraction is on Reaction at
`/mnt/datasets/SI-gma/acs/oprd_since_2000/out/op100154d_usi_u002/op100154d_usi_u002.pathway_gemini37_split_vertex_flex.resolved.json`,
SHA-256 `71a0a18197c0fe8bb66163bf32b8e88f8ffd1c34a5fcc08bc7d7449d7803c27d`.
Original paper/SI review and archive remain outstanding; JSON is not the publisher original.

### Second server pilot source — 16 November 2026

`10.1021/acs.oprd.5b00349`, indexed title *Recyclable NHC Catalyst for the
Development of a Generalized Approach to Continuous Buchwald-Hartwig Reaction
and Work-Up*. Nine-step adapter/mapping/evidence pilot, not a methods endorsement.
Authors and article version remain unverified; article not retrieved or reviewed.
SI archived from the server, byte-preserved but **unread**, at
`/Users/lukapraprotnik/University/Phd/PU_memos/papers/pdfs/op5b00349_si_001.pdf`;
adjacent `.provenance.md` records the server origin and SHA-256
`8abff7f07109bd6a032c19bca3f58da8e0ff1048ead7008db8fd6d924c1d69fd`.
Only the resolved extraction and automated provenance screen were inspected.
The three structural matches lack product-level yield fields in that extraction;
this is not a claim that the SI lacks yields. Ledger CC BY-NC classification
is not independent verification of the publisher PDF's licence; keep private.

### Additional methods references

| Paper | DOI | Relevance and access |
|---|---|---|
| Kearnes et al. (2021), *The Open Reaction Database* | `10.1021/jacs.1c09820` | Schema/provenance; `ord_2021_article.pdf` available |
| Schneider, Stiefl & Landrum (2016), *What's What: The (Nearly) Definitive Guide to Reaction Role Assignment* | `10.1021/acs.jcim.6b00564` | Role assignment; abstract/metadata only, full text/SI not retrieved |
| Ruiz-Castillo & Buchwald (2016), *Applications of Palladium-Catalyzed C–N Cross-Coupling Reactions* | `10.1021/acs.chemrev.6b00512` | Supporting chemical scope; repository full-text XML available |
| Horbaczewskyj & Fairlamb (2022), *Pd-Catalyzed Cross-Couplings: On the Importance of the Catalyst Quantity Descriptors, mol % and ppm* | `10.1021/acs.oprd.2c00051` | Catalyst loading and units; repository full-text XML available |
| Dunetz, Magano & Weisenburger (2016), *Large-Scale Applications of Amide Coupling Reagents for the Synthesis of Pharmaceuticals* | `10.1021/op500305s` | Supporting amide chemistry; publisher PDF unavailable |

### Supplement access update — 14 November 2026

The three previously missing priority SI (Fitzner, Liu and Gimadiev) have now
been supplied and reviewed in the linked addendum. Of the twelve additional
paths, two article PDFs are byte-identical to existing archived originals; the
four SI PDFs and six HTML supplements are new distinct files. HTML titles and
script dependencies were inspected statically, not the interactive observations.

Ai SI (`10.1039/D4DD00091A`) remains absent; secondary priority for the present
adapter task. Gimadiev Part I does not cover the separate conditions/endpoints
treatment. All supplied PDFs were readable locally. Receipt of a supplement is
not proof that it supplies executable rules or redistribution rights. No
chemistry policy or training eligibility changed.

## Existing project notes

- [BH collection recovery and public-release correction, 16 November 2026](notes/2026-11-16-bh-collection-recovery.md):
  Saebi et al., *On the use of real-world datasets for reaction yield prediction*,
  Chemical Science 14 (2023), 4997–5005, DOI `10.1039/D2SC06041H`.
  Relevant to BH ELN extraction, source bias, released data and ORD duplication.
  Published-article JATS XML saved at
  `/Users/lukapraprotnik/University/Phd/PU_memos/papers/saebi_2023_d2sc06041h_fulltext.xml`;
  source provenance and SHA-256 are in the linked note and adjacent provenance file.
  Targeted dataset/availability review only; publisher article PDF and SI remain
  unavailable (HTTP 403), not reviewed. No dataset rows imported. The note also
  registers metadata-only checks of Neves et al.'s Zenodo releases
  `10.5281/zenodo.17634928` and `10.5281/zenodo.19636649` for evaluation-lineage
  risk; original dataset files were deliberately not downloaded.

- Paper notes: `docs/literature/notes/`.
- Model-choice synthesis: `docs/literature/2026-10-29-pu-model-choice.md`.

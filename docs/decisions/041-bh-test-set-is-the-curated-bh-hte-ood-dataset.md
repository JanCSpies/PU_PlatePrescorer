# 041 — The Buchwald–Hartwig test set is JnJ25 from the curated bh-hte-ood dataset

- **Status:** Accepted, 2026-11-18 by Luka
- **Superseded by:** 055 (JnJ25 is no longer the BH test set: its substrates do not move in the literature's chemical space, so Buchwald-Hartwig has no test set) and 054 in part (its point 5, the DOI guard, removed 2026-12-05)
- **Replaces:** HiTEA as the held-out BH test (CLAUDE.md §1, `docs/design/rebuild.md` step 10).
  No accepted ADR named HiTEA, so nothing is superseded.

## Context

The BH model is trained only on literature positives: Pistachio, USPTO, CHORISO and the SI-gma
journals, with a yield of at least 20 % and Pd present (ADR 037). It needs a held-out test with
measured failures, which is the role Chemlex plays for amides.

Luka chose the curated BH HTE dataset of Neves et al., "Robust out-of-distribution prediction of
Buchwald–Hartwig reactions", *Nature Computational Science* (2026),
doi:10.1038/s43588-026-01017-6. The data are at <https://github.com/schwallergroup/bh-hte-ood>
(`data/BH_HTE_Curated_Dataset_v20260219.csv`, code Apache-2.0) and on Zenodo
(doi:10.5281/zenodo.19636649, CC BY 4.0). The dataset holds about 27,500 Pd-catalysed C–N
reactions from eight sources, with one consistent SMILES per chemical entity:

| source | reactions | origin and measurement |
|---|---:|---|
| JnJ25 | 11,328 | new Johnson & Johnson HTE campaign; UPLC-MS/CAD assay yield with external calibration |
| JACS.25 | 4,204 | Ha et al., *JACS* 2025 (Merck); LCAP |
| Sci.18 | 4,312 | Ahneman et al., *Science* 2018 |
| Sci.23 | 3,359 | Rinehart et al., *Science* 2023; quantitative HPLC |
| Nat.C.24 | 2,632 | King-Smith et al., *Nat. Chem.* 2024 (HiTEA); UV area ratio |
| Sci.15 | 768 | Buitrago Santanilla et al., *Science* 2015 |
| Chem.S.23 | 750 | Saebi et al., *Chem. Sci.* 2023; AstraZeneca notebook yields, not HTE |
| Chem.S.16 | 144 | Kutchukian et al., *Chem. Sci.* 2016 (informer library) |

Counts are from `data/dataset_summary.csv`.

Claude and codex each read only the paper, the README and the code, independently. Neither
opened the data or looked at any outcome. Both found the following:
- the authors' binary label is one global yield threshold of 10 % across all sources;
- the measurement differs by source, so one numeric cut-off does not mean the same thing
  everywhere;
- JnJ25 was generated for the paper itself.

Notes are in `scratch/bh_hte_research_20261118/`.

## Decision

1. **Label: the authors' published binary label (yield ≥ 10 %)** marks a test reaction as
   successful. We do not use a threshold of our own on the test.
   - Literature positives for training stay at a yield of at least 20 % (ADR 037).
   - The two thresholds may differ because the test metrics (ROC-AUC, PR-AUC) measure ranking.
   - The rule is the same as for Chemlex: each benchmark uses the cut-off of the paper that
     published it.
2. **The test is JnJ25 only, reported twice:**
   - **Main test:** all of JnJ25.
   - **Strictest part:** the JnJ25 reactions in which neither the aryl halide nor the amine
     occurs, by InChIKey, in any training table. The claim that the model generalises to new
     substrates rests on this part.

   The other seven sources are not read for testing. The reason is that they are published,
   so they could leak into training through patents or journal SI, and several are not
   calibrated HTE.
3. **Unit of scoring:** the pair (aryl halide, amine) → product. A pair is successful if at
   least one of its conditions is successful. A per-row score is reported alongside if the
   model sees conditions.
4. **Fixed before anyone sees an outcome:**
   - The rule for combining replicates comes from a count of the data's structure only, in the
     style of Chemlex (`benchmarks/labels.py`, "Stage 7b" in `docs/design/rebuild.md`): columns, missing values, replicate
     groups and SMILES forms.
   - The pinned version: the CSV `v20260219` at repository commit
     `3a44e398d9fed3f08cf396f1153be2960193f581`, sha256
     `247473787c33fb22ee48a4177593188f2a2c6ef140756566fe4610fee89ba333` (42,383,154 bytes),
     downloaded on 2026-11-18. The raw copy is in `Datasets/raw/bh-hte-ood/` (read-only, with
     `SHA256SUMS` and `PROVENANCE.txt`) and is never changed.
5. **Leakage control on the training side:**
   - Every reaction from the eight source papers is removed from training by DOI, and so is
     every reaction from the Neves paper itself, if SI-gma ever extracts its SI.
   - The overlap with JnJ25 is reported by InChIKey at three levels: a single substrate, the
     pair, and the reaction with conditions.
6. **Who may read the data:** agents may count the data's structure only (point 4). No agent
   looks at labels or yields until the frozen model is scored once. The CLAUDE.md wording that
   agents never read HiTEA now applies to this dataset.

## Consequences

- HiTEA is no longer a separate test, and its rows (Nat.C.24) are not used. The prototype's use of
  HiTEA rows for training therefore no longer touches the test.
- The JnJ25 test is retrospective. The authors chose part of it by model uncertainty (active
  learning), so its success rate is not that of a random plate. The paper says so; it is a
  transfer test, not proof of prospective uplift.
- `docs/design/rebuild.md` step 10 becomes "bh-hte-ood adapter + `configs/benchmarks/bh_hte.yml`",
  and CLAUDE.md §1, §9 and §11 replace HiTEA with this dataset.

## Strongest objection

The authors' label of 10 % sits below our training cut-off of 20 %. Reactions with a yield of
10–20 % therefore count as successes in the test, but would not have been positives in
training. This is accepted for three reasons:
- the label was fixed by others before we saw the data;
- the metrics are threshold-free rankings;
- it keeps both benchmarks under one rule (each benchmark uses its own paper's cut-off).

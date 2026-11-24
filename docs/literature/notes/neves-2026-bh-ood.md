> **Agent summary, not yet checked by Luka.** Written on 2026-11-24 by a Claude agent from the main text (9 pages) and from the parts of the Supplementary Information that I needed: Sections 2 and 3 (SI p. 4 to 10), the metric tables (SI p. 17 to 18), Section 4.5 (SI p. 15 to 16) and Section 5.5 (SI p. 21). I did not read SI Section 1, 4.1 to 4.4 and 5.1 to 5.4. Page numbers are the journal's printed pages, 1015 to 1023; "SI p. N" is the printed page of the Supplementary Information. I did not open any data file of the benchmark, and this note records no per-reaction yield or label (ADR 041). Read the paper before citing a detail.
>
> **Reference.** Paulo Neves, Bo Hao, Santeri Aikonen, Justin B. Diccianni, Jörg K. Wegner, Philippe Schwaller, Iulia I. Strambeanu. *Robust out-of-distribution prediction of Buchwald-Hartwig reactions.* Nature Computational Science 6, 1015-1023 (2026), doi:10.1038/s43588-026-01017-6. Received 15 December 2025, accepted 10 June 2026, published online 10 August 2026.
> **Licence.** Article open access, CC BY 4.0 (p. 1023). The curated data are on Zenodo, doi:10.5281/zenodo.19636649 (ref. 44, p. 1022; CC BY 4.0 per ADR 041); code at <https://github.com/schwallergroup/bh-hte-ood>, static version doi:10.5281/zenodo.19635488 (ref. 45).
> **Date read.** 2026-11-24.

# Neves et al. 2026: robust out-of-distribution prediction of Buchwald-Hartwig reactions

This is the paper behind our BH test set (ADR 041) and its validation layer (ADR 046).

## What they did

Three things: (1) they made a new BH HTE dataset, JnJ25, by active learning; (2) they merged it with seven published BH HTE and notebook datasets into one standardised set of about 27,500 reactions; (3) they trained classical ML models on it for out-of-distribution (OOD) prediction and tested them in the lab.

### How JnJ25 was built (p. 1017; SI p. 4 to 10)

Total 11,328 reactions in three rounds. 2,304 + 3,840 + 5,184 = 11,328 (my sum; the three round sizes are from SI p. 9, Supplementary Fig. 6). All reactions are Pd-catalysed C-N couplings, run in 96- or 384-well plates and quantified by UPLC-MS with a charged aerosol detector (CAD).

| round | reactions | substrate pairs | catalysts | bases | solvents | how chosen | where |
|---|---:|---:|---:|---:|---:|---|---|
| 1 | 2,304 | 12 | 8 | 6 | 4 | hand-picked informer set (76 aryl halides in the pool), substructures under-represented in the group's notebooks; diversity | SI p. 4 to 5, 9 |
| 2 | 3,840 | 576 (24 aryl halides × 24 amines) | 32 | 6 in the text, 5 in the figure box | 4 | first model-driven round; 4 to 8 random condition combinations per pair; 384-well, 1 µmol, about 20 days | SI p. 6, 9 |
| 3 | 5,184 | 300 | 32 | 8 | 6 | model-driven, uncertainty plus Tanimoto distance | SI p. 9 |

- **Round 1** gave "low predictive power, indicating a need for a broader substrate scope" (SI p. 5).
- **Rounds 2 and 3** used a BERT-enriched-embedding model (BEE) fine-tuned for yield classification, and ranked batch-mode active learning (RBMAL). The score is α·(1 − similarity) + (1 − α)·uncertainty, with α = |U|/(|U| + |D|), U the unlabeled and D the labeled set; similarity is Tanimoto on Morgan fingerprints (SI p. 8, eq. 1 and 2).
- The virtual space for rounds 2 and 3 was 186 aryl halides × 57 amines = 10,602 products, × 43 Pd precatalysts × 12 bases × 12 solvents = 65.6 million fully specified reactions (SI p. 7 to 8). The main text says 64 million (p. 1017).
- Substrates: 75 aryl halides and 37 amines, with 714 combinations of catalyst, base and solvent in the "final experimental set" (SI p. 8). I read this as round 3, because 75 × 4 amines = 300 pairs. The SI does not say so.
- **The model was uncertainty-driven, not success-driven.** Selection aimed at uncertain reactions and at diversity, not at reactions likely to succeed. This matches ADR 041: JnJ25 is not a random plate.
- Balanced accuracy on unseen substrates, averaged over 20 train-test splits with the test substrates removed from training: 72 % after round 2 and 80 % after round 3 (SI p. 9 to 10). Round 1 is not stated in the text (the bar in Supplementary Fig. 6 sits near 50 %, read from the figure).
- Not all reagents were screened equally: 9 of the 32 catalysts have fewer than 100 samples, and NaOTMS fewer than 500 (SI p. 10).

### The label (p. 1017, 1020 to 1021)

- One binary label for all sources: yield of at least 10 % is "successful". The authors call it "a standard go/no-go criterion in medicinal chemistry" (p. 1017).
- The sources measure yield differently: CAD, isolated yield, MisER, LC area percent. All are mapped to the binary label (p. 1017, 1020).
- Only 11.9 % of reactions fall in the 5 to 15 % boundary band, where measurement variability could flip the label (p. 1020).
- JnJ25 quantification: CAD peak area against an external calibration curve with noscapine as the universal internal standard (p. 1021). This is a calibrated yield. Chemlex's label is an uncalibrated UV area ratio (see `zhong-2025-chemlex.md`).
- Reaction conditions in the Methods: 100 °C, 16 h, 10 mol % precatalyst (p. 1021). The units printed for the amounts in the Methods look wrong (mmol and ml where µmol and µL are meant). I do not record them.

### The OOD test and the models (p. 1017 to 1019)

- OOD clusters: all reactions are put into DRFP fingerprints and clustered by k-means into 12 clusters. In each iteration three clusters are held out and nine are used for training, until every cluster has been tested. Ten iterations with different random seeds (p. 1018, Fig. 3 caption).
- Any test reaction that contains a substrate (aryl halide or amine) seen in training is dropped. The authors call this "a very challenging OOD test", and note that DRFP contains the reagents, so the clusters are shaped by reagent and substrate scope together (p. 1017).
- Models: random forest, XGBoost, logistic regression, MLP; features DRFP and a vector of physicochemical descriptors; one SMILES-based transformer (p. 1017). Eight metrics, of which four are shown.
- Production model: RF on "split" features, the substrate-product DRFP (2,048 bits) plus reagent descriptors, 2,069 dimensions. 500 trees, retrained on all 27,497 reactions. ROC-AUC 0.847, balanced accuracy 0.767, F1 0.735 on the held-out cluster test (SI p. 21).
- Feature choice mattered more than the model: "the choice of feature representation had a larger impact on OOD performance than the choice among top ML models" (p. 1019).

## What the data is

- 27,497 reactions from 8 sources: 11,328 from JnJ25 and 16,169 from seven published sets (my subtraction; the per-source counts are in ADR 041, taken from the dataset summary file). Fig. 1 says "total 11,300" and "total 16,100" (p. 1016).
- **Reagent space.**
  - Executed in JnJ25: 32 Pd precatalysts, 8 bases, 6 solvents (SI p. 9 to 10, Supplementary Fig. 6 and 8).
  - The Discussion says the models "operate within the reagent space covered during training (32 palladium precatalysts, 12 bases, 12 solvents)" (p. 1020). 12 and 12 are the sizes of the virtual-space dictionaries (SI p. 8), not what JnJ25 ran. The published sets may add reagents. I do not know which, so the 12 bases and 12 solvents stay unresolved.
  - Predictions for reagent classes not in training "should be interpreted accordingly" (p. 1020).
- Virtual space for the validation: 13 catalysts, 12 bases, 7 solvents, 12,252 aryl halides and 18,364 amines, about 2.46 × 10^11 reactions (p. 1020).
- Reproducibility: 384 reactions run in both 96-well and 384-well format. 228 differ by less than 5 percentage points, 105 by 5 to 10, 51 by 10 to 13.2, none more (p. 1021 to 1022).

## Results as reported

### Data diversity beats data size (p. 1017 to 1018, Fig. 3, Table 1)

- They define CRDS, the Compound-Reaction Diversity Score. It combines the number of unique reactant pairs, the number of unique reagent combinations and the size of the dataset, with adjustable exponents and thresholds that give diminishing returns (p. 1017). The formula is in SI Section 4, which I did not read.
- "Unexpectedly, we discovered that model performance on OOD predictions was determined not primarily by dataset size, but rather by a previously unrecognized relationship between data diversity and prediction accuracy."
- Table 1 (p. 1018), correlation with OOD performance across the data sources:

| | metric | CRDS | simplified CRDS | dataset size |
|---|---|---:|---:|---:|
| Pearson | ROC-AUC | 0.790 | 0.534 | 0.603 |
| Pearson | balanced accuracy | 0.770 | 0.558 | 0.541 |
| Spearman | ROC-AUC | 0.452 | 0.262 | 0.476 |
| Spearman | balanced accuracy | 0.429 | 0.214 | 0.405 |

- The text quotes only Pearson r = 0.79 for CRDS against 0.60 for dataset size (p. 1020). In Spearman, dataset size is not worse than CRDS on ROC-AUC (0.476 against 0.452). The number of data sources behind each correlation is not stated in the main text (Fig. 3 shows eight). The authors say the exponents "were empirically fitted to this reaction class" and would need recalibration elsewhere (p. 1020). I read that as a risk that CRDS was tuned on the same results it explains.
- Effect of JnJ25 (SI Table 4 and 5, p. 17), ROC-AUC on the OOD clusters: all sources with JnJ25 0.81 (kNN, DRFP) and 0.80 (RF, DRFP); all sources without JnJ25 0.65 (kNN, DRFP); JnJ25 alone, with test substrates removed, 0.65 (kNN, DRFP). These are the best model per training source, so the three figures are not one model.
- JnJ25 has the largest number of unique reagent combinations among the sources and the second-largest number of unique substrate pairs, after JACS.25 (p. 1017, Fig. 3a; the exact values are read from the figure only).

### Calibration (p. 1019, Fig. 4)

- Confidence = |p − 0.5| + 0.5, in five bins from 0.5 to 1.0 (SI p. 15 to 16, eq. 3). This makes a confident failure as "confident" as a confident success.
- RF reaches ROC-AUC above 0.90 in the highest-confidence OOD predictions (p. 1019). The authors conclude that model architecture matters less than expected for one reaction type with about 27,500 reactions.

### Prospective validation (p. 1019 to 1020, Fig. 5)

**Experiment 1, rescue (Fig. 5a).**
- 11 aryl-amine pairs that had failed before: 3 of them across 24 conditions each, 6 in one condition each. The other 2 are described in the same sentence, and I could not read their count reliably from the print (p. 1019).
- They enumerated 1,092 reagent combinations (catalysts, bases and solvents with at least 400 training samples), ranked them by predicted confidence, and ran the top 4 per pair.
- Result: 27 of 44 reactions succeeded (yield above 10 %), and 10 of the 11 pairs (91 %) got a viable route.
- This has no control arm. The source-data file for Fig. 5a holds 118 reactions, not 44 (SI p. 16). The paper does not say what the other 74 are.

**Experiment 2, new chemical space (Fig. 5b).**
- Sampled from the virtual space of about 2.46 × 10^11 reactions. Aryl halides and amines were absent from training. "Entirely novel."
- Three groups of reactions, as the main text states them (p. 1020):

| group | success rate (yield above 10 %) | fold enrichment over the baseline |
|---|---:|---:|
| baseline: 4,800 reactions "selected via diversity, space density, pharmacological relevance and model uncertainty" | "around 19 %" | 1 |
| moderate confidence (below 0.85) | 21 % | 1.11 |
| high confidence (above 0.85) | 33 % | 1.64 |

- The bars in Fig. 5b carry the labels 225 and 40. The caption does not say what they count. I read them as the numbers of reactions in the two bins, which would be 40 reactions in the high bin, about 13 successes (my arithmetic from 33 % of 40). This is my reading and has to be checked in the paper or its data. The source-data file for Fig. 5b has 300 reactions (SI p. 17).
- The axis label reads "Probability bin, P < 0.85 and P > 0.85", while the text and SI call the same bins "confidence". With the confidence formula above the high bin could include confident predicted failures. The paper does not say which it is.

**What this is, plainly.** It is the closest published comparison to our own prospective-plate claim: model-picked reactions against a baseline set, success measured in the lab, in a space the model never saw. The reported uplift is modest: one in three of the high-confidence reactions worked, against about one in five of the baseline, a fold enrichment of 1.64. Four things limit the comparison:
- the baseline is not a random draw but a set chosen for diversity and model uncertainty;
- the high bin may hold only about 40 reactions, and no confidence interval is given;
- the success threshold is 10 % yield, not ours;
- no randomisation and no sample-size calculation (p. 1022: "no statistical method was used to predetermine sample size", and the experiments "were not randomized or blinded").

A small inconsistency: 21 % / 1.11 gives a baseline of 18.9 % and 33 % / 1.64 gives 20.1 % (my division). The two do not match "around 19 %" at the same time. I do not know how much is rounding.

The paper does not say which model made the prospective predictions. The production model of SI Section 5.5 (RF, split features) is the likely one. That is my guess.

## What carries over to this project

- **The test set and its label.** JnJ25 as test set, the 10 % label and the OOD design (ADR 041) all come from this paper. Their OOD split removes any test reaction that contains a seen substrate. Our strictest part of the JnJ25 test does the same by InChIKey (ADR 041 point 2).
- **Data diversity beats data size.** The authors' main claim, from a correlation over a handful of sources. It supports spending effort on a diverse unlabeled space and diverse positives rather than on volume. I treat it as a hypothesis: the Spearman values and the fitted exponents weaken it (above).
- **Reagent space.** Their models predict well only inside the reagent space they saw (p. 1020). Our BH positives come from the literature, where the reagent mix differs from JnJ25. That is a limit on how far a transfer result can be read.
- **The prospective numbers** give us a published yardstick for the plate (above).
- **Label noise.** Only 11.9 % of reactions sit in the 5 to 15 % band, so the 10 % threshold is less fragile than the 20 % threshold of Chemlex, where replicates scatter widely (see `zhong-2025-chemlex.md`). That is the authors' number, not mine.

## What does not carry over

- Their models see the reagents (catalyst, base, solvent). The question they answer is which condition to pick for a substrate pair. Ours is which substrate pairs to put on a plate. Their prospective test varies conditions and substrates together.
- JnJ25 was chosen by model uncertainty. Its success rate is not that of a random plate (ADR 041).
- ADR 046, in its strongest objection, gives the rounds as 2,304, 3,840 and 4,800 reactions. The SI gives 5,184 for round 3 (SI p. 9), and the three rounds then add up to 11,328, which is the JnJ25 count in ADR 041. The 4,800 in the ADR probably comes from the baseline group of Fig. 5b. I have not changed the ADR. An accepted ADR is not rewritten, so whether this needs a new record is Luka's call.
- The SI cites a different Zenodo record for the data (doi:10.5281/zenodo.17634928, SI p. 6) from the one in the Data availability statement (10.5281/zenodo.19636649, p. 1022). The version we pinned in ADR 041 is the second.

## What it changes for this project

- Add the prospective result to the paper's related work as the nearest published comparison, with its limits stated: 33 % against about 19 %, fold 1.64, baseline not random, success at 10 % yield, a small high bin.
- Our own prospective plate should say in advance how the control is drawn, how many reactions are in each arm, and report an interval. The Neves paper does none of the three.
- The BH test set stays as in ADR 041. The only paper-level facts that change a number elsewhere are the 5,184 (not 4,800) of round 3 and the second Zenodo record above.

## Numbers we may cite

| what | value | where |
|---|---|---|
| JnJ25 size | 11,328 reactions in three rounds of 2,304, 3,840, 5,184 | SI p. 9 |
| merged dataset | 27,497 reactions from 8 sources | SI p. 21 |
| active-learning virtual space | 186 aryl halides, 57 amines, 10,602 products; 43 Pd systems, 12 bases, 12 solvents; 65.6 million reactions | SI p. 7 to 8 |
| balanced accuracy on unseen substrates | 72 % after round 2, 80 % after round 3 | SI p. 9 to 10 |
| binary label | yield of at least 10 %; 11.9 % of reactions in the 5 to 15 % band | p. 1017, 1020 |
| CRDS correlation with OOD ROC-AUC | Pearson 0.790, Spearman 0.452; dataset size 0.603 and 0.476 | p. 1018, Table 1 |
| ROC-AUC on OOD clusters | with JnJ25 0.81, without 0.65 (kNN, DRFP, best per source) | SI p. 17, Table 4 |
| production model | RF, 500 trees, split features; ROC-AUC 0.847, balanced accuracy 0.767, F1 0.735 | SI p. 21 |
| RF in the top confidence bin | ROC-AUC above 0.90 | p. 1019 |
| rescue experiment | 27 of 44 reactions above 10 % yield; 10 of 11 pairs | p. 1019 |
| prospective virtual space | about 2.46 × 10^11 reactions (13 catalysts, 12 bases, 7 solvents, 12,252 aryl halides, 18,364 amines) | p. 1020 |
| prospective success rates | baseline (4,800 reactions) around 19 %; moderate confidence 21 % (fold 1.11); high confidence 33 % (fold 1.64) | p. 1020, Fig. 5b |
| plate reproducibility | 384 reactions in both formats: 228 within 5 points, 105 within 5 to 10, 51 within 10 to 13.2 | p. 1021 to 1022 |

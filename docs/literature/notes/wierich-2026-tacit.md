> **Agent summary, not yet checked by Luka.** Written on 2026-11-24 by a Claude agent from the PDF of the preprint. The PDF I was given ends at reference [38]: its printed page 11 stops there, so references [39] to [50] are not in my copy. That includes the references for Chemlex ([49]) and AIChemEco ([50]). Page numbers are the printed ones (the abstract page and the title page carry none; the introduction is p. 2). Read the paper before citing a detail.
>
> **Reference.** Nick Wierich, Niklas Dobberstein, Frank Glorius. *Implicit Learning: Reaction outcome prediction from positive-only data.* ChemRxiv preprint, posted 28 October 2026, doi:10.26434/chemrxiv.15011216/v1. Preprint, not peer reviewed (p. 1).
> **Licence.** Preprint CC BY 4.0 (p. 1). Code, model weights and training data: <https://github.com/GloriusGroup/tacit> (Data availability, p. 10); MIT licence and Zenodo record are in ADR 044, not in the PDF.
> **Date read.** 2026-11-24.

# Wierich, Dobberstein and Glorius 2026: TACIT, reaction outcome prediction from positive-only data

## What they did

TACIT is a graph-edit model that predicts the product of a reaction. It is trained only on successful reactions. It also learns to say "no reaction", and that signal separates successful from failed wells in HTE data.

**No constructed unlabeled set.** TACIT uses no U at all, real or virtual. Each positive reaction supplies its own negatives (p. 3): "TACIT uses the unchanged bond pairs of each positive reaction as implicit negatives during training." The question the model is asked at every step is which bond pair reacts. All the other bond pairs of the same molecular graph are the negatives.

**Elementary step (p. 4, Fig. 2A).** Break two bonds, leaving four loose ends. Reconnect them in pairs to form two new bonds. Only one bond pair of the whole graph takes part in each step.

**Blockspace (p. 4, Fig. 2B).** Preprocessing. Each atom-mapped reaction is written as a matrix problem on the bond-electron matrix. Breadth-first search finds the shortest sequence of elementary steps from reactants to product. Reactions with no solution (missing reactants, wrong products) drop out. On USPTO-MIT this removes 74,525 reactions from the train set (18.2 %) and leaves 334,510 (p. 6).

**Model (p. 4, Fig. 2C).**
- GATv2 message passing gives atom representations.
- An atom-pair MLP turns them into bond representations.
- A bond self-attention transformer and a bond-pair attention block give a score per bond pair.
- A separate stop action is added. The argmax picks the next action. If it is stop, the prediction ends. Otherwise the step is applied and the new graph, with the history of steps, goes back into the model.

**The stop loss (p. 5).** An auxiliary stop loss trains the model to rank the stop action below the reactive bond pair but above all unreactive bond pairs. "Both signals use positive reactions only, where the unreactive bond pairs of each recorded reaction serve as negatives."

**Reactivity score (p. 5).** "To rank inputs by reactivity, we compare 1 − P(stop) at the first step, corresponding to the probability the model assigns to a reaction taking place."

**Other stop actions (p. 5).** MEGAN, FlowER and Reactron also have a stop or no-edit action. In those it only marks the end of a reaction that has happened. TACIT's stop loss ranks it against all unreactive bond pairs, and that is what turns the first-step stop probability into a reactivity score.

**Training data and input (p. 5).** USPTO-MIT (Lowe; Jin et al.). Temperature, time, concentrations and equivalents are not in the data or the model input, so "predictions need to be interpreted as referring to conditions averaged over the training data".

## What the data is

**USPTO-MIT.** 334,510 training reactions after blockspace (p. 6). Test set: 40,000 reactions (Table 1, footnote d, p. 7).

**Chemlex (p. 6).** 11,669 wells, 272 acids and 231 amines (8,068 acid-amine pairs), 7 combinations of coupling reagent and base. A well is successful at conversion of at least 20 %. Negative: conversion below 20 %, 8,614 wells. Positive: 3,055 wells, which is 26 % of the wells (Table 2 footnotes, p. 7). The test sets are "not filtered in any way" (p. 6).

**AIChemEco (p. 6).**
- 47,015 wells, 66 acids, 70 amines, giving 632 acid-amine pairs.
- 94 combinations of coupling reagent, additive and base. DMF is the solvent in all wells.
- Successful at yield of at least 20 %. Positive: 28,062 wells, 60 % of the wells. Negative: 18,953 wells (Table 3 footnotes, p. 8).
- By my arithmetic, 632 of the 4,620 possible pairs (66 × 70) are present, and there are about 74 wells per pair on average.
- The authors' comment: "the same pair often succeeds under some conditions and fails under others", so the outcome of a well "depends heavily on these conditions" and the dataset is "a considerably more challenging benchmark than Chemlex" (p. 7).
- Citation, licence and version: [50] is not in my PDF. [n]

**Baselines (p. 6).** MEGAN, Molecular Transformer, LocalTransform, ReactionT5 and FlowER. Reactron could not be run because its code is not public. All except FlowER (published checkpoint, because it needs a mechanistic dataset) are retrained on the blockspace-filtered USPTO-MIT. ReactionT5 is fine-tuned from a checkpoint pretrained on the Open Reaction Database. The models that have no stop action (ReactionT5, Molecular Transformer, LocalTransform) use their confidence in the top-1 prediction as the reactivity score: the sequence probability of the greedy prediction, or the top-1 template score for LocalTransform (p. 6). Evaluation is in the "mixed" setting, where substrates and reagents sit together on the reactant side.

## Results as reported

**USPTO-MIT top-1 (Table 1, p. 7).**

| model | top-1 % |
|---|---:|
| TACIT | 77.8 |
| TACIT without stop loss | 80.4 |
| MEGAN | 80.5 |
| FlowER | 42.8 |
| Molecular Transformer | 81.7 |
| LocalTransform | 80.4 |
| ReactionT5 | 95.1 |

- The stop loss costs 2.6 points (p. 6).
- ReactionT5: 34,552 of the 40,000 test reactions (86.4 %) are in its pretraining data. Top-1 is 97.5 % on those and 80.4 % on the other 5,448 (Table 1, footnote d).

**Chemlex (Table 2, p. 7).** All 11,669 wells, label at 20 %, scored per well.

| model | ROC-AUC | PR-AUC | correct product % |
|---|---:|---:|---:|
| TACIT | 0.80 | 0.56 | 92.8 |
| TACIT without stop loss | 0.67 | 0.35 | 92.5 |
| MEGAN | 0.69 | 0.38 | 94.8 |
| FlowER | 0.50 | 0.26 | 85.3 |
| ReactionT5 | 0.69 | 0.41 | 91.7 |
| Molecular Transformer | 0.68 | 0.42 | 85.7 |
| LocalTransform | 0.64 | 0.37 | 94.0 |

A random ranking gives ROC-AUC 0.5 and PR-AUC 0.26 (the share of successful wells). FlowER's first-step stop probability is zero in 99.7 % of the wells, so it carries no signal (p. 7).

**AIChemEco (Table 3, p. 8).** All 47,015 wells, label at 20 %.

| model | ROC-AUC | PR-AUC | correct product % |
|---|---:|---:|---:|
| TACIT | 0.61 | 0.69 | 99.2 |
| TACIT without stop loss | 0.53 | 0.59 | 99.4 |
| MEGAN | 0.47 | 0.56 | 99.4 |
| FlowER | 0.51 | 0.60 | 82.6 |
| ReactionT5 | 0.47 | 0.58 | 98.0 |
| Molecular Transformer | 0.51 | 0.61 | 98.0 |
| LocalTransform | 0.51 | 0.59 | 99.3 |

A random ranking gives ROC-AUC 0.5 and PR-AUC 0.60. TACIT is "the only evaluated model that performs clearly above random" there (p. 8).

## What carries over to this project

- TACIT answers our question from the opposite side. We build an unlabeled space and ask a PU model to rank substrate pairs. TACIT builds nothing. It reads the failures that a positive reaction already contains. It has no unlabeled set, so there is no U whose distribution has to be matched to the literature, which is the problem of Kato and of Sakai and Shimizu. It also has no U to be wrong about.
- It is trained on positive-only literature data and scores Chemlex better than the baselines trained the same way. The published ROC-AUC 0.80 and PR-AUC 0.56 are the number our model has to be set against. ADR 044 already makes TACIT a required baseline on Chemlex. This note records the method and the numbers and does not decide anything.
- The Chemlex number is a ranking of wells by a score from the first step, without a threshold. That fits our metrics.

## What does not carry over

- Conditions are not an input (p. 5). TACIT's score for a well is a statement about the substrates, with conditions averaged over USPTO-MIT. On Chemlex that is fine, because there the conditions are few. On AIChemEco the outcome depends mostly on the conditions, and the score is only 0.61.
- The published numbers are per well, on all coupling reagents, with the label at conversion of at least 20 % (p. 6). Ours are HATU reactions only, with replicates combined (ADR 044). The two must not share a column.
- ReactionT5 was pretrained on ORD, which overlaps with USPTO-MIT test, as the paper says itself (p. 6 to 7). Its Chemlex number may carry leakage from ORD in a different way than the others. The paper does not discuss this for Chemlex.
- Preprint, version 1. Numbers may change in review.
- The paper does not say which data chose the released checkpoint. ADR 044 has that as its strongest objection. Nothing in the PDF answers it.

## What it changes for this project

- **Record the shape of AIChemEco**, because ADR 046 makes it the amide validation set: 47,015 wells, 66 acids, 70 amines, 632 pairs, 94 reagent combinations, DMF, 60 % successful at 20 % yield. Everything else about it is outside this PDF: licence, version, where to get it, citation. [n] All of that has to be recorded in the style of ADR 041 point 4 before it is read.
- **Our validation scores on AIChemEco will not be comparable with a substrate-pair claim.** The published results there (0.47 to 0.51 for every baseline, 0.61 for TACIT) are close to chance because conditions dominate. A model that sees only substrates should not be expected to do much better there. This agrees with ADR 046 point 8.
- **TACIT has no unlabeled set, so it has nothing to say about the plate-hit-rate claim.** It shows that positive-only data holds a ranking signal for HTE failures. It does not show that the signal raises the hit rate of a plate.
- The 0.80 is a number to beat, but only on its own terms until we have run TACIT on our rows (ADR 044 points 2 and 4).

## Numbers we may cite

| what | value | where |
|---|---|---|
| USPTO-MIT after blockspace | 334,510 reactions; 74,525 removed, 18.2 % | p. 6 |
| TACIT top-1 on USPTO-MIT | 77.8 % (80.4 % without stop loss) | p. 7, Table 1 |
| Chemlex as used by the authors | 11,669 wells, 272 acids, 231 amines, 8,068 pairs, 7 reagent combinations; 3,055 positive, 8,614 negative | p. 6 to 7 |
| TACIT on Chemlex | ROC-AUC 0.80, PR-AUC 0.56 (random 0.5 and 0.26) | p. 7, Table 2 |
| best baseline on Chemlex | ROC-AUC 0.69 (MEGAN, ReactionT5), PR-AUC 0.42 (Molecular Transformer) | p. 7, Table 2 |
| AIChemEco as used by the authors | 47,015 wells, 66 acids, 70 amines, 632 pairs, 94 reagent combinations, DMF; 28,062 positive, 18,953 negative | p. 6 and 8 |
| TACIT on AIChemEco | ROC-AUC 0.61, PR-AUC 0.69 (random 0.5 and 0.60) | p. 8, Table 3 |
| baselines on AIChemEco | ROC-AUC 0.47 to 0.51 | p. 8, Table 3 |
| ReactionT5 and ORD | 34,552 of 40,000 USPTO-MIT test reactions (86.4 %) in ORD pretraining | p. 7, Table 1 footnote d |

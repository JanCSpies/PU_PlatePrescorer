> **Agent summary, not yet checked by Luka.** Written on 2026-11-24 by a Claude agent from the full PDF (8 pages, including the proof in Appendix A). Page numbers are the printed AAAI page numbers, 4838 to 4845. Read the paper before citing a detail.
>
> **Reference.** Tomoya Sakai, Nobuyuki Shimizu. *Covariate Shift Adaptation on Learning from Positive and Unlabeled Data.* Proceedings of the Thirty-Third AAAI Conference on Artificial Intelligence (AAAI-19), 2019, pp. 4838 to 4845, doi:10.1609/aaai.v33i01.33014838.
> **Licence of the data.** MNIST, LIBSVM and IDA benchmark sets, 20 Newsgroups (tiny version) (p. 4843 to 4844). Nothing is redistributed here. Licence of the PDF itself: copyright AAAI 2019, no open licence stated.
> **Date read.** 2026-11-24.

# Sakai and Shimizu 2019: PU learning under covariate shift

## What they did

They train a classifier from positive and unlabeled data when the input distribution at test time differs from the one at training time, and the input-output relation stays the same.

**Setting (p. 4839).**
- Three samples: positives from the training distribution, P_tr; unlabeled from the training marginal, U_tr; unlabeled from the test marginal, U_te. No test positives and no negatives.
- Covariate shift: p_tr(y | x) = p_te(y | x) but p_tr(x) ≠ p_te(x).
- Importance function w(x) = p_te(x) / p_tr(x).

**PUc risk (eq. 5, p. 4840).** The PU risk of du Plessis et al., with both terms multiplied by w(x):
R_PUc(g) = π_Ptr E_Ptr[ℓ̃(g(x)) w(x)] + E_Utr[ℓ(−g(x)) w(x)].
The paper shows it is an unbiased estimate of the PU risk on the test distribution (p. 4840). Positives from the test side are not needed. A new unlabeled sample from the test side is.

**The discussion paragraph and footnote 2 (p. 4840).**
- The weighted average over U_tr can be replaced by an unweighted average over U_te. That is the variant that later gets the name PUc-te.
- They say the unweighted version "will give a stable estimate of the risk since importance-weighting reduces the number of samples for estimation".
- Footnote 2: "suppose 20% of samples are important and 80% of samples are less important from the viewpoint of values of an importance function. In this case, the method ignores 80% of samples and trains a classifier by using only 20% of samples for covariate shift adaptation."
- In their preliminary experiments the weighted version still classified better. Their guess: the estimated weights are inexact, so the loss on the positives is biased by the weights, and it is better when the unlabeled loss is biased the same way (p. 4840). This is a guess, not shown.

**Which shift needs weighting (Section 3.2, p. 4840 to 4841).**
- Positive-only shift (p(x | y=+1) changes, p(x | y=−1) does not): weighting is necessary, unless the class-prior ratio exactly cancels the positive density ratio. Otherwise the first term of the PUc risk is biased.
- Negative-only shift (p(x | y=−1) changes, p(x | y=+1) does not): no weighting needed. The PUc-te risk, π_Pte E_Ptr[ℓ̃(g)] + E_Ute[ℓ(−g)] (eq. 7), is enough. It needs the test class prior π_Pte.
- Prior probability shift gives the PUw risk (eq. 8), which equals PUc-te. The difference between the two is whether p(x | y=−1) is the same on both sides.

**Implementation (Section 3.3, p. 4841 to 4842).**
- Class prior of the training data by kernel mean embedding (Ramaswamy, Scott, Tewari 2016).
- w by RuLSIF, the relative unconstrained least-squares importance fitting. The α-relative ratio w_α = p_te / ((1−α) p_tr + α p_te) is bounded by 1/α when α > 0, and equals w at α = 0. α trades efficiency against consistency.
- Squared loss ℓ(m) = (1−m)²/4. Linear-in-parameter model, closed-form solution. Hyper-parameters by importance-weighted cross-validation, 5-fold (p. 4842).
- Theorem 1 (p. 4842): the parameter error and the risk error go as O_p(1/√n_Ptr + 1/√n_Utr), if π_Ptr and w are known. Proof in Appendix A.

## What the data is

- Synthetic 2-d Gaussians (p. 4842 to 4843). 400 positives and 700 unlabeled from training, 700 unlabeled from test.
- MNIST, even digits positive. The shift is made by changing how often the digit subclasses are drawn: with probability 0.1 positives come from "0" and "2", with 0.9 from "4", "6", "8", and the rates are swapped on the test side (p. 4843). Same for the negatives. n_Ptr = 100, n_Utr = 500, n_Ute = 500.
- Seven benchmark sets: banana, susy, ijcnn1, comp-rec, comp-sci, comp-talk, a9a. The shift is made by splitting at the median distance from the mean and drawing 0.9 / 0.1 from each half for training and test (p. 4844). n_Ptr = 300, n_Ntr = 300, n_Utr = 700, n_Ute = 700.
- In every experiment π_Ptr = π_Pte = 0.5 (p. 4842). Misclassification rate, 100 trials.

## Results as reported

| shift (MNIST, p. 4843, Table 1) | PUc | PU | PUc-te |
|---|---:|---:|---:|
| positive-only | 31.68 | 33.66 | 47.12 |
| negative-only | 30.66 | 32.89 | 19.89 |

| benchmark (p. 4844, Table 2), misclassification % | PUc | PU |
|---|---:|---:|
| banana | 24.6 | 26.4 |
| susy | 40.1 | 40.1 |
| ijcnn1 | 46.0 | 48.1 |
| comp-rec | 21.4 | 24.7 |
| comp-sci | 22.0 | 25.1 |
| comp-talk | 15.9 | 20.3 |
| a9a | 21.8 | 23.5 |

The gain of PUc over plain PU is 0 to about 4 points. On susy it is nil, and on ijcnn1 PUc at 46.0 is close to chance. The supervised reference with weights (PNc) is much lower on most sets, for example 6.4 on comp-rec and 41.8 on ijcnn1 (p. 4844, Table 2).

## What carries over to this project

- The literature-to-plate difference is a covariate shift if the same substrate pair succeeds or fails the same way whoever runs it. In the literature our P is real positives; the plate is a matrix of substrate pairs, U_te in Sakai's terms.
- Our shift is a **positive-only** one in their sense: the substrates that the literature reports as working are not distributed like the ones on a plate. For that case their analysis says weighting is necessary, and the simple swap to the target unlabeled set (PUc-te) is biased. Table 1 shows PUc-te at 47.12 %, near chance, there.
- Footnote 2 says in one sentence what goes wrong when the weights are peaked: most samples stop counting.

## What does not carry over

- Three samples are assumed: P_tr, U_tr and U_te. We have P from the literature and a virtual U. We have no unlabeled sample of the literature's own marginal. So w = p_te / p_tr cannot be fitted as in the paper. This is my reading, not something the paper says.
- Same p(y | x) on both sides. In a plate the conditions, the scale and the label definition differ from the literature. I have no measurement that says p(y | x) is the same.
- π_Ptr and π_Pte are both 0.5 in every experiment (p. 4842), and Theorem 1 assumes both are known. Ours are neither equal nor known.
- The shifts are mild and made by subclass reweighting. The gain over PU is small even there.

## What it changes for this project

**PUc is not usable for us as published.** The reason is a count, not a theory. Two independent counts today fitted density-ratio weights between our inventory frame (the compounds on the shelf, the plate's side) and the literature frame, for each of the four roles (amide acid, amide amine, BH electrophile, BH amine). The memos are `scratch/u_space_counts_20261124/claude/memo.md` and `codex/memo.md`, "Count A".
- The two frames are separable. The classifier AUC is 0.93 to 0.97 in the Claude count, and heavy-atom count alone gives 0.86 to 0.92.
- With full-structure weights from a logistic model the effective sample size is below 1 % of the literature sample in both counts (Claude 0.02 to 0.15 %, Codex 0.03 to 0.24 % on held-out literature).
- With gradient-boosting weights it is 3 to 6 % in the Claude count, and 9 to 21 % with weights from size alone.
- Under 1 % is the situation of footnote 2 pushed to the end. In the Codex count the effective sample is 5.7 to 34 molecules per role. The weights are estimated from 95 to 145 stock molecules per fold, so even these figures are rough.
- Both memos conclude that the target is not contained in the literature's support, and that reweighting does not fill a support gap.

So what I can say today: PUc with full-structure weights is out. Three things I have not tried or do not know:
- RuLSIF with α > 0 (weights bounded by 1/α) was not measured. It would flatten the weights, but at α > 0 it no longer corrects the shift exactly (p. 4841). I would have to measure what it does to the effective sample size before using it.
- PUc-te does not fit our shift (above).
- Commands and numbers go into the journal before they are quoted. [n]: re-run both counts first.

This note supports one sentence in the paper: the difference between literature and plate is a covariate shift, and the standard fix by importance weighting is not available at the effective sample size we measure.

## Numbers we may cite

| what | value | where |
|---|---|---|
| MNIST positive-only shift, misclassification % | PUc 31.68, PU 33.66, PUc-te 47.12 | p. 4843, Table 1 |
| MNIST negative-only shift, misclassification % | PUc 30.66, PU 32.89, PUc-te 19.89 | p. 4843, Table 1 |
| seven benchmarks, PUc vs PU | see table above | p. 4844, Table 2 |
| sample sizes, MNIST experiment | n_Ptr 100, n_Utr 500, n_Ute 500 | p. 4843 |
| sample sizes, benchmarks | n_Ptr 300, n_Ntr 300, n_Utr 700, n_Ute 700 | p. 4844 |
| class priors in all experiments | π_Ptr = π_Pte = 0.5 | p. 4842 |
| convergence rate | O_p(1/√n_Ptr + 1/√n_Utr) | p. 4842, Theorem 1 |
| footnote on discarded samples | 20 % important, 80 % ignored (their example) | p. 4840, footnote 2 |
| bound of the relative ratio | 1/α for α > 0 | p. 4841 |

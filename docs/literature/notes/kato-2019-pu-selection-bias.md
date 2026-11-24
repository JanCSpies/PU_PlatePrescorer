> **Agent summary, not yet checked by Luka.** Written on 2026-11-24 by a Claude agent from the full PDF (17 pages, main text and appendices A to E). Page numbers are the page numbers printed in that PDF. Read the paper before citing a detail.
>
> **Reference.** Masahiro Kato, Takeshi Teshima, Junya Honda. *Learning from Positive and Unlabeled Data with a Selection Bias.* ICLR 2019 (conference paper, "Published as a conference paper at ICLR 2019"). No DOI is printed on the PDF. Code: <https://github.com/MasaKat0/PUlearning> (footnote 1, p. 7).
> **Licence of the data.** The paper uses UCI and LIBSVM sets, MNIST, CIFAR-10 and a SwissProt document set (p. 7). Nothing is redistributed here. Licence of the PDF itself: not stated.
> **Date read.** 2026-11-24.

# Kato, Teshima and Honda 2019: PU learning with a selection bias

## What they did

They drop SCAR (selected completely at random, p. 1) and ask what can still be learned from positives and unlabeled data when the labeled positives are not a random sample of all positives.

**Setting (p. 2).**
- Case-control. Positives are drawn from p(x | y=+1, o=+1). Unlabeled data are drawn from the marginal p(x). Negatives are never labeled. o=+1 means "observed".
- Selection bias means p(x | y=+1) differs from p(x | y=+1, o=+1).
- The class prior π = p(y=+1) is assumed known. They say it cannot be estimated with a guarantee in this setting (p. 2).

**The identification problem (p. 3).** Under SCAR the posterior is p(y=+1 | x) = π p(x | y=+1, o=+1) / p(x). Without SCAR the numerator is not available, so the posterior is not identifiable. They give up on the posterior and aim for its order ("partial identification", p. 3).

**Assumption 1, invariance of order (p. 3).** For all x_i, x_j: p(y=+1 | x_i) ≤ p(y=+1 | x_j) if and only if p(o=+1 | x_i) ≤ p(o=+1 | x_j). SCAR is a special case.

**What is identified (p. 3 to 4, Appendix A p. 13).**
- The density ratio r(x) = p(x | y=+1, o=+1) / p(x), eq. (1).
- Appendix A shows r(x) = C · p(o=+1 | x), with C = 1 / p(y=+1, o=+1). So r is the labeling propensity, up to a constant. It is not the posterior.
- Theorem 1 (p. 4): if Assumption 1 holds, r orders the inputs like the posterior does. The whole result rests on Assumption 1. Nothing in the data can check it.

**Threshold (p. 4).** θ_π is the value where the share of inputs with r above θ_π equals π (eq. 2). Theorem 2: at θ_π precision equals recall (the breakeven point). In practice θ_π is set on held-out or test inputs by calling the top π share positive (eq. 9, p. 7).

**Estimators of r (p. 5 to 6).**
- Pseudo classification risk with log loss (eq. 4): the PU risk with the positive expectation taken over the biased sample. Theorem 3 (p. 5, proof in Appendix C): its minimiser is π p(x | y=+1, o=+1) / p(x) where that lies in [ε, 1−ε], and is clipped to ε or 1−ε outside. So r̂ = f̂ / π. A non-negative version for deep nets follows Kiryo et al. (eq. 6).
- Direct density-ratio fitting by uLSIF, least-squares importance fitting (eq. 7 and 8, p. 6). Closed-form solution, leave-one-out score available.
- Models: linear-in-parameter with Gaussian-kernel basis for the linear experiments (eq. 10, p. 7); an MLP and an all-convolutional net for MNIST and CIFAR-10; a 5-layer MLP for the text data (Appendix D, p. 15).

## What the data is

All of it is outside chemistry.

| experiment | data | how the bias is made | p. |
|---|---|---|---|
| synthetic | two Gaussians, N(1, 2²) and N(−1, 2²); 1,000 positives, 10,000 unlabeled; π = 0.3 and 0.7 | p(x \| o=+1, y=+1) ∝ p(y=+1 \| x)^10 | 8 |
| six benchmarks | mushrooms, shuttle, pageblocks, usps, connect-4, spambase | p(o=+1 \| x, y=+1) ∝ p(y=+1 \| x)^20, with p(y \| x) from logistic regression; 400 positives, 800 / 1,600 / 3,200 unlabeled, π in {0.2, 0.4, 0.6, 0.8}, 100 runs | 8 |
| MNIST, CIFAR-10 | even digits positive; airplane, automobile, ship, truck positive | p(o=+1 \| x, y=+1) ∝ p(y=+1 \| x)^10 | 9 |
| RealData | SwissProt document set from Elkan and Noto; 2,453 labeled positives and 4,906 unlabeled; 348 of the unlabeled are positive, so π = 0.0709; bag-of-words, 78,894 dimensions | natural. The unlabeled examples were labeled later by Das et al. (2007) | 10 |

In every constructed case the selection is a monotone function of the true posterior. So Assumption 1 holds by construction. The experiments cannot show that it holds in real data. Only RealData is natural, and there the authors do not test the assumption either.

## Results as reported

- Table 2 (p. 9): error rates of PU, PUSB and DRSB on the six benchmarks. PUSB and DRSB are mostly lower than PU. It is not uniform: pageblocks at π = 0.2 gives PU 39.5 / 39.6 / 39.6 and PUSB 41.6 / 42.5 / 43.7 for 800 / 1,600 / 3,200 unlabeled, while DRSB is 23.1 / 23.1 / 22.2.
- Figure 2 (p. 9): nnPUSB has lower test error than nnPU on MNIST, CIFAR-10 and RealData. Values are read from curves, no table.
- With the estimated prior 0.1095 (KM2 of Ramaswamy et al., true 0.0709) the method still beats nnPU on RealData (Section 5.4, p. 10, Figure 3).
- With wrong priors 0.0209, 0.1209, 0.1709, 0.2709 the error of nnPUSB rises less than that of nnPU, and the precision-recall gap widens as the prior is further off (Appendix E, p. 15 to 17).

## What carries over to this project

- The language. Our literature positives are a biased sample of all working reactions. Kato's setting is the clean statement of that: positives from p(x | y=+1, o=+1), unlabeled from a marginal.
- What a PU score is then. A score trained to separate labeled positives from the unlabeled sample estimates the density ratio r(x) = p_lit(x) / p_U(x). With our virtual unlabeled space, p_U is the enumerated space, not the population the literature came from. So r says how much more typical a substrate pair is in the literature than in our enumeration. By itself that is a reporting-and-availability signal.
- For a plate we only need a ranking. Kato's Theorem 1 would give one, if Assumption 1 held. The threshold step needs π, and we do not need it for a ranking.

## What does not carry over

- Assumption 1 is the weak spot, and it is untestable from P and U alone. Their experiments build it in.
- Their unlabeled set is a sample of the same marginal p(x) that the positives came from. Our unlabeled set is an enumerated space with a different support. That is a second shift on top of the selection bias, and Kato does not treat it (Sakai and Shimizu 2019 does, see `sakai-2019-pu-covariate-shift.md`).
- The class prior π is assumed known and the threshold depends on it (p. 2, p. 7). In our setting the plate hit rate is the unknown we want to raise.
- The classifier h(x) = sign(r̂ − θ) is not our output. We rank.

## What it changes for this project

**We must not lean on invariance of order.** I measured it on our own literature today in two independent counts (`scratch/u_space_counts_20261124/claude/memo.md` and `codex/memo.md`, "Count B"). The test is a proxy: the Spearman correlation between how often a substrate pair is reported and its median reported yield. If the assumption held, that correlation should be clearly positive.

| count | Spearman, reporting frequency vs median yield | command |
|---|---|---|
| Claude | amide 0.02 to 0.04 per source once the zero-filled placeholder yields are removed; BH 0.05 to 0.08, and about 0 under Pd; the pooled amide 0.17 is an artefact of the placeholders | `sbatch -J b --mem=24G cluster_jobs/run_py.sbatch b_counts.py`, run from `scratch/u_space_counts_20261124/claude/` |
| Codex | +0.04 to +0.14 across its sensitivity rows | script in `scratch/u_space_counts_20261124/codex/`; exact command [n] |

Both are weak. The two counts differ in size and I have not reconciled them. Both memos say the test is only a proxy: a frequently reported pair is also an easy pair, the same reaction sits in several sources, and reported frequency is not a labeling probability. So the result is "no support found", not "the assumption is false". For the paper this means:
- Kato's Theorem 1 is not a justification for ranking by a PU score. If I cite it, I cite it as what would have to be true.
- The claim that the PU ranking tracks reactivity stands or falls on the validation reads and on the prospective plate, not on this theory.
- The numbers above move into the journal with their commands before any of them is quoted. [n]: re-run both before citing.

## Numbers we may cite

| what | value | where |
|---|---|---|
| RealData size | 2,453 labeled positives, 4,906 unlabeled, 348 positives among the unlabeled | p. 10 |
| RealData class prior | 348 / 4,906 = 0.0709 (paper's own figure) | p. 10 |
| class prior estimated by KM2 | 0.1095 | p. 10 |
| benchmark design | 400 positives; 800, 1,600, 3,200 unlabeled; π in {0.2, 0.4, 0.6, 0.8}; 100 runs | p. 8 |
| selection strength | exponent 10 (synthetic, MNIST, CIFAR-10), 20 (six benchmarks) | p. 8 to 9 |
| Theorem 1 | order of r equals order of p(y=+1 \| x) under Assumption 1 | p. 4 |
| Theorem 2 | precision equals recall at θ_π | p. 4 |

# Sampling intervals and memory in population counts

<!-- summary:start -->
**In short.** When people refresh independently, coarse sampling hides variation in their draw probabilities but leaves variation in their clock rates visible. With continuous observation the path bound extends to bounded interactions, even when the full population mixes slowly.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Sampling a stationary population

Each of N independent binary individuals refreshes at a personal Poisson rate. Write G for the population variance of rates and V for that of the probabilities of drawing one. Keep rates in a fixed compact subinterval of the positive axis and probabilities away from zero and one. Compare with a time-homogeneous Markov law on counts sharing the initial law.

At spacing Δ at most one, over time T at least two, the best path error in total variation has order min(1, √T (G + V/(1 + NΔ))). Zero spacing means observing every jump. The [equal-rate case](sampling.md) uses an [erasure estimate](erasure.md). The [joint calculation for rates and probabilities](rates-and-resolution.md) shows why the signals cannot cancel.

For [interacting individuals](PROOF.md), multiply each personal odds parameter by a common function of the number of other ones. Keep all rates, personal odds and multipliers bounded above and away from zero. Under continuous observation replace the signal by the sum of the variances of personal odds and rates. The constants are independent of mixing time. The [example](check.py) enumerates stationary configurations and verifies detailed balance.

## Prior work

Anari et al., Theorem 5 (α = 1), on entropic independence controls information under subsampling. The count comparison separates clock variation from composition effects and the interacting proof uses a conditional contraction within each count.

[Source 1](https://arxiv.org/pdf/2106.04105)

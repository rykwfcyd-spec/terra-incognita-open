# Predicting group counts without the elapsed time

<!-- summary:start -->
**In short.** The first-step allocation bound is attained only for two and three steps. In a second limit of weak retention, the information bound is attained exactly for composite horizons of at least nine steps.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Two bounds on path overlap

Divide N people into at most M groups. Each keeps a bit with probability r or redraws a fair bit. Retentions are quantiles of a positive continuous density on [a,b] inside (0,1). Specify the initial counts and draw configurations uniformly within each group. Maximize the worst overlap (one minus total variation) with the joint count path over H ≥ 2 steps, choosing the groups and one homogeneous Markov kernel on counts.

First let M and N/M⁴ tend to infinity at fixed H and fixed density. The [first-step bound](clock-matrix.md) is (1−1/H)^(H−1)/H. A second [information bound](clock-information.md) tends to H^(−H/2) as b decreases to zero. The [classification](period-classification.md) compares the population limits with this second bound. Setting all retentions to zero before taking the population limit gives exact prediction.

For [growing H](joint-slope.md) after the population limit, b=c/H for constant c>0 gives a ratio to H^(−H/2) of order H^(c/2) / (log H)^(c/4). The [proof index](PROOF.md) gives the finite checks.

## Prior work

Bian and Abate, Theorems 4 and 5, analyze trace distance via approximate bisimulation. Here one optimizes a single count kernel simultaneously for all starting counts.

[Source 1](https://arxiv.org/pdf/1701.04547)

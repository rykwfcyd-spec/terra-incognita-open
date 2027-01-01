# How long a count-only transition law stays accurate

<!-- summary:start -->
**In short.** Independent binary individuals retain their states at different rates. At equilibrium the best first-order path error grows as the retention variance times the square root of the observation length until it reaches constant order. A prescribed starting count introduces a separate error.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Three starting conditions

At each step individual i keeps its binary state with probability rᵢ and otherwise draws a new Bernoulli state. The individuals update independently. Keep all retentions below a fixed bound less than one and the common draw probability strictly between zero and one. Observe only the number of ones. A competitor uses one time-homogeneous transition matrix on counts for H steps, with the same initial count law.

Write V for the population variance of retention and D for the sum of absolute deviations from its mean. Up to constant factors, the best path error in total variation is the smaller of one and the sum of two terms. The first is √(H−1)V. For H at least two the second is zero at equilibrium, √N V for uniform allocation at the worst count and D/√N for the worst allocation. For one step only the worst allocation pays a cost.

The [path bounds](PROOF.md) use [fixed-horizon comparisons](collective-law.md). With [different draw probabilities](unequal-equilibria.md), a swap can affect the variance even when it preserves the mean. The [overlap estimate](separation.md) identifies when the path laws separate.

## At the critical scale

The [equilibrium limit](critical-profile.md) depends on the whole distribution of rates weighted by contributions to V. It uses [memory truncation](memory-length.md). Two populations with the same mean and variance give different limits in the [calculation](check.py).

Now let draws be fair and a vanishing fraction f of people share a retention r that tends to zero, with everyone else redrawing each time. Keep √N f r² and √H V convergent to positive limits and r√(2 log H) convergent, possibly to infinity. The same count can demand different transitions at the start and one step later. The [initial conflict](transient-profile.md) and [joint limit](joint-profile.md) give the minimax compromise. The equal mixture increases path error when the exposure parameter D lies at or below the crossover defined in the joint limit.

## Prior work

Strong Rayleigh conditioning and stochastic covering give the finite-memory estimate. The path comparison optimizes over all homogeneous first-order count laws.

[Source 1](https://arxiv.org/pdf/0707.2340) · [Source 2](https://arxiv.org/pdf/1108.0687)

[Equations (6) and (7) on Markov approximation](https://arxiv.org/pdf/1608.04637) identify the conditional kernel for stationary relative entropy rate. Here the overlap and total variation bounds concern finite paths.

[Geiger et al., Lemma 3, equation (22)](https://arxiv.org/pdf/1304.6603) gives the equilibrium conditional kernel by taking the aggregate map to be the sum of states.

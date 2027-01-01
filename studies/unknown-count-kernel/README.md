# Testing a Markov law from one count trajectory

<!-- summary:start -->
**In short.** With a fixed positive memory signal, a single count trajectory separates independent heterogeneous individuals from every homogeneous first-order count chain exactly when its length grows faster than the fourth root of the population.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Exchanging two marked paths

Each person either keeps a binary state or draws again from a personal Bernoulli law. Start at product equilibrium. Keep the refresh probability and both draw probabilities bounded away from zero. The [proof](PROOF.md) defines the memory signal L from pairwise differences in retention and redraw rates. Assume a fixed positive lower bound on L.

The null allows every initial distribution and every time-homogeneous transition matrix on counts. Any path without a repeat can have probability one under this null. For longer observations, look for four interior visits in the order A, B, A, B. Exchange the two paths from A to B. The statistic changes sign while every transition count stays fixed. Summing over markings avoids conditioning on which repeat was selected.

The [check](check.py) enumerates short paths and groups the scores by endpoints and directed transition counts. It also tests the positive covariance for a pair with unequal retention.

## Prior work

Diaconis and Freedman exchange two blocks on page 125, before Proposition 27. Besag and Mondal condition on sufficient statistics. Moving the marks with the blocks and summing over all markings produces a centered test statistic.

[Besag and Mondal](https://pubmed.ncbi.nlm.nih.gov/23432148/)

[Diaconis and Freedman](https://projecteuclid.org/journals/annals-of-probability/volume-8/issue-1/De-Finettis-Theorem-for-Markov-Chains/10.1214/aop/1176994828.pdf#page=11)

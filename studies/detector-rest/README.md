# Recovering shared inputs through random detector rest times

<!-- summary:start -->
**In short.** Dependent recordings from two detectors identify every shared Poisson rate at finite lags and the recovery laws, even with unbounded rest times. Independent recordings leave the single-detector ambiguity intact.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Independent rest after a hit

Each integer time at either detector has a private Poisson count. Each pair of times within a finite lag bound has a shared Poisson count. All these counts are independent, and each total input has positive finite mean. A live detector records a hit for positive input and rests for a fresh independent number of slots. Missed inputs never extend a rest.

Rates and rest laws repeat with an unknown integer period. Observe the joint binary record in periodic operation with finite residual rests. The lag bound can be unknown. [Recovery](recovery-complete.md) first identifies the marginal latent hit probabilities and post-hit distributions, then uses runs of shortest gaps to recover shared rates. If the records are independent, all shared rates vanish.

For example, immediate recovery and hit probability 1/2 give the same gaps as hit probability 3/4 with zero rest of probability 2/3 and a positive geometric rest otherwise. The [calculation](check.py) convolves the two waiting times exactly. [Sampling](recovery-samples.md) distinguishes independent windows from one long run.

## Prior work

The result of Kiefer et al. supplies a finite word test for weighted automata. Identification with unbounded rest uses arbitrarily long positive-probability record patterns.

[Source 1](https://lmcs.episciences.org/908/pdf#page=5) · [Source 2](https://arxiv.org/pdf/1004.4864)

# A lamp that forgets quickly can require perfect hidden dependence

<!-- summary:start -->
**In short.** The colors of this lamp lose their dependence on the past exponentially fast. Yet in every equilibrium machine that makes the record, two hidden states taken any time apart can be distinguished perfectly from two independent draws. Dropping equilibrium permits a countable machine that converges uniformly to stationarity.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Exact calculation](check.py)

The more time passes, the less the lamp's past tells us about its future. Even for very rare events, their joint probability divided by the product of their separate probabilities approaches one exponentially fast. Could some machine in equilibrium that makes this record forget its own past as well?

## What no equilibrium machine can forget

For the binary lamp constructed here the answer is **no** in a precise sense. Pick any two times, as far apart as desired. In every continuous-time equilibrium realization the pair of hidden states has a property with probability one that two independent states would have with probability zero. Their total variation distance from independence stays at its maximum. The maximum covariance of two events, as a supremum, also stays at **1/4**.

The [construction](PROOF.md#2-the-circle-machine) has a pointer. It can take a step of an irrational angle around a square and it can forget which of three or five roots gave its present phase. Raising its direction to the fifteenth power removes both root ambiguities. Two copies of that direction at different times must differ by one of a countable list of rotations. Two independent uniform angles never satisfy this restriction.

A slow extra pointer could always be added to a fast machine. [The crucial step](PROOF.md#3-the-entire-machine-is-a-factor) proves that every equilibrium machine making the record contains this pointer and its transition law. Here equilibrium means ordinary time reversal with no state exchange, and the machine may have any standard Borel state space.

## What the colors forget

Only the first seven angular harmonics and the constant enter predictions on the square. On these functions the same [motion has a positive spectral gap](PROOF.md#5-what-the-record-can-remember). For every pair of events in the observed past and future, separated by time $`t`$, the difference between their probability ratio and one is at most $`(187753/168)e^{-t/212}`$. The slowly changing functions responsible for the hidden dependence have much higher frequencies.

## Letting the machine run out of equilibrium

Keep the clock and the entire color law. Now a [countable machine](PROOF.md#6-a-countable-machine-that-forgets-its-state) can converge uniformly exponentially fast to its stationary distribution. Certain routes look identical in color, even when observed along the way. Matching a randomly planned route of **28 circuits** allows a fresh start from one of eight phases. The exact probability of this opportunity is extremely small. The construction demonstrates uniform convergence, with no practical speed guarantee. It uses one-way transitions.

In [the follow-up](../reciprocal-mixing/README.md), every transition has a reverse and the same record can be made with arbitrarily small positive entropy production. A fixed time to forget forces a positive cost.

## Reading at intervals

In continuous time, even dropping equilibrium cannot give a finite chain for this record. A continuous-time equilibrium machine matching the joint distribution of **315** consecutive equally spaced readings must already have the full pointer. Yet if the hidden chain is required to take just one step per reading, [finite reversible sampling](../finite-sampling/PROOF.md) works for every positive spacing.

## Reproduction

Run **python -B check.py** in this folder. The calculation uses exact arithmetic to check the bound for visible events and the cancellation of all **14** signed nonconstant frequencies in the planned routes. [The proof](PROOF.md) gives the statements for all times, words and competing equilibrium machines.

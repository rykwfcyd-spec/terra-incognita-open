# Any positive sampling interval permits a finite equilibrium chain

<!-- summary:start -->
**In short.** Fix any positive minimum time between readings. If the record of an equilibrium process has finite prediction rank, one finite matrix exponential reproduces every word probability for all allowed sequences of gaps. The minimum state count at a fixed spacing tends to the continuous-time minimum as the spacing shrinks.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Exact examples](check.py)

Suppose a hidden machine in continuous time is in equilibrium. It shows finitely many letters, one determined by its current state. If finitely many independent predictions describe the record, **every fixed positive sampling interval permits a finite reversible chain** that makes the entire sampled record. Its hidden states can be completely different from those of the original machine.

## The two clocks

At a fixed interval the new chain takes one step per reading. It gets every probability right, for strings of every length. A machine required to run in continuous time between readings can still need infinitely many states. The [example with a hidden circle](../hidden-mixing/README.md) has just this property.

Fix the shortest permitted gap, say one second. The gaps can now vary from one reading to the next. [One finite matrix exponential](EXPONENTIAL.md) gives the transition probabilities for every gap of at least one second, even when the original motion includes diffusion. Two seconds followed by three give exactly the same transition as five seconds on every hidden state. The construction works for any positive minimum gap.

## Why the construction works

Inserting letter conditions at different instants inside a wait gives many ways to split its transition probabilities. A signed sum of these ways acts on all predictions as an independent redraw of the state. Subtract a small amount of that sum and add a true independent redraw. The [resulting kernel](PROOF.md#adding-independent-replacement-at-a-fixed-lag) keeps every prediction and leaves a positive allowance for every transition. Group states with nearly identical predictions and use that allowance to [correct the errors exactly](PROOF.md#3-exact-finite-compression-with-a-small-correction).

For a single exponential we need a positive allowance throughout a time interval. [The proof](EXPONENTIAL.md#2-what-a-separating-functional-would-have-to-satisfy) considers the obstruction that would exist if every attempt failed. [Auxiliary states](DELAY.md) force its distribution at a cut to give little mass to every set of small stationary probability. Averaging two lengths of time then rules out the obstruction.

## As the gap shrinks

The smallest number of states tends to the minimum for a continuous-time equilibrium chain. If the latter is finite, the counts eventually agree exactly. If it is infinite, no fixed number suffices at arbitrarily small gaps. [The proof](PROOF.md#5-what-happens-as-the-clock-gets-finer) needs no upper bound on transition rates.

## A clock read too early

Run **python -B check.py** in this folder. It checks two rational examples on a three-site path. In the first, all **16** ways of prescribing colors at four interior times together span the **9** dimensions of the matrix space. In the second, one change of coordinates preserves all measured probabilities for allowed gaps. Its exponential has a negative entry at time $`\log(10/9)`$, but all entries are at least $`21/400`$ from time $`\log 2`$ onward. The [two calculations](PROOF.md#6-two-exact-calculations) illustrate the proofs. The general sampling results are analytic.

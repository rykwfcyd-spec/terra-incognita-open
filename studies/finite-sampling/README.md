# Any positive sampling interval permits a finite equilibrium chain

<!-- summary:start -->
**In short.** A hidden machine in equilibrium may need infinitely many states to keep running. If finitely many independent predictions describe its record, reading it at any fixed positive interval gives a record a finite equilibrium chain can reproduce exactly. As the interval shrinks, the minimum state count tends to the minimum for continuous time.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Exact examples](check.py)

Suppose a hidden machine in continuous time is in equilibrium. It shows finitely many letters, one determined by its current state. If finitely many independent predictions describe the record, **every fixed positive sampling interval permits a finite reversible chain** that makes the entire sampled record. Its hidden states can be completely different from those of the original machine.

## The two clocks

At a fixed interval the new chain takes one step per reading. It gets every probability right, for strings of every length. A machine required to run in continuous time between readings can still need infinitely many states. The [example with a hidden circle](../hidden-mixing/README.md) has just this property.

More generally, specify a positive minimum gap. The [finite construction](PROOF.md#1-statements) uses a common state set, stationary probabilities and letters for all allowed gaps. The matrices for different gaps agree under composition on the predictions. If there is an equilibrium realization with bounded jump rates, one can even use a single matrix exponential with the composition law on every hidden function.

## Why the construction works

Inserting letter conditions at different instants inside a wait gives many ways to split its transition probabilities. A signed sum of these ways acts on all predictions as an independent redraw of the state. Subtract a small amount of that sum and add a true independent redraw. The [resulting kernel](PROOF.md#adding-independent-replacement-at-a-fixed-lag) keeps every prediction and leaves a positive allowance for every transition. Group states with nearly identical predictions and use that allowance to [correct the errors exactly](PROOF.md#3-exact-finite-compression-with-a-small-correction).

## As the gap shrinks

The smallest number of states tends to the minimum for a continuous-time equilibrium chain. If the latter is finite, the counts eventually agree exactly. If it is infinite, no fixed number suffices at arbitrarily small gaps. [The proof](PROOF.md#5-what-happens-as-the-clock-gets-finer) needs no upper bound on transition rates.

## A clock read too early

Run **python -B check.py** in this folder. It checks two rational examples on a three-site path. In the first, all **16** ways of prescribing colors at four interior times together span the **9** dimensions of the matrix space. In the second, one change of coordinates preserves all measured probabilities for allowed gaps. Its exponential has a negative entry at time $`\log(10/9)`$, but all entries are at least $`21/400`$ from time $`\log 2`$ onward. The [two calculations](PROOF.md#6-two-exact-calculations) illustrate the proofs. The general sampling results are analytic.

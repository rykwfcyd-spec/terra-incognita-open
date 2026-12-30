# Three thermometers can contradict every pairwise explanation

<!-- summary:start -->
**In short.** Every pair of instruments can agree with an equilibrium model even when all three together cannot. Positive real cross spectra at every frequency do not prevent this contradiction.

`self-checked` · `proof` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md) · [Decision procedure](DECISION.md)

## Result

Three thermometers record the fluctuations of one system, each with its own unknown delay. For any **two** of them, the records can be explained by a system in equilibrium. All three together cannot.

Testing instruments in pairs can therefore miss a violation of equilibrium. For exact rational spectra a finite procedure decides whether a joint explanation exists.

## How it works

Each pair passes because the relevant two-by-two matrices are positive. At two poles of the full spectrum the three-by-three residue matrices have negative determinants. Absorbing both into one response would need a zero between them, which the allowed instruments exclude.

## Limits

The system is a finite set of overdamped Gaussian modes and each instrument is a positive relaxation filter. Noisy spectra need a separate statistical test.

## What the script checks

[The script](check.py) checks the example in rational arithmetic.

# A reversible-looking binary signal can hide dissipation to any order

<!-- summary:start -->
**In short.** A binary signal agrees with one equilibrium chain at every choice of fewer than a prescribed number of times. One more reading can force positive dissipation even though the signal still looks identical backwards.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md)

## Result

A lamp turns on and off. Its record looks the same backwards, and any set of fewer than m readings agrees exactly with one simple machine in equilibrium. Can the machine inside still be forced to dissipate energy?

Yes, for every m from three on. Reading the lamp at **m** equally spaced times already gives a positive lower bound on the entropy production of every finite machine that could have made the record. The number of readings needed can therefore be as large as you like.

## How it works

Each block of m hidden signs is random except that their product is fixed. Any smaller group of signs looks completely random, so shorter tests see nothing. Random restarts keep that agreement in continuous time.

## Limits

The readings are exact and instantaneous, and reversing time leaves each hidden state unchanged.

## What the script checks

[The script](check.py) builds the machines for three, four and five readings, compares every shorter correlation with the equilibrium chain and checks the size of the first difference.

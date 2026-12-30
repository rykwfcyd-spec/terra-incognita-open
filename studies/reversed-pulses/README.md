# How many pulses reveal an irreversible chain?

<!-- summary:start -->
**In short.** A pulse retains a fraction of the population in each state. Comparing final totals for a sequence and its reverse can reveal circulation even when the intermediate states are hidden.

`self-checked` · `proof` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md)

## Result

Cells switch among n hidden states. A pulse lets a different fraction survive in each state, and you only count the final survivors. Apply a sequence of pulses, then the same sequence backwards. How many pulses can it take before the two counts reveal a circulation among the states?

Exactly **2n−3** in the worst case, for n at least three, when the pulses can tell every pair of states apart. Some circulating systems stay invisible to every shorter sequence, whatever the doses and waiting times. If all sequences of this length agree, the system obeys detailed balance.

## How it works

Two groups of nearly simultaneous pulses act as polynomials in the state responses, and their order tests an antisymmetric form. An example whose circulation lives in the two highest polynomial degrees shows that fewer pulses are not enough.

## Limits

The criterion compares exact survival probabilities. When two states respond identically to every pulse, circulation can stay hidden, and the proof gives a finite test for that case.

## What the script checks

[The script](check.py) builds the extremal systems with three, four and five states and confirms that one pulse fewer sees no difference while the stated number does.

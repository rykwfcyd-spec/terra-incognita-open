# Occupation times determine entropy production fluctuations

<!-- summary:start -->
**In short.** Discarding the order of visits can hide which way a current flows. The long-time generating function of all occupation times still determines every entropy production cumulant per unit time.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md)

## Result

Record only how long a machine spends in each state and discard every jump. The direction of its flows is gone from the record. The long-run fluctuations of these times still determine the fluctuations of entropy production along the path, at **every** order, and even their joint fluctuations with the times themselves.

This holds for finite chains where every allowed jump can also be reversed.

## How it works

Weighting the time spent in chosen states determines every principal minor of the rate matrix. The generating function of entropy production depends only on those minors, even where several different rate matrices share them.

## Limits

Every state is distinguished. If two states are joined by several channels, the physical entropy production can be larger than the one computed here.

## What the script checks

[The script](check.py) checks the identities on small exact examples.

# Reflection positivity can miss dissipation

<!-- summary:start -->
**In short.** Compare the past and future with the same classifier on both sides of time zero. Even a binary signal passing every reflection positivity test can give a matrix impossible at equilibrium.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md)

## Result

Sort the past of a record into classes, and the future into the same classes read backwards. The table of joint probabilities is symmetric. Every equilibrium record satisfies a condition called reflection positivity, which makes the table positive semidefinite.

The condition is weaker than equilibrium. For records of a single on–off signal, reflection positivity allows every table that is positive semidefinite with nonnegative entries, up to limits. Detailed balance allows only mixtures of products of a probability vector with itself. From **five** classes on these sets differ, so a finite set of readings can reveal dissipation that reflection positivity misses.

## How it works

At equilibrium the past and the future are independent given the present and follow the same law, which gives the mixture of products. A cycle of five classes separates the two sets.

## Limits

The description covers one classification at a time.

## What the script checks

[The script](check.py) checks the separating example.

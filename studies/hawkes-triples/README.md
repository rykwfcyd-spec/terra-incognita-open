# Shorter gaps come first more often in self-exciting triples

<!-- summary:start -->
**In short.** An event raises the rate of later events by a mixture of decaying exponentials. Among triples with the same two unequal gaps, the shorter gap comes first more often.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md) · [Formulas](CALCULATION.md) · [Computer-assisted certificate](CERTIFICATE.md)

## Result

Earthquakes trigger earthquakes and posts trigger posts. Suppose every event raises the chance of later ones and the effect fades at any mixture of exponential rates. Pick three events separated by a short gap a and a long gap b.

**Short then long is always more common than long then short.** The difference in density is at least Λ r(a+b)(r(a)−r(b)), where Λ is the mean event rate and r(t) is the expected density of descendants a time t after an event. A model driven only by a reversible outside influence can match the mean rate and all pair statistics, and there the difference is zero.

## How it works

Three related events share a last common ancestor. Summing over the possible family trees gives the bound plus remaining terms, and an exact integer certificate shows that those terms are nonnegative.

## Limits

There is one type of event, a constant positive background and total triggering below one. Other events may lie between the three. Consecutive waiting times are a different statistic.

## What the script checks

[The script](check.py) evaluates the exact formula in high precision on random mixtures and compares it with the bound. The certificate has its own C++20 program.

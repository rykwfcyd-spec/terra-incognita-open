# Which source periods fit delayed arrivals?

<!-- summary:start -->
**In short.** Each event independently reaches each station at most once. With two possible immediate arrivals per event, one fixed law of all station triples admits only finitely many least source periods. Even fixing the record period can leave their size unbounded across laws.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Fixing a law and fixing a period

Independent Poisson counts have positive means at integer times. For each event the n ≥ 3 stations independently receive at most one arrival each, with a delay from zero through K. Each station has a positive chance of both detection and omission, and each arrival mean is positive. At least two stations can receive the event immediately. Their identities may change over time.

The [full law](source-network.md) determines all parameters for every such system exactly when n exceeds both K+1 and 2K−2. With K positive even all [pair laws](source-order.md) can hide any period. The [triple argument](source-fixed-law.md) bounds the length of a sequence in which each new period fails to divide the previous least common multiple. Its bound does not bound the periods themselves. The [construction](source-period-unbounded.md) changes the law as the target period grows.

With n ≥ 4 and n > K+1, the [full-law calculation](source-period-list.md) starts from two distinct explanations when available. In a seven-station example the possible periods are 1, 10 and 20. Interpolation restricted to the segment between the two inputs misses 10.

## Prior work

Lovitz and Petrov give a splitting criterion for product tensors in Theorem 4. The finite list argument here uses a common cut for each finite family of explanations and a bound on the dimension of polynomial evaluations.

[Source 1](https://arxiv.org/pdf/2103.15633#page=5)

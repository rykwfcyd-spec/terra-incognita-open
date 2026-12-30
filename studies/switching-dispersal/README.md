# Faster switching strictly increases optimal dispersal

<!-- summary:start -->
**In short.** One of two sites is more favorable and may switch independently each generation. Up to a switching probability of one half, faster switching strictly increases the unique dispersal fraction maximizing long-run logarithmic growth.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md) · [Main interval calculation](DOMAIN.md) · [Distributions around a switch](RENEWAL.md) · [Rare movement](RARE.md)

## Result

Two sites take turns being the better place to live. Each generation the advantage switches sides with probability p. What fraction of the population should move?

For p up to one half there is exactly **one** best fraction, and it rises strictly as switching becomes more frequent, reaching one half when each generation is independent. This holds for any two growth factors, however close, and for any two switching probabilities, however close.

## How it works

The proof shows that growth bends downwards at every stationary point, which leaves room for only one maximum. Its position then moves in one direction with p. Interval arithmetic covers the main range and separate estimates cover the edges of the range, where movement is rare.

## Limits

Moving costs nothing and gives no advance knowledge of the next switch. The best fraction generally differs from the switching probability.

## What the script checks

[The script](check.py) checks the case of independent generations. The full interval proof uses the C++ programs and parameters on the [main calculation page](DOMAIN.md).

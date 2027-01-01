# When a single threshold stops being optimal for one bit

<!-- summary:start -->
**In short.** A recorder sees a Gaussian sum. The decoder also knows one summand. A split at zero uniquely minimizes mean squared error up to correlation one over the square root of two, including equality. Beyond it, reversing a distant tail improves prediction.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## A global comparison

Let X and W be independent standard normals. A recorder sees Y = X + tW for t ≥ 0. It writes a bit before the decoder sees W. Optimal splits are counted up to exchanging the two symbols and changes on null sets. The decoder uses the conditional mean of X. The correlation between Y and W is r = t/√(1+t²).

The [existence and switching argument](earlier-bit.md) reduces any optimal record to a locally finite set of switches. The [turning-point bounds](bit-turn.md) constrain every competing measurable partition. The [interval proof](PROOF.md) forces exactly one central switch and rules out any later one, including at equality. Its integer bounds are implemented in [two](threshold_bounds.py) [stages](threshold_switch.py).

For t > 1, [flipping a tail](threshold-bit.md) gives a strict gain. Set ε = r² − 1/2 and let c be the standard normal upper quartile divided by √2. As ε decreases to zero the nearest additional switch has distance asymptotic to c/ε. The log gain in explained variance multiplied by ε² tends to −c²/4. The [onset calculation](bit-onset.md) takes the Gaussian limit before approaching the transition.

## Prior work

Proposition III.1 of the Gaussian side-information transmission study gives a necessary condition with a noisy channel and a power constraint. Here the bit is noiseless and the comparison ranges over all measurable partitions.

[Source 1](https://arxiv.org/pdf/1703.01092#page=6)

[Rebollo-Monedero, Zhang and Girod, equations (3) and (5)](https://web.stanford.edu/~bgirod/pdfs/RebolloDCC03.pdf#page=5) give the conditional choice of cell and decoder. Use two fixed labels, source X + tW and side information W, then subtract tW from their reconstruction.

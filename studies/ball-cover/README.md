# How many balls cover a set that grows almost as little as possible?

<!-- summary:start -->
**In short.** A set in the binary cube whose large neighborhood is only a bounded factor above minimum can be covered up to a fixed small exception by a bounded number of balls, adding a constant to the radius. At positive entropy rate no enlargement is needed.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Strongest theorem](UNIFORM.md) · [Examples](LIMITS.md) · [Related work on central layers](../cube-tree/WAIST.md)

## A question about large neighborhoods

In 2021 [Alexey Milovanov asked on MathOverflow](https://mathoverflow.net/questions/391380/a-robust-version-of-harpers-theorem) whether almost all of a set in the binary cube could be covered by subexponentially many balls when its neighborhood is at most a polynomial factor above the minimum. The neighborhood radius is at least a positive fraction of dimension, and the neighborhood occupies at most $`2^{0.99 n}`$ points. The reference radius $`R`$ is the smallest radius at which **the number of points** in a ball reaches the size of the original set. The question allows adding $`o(n)`$ to $`R`$.

**Yes.** One can even keep radius $`R`$, take the exceptional fraction to be $`1/n`$, and allow any neighborhood ratio of $`\exp(o(n))`$.

## When does the count stop depending on dimension?

Write $`A`$ for the ratio of the actual neighborhood size to the minimum. Fix the lower bound on the radius as a fraction of dimension and the upper bound on the neighborhood's exponential rate below one bit per coordinate. For an allowed exceptional fraction $`\varepsilon\in(0,1/2]`$ put $`d=1+\log(A/\varepsilon)`$. [The covering bounds](UNIFORM.md) are as follows.

* Adding $`O(d)`$ to the radius always allows $`\exp(O(d))`$ balls.
* The same count at radius $`R`$ holds if the original set has at least $`2^{\kappa n}`$ points for fixed $`\kappa>0`$. Constants may depend on $`\kappa`$.
* In general the count at radius $`R`$ is at most $`\exp(O(d\log(e n/d)))`$ when $`d\le n`$. This order in the exponent is necessary for some sparse sets.

Thus at constant ratio and fixed allowed exception, a bounded number of balls of radius $`R+O(1)`$ suffices in all dimensions. At radius $`R`$ even polynomially many balls may be necessary for constant ratio. For polynomial ratios, the general bound at unchanged radius is $`\exp(O(\log^2 n))`$ and some examples need that order in the exponent. [The examples](LIMITS.md) also show that a requirement to cover every point fails even when the ratio tends exponentially fast to one.

## Turning prediction errors into centers

Read a uniform point of the set one bit at a time in any fixed order. Predict each next bit from the preceding true bits by taking its more probable value. The [number of wrong predictions](MISTAKES.md) differs from $`R`$ in expected absolute value by at most $`O(1+\log A)`$. The prediction string can itself depend on the point. To obtain fixed centers we need to say how much information about the point is needed to approximate that string.

We change some bits toward the less probable outcome. The size of the enlarged set limits the entropy gained. To keep the constants independent of dimension we compare the pattern of mistakes with independent bits reweighted according to how near their total is to $`R`$. The changed observation retains enough information to reproduce most predictions. [Adding noise to the predictions themselves](COMMON.md) then gives an approximation that uses little information about the original point. An entropy comparison produces one fixed center covering an appreciable fraction. Repeat on the uncovered remainder.

The [first proof](PROOF.md) gave a bound with an extra $`\log n`$ in the budget. It uses [a scalar inequality and a coupling](MOVE.md), [a comparison with random erasures](ERASURE.md) and [two blocks predicting each other](CENTER.md). The sharper argument uses the scalar inequality directly. It is independent of the two-block comparison.

## Prior results and limits

* [Harper's theorem for neighborhoods](https://arxiv.org/pdf/1806.11061#page=2) is the exact minimization input. Initial segments in simplicial order are the reference for arbitrary cardinalities.
* The [Keevash–Long](https://arxiv.org/pdf/1807.09618#page=2) and [Przykucki–Roberts](https://arxiv.org/pdf/1808.02572#page=2) stability results cited in the question control closeness to a ball under their respective size and error conditions. The result here asks for multiple centers and allows large multiplicative errors at a macroscopic neighborhood radius.
* Conditional couplings and entropy in enlargement problems have a long history, including [Marton's work on the blowing-up lemma](https://isl.stanford.edu/groups/elgamal/abbas_publications/M003.pdf#page=6). [Polyanskiy and Wu](https://arxiv.org/pdf/1508.06025#page=18) explain the relation of information contraction to erasures. The cost comparison for a history-dependent observation and the conversion of approximate common predictions to centers are derived here.

The proof gives existence and does not bound the computation required to find the centers. Constants in the exponents are not optimized.

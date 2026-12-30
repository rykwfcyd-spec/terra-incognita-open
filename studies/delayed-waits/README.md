# How narrowly can a zero-free distribution tell time?

<!-- summary:start -->
**In short.** A probability generating function without zeros inside the unit disk needs an interval of width at least of order the cube root of its center to hold a fixed majority. We find matching bounds with a degree budget and for signed jump clocks that become probabilities after a delay.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Main proof](PROOF.md) · [Majority intervals](WINDOW.md) · [Degree budget](DEGREE.md) · [Application](INTERPOLATION.md)

Put probabilities on the nonnegative integers. Suppose their generating function $`P(z)=\mathbb E z^X`$ never vanishes for $`|z|<1`$. How tightly can you pack most of the probability around a large number $`n`$?

## How wide must a majority be?

For any fixed fraction strictly between half and one, the smallest possible half-width around $`n`$ has order $`n^{1/3}`$. No moment assumptions are needed. Even a polynomial suffices for the upper bound. At exactly half one can instead take $`(1+z^n)/2`$ for integer $`n`$ and put that much probability at a single point.

[The proof](WINDOW.md) uses the phase of the characteristic function on a short interval. A majority there forces the phase to follow a line of slope determined by the center. A positive real part lets us compare two smooth averages of this phase with Laplace transforms on the real axis. The missing zeros now obstruct concentration.

## How much degree is needed?

Let the mean be $`n\ge1`$. The polynomial has to have degree at least $`2n`$. For an integer degree budget $`N\ge2n`$ the least possible standard deviation $`d`$ satisfies

```math
       d^3\asymp \max\{n,n^2/(N-2n+\sqrt n)\}.
```

The same formula holds up to factors depending on the fraction when $`n`$ is a specified majority center instead of a prescribed mean and $`d`$ is the interval half-width. [The lower bound](DEGREE.md) combines the phase estimate with the constraint on each root. [The upper bound](BLOCKS.md) makes a product with controlled roots. Although one factor has a negative coefficient, a fixed integer power of the product has strictly positive coefficients in **all** degrees.

For example, when the allowed degree is just twice the mean, the minimum variance is $`n/2`$. The standard deviation then has order $`\sqrt n`$. An extra $`n^{3/4}`$ degrees brings the optimal width to order $`n^{5/12}`$. An extra fixed positive fraction of $`n`$ takes it all the way down to order $`n^{1/3}`$.

## Why signed waiting times lead here

Suppose a random time increases by jumps of lengths at least $`h`$. With ordinary nonnegative jump rates, variance at mean time $`a`$ is at least $`ah`$. Allow signed rates, while insisting that at every real time $`t\ge a`$ the resulting waiting time has a genuine probability law, with mean $`t`$. For $`h/a\to0`$ the best variance at $`a`$ now has order

```math
                              a^{2/3}h^{4/3}.
```

The [lower bound](PROOF.md) needs positivity only at $`a`$ and allows arbitrary real lengths. The [upper bound](CONSTRUCTION.md) uses a finite list of lengths on the lattice of step $`h`$ and works simultaneously for every allowed time. There is a gap in the **logarithm** of the Laplace transform. A gap just in the support of a probability law would allow a point mass far from zero.

## Fitting several decay rates

A [finite sampler](../finite-sampling/README.md) may have a common holding probability $`p`$ at every state. Remove this part and mix powers of the remaining matrix by a signed exponential which is probabilistic from the prescribed time onward. For two or more fixed distinct positive decay rates the least common holding allowance needed by this method has order $`h^{1/3}`$, for small sampling interval $`h`$. [This follows](INTERPOLATION.md) from a lower bound for approximating two Laplace values, and an exact interpolation that preserves the onset of positivity. A single rate needs no holding.

## Scope and reproduction

These are proofs with absolute or parameter-dependent constant factors. The constructions are existence arguments. The estimate for holding is about one method and leaves the unrestricted common finite matrix problem open. The bounds on the mean and the variance at degree exactly twice the mean are classical. The disk assumption here differs from a zero-free sector with roots confined to an annulus.

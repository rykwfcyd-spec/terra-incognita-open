# How narrow can an interval carrying a majority be?

[Overview](README.md) · [The gap inequality](PROOF.md#2-a-two-point-inequality-from-complex-contraction) · [Construction](CONSTRUCTION.md)

## 1. A statement just about polynomials

Let $`X`$ be nonnegative integer valued, with probability generating function $`P(z)=\sum_{j\ge0}p_j z^j`$. Assume $`P`$ has **no zero in the open unit disk**, including at zero. For fixed $`1/2<\alpha<1`$, if $`n\ge1`$ and

```math
                      \Pr\{|X-n|\le d\}\ge\alpha,
```

then

```math
                            d\ge c_\alpha n^{1/3}.               \qquad\text{(1)}
```

The center need not be the mean, or even an integer. There is no hypothesis on the tail or degree. For every sufficiently large $`n`$ there is a **polynomial** with strictly positive coefficients, zero-free even on the closed disk, attaining $`d\le C_\alpha n^{1/3}`$. Thus this power is sharp. At $`\alpha=1/2`$ the assertion fails for $`(1+z^n)/2`$ at every positive integer $`n`$. Moving the weight at zero slightly above half gives counterexamples zero-free on the closed disk at every $`\alpha<1/2`$.

The same lower bound on the open disk gives $`\mathrm{Var}(X)\ge c (\mathbb E X)^{2/3}`$ for $`\mathbb E X\ge1`$ by taking $`\alpha=3/4`$ and $`d`$ twice the standard deviation. For the majority assertion this deduction cannot simply be reversed. A small amount of mass arbitrarily far out can give arbitrarily large variance.

## 2. One member of a signed convolution family

For the signed exponent with gap $`h`$ of [the main proof](PROOF.md#1-the-gap-is-in-the-logarithm-of-the-transform), let $`\exp(-\phi)`$ be the Laplace transform of one probability member, absorbing its time into the exponent. We prove for any center $`b>0`$

```math
           \Pr\{|X-b|\le d\}\ge\alpha>1/2
              \quad\Longrightarrow\quad
           d\ge c_\alpha\min\{b,(b h^2)^{1/3}\}.               \qquad\text{(2)}
```

It suffices to consider $`d>0`$ because we can enlarge an interval consisting of one point by arbitrarily little.

Choose $`\gamma>0`$ small enough that $`\eta=\alpha\cos\gamma-(1-\alpha)>0`$. For $`|u|\le R=\gamma/d`$ the real part of $`\mathbb E e^{-iu(X-b)}`$ is at least $`\eta`$. Its modulus is at most one. The logarithm continuing from zero has imaginary part bounded by $`\pi/2`$ in absolute value. Consequently

```math
               |\phi(iu)-ibu|\le E=\log(1/\eta)+\pi/2
                                      \qquad(|u|\le R).        \qquad\text{(3)}
```

The center $`b`$ here is specified by the interval. No derivative of $`\phi`$ at zero is assumed finite.

### Transfer without a moment

Write $`F(z)=\phi(Rz)`$, $`\beta=bR`$ and $`V(u)=\mathrm{Re}F(iu)`$. We have $`0\le V(u)\le E`$ for $`|u|\le1`$. We claim

```math
             |F(x)/x-\beta|\le C E\qquad (x=1/2,\ 1).          \qquad\text{(4)}
```

Use the first Poisson identity in [Section 3](PROOF.md#3-from-a-short-frequency-interval-to-a-positive-real-argument),

```math
               F(z)/z=\frac{2}{\pi}\int_0^\infty
                           \frac{V(u)}{u^2+z^2}\,du.
```

Choose two fixed smooth probability densities $`w_1,w_2`$ compactly supported in $`(1/4,1/3)`$ and $`(1/2,2/3)`$, respectively. Average the real part of the identity at $`z=\epsilon+i s`$ against each. In the limit $`\epsilon\downarrow0`$ each left side is within $`4E`$ of $`\beta`$ by (3).

On $`0\le u\le1`$ each averaged kernel is absolutely bounded by a constant independent of $`\epsilon`$, by the partial fractions and smooth subtraction in [Section 3](PROOF.md#3-from-a-short-frequency-interval-to-a-positive-real-argument). Thus this part costs at most $`CE`$. On $`u\ge1`$ the limiting kernels are $`K_j(u)=\int w_j(s)/(u^2-s^2)\,ds`$. Dominated convergence there uses $`V`$ bounded and the kernels $`O(u^{-2})`$. By the separation of supports,

```math
  K_2(u)-K_1(u)=\iint w_1(s)w_2(t)
         \frac{t^2-s^2}{(u^2-t^2)(u^2-s^2)}\,ds\,dt
           \ge c u^{-4}.
```

Subtracting the two averages gives $`\int_1^\infty V(u)u^{-4}du\le CE`$. For $`x=1/2,1`$ the kernel $`(u^2+x^2)^{-1}`$ differs from $`K_1(u)`$ by at most $`C u^{-4}`$ for $`u\ge1`$ and costs $`O(E)`$ over $`[0,1]`$ against $`V`$. This proves (4).

### Using the gap

The zero exponent is immediate, so assume it is nonzero. By [the ratio inequality](PROOF.md#2-a-two-point-inequality-from-complex-contraction) and the double-angle identity,

```math
             F(1)\le \frac{2 F(1/2)}{1+\tanh^2(hR/4)}.
```

Combine this with (4) to obtain $`\beta\min(1,h^2R^2)\le C E`$. With $`R=\gamma/d`$ the two cases $`hR\ge1`$ and $`hR\le1`$ prove (2). $`\square`$

## 3. Passing to and from polynomials

Given $`P`$ in Section 1, for $`0<r<1`$ use the tilted distribution $`P(rz)/P(r)`$. It has an analytic logarithm on $`|z|<1/r`$, real on the positive radius, with absolutely summable Taylor coefficients. Substituting $`z=e^{-s}`$ in its logarithm gives exactly a signed exponent with gap one upon changing the sign. The interval probability converges to its original value as $`r\uparrow1`$. Apply (2) at any fixed fraction strictly between $`1/2`$ and $`\alpha`$ and then let $`r\uparrow1`$. This proves (1), allowing zeros anywhere on the unit circle.

For the reverse direction take the probability in [Section 5 of the construction](CONSTRUCTION.md#5-consequences-for-physical-waiting-times) with $`h=1`$ and $`a=n`$. Its mean is $`n`$, its variance is $`O(n^{2/3})`$, and its generating function is the exponential of a polynomial. Chebyshev's inequality gives the desired interval with probability **strictly** above $`\alpha`$ if $`C_\alpha`$ is large enough. The generating function has a positive minimum modulus on the closed disk for each fixed $`n`$. Its Taylor truncations converge uniformly there and therefore eventually have no zeros there. Normalizing at one preserves zero-freeness and convergence of the interval probability. The first two derivatives at one also converge, so polynomials can retain the same order of variance and a mean arbitrarily close to $`n`$.

## 4. What prior zero-free estimates say

- [Michelen and Sahasrabudhe, Theorem 2 and Corollary 4](https://arxiv.org/pdf/2102.07699#page=3) give variance and small-ball bounds with a **sector** free of roots and upper and lower restrictions on the moduli. Those conditions allow roots inside the unit circle. Here the circle may carry roots arbitrarily close to one and the outside moduli have no upper bound. The conclusion concerns majority mass in an interval far from degree zero.
- [Polynomial concentration, product coefficients, and Mahler measure](https://arxiv.org/pdf/2612.23483) considers, among other problems, concentration at **low** degrees and sharp exponential rates for Mahler measure. Approximation by zero-free Taylor sections on a compact disk in the upper bound is a standard step, also used there. The question here fixes a remote center and asks how the width must grow with it.
- The representation of a law on nonnegative integers by a signed logarithm when its generating function has no zeros on the closed disk is classical. See [Zhang, Li and Kerns](https://arxiv.org/pdf/1701.03892). The tilt above only uses analyticity inside the disk.

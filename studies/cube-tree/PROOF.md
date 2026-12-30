# Entropy visible in a tree from a binary cube

[Small sets](BOUNDARY.md) · [Winning scores](SCORES.md) · [Several scales](PREFIXES.md) · [One map for all orders](UNIVERSAL.md)

## 1. Result

Use $`n`$ independent fair bits and a map $`f`$ to the vertices of a fixed infinite $`d`$-regular tree, $`d\ge3`$. Flipping one bit may move the output **at most one edge**. Write $`p`$ for its law and $`I=-\log p(f(X))`$ for the information in the observation, in nats. Define

```math
   H_a(p)=\frac1{1-a}\log\sum_{v:p(v)>0}p(v)^a,\quad
   H_1=\mathbb E I,\qquad H_\infty=-\log\max_v p(v).
```

Let $`C_a(n)`$ be the maximum over such maps. It exists by fixing the output of one input and restricting to the radius-$`n`$ ball. Put $`N=n^{1/3}`$. The following estimates hold uniformly in the indicated parameters, with constants allowed to depend on $`d`$.

* For $`0\le a\le1`$,

```math
                        C_a(n)\asymp N+n(1-a)^2 .                    \qquad\text{(1)}
```

* For $`0\le\lambda=a-1\le1/N`$,

```math
                        C_{1+\lambda}(n)\asymp N .                  \qquad\text{(2)}
```

* For $`1/N\le\lambda\le1`$,

```math
 C_{1+\lambda}(n)
       =\frac{1+\lambda}{2\lambda}\log(n\lambda^3)+O_d(1/\lambda),
 \qquad
 C_{1+\lambda}(n)\asymp_d \frac{1+\log(n\lambda^3)}{\lambda}.         \qquad\text{(3)}
```

* For $`1\le\lambda\le\infty`$,

```math
 C_{1+\lambda}(n)=\frac{1+\lambda}{2\lambda}\log n+O_d(1),            \qquad\text{(4)}
```

using the limiting coefficient $`1/2`$ at infinity.

In particular the leading log coefficient at fixed $`a>1`$ is $`a/[2(a-1)]`$. At $`a=1`$ the order is the cube root, and at any fixed lower order it is linear. In defining the maximum we allow a different map for each $`n,a`$. In fact [one map for each dimension](UNIVERSAL.md) attains all these estimates simultaneously. The cube root upper bound at order one also follows from [a separate product argument](../tree-quotient/TENSOR.md) that requires no cube isoperimetry.

## 2. From the upper information tail to (1)

The [boundary argument](BOUNDARY.md#3-points-of-very-small-probability) gives absolute constants in the exponent up to dependence on the degree,

```math
               \Pr(I\ge s)\le C\exp(-c s^{3/2}/\sqrt n),\qquad s\ge N.    \qquad\text{(5)}
```

Integration gives $`H_1=O(N)`$. For $`\mu=1-a>0`$ one has $`H_a=\mu^{-1}\log\mathbb E e^{\mu I}`$. At $`\mu=1/N`$ the exponential moment is bounded by (5), so monotonicity gives the upper bound for smaller $`\mu`$. For $`\mu\ge1/N`$, use

```math
   \mu s-\tfrac c2 s^{3/2}/\sqrt n\le C n\mu^3
```

by maximizing on the half-line. The moment of $`\exp((c/2)I^{3/2}/\sqrt n)`$ is bounded by (5), giving $`H_a\le C n\mu^2+O(1/\mu)`$.

For the converse, [a single score competition](SCORES.md#2-rare-deep-outputs) gives for each integer $`1\le k\le c_0 n`$ a map with

```math
             \Pr(I\ge k\log 2)\ge c_1\exp(-C_1 k^{3/2}/\sqrt n).       \qquad\text{(6)}
```

Taking $`k=\lfloor N\rfloor`$ gives $`\Omega(N)`$ for Shannon entropy. For $`\mu\ge A/N`$ choose $`k=\lfloor c_2 n\mu^2\rfloor`$ with $`c_2`$ small enough, $`A`$ large enough in this order. Then

```math
        H_{1-\mu}\ge k\log 2-C_1 k^{3/2}/(\mu\sqrt n)+\log(c_1)/\mu
                         \ge c_3 n\mu^2
```

by the choices of constants. For smaller $`\mu`$ the Shannon lower bound suffices. This proves (1). All uses of monotonicity follow from convexity of the log moment generating function of $`I`$.

## 3. From the lower information tail to (2)–(4)

For $`\lambda>0`$ use $`H_{1+\lambda}=-\lambda^{-1}\log\mathbb E e^{-\lambda I}`$. By (6), $`\mathbb E e^{-I/N}`$ is bounded strictly below one for a suitable map. This gives the lower bound of (2) by monotonicity, and (1) gives the upper bound.

Let $`1/N\le\lambda\le1`$ and $`s=1/\lambda`$. Set

```math
                         m_s=s^{3/2}/\sqrt n\le1 .
```

For **every** map, a set of at most $`e^{C_d s}`$ output vertices has total mass at least $`c_d m_s`$ by [the central mass estimate](BOUNDARY.md#4-a-small-collection-that-carries-mass). Convexity gives

```math
          \sum p(v)^{1+\lambda}\ge
                     (c_d m_s)^{1+\lambda}e^{-C_d\lambda s}.
```

In the other direction [the several-scale construction](PREFIXES.md) gives a map with this sum at most $`C m_s^{1+\lambda}`$. Taking logarithms proves the additive estimate in (3). For the two-sided order when $`\log(n\lambda^3)`$ is bounded, use (6) with $`k=\lfloor N\rfloor`$ again. Since $`\lambda N\ge1`$, it gives $`\mathbb E e^{-\lambda I}\le1-c`$ and hence $`H_{1+\lambda}\ge c/\lambda`$. For sufficiently large $`\log(n\lambda^3)`$ the additive estimate suffices.

For $`\lambda\ge1`$, [a median vertex](BOUNDARY.md#2-rooting-the-tree) has mass at least $`c_d/\sqrt n`$. Its single contribution gives the upper bound in (4). For the map from (3) with $`\lambda=1`$ the sum of squares is $`O(1/n)`$. Hence its largest atom is $`O(1/\sqrt n)`$ and for $`\lambda\ge1`$ the sum of powers $`1+\lambda`$ is bounded by the sum of squares times the $`(\lambda-1)`$-st power of this maximum. This proves the matching lower bound including infinity. $`\square`$

## 4. Comparison and scope

[Funano](https://arxiv.org/abs/0801.1371) studies central and moment concentration of Lipschitz maps into real trees. A path already permits distances of order $`\sqrt n`$ via Hamming weight. Our objective counts the probabilities of individual vertices, which a distance moment alone does not determine. We use [Harper's vertex inequality](https://arxiv.org/pdf/1807.09618#page=1), a classical input. The results here are the sizes of the two information tails under the tree constraint and the resulting uniform Rényi estimates. The score construction chooses a finite code by a probabilistic existence argument.

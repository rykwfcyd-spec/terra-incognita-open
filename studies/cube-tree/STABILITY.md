# Nearly smallest balanced cuts have two sides close to majority

[Exact waist](WAIST.md) · [Random faces](FLUX.md) · [Applications](SLACK.md)

## 1. Statement

In $`Q_n`$, delete a set $`Z`$ of mass at most $`(1+\gamma)m`$, with $`m=2^{-n}\binom{n}{\lfloor n/2\rfloor}`$, so that each component has mass at most $`1/2`$. Put $`\tau=\sqrt{\gamma+1/n}`$. For $`\tau`$ sufficiently small there are two components $`A,B`$ and an orientation of the bits with signed sum $`S`$ such that

```math
 \mu(A\triangle\{S<0\})+\mu(B\triangle\{S>0\})\le C\tau,\qquad
       \sum_{D\ne A,B}\mu(D)\le C\tau^2 .                              \qquad\text{(1)}
```

The sum is over the remaining components. The square root in the approximation of the sides has sharp order. The deleted vertices themselves need not be near a single layer in relative symmetric difference.

A useful two-side version does not require either side to be connected or exactly balanced. Let $`O,Z,F`$ partition the cube, with no edge between $`O`$ and $`F`$ and the same bound on $`\mu(Z)`$. Put $`b=\mathbf1_F+\mathbf1_Z/2`$. Orient each coordinate so that $`c_i=\mathbb E[x_i b]\ge0`$ in the oriented signs $`x_i`$. Use $`S=\sum_i x_i`$, the middle score $`s_0`$, $`b_0`$, $`r`$ and $`\delta`$ of [the direction estimate](FLUX.md#1-the-estimate). Then

```math
         r+\delta^2\le C e,\qquad
         e=\gamma+(\mathbb E b-1/2)^2+1/n .                             \qquad\text{(2)}
```

In particular, for a set of mass $`1/2`$ whose outer vertex boundary has size at most $`(1+\gamma)\binom{n}{\lfloor n/2\rfloor}`$, some oriented majority differs on at most $`C\tau`$ of the cube. Put the set on one side and its boundary in $`Z`$. This estimate controls the mass discrepancy uniformly in dimension. [Keevash and Long, Theorems 1.1 and 1.3](https://arxiv.org/pdf/1807.09618#page=2) give fine structural bounds in a different regime of very small errors. We use their exact consequences for [the equality classification](SHAPE.md). The proof here needs no equality assumption.

## 2. A bound on higher degrees from random restrictions

The binomial mass bound implies $`\delta\le C\sqrt{r+1/n}`$. Indeed outside $`|S-s_0|\le h\sqrt n`$ the disagreement has mass at most $`2r/h`$, and inside it has mass $`O(h+n^{-1/2})`$. Take $`h=\sqrt{r+1/n}`$.

Reveal a uniform $`q`$-subset $`J`$ and the signs on it, for $`\rho=q/n`$ small. Put $`K=\sum_{i\in J}x_i`$, $`d=b_0-b`$, $`u=\mathbb E_J d`$. The proof of [the band estimate](FLUX.md#3-restrict-first-to-a-larger-face-of-revealed-coordinates) and the dyadic summation following it give

```math
              \mathbb E\big[e^{c K^2/q}u^2\big]\le C(r+1/n)             \qquad\text{(3)}
```

with absolute constants for $`1\le q\le n/8`$. In detail, use a small absolute $`c`$ in the Hölder step so that $`\mathbb E e^{5 c K^2/q}`$ stays bounded. Start the dyadic bands at $`h=\sqrt{r+1/n}`$. Their masses are $`O(h 2^{-j})`$ including $`j=0`$. The resulting weighted norm is bounded by $`C h`$.

Decompose $`u=d_\emptyset+L+T`$ into constant, linear, and higher-degree parts, where $`d_\emptyset=\mathbb E d`$, $`L=\sum_{i\in J}d_i x_i`$, $`d_i=\mathbb E x_i d`$. Then

```math
               \mathbb E T^2\le C\rho^2(r+1/n).                         \qquad\text{(4)}
```

Indeed take (3) first at $`q_0=\lfloor n/8\rfloor`$, then pass to a random $`q`$-subset of these $`q_0`$ coordinates. Each surviving product of degree at least two survives again with probability at most $`(q/q_0)^2`$. Use orthogonality.

## 3. The gain from choosing the signs

Write $`\nu=(2\pi)^{-1/2}`$. Symmetry and the edge identity for $`b_0`$ give $`\mathbb E x_i b_0=m/2`$ and $`\sqrt n\,m/2=\nu+O(1/n)`$. Each $`0\le c_i\le\mu(Z)/2`$, since any edge of nonzero increment has one endpoint in $`Z`$ and increment of magnitude $`1/2`$. Thus

```math
 -\gamma m/2\le d_i=m/2-c_i\le m/2,\qquad
          \frac1{\sqrt n}\sum_i d_i=r+O(e).
```

We may assume $`\gamma\le1`$. Consequently

```math
 \sum_i d_i^2\le(m/2)\sum_i d_i+O(n\gamma m^2)\le \nu r+C e .
```

This is where the orientation matters. From (4) we have

```math
 \mathbb E u^2\le \rho\nu r+C\rho^2 r+C e,\qquad
 \mathbb E L^4\le C(\rho^2 r+e).                                      \qquad\text{(5)}
```

For the fourth moment first condition on $`J`$ and bound by $`3(\sum_{i\in J}d_i^2)^2`$. The diagonal terms cost $`O(\rho m^2)`$ and the others $`O(\rho^2(r+e)^2)`$, with $`r`$ bounded absolutely. Hence for any fixed $`\alpha>0`$,

```math
               \mathbb E[u^2\mathbf1_{\{|u|>\alpha\}}]
                            \le C_\alpha(\rho^2 r+e).                 \qquad\text{(6)}
```

Where $`|L|\ge |u|/2>\alpha/2`$ use its fourth moment. Else use (4) and the squared mean.

## 4. Using the central curvature with its coefficient

Set $`M=n-q`$, $`p_0=\mathbb E_J b_0`$. Always use the tangent estimate (3) of [the random face proof](FLUX.md#2-looking-at-a-random-face), with constant $`C_0`$ in its exponential weight. In the range $`|K|\le\alpha\sqrt n`$, $`|u|\le\alpha`$, for sufficiently small fixed $`\alpha,\rho`$ and all large $`n`$ we can sharpen it to

```math
 F_M(p_0-u)\ge F_M(p_0)+\frac{2(K-s_0)}{M+1}u
                   -\frac{C|u|}n-\frac{5u^2}{4\nu\sqrt n}.             \qquad\text{(7)}
```

To check the coefficient, all knots crossed have indices within $`O(\alpha\sqrt n+1)`$ of $`M/2`$, by the central binomial mass bound. By Stirling the gaps there are at least $`(1-O(\alpha^2)-o(1))\,2\nu/\sqrt M`$. Slopes change by $`4/(M+1)`$ per knot. At distance $`v`$ from the starting knot the derivative differs from its starting mean slope by at most $`C/M+(1+O(\alpha^2)+o(1))\,2v/(\nu\sqrt M)`$. Integrating from $`0`$ to $`|u|`$ gives (7).

For $`|K|>\alpha\sqrt n`$ the expected cost of the coarser quadratic term, after multiplication by $`\sqrt n`$, is at most $`C\exp(-c\alpha^2/(2\rho))(r+1/n)`$ by (3), choosing $`\rho`$ small enough that $`C_0\rho\le c/2`$. For smaller $`|K|`$ and $`|u|>\alpha`$ it is at most $`C_\alpha(\rho^2 r+e)`$ by (6). The linear error after scaling is $`O(\delta/\sqrt n)\le C\sqrt{(r+1/n)/n}`$.

Average (7) with these errors. As in [the random face proof](FLUX.md#2-looking-at-a-random-face), $`\mathbb E F_M(p_0)=m`$, $`\mathbb E F_M(p_0-u)\le (1+\gamma)m`$, and $`\mathbb E[(K-s_0)u]/\sqrt n=\rho r+O(e)`$. Thus (5) gives

```math
   2\rho r\le \tfrac54\rho r+
      C_\alpha(\rho^2+\exp(-c\alpha^2/(2\rho)))r+
      C_\alpha e+C\sqrt{(r+1/n)/n}.
```

Here the exact positive coefficient on the left before weakening is $`2n\rho/(M+1)\ge2\rho`$. Fix $`\alpha`$ first, then take $`q=\lfloor\rho_* n\rfloor`$ with a sufficiently small constant $`\rho_*>0`$. Absorb the quadratic and exponential errors and then the square root by Young's inequality. This proves (2), with constants enlarged for bounded $`n`$.

## 5. Finding a large component without a two-side assumption

Let $`A_i`$ now be all the components, of masses $`a_i\le1/2`$. Reveal $`q=\lceil Bn\tau^2\rceil`$ coordinates as above with a sufficiently large fixed $`B`$ and $`\tau`$ sufficiently small. Put $`\rho=q/n`$, $`M=n-q`$, $`z_J=\mathbb E_J\mathbf1_Z`$ and

```math
                U=\left(\max_i\mathbb E_J\mathbf1_{A_i}
                                      +z_J/2-1/2\right)_+ .
```

By [the many-color inequality](WAIST.md#2-a-binomial-polygon-for-many-colors), $`\mathbb E F_M(1/2+U)\le(1+\gamma)m`$. With $`m_M=2^{-M}\binom M{\lfloor M/2\rfloor}`$ the central bound in [the main child argument](TRUNK.md#2-all-but-one-child) gives $`F_M(1/2+U)\ge m_M(1-C U^2-C/M)`$ also for larger $`U`$ by increasing $`C`$. Since $`m_M/m=(1-\rho)^{-1/2}(1+O(1/n))`$, we get

```math
                              \mathbb E U^2\ge c\rho .                 \qquad\text{(8)}
```

Let $`g=1/2-\max_i a_i`$. Suppose $`g>0`$. Write $`\mathbb E_J\mathbf1_{A_i}=a_i+L_i+T_i`$ with linear and higher parts. Since the components are disjoint,

```math
     \sum_i \mathbb E T_i^2\le \rho^2,\qquad
     \sum_i \mathbb E L_i^4\le C(\rho^2+\rho m^2),\qquad
     \mathbb E z_J^2\le C(m^2+\rho m).
```

For the first and third use orthogonality and the probabilities that a product survives. For the second, the sum over all components and coordinates of squared linear coefficients is at most one. Every individual coefficient has magnitude at most $`\mu(Z)`$ by pairing across the coordinate. Use the fourth moment calculation from (5).

Since $`(\max_i L_i-g)_+^2\le g^{-2}\sum_i L_i^4`$, we get

```math
           \mathbb E U^2\le C\big((\rho^2+\rho m^2)/g^2+
                                    \rho^2+m^2+\rho m\big).
```

Choose $`B`$ large and then $`\tau`$ small. Comparison with (8) forces $`g\le C\sqrt\rho\le C'\tau`$.

Take a largest component as $`O`$, the other components as $`F`$, and apply (2) with $`e=O(\tau^2)`$. The estimate on wrong directions in [the edge identity](FLUX.md#1-the-estimate) now costs $`C n m\tau^2`$. Apply [the square and grouping argument](TRUNK.md#1-one-step-of-a-path) to $`F`$ with components in place of children. Two different components cannot have a common neighbor outside $`Z`$, which is the only tree property used there. In that argument use $`\tau`$ in place of $`t`$. The estimates through (5) use only $`m=O(\tau)`$, $`1/n=O(\tau^2)`$, the $`O(\tau)`$ displacement from half mass, and $`\mu(Z)\le m+O(m\tau^2)`$. Thus all but one component of $`F`$ have total mass $`O(\tau^2)`$, including the trimmed part. This proves (1).

## 6. Sharpness

Ignore $`h`$ of the bits, $`1\ll h\ll n`$, and remove a middle layer in the remaining $`n-h`$ bits. The two remaining components have the required sizes and the relative excess of the deleted mass is $`(1+o(1))h/(2n)`$ by Stirling. For **any** orientation of all $`n`$ bits, condition on the retained ones. With probability at least $`c\sqrt{h/n}`$ the oriented retained sum is within $`\sqrt h/2`$ of zero by the binomial mass bound. On this event either strict majority of the full sum has conditional probability bounded below by a positive constant, by the independent ignored signs. Any decision using only the retained bits must therefore disagree with the full majority on mass at least $`c'\sqrt{h/n}`$.

Also, conditionally on the retained bits, the probability of landing on any specified oriented full layer is $`O(1/\sqrt h)`$. Hence the fraction of deleted vertices lying on any one such layer tends to zero. This explains the distinction between stability of the sides and of the separating set. $`\square`$

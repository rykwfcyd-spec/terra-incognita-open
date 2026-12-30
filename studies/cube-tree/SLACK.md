# The collision cost of approaching the best point cap

[Stability](STABILITY.md) · [Exact case](RAMPS.md)

For nonexpanding maps from $`n`$ independent fair bits to the vertices of a fixed infinite regular tree of degree at least three, put $`m=2^{-n}\binom{n}{\lfloor n/2\rfloor}`$. Uniformly in $`0\le\gamma\le1`$,

```math
               \min_{\max p\le(1+\gamma)m}\ \sum_v p(v)^2
                      \ \asymp\ \frac1{n(\gamma+n^{-1/3})}.            \qquad\text{(1)}
```

The minimum largest mass is exactly $`m`$ by [the separator theorem](WAIST.md). Thus the relative tolerance that changes the order of the cost is $`n^{-1/3}`$. At tolerances tending to zero one cannot keep a bounded additive loss from the best order-two entropy. The penalty is $`\log(1/(\gamma+n^{-1/3}))+O(1)`$ nats.

## 1. A forced path with slack

Put $`t=(\gamma+n^{-1/3})^{1/2}`$. For $`t`$ above a small constant the median mass alone suffices. Otherwise root at a median. By [the stability result](STABILITY.md) the complement of the root fiber has two big components approximately given by an oriented majority. They lie in distinct branches because each branch has mass at most $`1/2`$. Choose the positive branch with preimage $`B_1`$. Then $`\mu(B_1\triangle\{S>0\})\le C t`$.

Use the argument of [the forced path](TRUNK.md) while the loss $`\mu(B_1\setminus B_j)`$ is less than $`t`$. Its first two sections still apply: the changes in the cap contribute at most $`m t^2`$ to (4) there, and the direction estimate has $`\gamma\le t^2`$. We have $`m=O(t^3)`$, $`1/n\le t^2`$. Thus each step uses a vertex of mass at least $`c m`$, loses $`O(t^2)`$, and the dropped set apart from mass $`O(m)`$ has outer boundary of mass at most $`C m t^2`$.

There is one adjustment to the chain argument since $`B_1`$ need not be entirely on one side of a fixed layer. At the first crossing of loss $`t`$, say after $`l`$ steps, both starting and ending subtrees still differ from $`\{S>0\}`$ in mass $`O(t)`$. The [direction estimate](FLUX.md) at both ends shows that above $`Kt\sqrt n`$ and below $`-Kt\sqrt n`$ the combined loss is $`O(t/K)`$. Below the negative cutoff even the starting set has this small mass. Fix $`K`$ large and then require $`t`$ sufficiently small depending on $`K`$.

On some level between $`-2Kt\sqrt n`$ and $`-Kt\sqrt n`$ the fraction in $`B_1`$ is $`O(1/K^2)`$ since these levels have total mass at least $`cKt`$. Start a uniform increasing chain there. At each level of the central band $`|S|\le Kt\sqrt n`$ the fraction in the union of the $`l`$ dropped sets with small boundary is at most

```math
                            C/K^2+C l t^2 .
```

Indeed either the chain starts in $`B_1`$ or it meets one of the indicated boundaries, each of mass $`O(m t^2)`$ and at levels of mass at least $`c m`$ along the relevant part of the chain. Multiply by the band mass $`O(Kt)`$, add the exceptional $`O(lm)`$ and the two tails. Thus $`t\le C t/K+C K l t^3`$ and $`l\ge c/t^2`$. This proves the lower bound in (1).

## 2. Reserving an independent set of bits

When $`\gamma\le n^{-1/3}`$ use [the construction at zero slack](RAMPS.md). Assume $`\gamma\ge n^{-1/3}`$. It suffices to consider $`\gamma\le\gamma_0`$ for a small absolute constant, since one can use the map for $`\gamma_0`$ above it.

Reserve $`r=\lfloor\gamma n/8\rfloor`$ bits. On the remaining $`M=n-r`$ bits use [the same interpolated heights](RAMPS.md#2-a-family-of-heights) with the following changes. The middle mass $`m_M`$ is at most $`(1+\gamma/4)m`$ by Stirling. Start the first row on either side at $`a=1`$, so there are no initial ordinary layers. At a row starting at $`a`$ take

```math
              s=\min(\gamma^{1/6},\,\max(\sqrt\gamma,a/\sqrt M)).
```

The construction of the heights and their estimates (2)–(4) there hold with $`M`$ in place of $`n`$. Indeed $`\epsilon s\sqrt M`$ tends uniformly to infinity and the fraction of allocated bits is $`O(\epsilon^2 s/\sqrt\eta+L/M)`$, at most $`1/2`$ by choosing $`\gamma_0`$ sufficiently small. The proof of (4) holds also at $`u=1`$, where the ordinary layer probability is already nonincreasing. The main vertex at each step has mass bounded by

```math
             \Pr(x=u)+C(\epsilon^2+\eta)s^2 m_M\le(1+\gamma)m .
```

For $`s=\sqrt\gamma`$ use the slack in the cap. Otherwise use the ordinary layer deficit of order at least $`s^2 m_M`$. Use fixed small $`\epsilon,\eta`$ and then a sufficiently small $`\gamma_0`$. Continue rows until no inputs remain.

On the reserved bits choose a fixed map $`U`$ into a rooted binary tree as in [the several-block construction](PREFIXES.md) at $`\lambda=1`$. Its law $`q`$ satisfies

```math
              \sum_w q(w)^2\le C/r,\qquad
              \max_{|w|=h}\Pr(U\text{ starts with }w)\le C e^{-ch}.
```

For the prefix bound, any prefix of length $`h`$ beyond the first block specifies a complete winning block of length at least $`h/4`$, unless that length is inaccessible. Enlarge constants at small lengths.

For each side region $`D`$ in [the height construction](RAMPS.md#4-turning-the-heights-into-a-tree) let $`T=\min(x-F-u,u-x+G)`$ there. Use a separate copy of the binary tree with its root one step from the associated main vertex, and return $`U`$ truncated at depth $`T-1`$ in that copy. The boundary of $`D`$ has $`T=1`$. A change in the unreserved bits changes $`T`$ by at most one inside $`D`$. A change in the reserved bits keeps $`T`$ fixed, and truncation to a fixed depth is nonexpanding. Thus the edge condition holds.

## 3. The sum over all rows

For a single region write $`d=\Pr(D)`$ and $`b_*=\sup_h\Pr(D,T=h)`$. Conditional on the bits allocated to heights, there are at most $`H`$ layer choices for $`D`$ and at most two for a given $`T`$, always requiring $`F<G`$. Hence

```math
                d\le C\eta\epsilon s^3,\qquad b_*\le C\eta s^2 m_M.
```

A side vertex $`w`$ at depth $`h`$ has mass at most

```math
                   d\,q(w)+\Pr(D,T=h+1)\Pr(U\text{ starts with }w).
```

As $`s^3\le\sqrt\gamma`$ and $`\max q\le C/\sqrt r`$, this obeys the cap by the small choices of constants. The sum of squared masses in that copy is at most $`C(d^2/r+b_*^2)`$, since the sum of squared prefix probabilities at each depth is at most $`C e^{-ch}`$. Across all copies $`\sum d^2\le1`$.

Both $`b_*`$ and each main vertex mass in the row are at most $`C m e^{-c a^2/M}`$. Indeed every layer condition used for them specifies at most two values of the remaining unallocated count and requires $`x\ge a`$. If the allocated count is more than $`a/3`$ above its mean, use its tail bound and the uniform $`C m`$ bound for a specified unallocated count. Otherwise use the local binomial bound above the mean for the latter, with constants covering bounded $`a`$.

Each row uses $`O(1/s^2)`$ main vertices and as many side copies. The sum of $`s^{-2} e^{-c a^2/M}`$ over rows is $`O(1/\gamma)`$. There are a bounded number of rows at the starting scale, then $`a`$ grows by a fixed proportion until $`s`$ reaches $`\gamma^{1/6}`$. These stages sum geometrically. At the final scale $`a/\sqrt M`$ increases by at least $`c\gamma^{1/6}`$ per row, contributing $`O(\gamma^{-1/3}\gamma^{-1/6})`$. Thus the remaining square costs are $`O(m^2/\gamma)`$ in total. Together with $`O(1/r)`$ and the root this proves (1). $`\square`$

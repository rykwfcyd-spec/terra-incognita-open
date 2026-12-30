# An exact point cap forces a long path of large atoms

[Direction estimate](FLUX.md) · [Matching construction](RAMPS.md)

Let $`m=2^{-n}\binom{n}{\lfloor n/2\rfloor}`$. If $`f`$ sends every edge of $`Q_n`$ to an edge or a vertex of a tree and $`\max p(v)\le m`$, then **at least $`c n^{1/3}`$ consecutive vertices of a path have mass at least $`c m`$ each**. In particular

```math
                              \sum_v p(v)^2\ge c n^{-2/3}.               \qquad\text{(1)}
```

The tree degree need not be bounded.

## 1. One step of a path

Set $`t=n^{-1/6}`$, so $`m\asymp t^3`$. Orient the cube by signs with sum $`S`$ as in [the direction estimate](FLUX.md). Consider a rooted subtree at a vertex $`v`$ with preimage $`B`$. Write $`Z=f^{-1}(v)`$, $`O=B^c`$, $`F=B\setminus Z`$ and partition $`F`$ according to the child subtrees of $`v`$. Different children cannot be adjacent in the input. Suppose

```math
                         \mu(B\triangle\{S>0\})\le C_0 t.              \qquad\text{(2)}
```

Constants below may depend on fixed $`C_0`$. The function $`b=\mathbf1_F+\mathbf1_Z/2`$ differs from the reference $`b_0`$ of the direction estimate on mass $`O(t)`$, since the middle layers have mass $`O(m)`$. Hence

```math
  \mathbb E[|S-s_0|\, |b-b_0|]/\sqrt n\le C t^2,\qquad
  \text{number of wrong directions at }Z\ \le C n m t^2\,2^n .          \qquad\text{(3)}
```

Also $`\mu(Z)\ge m(1-C t^2)`$ by the same edge identity $`n\mu(Z)\ge2\mathbb E[S b]`$.

Call $`z\in Z`$ bad if it has fewer than $`n/3`$ up neighbors in $`F`$. By (3) the bad vertices have total mass $`O(m t^2)`$, since all but an exponentially small fraction of the cube have at least $`5n/12`$ up neighbors. At every other $`z`$ choose the child with the most up neighbors there, breaking ties arbitrarily. Remove temporarily the set $`R`$ of $`y\in F`$ having at least $`n/6`$ up neighbors in $`Z`$. Its mass is $`O(m t^2)`$ by counting the wrong down directions at $`Z`$.

A good $`z`$ can touch a vertex of $`F\setminus R`$ **only** from its chosen child. Indeed, if $`y`$ is a neighbor in a different child, at least $`n/6`$ up neighbors $`z^i`$ of $`z`$ lie in $`F`$ outside the child of $`y`$. For each such $`i`$, flip that bit also at $`y`$. It is an up move since it differs from the direction $`zy`$. The resulting vertex touches both children, so maps to their unique common neighbor $`v`$. This puts $`y`$ in $`R`$.

Write $`E_i`$ for the child sets after removing $`R`$. For **any** division of the indices into two groups, let $`A,A'`$ denote the two unions of these sets. Their outer vertex boundaries satisfy

```math
                \mu(\partial A)+\mu(\partial A')\le m+C m t^2 .       \qquad\text{(4)}
```

Indeed the only possible boundary vertices are in $`Z\cup R`$, and only the bad set and $`R`$ can be counted twice.

## 2. All but one child

We show there is a single main child such that the union $`E`$ of the remaining trimmed sets has

```math
                        \mu(E)\le C t^2,\qquad \mu(\partial E)\le C m t^2.  \qquad\text{(5)}
```

Use the [polygon](WAIST.md#2-a-binomial-polygon-for-many-colors) on a set of mass $`a`$ with boundary mass $`z`$, giving $`z\ge F_n(a+z/2)`$. Here are elementary bounds we will use:

```math
 \begin{aligned}
 F_n(u)&\ge m\big(2u+c\min(u,1/2-u)\big) &&(0\le u\le1/2),
 \\ F_n(u)&\ge m\big(1-C(u-1/2)^2-C/n\big) &&(|u-1/2|\le c_1).
 \end{aligned}
```

For the first, $`F_n(1/4)/m`$ tends by the binomial central and local limit estimates to $`\exp(-(\Phi^{-1}(1/4))^2/2)>1/2`$, with $`\Phi`$ the normal distribution function. Use concavity on either side of $`1/4`$. For the second, within $`\sqrt n`$ levels of center the knot spacing is at least $`c/\sqrt n`$ by Stirling and consecutive slopes differ by $`4/(n+1)`$. Sum the slope changes from the center, using $`|u-1/2|/\sqrt n\le (u-1/2)^2+1/n`$. Only sufficiently large $`n`$ is needed.

In (4) take $`a=\mu(A)\ge a'=\mu(A')`$, where $`a+a'=1/2+O(t)`$. Both boundary masses are $`O(m)`$. To retain the leading coefficient we apply the displayed lower bounds at the shifted arguments themselves. The first bound, by symmetry if an argument exceeds $`1/2`$, gives

```math
            \mu(\partial A)+\mu(\partial A')
                    \ge m(1+c' a'-O(t)).
```

Indeed the smaller argument is at most $`1/4+O(t)`$, the larger at most $`1/2+O(t)`$, and their sum is $`1/2+O(t)`$. Hence $`a'=O(t)`$. The second bound at $`a+\mu(\partial A)/2`$ now gives $`\mu(\partial A)\ge m(1-Ct^2)`$. Subtract this from (4) and use the first bound at the smaller argument to obtain both estimates in (5) for $`A'`$.

This works for every grouping. Thus there is a child carrying more than half of $`F\setminus R`$ for large $`n`$. Otherwise collecting children until their mass reaches one quarter of the trimmed total leaves at least a quarter on the other side, a contradiction. Take that child alone and (5) follows. The mass dropped by following it, including $`Z`$ and any temporarily removed vertices in other children, is $`O(t^2)`$.

## 3. Accumulating the losses

Root at a median $`o`$. Its fiber is a smallest balanced separator by [the exact bound](WAIST.md). By [the classification](SHAPE.md), one can orient the bits and start in a branch with preimage $`B_1`$ satisfying

```math
                \{S>6\}\subseteq B_1\subseteq\{S\ge-6\}.              \qquad\text{(6)}
```

Indeed for a plain middle layer the two sides are connected and cannot go into the same branch. For either projection in the classification the side of mass $`1/2`$ is connected for sufficiently large $`n`$. To see this for the parity projection, increase the ordinary bits to all ones, where the pair may be changed freely. The projected signed sum differs from the full one by at most three. The half-mass side fills its branch.

Follow the main child repeatedly while $`\mu(B_1\setminus B_j)<t`$, where $`B_j`$ is the current subtree preimage. Condition (2) holds with a fixed constant. If the loss first reaches $`t`$ at $`B_{l+1}`$, the step bound $`O(t^2)`$ shows that (2) still holds there with a slightly larger constant. Hence by the first estimate of (3) at this endpoint, at most $`C t/K`$ of the lost mass is above $`S=Kt\sqrt n`$, for any fixed large $`K`$. This uses (6) and $`b=0`$ off $`B_{l+1}`$. Fix $`K`$ so this is below $`t/2`$.

We bound each step's loss in the band $`-6\le S\le Kt\sqrt n`$. The part in $`Z\cup R`$ has mass $`O(m)`$. For the other part $`E`$ of (5), use a uniform increasing chain from all minus to all plus, obtained by a random ordering of flips. If the chain visits $`E`$ in this band, it must first pass through an outer boundary point at height between $`-8`$ and $`Kt\sqrt n`$. Each such level has mass at least $`c m`$, and the chain is uniform at each level. Thus the probability of a visit is at most $`C\mu(\partial E)/m\le C t^2`$. Each level therefore has fraction at most $`C t^2`$ in $`E`$ within the band. The band has mass $`O_K(t)`$, giving loss $`O_K(t^3)`$ per step. Crucially, the estimate of the loss above the band was applied **once** at the endpoint.

It follows that $`l\ge c/t^2=c n^{1/3}`$. A crossing must eventually occur since the support is finite and the main child exists as long as the loss is smaller than $`t`$. By (3) and the bound following it, each traversed vertex has mass at least $`c m`$. This proves the path assertion and (1). $`\square`$

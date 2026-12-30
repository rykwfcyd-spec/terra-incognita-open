# How many trees can carry the full entropy?

[Walk and distance](LAMPS.md) · [The single graph bound](IMAGE.md)

## 1. Two different thresholds

Let $`H_n(k)`$ be the maximum entropy in nats of a deterministic nonexpanding image of $`X_n`$ in a product of $`k\ge1`$ copies of the same tree $`T_d`$, with sum distance. One may choose a different map at each $`n`$ and use only the radius-$`n`$ ball as domain. After fixing the image of the identity there are only finitely many such maps on this ball. Put $`h=u\log b`$ as in [the walk calculation](LAMPS.md).

Then

```math
           H_n(k)\asymp_d\min(n,k\sqrt n),\qquad
           \frac{H_n(k_n)}{n}\to h\quad\Longleftrightarrow\quad
                        \frac{k_n}{\sqrt n}\to\infty .\qquad\text{(1)}
```

In particular, for each fixed $`C<\infty`$ the limsup of $`H_n(\lceil C\sqrt n\rceil)/n`$ is strictly less than $`h`$. This second claim uses the matching tree degree and the Lipschitz constant one.

The upper order bound follows from [the image entropy estimate](IMAGE.md) and the entropy of the source. Conversely read the lamps closest to zero. This projection is nonexpanding, since one generator changes one lamp by one edge. Each edge at distance at most $`\sqrt n`$ has expected crossing count at least $`c\sqrt n`$ for large $`n`$, using the central binomial estimate for pointer positions at times in $`[n/2,n)`$ of the proper parity. Given the crossing counts the selected lamps are independent, with total entropy at least $`h`$ times the sum of their counts. This proves the lower order bound. When $`k/\sqrt n\to\infty`$ the selected lamps cover all crossings with probability tending to one, by the pointer maximum estimate. This gives sufficiency for the second threshold.

## 2. The cost of frequently used prefixes

Suppose for a contradiction that $`k\le C\sqrt n`$ and the output $`Y`$ of some maps has entropy $`hn-o(n)`$ along a subsequence. Root the output trees at the image of the identity. Denote by $`T`$ the sum of output depths. Condition on a record $`W`$ consisting of the full array of crossing counts, the pointer endpoint, and the final depths $`D_i`$ of all lamps. Its entropy is $`O(\sqrt n\log(n+1))`$ by the range estimate. Conditional on $`W`$ the active lamp addresses $`A_i`$ are independent uniform words on the corresponding spheres. Put $`D_*=\max_i D_i`$, $`B=\sum_i D_i`$. By the distance formula and the assumptions,

```math
                   T\le B+2R,\qquad \mathbb E B=un+O(\sqrt n).
```

For each outward edge $`e`$ in each output tree let $`g_e`$ indicate whether the root path of the output uses $`e`$. Put $`p_e=\mathbb E[g_e\mid W]`$. All sums of edge indicators are finite since $`T\le n`$. Mark an edge at depth $`j`$ as heavy when $`p_e>b^{-j/2}`$. There are at most $`b^{j/2}`$ such edges at this depth in each tree, by disjointness. In each output coordinate let $`J`$ be the depth of its last heavy edge, zero if none, and write $`J_*`$ for the sum of these depths.

Given $`W`$, describe the depth and $`J`$ in each output coordinate. For $`J>0`$ specify the heavy edge at depth $`J`$ from its list, then the remaining suffix. At $`J=0`$ use the ordinary sphere bound. The chain rule and log support sizes give

```math
        H_{\rm Sh}(Y\mid W)
             \le O(k\log(n+1))+\log b\,\mathbb E(T-J_*/2).
```

Since conditioning lost $`o(n)`$ nats, $`\mathbb E T=un+o(n)`$ and $`\mathbb E J_*=o(n)`$. It follows that

```math
 \mathbb E\sum_e p_e^2=o(n),\qquad
 \mathbb E\sum_e\mathrm{Var}(g_e\mid W)=un+o(n).\qquad\text{(2)}
```

Indeed the heavy edges contribute at most $`\mathbb E J_*`$ to the first sum. At each depth in each coordinate the light edges contribute at most $`b^{-j/2}`$.

## 3. Resampling half of the lamps

Conditionally on $`W`$, independently replace each $`A_i`$ with probability $`1/2`$ by a fresh sample in its sphere. Use primes for the corresponding new input and output. These inputs are still in the ball since their distance to the identity depends only on $`W`$. The nonexpanding map and the distance formula give

```math
 \mathbb E[d(Y,Y')\mid W]\le \sum_i D_i+2R .
```

Indeed changing a set of lamps costs at most twice their total depth plus a single traversal charge $`2R`$.

On the other hand $`d(Y,Y')=\sum_e(g_e-g'_e)^2`$. Use the orthogonal decomposition of a function on the independent addresses by subsets of coordinates, as in [O'Donnell, Chapter 8](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=214). If $`V_{e,j}`$ is the conditional variance contribution from subsets of size $`j`$, then

```math
   \mathbb E[(g_e-g'_e)^2\mid W]
           =2\sum_{j\ge1}(1-2^{-j})V_{e,j}.
```

Indeed expand in a product of orthonormal bases containing the constant one. Each nonconstant tensor survives in conditional expectation exactly when none of its nonconstant coordinates is replaced. Its multiplier is then averaged to $`2^{-j}`$. Thus the coefficient in the display is one at $`j=1`$ and at least $`3/2`$ for $`j\ge2`$. By (2) and the upper bound we must have

```math
                 \mathbb E\sum_e\sum_{j\ge2} V_{e,j}=o(n).\qquad\text{(3)}
```

## 4. Why the remaining variance cannot be packed

The one-coordinate contribution is

```math
             V_{e,1}=\sum_i\mathrm{Var}(\mathbb E[g_e\mid W,A_i]\mid W)
                        \le C_d n b^{D_*} p_e^2 .
```

Each conditional probability inside has mean $`p_e`$ and maximum at most $`p_e`$ times the size of that input sphere. There are at most $`n`$ active inputs. For light edges at depths $`j>2D_*+8\log_b(n+1)`$ this bound is at most $`C_d(n+1)^{-3}p_e`$, with negligible sum. The total variance on heavy edges is negligible in expectation by Section 2. Equation (3) now gives

```math
           \mathbb E\!\left[\sum_{\text{output coordinates }a}
           \big(\mathrm{depth}_a-2D_*-8\log_b(n+1)-1\big)_+
                    \right]=o(n).\qquad\text{(4)}
```

Indeed the left side is bounded by the expected sum of $`p_e`$ over the deep edges just considered, and $`p_e=\mathrm{Var}(g_e\mid W)+p_e^2`$. This estimate allows the assignment of lamps to output coordinates to depend arbitrarily on the entire input.

For every fixed $`\epsilon>0`$, with probability bounded below independently of large $`n`$, **all** the crossing counts are at most $`\epsilon\sqrt n`$. Here is a direct proof. Split the steps into a fixed large number $`m`$ of nearly equal blocks. For a block of length $`l`$, require final displacement between $`2\sqrt l`$ and $`3\sqrt l`$, maximum absolute displacement from the start at most $`A\sqrt l`$, and maximum edge crossings at most $`A\sqrt l`$. By the central limit theorem, the [moment estimates](BRIDGES.md#4-local-times) and a fixed sufficiently large $`A`$, the joint probability is bounded below by a positive constant. The block events are independent. Their starting points advance by at least a constant times $`\sqrt{n/m}`$, so any one edge is in the ranges of at most $`O(A+1)`$ blocks. On their intersection every crossing count is $`O(A(A+1)\sqrt{n/m})`$. Choose $`m`$ large enough, still fixed.

On this event $`D_*\le\epsilon\sqrt n`$. But $`B/n\to u`$ in probability, by coupling all lamp steps to independent free signs with expected total reflection correction $`O(\sqrt n)`$. Also $`T/n\to u`$ in probability since $`B+2R-T\ge0`$ has expectation $`o(n)`$. Taking $`\epsilon`$ so that $`2 C\epsilon< u/2`$ contradicts (4) on a set of probability bounded away from zero. This proves necessity, including the strict limsup gap by subsequence selection. $`\square`$

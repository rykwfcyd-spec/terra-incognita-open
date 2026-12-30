# A small amount of conditioning makes the line walk usable

[Application](IMAGE.md)

Let $`S_0=0,S_1,\ldots,S_n`$ be a simple symmetric random walk on $`\mathbb Z`$. Divide the time steps into $`O(n/L)`$ successive blocks of length between $`L`$ and $`2L`$, for $`1\le L\le n`$. We use $`L`$ of order $`\sqrt n`$.

**Lemma.** By giving a discrete variable of entropy $`O(n/L)`$ one can represent the conditional line path by independent variables of two kinds.

* The positions at the block boundaries are conditionally independent.
* Each bridge between these positions is sampled given its endpoints by a fresh independent seed.

Thus changing one input variable changes the path within at most two consecutive blocks. Giving the exact positions at all boundaries instead could cost an extra logarithmic factor.

## 1. Coarse positions

Use the integer coordinate $`U_t=(S_t-(t\bmod 2))/2`$ at each checkpoint. Take a power of two $`B`$ between $`\sqrt L`$ and $`2\sqrt L`$, using one at $`L=1`$. Record the box indices $`\lfloor U_t/B\rfloor`$ there. Their successive differences have uniformly bounded second moments by the walk variance. Each has bounded entropy, for instance by comparison to the normalized weights $`(1+j^2)^{-1}`$ on the integers, so the record has the stated entropy order.

For a block from time $`t`$ to $`t+h`$ the transition matrix in these integer coordinates is $`p(v-u)`$, a shifted binomial mass function with maximum $`O(1/\sqrt L)`$. Its sum of absolute first differences is twice its maximum by unimodality.

## 2. Positive rectangles

On each pair of consecutive recorded boxes, write the transition as a sum of nonnegative multiples of rectangle indicators. At stage zero use the minimum entry on the whole box pair. At stage $`j`$ subdivide both boxes dyadically to length $`B/2^j`$. Use on each such rectangle the difference between its minimum and its parent's minimum. The final rectangles are singletons, so the coefficients sum to the transition entry at every point.

Given the checkpoint positions, choose one of the containing rectangles independently for each block, with probability proportional to its coefficient. Record the level and the two within-box subindices. The extra entropy per block is bounded. In fact for fixed $`u`$, under the original transition out of $`u`$ the probability of choosing a level greater than $`j`$ is bounded by

```math
       \sum_v\left(p(v-u)-\min_{|e|\le 2 B/2^j} p(v-u+e)\right)
                        \le C\,2^{-j}.
```

The sum uses all next boxes. The bound follows by summing nearby absolute differences of $`p`$, each used at most $`4 B/2^j+2`$ times, for levels before the last. Consequently the mean level and its entropy are bounded, and the subindices take at most $`2j`$ bits given that level. The calculation is unconditional on the box record, which suffices for the entropy upper bound.

## 3. Independence

Fix a joint record of boxes and rectangles of positive probability. The product of original transition probabilities and conditional rectangle probabilities is now a product of constants and rectangle indicators, with $`U_0`$ fixed. Each checkpoint is restricted only to the intersection of its incoming and outgoing intervals, or just the incoming one at the end. The conditional law is a product of uniform laws there. The path segments given the checkpoints keep their original independent bridge laws. Independent finite seeds can be used, for instance by preparing one independent bridge for each possible endpoint pair and reading the required entry of the array for a block. This proves the lemma. $`\square`$

## 4. Local times

We include the moment estimates needed in the application. For $`R`$ the edge range, $`N_i`$ the edge crossing counts and $`M_*=\max_i N_i`$,

```math
      \mathbb E R^j=O_j(n^{j/2})\quad(j\ge1),\qquad
      \mathbb E M_*=O(\sqrt n),\qquad
      \sum_i\mathbb E N_i^2=O(n^{3/2}).\qquad\text{(1)}
```

The first follows by the exponential martingale bound for the maximum in each direction. The last follows from the second since $`\sum N_i=n`$.

Here are details of the bound on the maximum. Let $`L_n(a)`$ count visits to $`a`$ at times $`0,\ldots,n-1`$. For an integer interval $`I`$ of size $`h\ge1`$, uniformly over starts,

```math
      \mathbb E L_n(I)\le C h\sqrt n,\qquad
      \mathbb E L_n(I)^2\le C h^2 n .
```

The first follows by the maximum binomial mass bound at each time, and the second by ordering the two visits and applying the first bound after the earlier one. The same argument for four visits gives $`\mathbb E L_n(a)^4\le C n^2`$.

The identity

```math
 |S_n-a|-|a|=L_n(a)+\sum_{k< n}\mathrm{sign}(S_k-a)(S_{k+1}-S_k),
 \qquad \mathrm{sign}(0)=0
```

gives for $`a\ne b`$

```math
       \|L_n(a)-L_n(b)\|_4\le 2|a-b|+C n^{1/4}|a-b|^{1/2}.
```

Indeed the martingale difference between the two sums has quadratic variation at most four times the visits to the intervening closed interval. The fourth moment bound $`\mathbb E M_n^4\le C\mathbb E [M]_n^2`$ here also follows directly. Expand the fourth power one step at a time, cancel the odd terms by conditional symmetry and bound by $`6\mathbb E[\max_{k\le n}|M_k|^2 [M]_n]+\mathbb E [M]_n^2`$. Apply Cauchy–Schwarz and Doob's fourth moment inequality.

On an interval of dyadic length $`B'`$ between $`\sqrt n`$ and $`2\sqrt n`$, use adjacent increments of successively finer dyadic grids. At level $`j`$ the fourth norm of the largest increment is at most $`2^{j/4}`$ times the preceding bound at spacing $`B'2^{-j}`$. These norms sum to $`O(\sqrt n)`$. Including the two endpoints, every site is reached by a chain using at most one increment at each scale. Thus the maximum local time on any such interval has fourth norm $`O(\sqrt n)`$ uniformly. Tile the line by these intervals. The probability of visiting interval number $`k`$ is bounded by $`C e^{-c k^2}`$ when numbered from the origin in either direction. Hölder's inequality and summation give the same $`O(\sqrt n)`$ bound on the expected global maximum. Finally $`N_i\le L_n(i)+L_n(i+1)`$, proving (1).

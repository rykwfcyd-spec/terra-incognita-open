# One fixed map for every late pair of observations

[Question and necessity](BOX.md) · [Local probability estimates](RADII.md)

## 1. Statement and plan

Let $`\beta`$ be a refinement of $`\alpha`$ as in [the distributional theorem](BOX.md). There is a fixed deterministic map $`F`$ of vertices taking the input root to the output root, taking every edge to an edge, and satisfying

```math
 \|\mathcal L(F(X_n),F(X_{n+1}))-\mathcal L(Y_n,Y_{n+1})\|_{\rm TV}
                                              \longrightarrow 0.\qquad\text{(1)}
```

For a strict refinement [three consecutive observations](BOX.md#3-three-observations-and-entire-paths) cannot be matched. Every random choice in the construction below is a deterministic function of letters in a vertex address. No new randomness is available to $`F`$.

Treat a single input coordinate with its assigned group of $`s`$ output coordinates. When $`s=1`$ use the identity. Otherwise write $`\gamma`$ for the within-group weights, so $`\beta_j=\alpha_i\gamma_j`$ there. As before $`b=d-1`$ and $`u=(d-2)/d`$. Label the successors of each rooted tree by $`d`$ symbols at its root and by $`b`$ symbols thereafter. At depth $`m`$ a uniform vertex has independent uniform address letters with these alphabet sizes. The word from the root to any input vertex will determine a walk from the output root. Reading one more letter always makes one edge step. This ensures a nonexpanding map with no restrictions on the order in which input addresses are visited by the actual random walk.

The output must reproduce the distribution of the **vector** of depths. If their sum is $`t`$ near $`u\alpha_i n`$, the target deviations of the first $`s-1`$ depths about $`t\gamma`$ have to look locally Gaussian with covariance approximately

```math
           \frac{t}{u} V,\qquad
 V=\mathrm{diag}(\gamma_1,\ldots,\gamma_{s-1})
                      -\gamma_{< s}\gamma_{< s}^{\mathsf T}.\qquad\text{(2)}
```

The last depth is fixed by the sum. [The radial calculation](RADII.md) proves the required total variation version with the parity constraint on the sums. Assigning letters independently to output trees with frequencies $`\gamma`$ would give covariance $`t V`$ and miss the factor $`1/u`$.

## 2. The address rule

An even number of **seed letters** will be used intermittently. For each successive pair of seed letters step to a fixed chosen neighbor of the current output and straight back. At a proper prefix of a pair the output is that neighbor. The choice of neighbor can use any fixed enumeration. In contrast, every **payload letter** advances one level in one target tree. A seed is used solely to determine future assignments or initial directions.

First ignore two seed letters. All remaining input letters now have alphabet size $`b`$. Obtain uniform first directions for all $`s`$ output trees from a seed of random even length with exponential tail. In each trial read an even number $`D`$ of letters with $`b^D\ge d^s`$, accept an initial segment of the $`b^D`$ equiprobable words of size a positive multiple of $`d^s`$ and use its residue modulo $`d^s`$. Repeat on rejection. The chosen directions are independent of the waiting length. Next use $`s`$ payload letters, one for each tree, to take these first edges, ignoring their symbol values. An unfinished trial always specifies an output by the rule for seed pairs.

Then for $`k=1,2,\ldots`$ use blocks of $`L_k=k^3`$ payload letters, each preceded by a deterministic even number $`O(1+\log k)`$ of seed letters. These seed letters select an assignment word of length $`L=L_k`$ from the following law, to total variation error at most $`k^{-3}`$.

* Fix an integer $`J>1/u`$ and $`\theta=(1/u-1)/(J-1)`$. Partition $`L`$ positions into $`\lfloor\theta L/J\rfloor`$ groups of size $`J`$ and the rest singletons. Independently label each group with distribution $`\gamma`$, giving all its positions the same label. Use only the total counts $`C_1,\ldots,C_s`$ of these labels.
* Make a balanced word with these counts and rotate it by an independent uniform cyclic offset. A balanced word here can be made by sorting the numbers $`h/C_j`$ for $`1\le h\le C_j`$, marked with letter $`j`$, breaking ties by index. The counts up to any threshold $`x`$ differ from $`x C_j`$ by at most one. Allowing ties and subtracting two prefixes shows that any cyclic interval of length $`a`$ has count vector $`a C/L+O_s(1)`$.
* The label in a payload position selects the output coordinate to advance, and the actual input letter there selects its next successor among $`b`$ alternatives.

There are at most $`(L+1)^s L`$ choices of counts and offset. Rounding their cumulative probabilities, or distributing integer remainders, on an even-length base-$`b`$ seed with at least $`k^3(L+1)^s L`$ possibilities gives the asserted accuracy. This is a prescription also for nonrational $`\gamma`$ using their real probabilities. The map is defined once on all finite addresses, independently of $`n`$.

## 3. What is seen at a payload position

Condition on the input depth $`m`$ and the length of the initial seed. Exclude the few positions in or immediately adjacent to later seed intervals, so the last and next letters are payload positions in the same block. We work as this block index tends to infinity with initial seed length bounded. Let $`t`$ be the total number of payload letters read. The number of seed letters used since initialization is $`O(k\log(k+1))=o(\sqrt m)`$, as $`m`$ is of order $`k^4`$. In particular $`m-t`$ is even and $`o(\sqrt m)`$.

Let $`G_{t,\gamma}`$ be the lattice Gaussian approximation in [the radial calculation](RADII.md#1-lattice-convention) with center $`t\gamma_{< s}`$ and covariance $`(t/u)V`$. Complete the last coordinate to sum $`t`$. We claim that the depth vector has this law up to vanishing total variation error. Moreover, for **either** the last or the next assignment label separately, its joint law with the depths is within vanishing total variation of the product with $`\gamma`$.

First use ideal independent count and rotation laws. In a complete block the count vector has mean $`L\gamma`$ and its first $`s-1`$ coordinates have covariance

```math
          \left(L+J(J-1)\lfloor\theta L/J\rfloor\right)V
                            =(L/u+O(1))V.
```

Summed over completed blocks, a positive limiting fraction of the positions are independent singletons. The local limit proof in [the radial calculation](RADII.md#3-the-distribution-inside-one-group) gives the claimed Gaussian shape for their total together with the size-$`J`$ groups, with the total completed length in place of $`t`$. Omitting any fixed initial number of blocks does not affect this assertion.

The current partial block of $`a`$ payload letters contributes $`a\gamma+O_{\Pr}(\sqrt L+1)`$ by the count variance and the cyclic interval bound. This error is $`o_{\Pr}(\sqrt t)`$, and $`L=o(t)`$. Its entire assignment word is independent of the completed blocks. Conditional on that word we can translate the completed Gaussian by the partial counts and the fixed initial directions. By continuity on the scale $`\sqrt t`$ the expected total variation error relative to $`G_{t,\gamma}`$ tends to zero. The label at either specified position has law $`\gamma`$ by the uniform rotation and the mean counts. This proves the joint assertion. Independence of the two labels from **each other** is neither required nor claimed.

For the rounded law couple all blocks from a fixed $`k_0`$ onwards to the ideal choices at cost at most $`\sum_{k\ge k_0} k^{-3}`$. Earlier blocks contribute a bounded displacement for fixed $`k_0`$, already allowed in the calculation. Send $`k_0`$ to infinity last. The payload symbols determining successors are independent of the seed letters. Thus given the depths and either tested assignment label, the output directions have the exact independent uniform laws on their spheres, including the first symbols because of the independent accepted residue.

## 4. Returning to a random observation time

The input depth vector at $`n`$ has the lattice Gaussian law up to $`o(1)`$ in total variation by [the radial calculation](RADII.md#2-walk-depths). In particular, for any fixed large $`A`$ we can work within $`A\sqrt n`$ of each mean $`u\alpha_i n`$ with an error tending to zero as $`A`$ grows. First condition on the initial trial lengths, cutting off their exponential tails at a fixed constant. This can be done by extending each uniform sphere address to an independent infinite string, as the depths are independent of those strings. The probability of not finishing initialization tends to zero.

In each such central interval the block lengths are of order $`n^{3/4}`$, so there are only a bounded number of seed intervals meeting it. They and their immediately adjacent positions occupy $`O(\log n)`$ exceptional depths. Their probability tends to zero by the radial approximation. Off the exceptions the map from $`m`$ to $`t`$ in each coordinate is injective, decreases it by $`o(\sqrt n)`$ and preserves parity. Hence the joint law of the resulting group totals is within $`o(1)`$ of the input depth law. Indeed on this good set the Gaussian masses at the source and image lattice points have ratio $`1+o(1)`$ uniformly on the central box. Summing their overlap proves the assertion, without requiring surjectivity on all depths. Remove the two cutoffs after taking the limit.

Apply Section 3 independently to each split group, given the input depths and initialization lengths. By [the Gaussian decomposition](RADII.md#4-conditioning-on-the-group-totals) the resulting vector of depths has the target law up to vanishing total variation. The labels for a last or next payload position in any tested group may be included with their independent law $`\gamma`$, with the same vanishing error. All output positions are uniform on their spheres given the depths up to this error. This proves the one-time conclusion.

Finally, away from the negligible exceptions, the next input step chooses a group with probabilities $`\alpha_i`$. Its sign is outward with probability $`b/d`$ and inward with probability $`1/d`$, independently of the current address given a nonzero depth. Outward uses the **next** assignment and an independent uniform successor letter. Inward undoes the **last** payload step and goes to the parent in that assigned coordinate. In each case the target coordinate therefore has distribution $`\alpha_i\gamma_j=\beta_j`$ jointly with the desired first observation up to vanishing error. Target zero depths have vanishing probability and can be discarded. These are precisely the transition probabilities required for (1). $`\square`$

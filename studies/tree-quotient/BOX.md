# An observation at one time detects forbidden mergers

[Counterexample](PROOF.md) · [Converse construction](SPLIT.md)

## 1. Statement

Use the walks on products of $`d`$-regular trees in [Section 2](PROOF.md#2-calculation), with the same $`d\ge3`$, positive probability vectors $`\alpha`$ of length $`m`$ and $`\beta`$ of length $`r`$, and fixed starting vertices. Denote the walks by $`X,Y`$. A **refinement** means a partition of the target coordinates into groups $`J_1,\ldots,J_m`$ with

```math
                  \sum_{j\in J_i}\beta_j=\alpha_i\qquad(1\le i\le m).
```

The distances are the sums of the ordinary edge distances.

**Theorem.** If $`\beta`$ is not a refinement, every nonexpanding vertex map $`f_n`$ satisfies

```math
       \|\mathcal L(f_n(X_n))-\mathcal L(Y_n)\|_{\rm TV}
                             \ \ge\ 1-Ce^{-cn} .\qquad\text{(1)}
```

The positive constants depend only on the two probability vectors and $`d`$. The map need not take the input start to the output start. It can change with $`n`$. The same conclusion holds if, for every pair in the input radius-$`n`$ ball, the distance of their images is at most their distance plus $`\epsilon n`$ for a sufficiently small fixed $`\epsilon>0`$.

If $`\beta`$ is a refinement, [one fixed edge-preserving map](SPLIT.md) makes the total variation distance go to zero, even on two consecutive observations at $`n,n+1`$.

## 2. Proof of (1)

Write $`u=(d-2)/d`$. For any fixed small $`\lambda>0`$, outside a set of probability exponentially small in $`n`$, every input coordinate depth is within $`\lambda n`$ of $`u\alpha_i n`$. The same holds for output depths and $`u\beta_j n`$. Use sums of independent bounded signed coordinate increments, plus the reflection corrections in [the speed calculation](PROOF.md#2-calculation). The corrections have exponential tails. Conditional on all depths, the coordinates are independent uniform points on their spheres. Depth and prefixes are always taken from the specified start of the appropriate walk.

Let $`P`$ be the input law at $`n`$ and $`Q`$ the desired output law. Thin $`P`$ to a subprobability whose image is dominated by $`Q`$. Give each input $`x`$ the acceptance probability

```math
             a(x)=\min\{1,Q(f_n(x))/(f_{n*}P)(f_n(x))\}
```

on the support, then discard atypical input and output depths by setting the weight to zero there. The retained mass is the overlap $`1-\mathrm{TV}`$ up to an exponentially small loss. Every typical target point has, in each component, a prefix of length $`k=\lfloor\lambda n\rfloor`$ when $`n`$ is large and $`2\lambda< u\min_j\beta_j`$. Each prescribed such prefix has target probability at most $`C(d-1)^{-k}`$.

Condition on one input depth vector with probability $`w>0`$. Draw two independent values for each input coordinate. Combine them in all $`2^m`$ ways, writing $`Z_\sigma`$ for a corner of this random box. Given the samples, retain each corner independently with probability $`a(Z_\sigma)`$. If the mean conditional acceptance probability is $`\theta`$, then

```math
             \Pr(\text{every corner retained})\ \ge\ \theta^{2^m}.
```

This is the elementary box inequality. Double the coordinates one at a time. At each doubling the new product expectation is the expectation of a square of a conditional mean, at least the square of the previous product expectation. This proves the claim also for weights and coincident corners.

The all-zero and all-one corners are independent. Given the depth vector, the retained image of either has mass at most $`C(d-1)^{-k}/w`$ on each specified prefix in a target component, since its unconditional contribution is dominated by $`Q`$. By independence and a union bound, the probability that both are retained and share a $`k`$-prefix in **any** target coordinate is at most $`Cr(d-1)^{-k}/w`$.

We show that retaining every corner requires such a shared prefix. Otherwise follow the chain between these two opposite corners changing one input coordinate at a time, in order. Write $`I_i`$ for the set of output indices whose $`k`$-prefix changes at step $`i`$. Every output index changes at least once. At step $`i`$ the input distance is at most $`2(u\alpha_i+\lambda)n`$. In every output index $`j`$ with a changed prefix, the distance is at least $`2(u\beta_j-2\lambda)n`$. The assumed distance bound gives

```math
              \sum_{j\in I_i}\beta_j
                  \ \le\ \alpha_i+\frac{(2r+1)\lambda+\epsilon/2}{u}.
```

Take $`\lambda,\epsilon`$ so small that the error is below the smallest **positive** difference between a subset sum of $`\beta`$ and any $`\alpha_i`$, if any such difference exists. Finiteness suffices. Thus each sum is at most $`\alpha_i`$. Summing over steps forces every output index to occur exactly once and every inequality to be an equality. This is a refinement, a contradiction.

It follows that $`w\theta\le (Cr(d-1)^{-k})^{1/2^m} w^{1-1/2^m}`$. There are at most $`(n+1)^m`$ input depth vectors. Summing gives (1), absorbing polynomial factors and the two atypical probabilities into the constants. $`\square`$

## 3. Three observations and entire paths

For a strict refinement, any deterministic vertex map $`f`$, even if chosen separately for this window, has

```math
 \|\mathcal L((f(X_{n+s}))_{s=0}^2)-
           \mathcal L((Y_{n+s})_{s=0}^2)\|_{\rm TV}
       \ \ge\ \frac{\sum_i\alpha_i^2-\sum_j\beta_j^2}{d}\ >0.\qquad\text{(2)}
```

The event is equality of the first and third observations. A return in the original walk has probability $`\sum_i\alpha_i^2/d`$ and remains a return under every map. The target probability is $`\sum_j\beta_j^2/d`$. A strict split lowers the sum of squares. No distance bound is used here. Applying the test on disjoint pairs of successive steps gives distance at least $`1-Ce^{-cN}`$ for paths with $`N`$ steps, by concentration about the distinct return frequencies. Each original pair has the same conditional return probability given its entire past, making these indicators independent. Mapped returns dominate the original ones pointwise.

For a nonrefinement (1) already gives exponential separation for the whole path under nonexpanding maps. Thus apart from reordering, all the different probability vectors above give path laws exponentially separated after any such map, despite identical entropy rates, speeds and return exponents.

## 4. Exact laws from one start

Suppose one fixed map gives the exact desired path law from just the specified start. Every adjacent pair occurs with positive probability at some time, so the map preserves edges and is nonexpanding. The preceding results force a permutation of the weights. The same reasoning works even with just the exact one-time laws for all times and the edge condition. Indeed (1) forces a refinement and comparison of the number of possible positions at time one gives $`md\ge rd`$, ruling out a strict refinement.

After identifying the roots and permuting coordinates the source and target are the same weighted graph. The map must permute the finite support of the distribution at time $`n`$ since it maps that support onto itself. The supports for each parity are increasing. Hence the map is bijective on each parity class and preserves parity. Since every vertex has the same finite degree it is a graph isomorphism.

For completeness, two different edges at a vertex lie on a common square exactly if they are in different coordinates. A graph isomorphism thus induces a permutation of factors at each vertex. Across one edge the corresponding coordinate is shared, and taking the square with each other direction shows that every other coordinate agrees at the two vertices. The permutation is global. The image component in the assigned coordinate is unaffected by changes in any other coordinate, so the map is a product of individual tree isomorphisms after that permutation. The one-step law matches the weights. This also proves sufficiency.

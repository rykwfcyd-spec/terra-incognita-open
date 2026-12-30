# Every smallest balanced separator

[Sharp separator bound](WAIST.md) · [Statement for all entropies](PROOF.md)

## 1. Shapes

Let $`n\ge1`$. Up to permuting and flipping bits, the sets of size $`\binom n{\lfloor n/2\rfloor}`$ separating $`Q_n`$ into components of size at most $`2^{n-1}`$ are the following.

* The middle layer of $`Q_n`$.
* For $`n=2k`$, the inverse image of a middle layer of $`Q_{n-1}`$ under deletion of a single bit.
* For $`n=2k`$, the inverse image of a middle layer of $`Q_{n-1}`$ under replacement of two bits by their sum modulo two.

The descriptions may coincide in small dimensions. All attain equality at **every radius** in [the neighborhood inequality](WAIST.md#1-exact-statement). For the two projections the output bits are independent and fair, and any prescribed one-bit move downstairs can be lifted in one input step. Thus distances to inverse images are exactly the distances downstairs. The two central choices of layer in odd dimension give equal neighborhood masses. Averaging them by Pascal's rule gives the central band mass in the next even dimension. The surviving vertices on each side have at most half the original mass. Each shape also occurs as a median fiber in a map with the smallest possible maximum fiber, by taking the weight in the indicated cube.

## 2. Reduction to one or two large colors

Use the notation and proof of [the polygon bound](WAIST.md#2-a-binomial-polygon-for-many-colors), with one color per component. The arguments work as well for nonconnected color classes. Assume $`z=m_k`$ and every color has $`a_i\le1/2`$.

**Odd dimension $`2k+1`$.** A color of mass strictly between $`V_{k-1}`$ and $`V_k=1/2`$ would have outer boundary strictly larger than $`m_k`$. Indeed in the extremal initial segment the partial $`k`$-layer gains a strictly larger fraction of the next layer than its own density. Equality in the double count would disconnect the incidence graph between the two layers. This graph is connected by exchanges of one element. For $`k=0`$ there is no partial nonempty layer.

We show some color has mass $`1/2`$. Otherwise all $`a_i\le V_{k-1}=1/2-m_k`$ and $`w=1/2`$. Split along any coordinate. Both face values $`w_b`$ are at most $`1/2+m_k/2`$ by (5) of the polygon proof. Equality in (3) forces **both** values to attain that bound, since $`F_{n-1}`$ is strictly decreasing on $`[1/2,1]`$ in even dimension. But whichever color attains it in a face must then have parent value $`w_i\ge1/2`$, again by (5), contradicting $`a_i\le1/2-m_k`$. This proves the assertion.

**Even dimension $`2k`$.** If some color has $`a_i>V_{k-1}`$, its mass must equal $`1/2`$. A strict intermediate size would give a strict gain in [the half-layer argument](WAIST.md#4-the-exceptional-half-layer) at radius zero, by the same connected incidence graph on sets containing the first coordinate.

Otherwise $`w=1/2`$. Split along any coordinate. Both $`w_b\le1/2+m_k/2`$ are on the plateau of $`F_{n-1}`$ of height $`m_k`$. Both faces must have deletion mass $`m_k`$, and their color masses are at most $`1/2`$ since $`a_{i,b}=w_{i,b}-m_k/2`$. The odd case gives one color of mass $`1/2`$ on each face. They are distinct since no parent color is that large. Their subsets of the common $`(n-1)`$-cube are disjoint by the surviving-edge rule, so they partition it. Every other survivor must agree with its opposite vertex in one of these two half sets. Hence the two colors exhaust all survivors and both have mass $`V_{k-1}`$.

## 3. The one-set input from vertex isoperimetry

In the odd case the color of mass $`1/2`$ is the size of a ball of radius $`k`$. In the last even case each color is the size of a ball of radius $`k-1`$. In both cases its outer boundary is contained in $`Z`$ and already needs all $`|Z|`$ vertices by Harper. Uniqueness for exact ball sizes, for instance [Keevash and Long, Theorem 1.1 and the following remarks](https://arxiv.org/pdf/1807.09618#page=2), makes the color a ball, so $`Z`$ is a middle layer.

It remains to treat a color of size $`2^{2k-1}`$ in even dimension. Its outer boundary is again exactly $`Z`$. The case $`k=1`$ is immediate by inspecting whether the two points are adjacent. For $`k\ge2`$ use [Keevash and Long, Theorem 1.3](https://arxiv.org/pdf/1807.09618#page=3) with the paper's $`x=2k-1`$ and its $`k`$ equal to ours. In their decreasing convention the size and boundary are

```math
        \sum_{i\ge k+1}\binom{2k}{i}+\binom{2k-1}{k},\qquad
        \binom{2k}{k}-\binom{2k-1}{k}+\binom{2k-1}{k-1}
             =\binom{2k}{k}.
```

These give equality in their Lovász bound. Taking the tolerance arbitrarily small shows the set is a generalized Hamming ball of one of their two types. The parameter $`s`$ in their definitions must be $`2k-1`$ by size, since this size lies strictly between two consecutive complete-layer sums.

The first type consists of all sets of size at least $`k+1`$ and all $`k`$-subsets of $`[2k-1]`$. This means at least $`k`$ ones in the first $`2k-1`$ positions. For the second type add to the levels of size at least $`k+1`$ all $`k`$-sets and $`(k-1)`$-sets in $`[2k-2]`$. If $`t`$ is the number of ones outside the last pair, the condition is $`t\ge k-1`$ for an equal pair and $`t\ge k`$ for an unequal pair. Thus one may use the bit indicating agreement of the pair, which differs from their sum modulo two by a flip. In both cases the boundary has the indicated inverse-image description. $`\square`$

The two generalized balls themselves and their one-set characterization are known. The step specific to this question is forcing a single extremal color even when the original cut had no prescribed number of sides.

# How the boundary of a cube controls both tails

[Main theorem](PROOF.md)

## 1. The loss at the edge of a small set

Let $`\mu`$ be uniform on $`\{0,1\}^n`$ with Hamming distance. For $`0<\mu(A)=a\le1/2`$ its inner vertex boundary has mass at least

```math
                c a\sqrt{\log(1/a)/n} .                            \qquad\text{(1)}
```

Consequently,

```math
 \mu\{x\in A:d(x,A^c)>r\}\le
                     a\exp(-c r\sqrt{\log(1/a)/n})                 \qquad\text{(2)}
```

for integer $`r\ge0`$, by eroding $`r`$ times. Indeed the relative rate in (1) can only improve as the set shrinks.

We detail how (1) follows from [Harper's vertex theorem as stated by Keevash and Long](https://arxiv.org/pdf/1807.09618#page=1). That theorem minimizes the outer boundary at an initial segment of the simplicial order. Apply it to the complement. After a bit complement an extremizer for the inner boundary consists of all levels strictly below $`k`$ and a fraction $`\theta`$ of level $`k`$ with $`k\le\lfloor n/2\rfloor`$. Write $`m_i=2^{-n}\binom ni`$ and $`V_j=\sum_{i\le j}m_i`$. If $`k=0`$ the assertion is immediate. Otherwise the inner boundary has mass at least

```math
                 \theta m_k+(1-\theta)m_{k-1}.
```

Indeed all chosen $`k`$-sets have a neighbor outside, and the missing $`k`$-sets touch at least the same fraction of the preceding level by double counting inclusions.
There are $`(1-\theta)k\binom nk`$ such incidences, with at most $`n-k+1`$ at each lower set. Division gives $`(1-\theta)\binom n{k-1}`$. In the other direction the chosen sets give $`\theta(n-k)\binom nk`$ incidences with multiplicity at most $`k+1`$, hence at least $`\theta\binom n{k+1}`$ upper neighbors.

For clarity, for $`j=k-1`$ the elementary binomial estimates are

```math
 \frac{m_j}{V_j}\ge c\left(n^{-1/2}+\frac{n-2j}{n}\right),\qquad
 \log(1/V_j)\le C\left(1+\frac{(n-2j)^2}{n}\right).
```

For the first, consecutive downward ratios are at most $`j/(n-j+1)`$, giving the term $`(n-2j)/n`$. Within $`\sqrt n`$ of the middle use $`m_j\ge c/\sqrt n`$ by Stirling's inequalities. For the second, when $`j<n/4`$ use $`V_j\ge2^{-n}`$. Otherwise sum at least a constant times $`\sqrt n`$ levels immediately below or at $`j`$. By Stirling's inequalities each has mass at least $`c n^{-1/2}\exp(-C(n-2j)^2/n)`$, adjusting constants for small $`n`$. This follows by bounding the binary relative entropy from $`1/2`$ by a constant times squared displacement on $`[1/8,1/2]`$. Finally $`\theta m_k+(1-\theta)m_j`$ is at least half of $`\theta m_k+m_j`$, while $`a=V_j+\theta m_k`$. Thus its ratio to $`a`$ is at least $`m_j/(2V_j)`$, proving (1).

## 2. Rooting the tree

Let $`Y=f(X)`$ and $`p`$ be its law under the one-edge constraint. The image has diameter at most $`n`$ and is connected since the cube is connected and an edge can only map to an edge or a point. Root the tree at a median $`o`$ within the image, so each forward branch has mass at most $`1/2`$. Move into any branch of mass greater than half until this is true. Finite support ensures termination.

One has $`p(o)\ge c_d/\sqrt n`$. If it is below $`1/2`$, some first branch has mass between $`1/(2d)`$ and $`1/2`$. Every point of the outer boundary of its preimage maps to the root. Apply Harper directly to the outer boundary. The initial segment of that mass contains all levels below $`k`$ and a fraction $`\theta`$ at $`k`$. Its outer boundary contains the rest of level $`k`$ and at least the fraction $`\theta`$ of level $`k+1`$ by double counting. The binomial tail bound puts $`k`$ within $`O_d(\sqrt n)`$ of the middle. Both levels have mass at least $`c_d/\sqrt n`$ by Stirling. This proves the root bound for all large $`n`$, and a change in constant covers small $`n`$.

For $`s\ge1`$ call a vertex heavy if the whole subtree below it, including itself, has mass at least $`e^{-s}`$. The heavy vertices form a connected set $`K_s`$ containing the root. Every such vertex $`v`$ satisfies

```math
                             p(v)\ge c_d e^{-s}/\sqrt n.            \qquad\text{(3)}
```

For a nonroot use (1) on the subtree preimage, of mass between $`e^{-s}`$ and $`1/2`$. Its inner boundary maps to $`v`$ because its parent edge is the only way out. For the root use the preceding estimate. At any depth there are at most $`e^s`$ heavy vertices and hence at most $`(n+1)e^s`$ in all.

## 3. Points of very small probability

Use $`s\ge n^{1/3}`$ and first suppose $`s\le n\log 2`$, since there is no larger information value. Take the heavy set with threshold parameter $`s/4`$ and put $`r=\lfloor c_d' s\rfloor`$, with $`c_d'>0`$ small enough that the number of points within distance $`r`$ of this set is at most $`C_d(n+1)e^{s/2}`$. This uses bounded degree only. The total mass of points in this neighborhood with $`p(v)\le e^{-s}`$ is at most $`C_d(n+1)e^{-s/2}`$.

Each connected component outside the heavy vertices is a whole subtree of mass smaller than $`e^{-s/4}`$. A point mapping farther than $`r`$ from the heavy set must lie more than $`r`$ input steps inside its component preimage. Apply (2) there and sum over the disjoint components. This gives

```math
                 \Pr\{-\log p(Y)\ge s\}\le C_d e^{-c_d s^{3/2}/\sqrt n},
```

since the previous neighborhood term also obeys this bound, with constants enlarged for bounded $`n`$.

## 4. A small collection that carries mass

Let $`1\le s\le n^{1/3}`$ and $`m_s=s^{3/2}/\sqrt n`$. We prove there is a set of at most $`e^{C_d s}`$ vertices with mass at least $`c_d m_s`$. If $`K_s`$ has at least that much mass, select heavy vertices until the target is reached. By (3) at most $`1+C_d s^{3/2}e^s`$ are needed.

Otherwise $`K_s`$ itself has at most this many vertices. Its neighborhood of radius $`\lceil s\rceil`$ has size at most $`e^{C_d s}`$. By (2), at most $`\exp(-c m_s)`$ of the whole probability can be outside this neighborhood. Since $`m_s\le1`$, the mass retained is at least $`c' m_s`$, as claimed. $`\square`$

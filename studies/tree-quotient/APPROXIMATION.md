# Exact spectral equality has no converse in mean

[Exact result](CONVERSE.md) · [Quotient construction](../quotient-entropy/PROOF.md)

## 1. Maximal failure even at fixed degree

Fix an integer $`D\ge3`$. Put $`q=D-1`$, $`u=(q-1)/(q+1)`$. There are symmetric simple walks of degree $`D`$ on **amenable** groups $`G_R`$ such that

```math
  \rho_R=1,\qquad h_R\to u\log q,\qquad
  \mathrm{dist}(\log K_R(g,\xi),\{-\log q,\log q\})
                   \to0\quad\text{in every finite } L^p .\qquad\text{(1)}
```

The last law is the product of the uniform step and the **full Poisson boundary law** of that walk. Each log derivative is bounded in absolute value by $`\log D`$. This disproves stability under averaged convergence in the [spectral converse](CONVERSE.md). The spectral radius at exact equality would be $`2\sqrt q/(q+1)<1`$.

## 2. The construction works also in odd degree

Use the free product $`\Lambda`$ of $`D`$ groups of order two, with generating involutions $`s_i`$. Its Cayley graph is the $`D`$-regular tree. Put $`K=\ker(\Lambda\to(\mathbb Z/2)^D)`$, with one coordinate per letter. The group $`K`$ acts freely on the tree, with no inversion of edges since an inverted edge would require a conjugate of a generating involution. The quotient graph is the cube, so $`K`$ is free of rank $`D2^{D-1}-2^D+1\ge3`$ by lifting paths from a spanning tree and its remaining edges. Thus $`\Lambda/[K,K]`$ has a finite-index normal lattice of rank at least three.

Apply [the common projection and edge parity construction](../quotient-entropy/PROOF.md#2-a-common-transient-projection) with this quotient. For the finite groups separating a ball of radius $`R`$, take the ball in the original tree and the permutations that across each edge of a given label exchange its endpoints, fixing all points missing their neighbor of that label. These involutions define a finite permutation image of $`\Lambda`$. Distinct reduced words of length at most $`R`$ take the root to different vertices (in reverse order if using left composition). Use its diagonal product with the common projection for the base. Each generator toggles its edge and moves. Its square is trivial, as required by the free product relations. The group $`G_R`$ is an extension of a virtually abelian group by an abelian group, hence amenable. The $`D`$ letters remain distinct with no hold.

For completeness, $`\rho_R=1`$ can also be seen without using the amenability criterion. Confine the base walk to a large finite set for $`2m`$ steps and return it to its origin. One can make the exponential rate of these base returns arbitrarily close to one. Indeed a box in a finite-index normal lattice together with all right coset representatives has a vanishing fraction of vertices escaping under one right multiplication, since each generator uses finitely many translations in these coordinates. The killed symmetric matrix has a Rayleigh quotient approaching one on the constant vector in that set. Its even power has trace at least the $`2m`$-th power of its largest eigenvalue, so some starting point has at least this return probability divided by the size of the set. Translate to start at the identity, choosing a maximizing point for each $`m`$. For one such confined return, the possible lamp vectors take at most $`2^{D|\mathrm{box}|}`$ values with the box size counting all representatives. Two independent such segments can have the same value, at total probability at least the square of the confined return probability divided by that number, by Cauchy–Schwarz. Their concatenation returns also the lamps. Take $`4m`$-th roots for fixed box and then increase the box.

## 3. Detecting the first letter and nothing better to leading order

In the coupling of Section 2, write $`U`$ for the first letter, $`\Xi`$ for the limiting ray in the original tree and $`J`$ for its first direction. The argument with [stabilized parities](../quotient-entropy/PROOF.md#4-recovering-prefixes-and-passing-to-entropy) gives functions $`J_R`$ of the quotient boundary with $`\Pr(J_R\ne J)\to0`$. Only the $`D`$ parities at the origin are needed.

By symmetry of the tree, from the first step at a neighbor the chance of ever coming back is $`1/q`$. This follows by stopping $`q^{-\mathrm{distance}}`$ at zero or a high level. If the walk never comes back, $`J=U`$. Otherwise $`J`$ is a new uniform choice. Bayes' rule thus gives

```math
     D\Pr(U=i\mid J=j)=
                \begin{cases} q&i=j,\\1/q&i\ne j.\end{cases}\qquad\text{(2)}
```

In particular $`I(U;J)=u\log q`$. The full entropy of the tree walk is also $`u\log q`$ by [the direct radius calculation](PROOF.md#2-calculation). If $`\mathcal B_R`$ denotes the invariant information on the quotient,

```math
             I(U;J_R)\le I(U;\mathcal B_R)=h_R\le u\log q .
```

The outer terms approach one another by the finite-alphabet coupling. The difference of the first two terms is the expected relative entropy between the conditional letter laws given $`\mathcal B_R`$ and given $`J_R`$. Pinsker's inequality makes their mean absolute discrepancy tend to zero. The conditional law given $`J_R`$ also approaches (2) in the stated coupling. Since $`D\Pr(U=i\mid\mathcal B_R)=K_R(s_i,\xi)`$ this proves the two-value approximation in probability. Stationarity gives $`K_R\le D`$ and the inverse transform gives $`K_R\ge1/D`$, proving (1). $`\square`$

The inverse implication fails as strongly as possible on the high side of the spectral radius. In the upper bound by an essential supremum in [equation (5)](CONVERSE.md), the supremum stays one even though the conditional mean square-root ratio converges in every finite moment to $`2\sqrt q/(q+1)`$.

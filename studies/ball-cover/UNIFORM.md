# A covering bound independent of dimension

[Earlier result](PROOF.md) · [Sequential estimate](MISTAKES.md) · [Common prediction](COMMON.md) · [Limits](LIMITS.md)

## 1. The theorem

Fix $`\rho,\sigma>0`$. For nonempty $`S\subseteq\{0,1\}^n`$ let $`R`$ be the least radius of a Hamming ball containing at least $`|S|`$ points **by count**, without requiring it to contain $`S`$. Let $`V(k,r)`$ be the minimum size of a closed $`r`$-neighborhood of $`k`$ points. Suppose

```math
     r\ge\rho n,\qquad |N_r(S)|\le 2^{(1-\sigma)n},\qquad
     A=\frac{|N_r(S)|}{V(|S|,r)} .
```

For $`0<\varepsilon\le1/2`$, put $`d=1+\log A+\log(1/\varepsilon)`$. A fraction at least $`1-\varepsilon`$ of $`S`$ can be covered by

* at most $`\exp(Cd)`$ balls of radius $`R+\lceil Cd\rceil`$,
* at most $`\exp(Cd\log(e n/d))`$ balls of radius $`R`$ for $`d\le n`$,
* at most $`\exp(C_\kappa d)`$ balls of radius $`R`$ if $`|S|\ge2^{\kappa n}`$, for fixed $`\kappa>0`$.

Constants depend only on $`\rho,\sigma`$ and on $`\kappa`$ when marked. The first and third bounds have no dependence on dimension at fixed $`A,\varepsilon`$. The second bound exhibits a necessary dependence in the sparse regime. For $`d>n`$ pointwise covering trivially suffices.

## 2. Proof

The [one-ball result](COMMON.md#3-a-fixed-center), using [the weighted neighborhood and prediction bounds](MISTAKES.md), gives a ball of radius $`R+O(1+\log A)`$ capturing a fraction at least $`\exp(-C(1+\log A))`$. Its only dependency on the earlier argument beyond elementary volume estimates is [the scalar inequality](MOVE.md#1-a-scalar-inequality).

Apply this to any remainder $`S'\subset S`$ of size at least $`\varepsilon|S|`$. Write $`R'`$ for its least radius. In the range up to $`R+r\le(1/2-c)n`$ consecutive ball volumes grow by a factor at least $`1+c'`$. Since $`B(R')\ge|S'|>\varepsilon B(R-1)`$,

```math
                 R-R'\le C(1+\log(1/\varepsilon)).
```

For radii from $`R'+r-1`$ to $`R+r`$ the adjacent ratios are also bounded above by a constant because $`r\ge\rho n`$. Thus the neighborhood ratio of $`S'`$ is at most $`A B(R+r)/B(R'+r-1)\le\exp(Cd)`$. This uses [Harper's initial segment theorem](https://arxiv.org/pdf/1806.11061#page=2) at the two sizes. All arguments are for sufficiently large $`n`$ and bounded dimensions are covered by enlarging $`C`$. Singletons can be taken directly.

Consequently at each step we can remove a fraction at least $`e^{-C d}`$ of the remainder using one ball of radius $`R+l`$, where $`l=\lceil C d\rceil`$ is fixed for the whole procedure. After at most $`\lceil e^{Cd}\log(1/\varepsilon)\rceil`$ steps the uncovered mass is at most $`\varepsilon`$. This proves the first bound. The second follows as in [the earlier proof](PROOF.md#4-covering-the-required-fraction) by replacing each ball with all centers at distance at most $`l`$ and radius $`R`$.

For the last bound $`R\ge c_\kappa n`$. When $`l\ge R/2`$, even individual points cost at most $`\exp(C_\kappa d)`$ in total. Otherwise at each removal step retain the same center if radius $`R`$ still captures at least half of the captured points. In the other case flip a uniform $`l`$-subset of its coordinates. Each captured point in the annulus outside radius $`R`$ then falls inside the new ball of radius $`R`$ with probability at least $`(R/(2n))^l`$, by flipping only coordinates on which it differs from the old center. By averaging, some single center of radius $`R`$ captures a fraction at least $`e^{-C_\kappa d}`$ of the current remainder. Iterate as before. This avoids paying to cover every point of the enlarged ball. $`\square`$

## 3. Why constant ratios still require care

The [sparse example](LIMITS.md#1-polynomial-neighborhood-cost-can-require-more-than-polynomially-many-centers) works also at $`l=\lceil K\log n\rceil`$ with a fixed large $`K`$. In the notation there the log volume gap between the full $`l`$-ball and the restricted sphere is $`(\log2+o(1))l`$. Every decrement of one radius near $`l`$ costs $`(1+o(1))\log n`$ in log volume. Hence $`1\le l-R\le C_K`$ for $`K`$ large. The neighborhood ratio stays bounded, but a radius-$`R`$ ball captures at most $`n^{-c}`$ of the set. Thus even with constant ratio the dimension-free conclusion at **unchanged** radius fails for general sizes.

More generally, the same proof for $`K\log n\le l=o(n)`$ gives $`d\asymp l/\log(n/l)`$ for fixed allowed exception and requires $`\exp(\Omega(d\log(e n/d)))`$ balls at radius $`R`$. The rounding error costs at most one level, absorbed by taking $`K`$ large. The [many-center and outlier examples](LIMITS.md#2-many-centers-can-also-be-necessary-at-positive-rate) still apply. In the many-center example $`d\le C b`$, enough for the lower bound $`\exp(\Omega(d))`$.

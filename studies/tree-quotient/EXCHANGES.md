# Cutting and rearranging finitely many intervals does not evade integrality

[The coordinate at a denominator prime](DENOMINATOR.md) · [How much extra information?](FIBERS.md)

## 1. The result

Consider a symmetric finitely supported generating random walk on a group. Suppose its Poisson boundary, with the hitting law, can be identified modulo null sets with $`[0,1)`$ and Lebesgue measure in such a way that each supported step is a **finite piecewise affine bijection** up to endpoints. Each piece may be increasing or decreasing, and the pieces may be rearranged arbitrarily. Suppose all absolute slopes are $`q,1/q`$ for a common $`q>1`$. Then $`q`$ is an integer.

More precisely, for a $`\mu`$-boundary of this form and a prime $`l`$ in the reduced denominator, the coordinate (2) in [the circle proof](DENOMINATOR.md#2-an-affine-calculation-along-the-realized-direction) exists but cannot be a function of the observed point. Rationality of $`q`$ again holds by the [single-vertex argument](ARITHMETIC.md#1-the-obstruction). The first part of that proof, through the uniform approximation in [Section 3](DENOMINATOR.md#3-upward-choices-give-a-uniform-bound), did not use continuity across the pieces. A product formula for the germ at an ordinary point is well defined even for group relations modulo null sets since two affine functions equal almost everywhere on an interval coincide there.

Suppose the extra coordinate were determined by the observation. In the notation of that proof we then have a right-continuous $`F:[0,1)\to\mathbb Q_l`$ with limits from the left, uniformly approximable by finite step functions, and
```math
                    F(st)=aF(t)+L(b)\quad\text{a.e. on a piece }
                                  s(t)=at+b .\qquad\text{(1)}
```
Here $`L`$ is rational linear on the span of 1, all cut points and translations, $`L(1)=1`$, and $`Q=|q|_l>1`$. Put $`p=1/(1+q)`$. On every side of every point the mass of steps with absolute slope $`q`$ is $`p`$.

## 2. There can be only finitely many nonzero jumps

Identify the ends of the unit interval as one point, for pairing sides only. At interior points put $`J(t)=F(t+)-F(t-)`$. Use
```math
                      J(0)=F(0+)+1-F(1-).\qquad\text{(2)}
```
At every threshold $`r>0`$ only finitely many points have $`|J|_l\ge r`$ by uniform step approximation. At a point interior to a step piece with image interior to its image piece, (1) gives
```math
                           J(st)=|a| J(t) .\qquad\text{(3)}
```
Here $`|a|`$ is the ordinary absolute value. A negative slope interchanges the two sides.

Remove the finitely many cuts, including the seam and all domain and range cuts for steps and inverses, when specifying exceptions to this calculation. For every sufficiently small positive jump norm, at **all** points of that norm and of the next larger norm by a factor of $`Q`$, there is no exception. The same applies when using inverse steps. Indeed there are only finitely many positive exceptional norms. Write $`N(r)`$ for the number of jumps of norm exactly $`r`$.

Count weighted step edges between the layers $`r`$ and $`Qr`$ in both directions. For all sufficiently small $`r>0`$,
```math
                      pN(r)=(1-p)N(Qr).\qquad\text{(4)}
```
A step from a regular point goes to a regular point for its inverse piece, so nonzero jumps are carried to nonzero jumps with the designated norm. Reversal preserves the step mass. The counts are finite. If $`N(r)>0`$ in that range then $`N(r Q^{-j})=q^j N(r)`$ for every $`j\ge1`$. A nonintegral rational $`q`$ cannot have all these products integral. This proves finiteness of the nonzero jumps.

Between jumps the representative is continuous and hence constant by total disconnectedness. Telescoping and (2) now give
```math
                              \sum_t J(t)=1.\qquad\text{(5)}
```

## 3. Individual sides and a signed count

We must still rule out finitely many jumps supported at special points. A generator can split the pair at a cut and send its sides to unrelated points.

Take the countable collection of sided points obtained from the jumps, the seam and all the cuts above by closing under pairing at a point and transport of sides by every step. All coordinates involved lie in the domain of $`L`$, enlarging that rational vector space and extending $`L`$ if necessary for the finitely many initial jumps. Steps are bijections of the sided points, with their actual one-sided images. This follows by using the paired affine partitions of source and target for each map. Irrelevant endpoint conventions in a measurable action never enter the construction.

At a right side with real coordinate $`t`$ assign the quantity $`y=F(t+)-L(t)`$. At a left side assign $`y=L(t)-F(t-)`$. At the seam the right side uses 0 and the left uses 1. The sum on a pair is exactly $`J(t)`$. For every step including one that splits that pair, (1) gives on each side $`v`$
```math
                           y(sv)=|a| y(v).\qquad\text{(6)}
```
Indeed a change in orientation also changes the sign convention. Each side uses its own real image endpoint.

Fix $`y_0\ne0`$. Give a side weight $`+1`$ if $`y=q^k y_0`$, weight $`-1`$ if $`y=-q^k y_0`$, and zero otherwise. Denote the sum of weights by $`D_k`$, **adding the two sides at each point first**. The sum is finite since all pairs except the finitely many jumps cancel. Moreover $`k\mapsto D_k`$ has finite support.

Applying a step to all sides preserves this paired sum. To justify the regrouping, away from finitely many cuts the paired sides are taken bijectively to paired sides, by the affine pieces. The remaining finitely many sides can be reordered without any summability concern. Average the resulting identity over the steps. By (6) the mass of upward shifts is $`p`$ on every individual side. We obtain
```math
                        D_k=pD_{k-1}+(1-p)D_{k+1}.\qquad\text{(7)}
```
There is no nonzero finitely supported solution, by evaluating just beyond the last nonzero entry.

Group the finitely many nonzero side values at the jumps into classes modulo multiplication by $`\pm q^{\mathbb Z}`$. Within each such class the sum is $`y_0\sum_k q^k D_k=0`$ for a representative $`y_0`$. Thus $`\sum_t J(t)=0`$, contradicting (5). This proves the result. $`\square`$

## 4. What the proof needs

The finite set of cuts was used twice. It permitted exact reversal of the small-jump counts, then finite regrouping when pairs were split. No circle order preserved by the group was required. Even a model of a Cantor boundary given by finitely many affine interval pieces for each generator would be subject to this obstruction.

For background on using permutations of discontinuity data for interval exchanges, compare [Juschenko, Matte Bon, Monod and de la Salle](https://arxiv.org/abs/1503.04977). Ordinary interval exchanges there preserve lengths. We are using unequal slopes, a stationary probability and conditional information at infinity.

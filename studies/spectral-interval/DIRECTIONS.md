# What a nearly maximizing function sees in every direction

[Sharp edge expansion](SHARPNESS.md) · [Entropy equality](../tree-quotient/CONVERSE.md)

Use the notation of [the sharpness estimates](SHARPNESS.md) and assume $`c^2+\rho^2=1`$, $`0< c<1`$. Let $`\mathcal H`$ be the nonempty compact space of all integer heights $`H`$ of (3) there. Each starts at 0, changes by one in absolute value on every edge and has total weight $`p`$ of upward steps at every point. The topology is agreement on finite sets. The left action is

```math
              (gH)(y)=H(g^{-1}y)-H(g^{-1}).
```

## 1. A simultaneous limit

Let $`f_n\ge0`$ be any finitely supported $`\ell^2`$ unit vectors with $`\langle f_n,Pf_n\rangle\to\rho`$. If $`X`$ has law $`f_n^2`$, then for every finite set $`F`$,

```math
   \sup_{H,K\in\mathcal H}
       \Pr\{(X^{-1}H)|_F\ne(X^{-1}K)|_F\}\longrightarrow0.\qquad\text{(1)}
```

In particular along any subsequence giving a limit law $`\eta`$ for one fixed height, we get the same limit **uniformly over starting heights** for continuous tests. Every such law is stationary and satisfies

```math
                     \frac{d g_*\eta}{d\eta}(H)=q^{H(g)}.\qquad\text{(2)}
```

Indeed put $`a(x,s)=b^{H(xs)-H(x)}`$, $`b=\sqrt q`$. We have $`a(xs,s^{-1})=a(x,s)^{-1}`$ and $`\sum_s\mu(s)a(x,s)=\rho`$. Therefore

```math
 \sum_{x,s}\mu(s)\frac{|f_n(xs)-a(x,s)f_n(x)|^2}{a(x,s)}
                      =2(\rho-\langle f_n,Pf_n\rangle).\qquad\text{(3)}
```

The error bound is uniform in $`H`$. Telescoping as in [the construction of heights](SHARPNESS.md#3-the-heights-and-all-the-walk-norms) yields for each fixed $`g`$

```math
       \sup_H \sum_x |f_n(xg)-f_n(x)b^{(x^{-1}H)(g)}|^2\to0 .
```

Distinct possible multipliers for fixed $`g`$ are separated by a positive constant as their list is finite. Comparing $`H,K`$ proves (1). It also follows by Cauchy–Schwarz that $`f_n(xg)^2`$ may be replaced in $`\ell^1`$ by $`f_n(x)^2 q^{(x^{-1}H)(g)}`$. For a continuous function $`\varphi`$ sum against $`\varphi(x^{-1}H)`$ and change variables $`y=xg`$ on the first side. The limit is (2). Stationarity follows from $`pq+(1-p)/q=1`$.

The support of $`\eta`$ is closed invariant by (2). It belongs to every orbit closure by (1), hence is the unique minimal closed invariant subset. This assertion concerns the support. Uniqueness of a stationary **measure** will follow under the additional entropy assumption below.

The associated unitary representation

```math
        U_g\varphi(H)=q^{H(g)/2}\varphi(g^{-1}H)
```

is weakly contained in the regular representation. For a finite list of continuous tests realize them as the functions $`x\mapsto f_n(x)\varphi(x^{-1}H_0)`$ for fixed $`H_0`$, along the subsequence. Inner products converge, and right translation by $`g`$ differs in norm by $`o(1)`$ from the realization of $`U_g\varphi`$ by the same telescoping estimate. Thus the norm of each finite linear combination of the $`U_g`$ is bounded by the corresponding regular norm, first on continuous functions, then by density.

Conversely a height system with (3) of [the sharpness estimates](SHARPNESS.md) for a specified $`p\in(0,1/2)`$, admitting a probability with (2) and that norm comparison, forces sharpness. The constant test in the representation gives $`\rho\ge2\sqrt{p(1-p)}`$. Summing the drift $`1-2p`$ of $`-H`$ over any finite set cancels internal edges and gives $`c\ge1-2p`$. The edge Cheeger bound forces equality in both. This equivalence does not presume that $`\eta`$ is a Poisson boundary.

## 2. What the entropy equality adds

Suppose in addition that the walk entropy is

```math
                             h=c\log q.\qquad\text{(4)}
```

In particular both hypotheses hold for the [two values on the full Poisson boundary](../tree-quotient/CONVERSE.md) with $`q>1`$. Indeed almost every boundary point gives the height $`\log_q K_g`$, where $`K_g`$ is its likelihood ratio. Its drift gives the Cheeger lower bound and the spectral identity gives the matching upper bound as in Section 1.

**Then $`\mathcal H`$ carries exactly one stationary probability.** Every stationary probability on $`\mathcal H\times\mathcal H`$ for simultaneous translation is supported on the diagonal. For any finite $`F`$ the conclusion (1) holds also with $`X`$ chosen by taking the original walk at a time uniform in $`\{0,\ldots,n-1\}`$. It holds without time averaging for the walk made lazy by holding with probability $`1/2`$.

Here is the entropy calculation. For any stationary law $`\tau`$ on a compact group space (a compact space with continuous $`G`$-action), set $`K_s=d s_*\tau/d\tau`$ for supported steps. These densities exist and are bounded above and below away from zero by stationarity and symmetry with finite support. Its Furstenberg entropy satisfies

```math
                    h_\tau=\sum_s\mu(s)\int K_s\log K_s\,d\tau\le h .
```

Indeed multiply an independent point of law $`\tau`$ by the product of $`n`$ independent steps. Its mutual information with the increments is $`nh_\tau`$ by the chain rule, since given earlier increments one can undo them and the still later product acts on a point with unchanged marginal. It is at most the entropy of the walk endpoint.

On either the single space of heights or the pair space use the sign $`H(s)`$ of one coordinate. Under the law $`\mu(s)\tau(dH)`$ its chance to be positive is $`p`$. Under the law weighted by $`K_s`$ it is $`1-p`$, by changing variables to $`sH`$ and using $`(sH)(s)=-H(s^{-1})`$. Data processing for relative entropy gives

```math
            h_\tau\ge (1-2p)\log((1-p)/p)=c\log q.
```

By (4) there is equality. Strict convexity of $`t\log t`$ forces the density to be constant conditional on the sign, that is, $`K_s=q^{H(s)}`$. For a pair this argument applies to both coordinates with the same density. Thus the signs are equal almost surely, simultaneously on all steps. All translates have equivalent measures, so the equality holds on the whole graph.

Two stationary probabilities can be coupled stationarily. Start with their product and take a subsequential limit of the Cesàro averages under simultaneous translation. The marginals are unchanged, hence they agree by the diagonal conclusion. For the uniform probability assertion, otherwise choose varying pairs and a subsequential limit of these time-averaged laws violating agreement on $`F`$, a clopen test. The limit is stationary, a contradiction. For the lazy version the total variation difference between the laws of two successive times tends to zero uniformly in the starting pair. This follows by mixing with the binomial clock, whose mass function is unimodal with largest atom tending to zero. Every limit is therefore stationary for the lazy kernel and hence for the original kernel.

## 3. The directions arise from ordinary distances

Under (4), the speed in the generating word distance is exactly $`c`$. The unique stationary law in Section 2 is supported on pointwise limits of functions

```math
                        H_z(y)=|z|-|z^{-1}y|
```

with $`z`$ tending to infinity. In particular for almost every direction and any finite collection of **finite** paths starting at the identity and always increasing in height, there is a common vertex $`z`$ such that each of the paths extends to a shortest path from identity to $`z`$. The vertex can be required arbitrarily far away.

For the speed lower bound, follow any fixed height. Its negative has mean increment $`c`$ and is at most the word length. Let $`\ell`$ be the speed. Take a subsequential Cesàro limit of the laws of $`H_{X_n}`$ in the compact space of normalized real 1-Lipschitz functions with the pointwise topology. This law $`\tau`$ is stationary since $`gH_z=H_{gz}`$ and left increments give the same marginal products. The vertices go to infinity in probability by the bounded-increment law of large numbers for $`-H(X_n)`$, or by the independent signs along this fixed height. The expected value of $`H(s)`$ under $`\mu\times\tau`$ is $`-\ell`$ by telescope of the expected distances, and under density $`K_s`$ is $`\ell`$ by symmetry as above.

For completeness send a pair $`(s,H)`$ to a bit of success probability $`(1+H(s))/2`$ with auxiliary independent randomness. The same relative entropy estimate gives

```math
                   h\ge h_\tau\ge\ell\log((1+\ell)/(1-\ell)).
```

This is the mechanism of [Gouëzel, Mathéus and Maucourant, Theorem 1.2 and Proposition 2.4](https://ems.press/content/serial-article-files/29744#page=7). Thus $`\ell=c`$. Equality implies $`K_s`$ equals $`q`$ or $`1/q`$ according to that bit almost surely. Since the two values differ, the bit must be determined by $`(s,H)`$, hence $`H(s)=\pm1`$. Stationarity gives mass $`p`$ to positive steps at almost every height, and equivalence gives the same rules at all translates. So $`\tau`$ is the unique measure on $`\mathcal H`$. By compactness and escape it is supported on the stated limits.

Along each increasing path of length $`m`$ the height difference is $`m`$. For finitely many such paths choose a common approximating $`z`$ far away for which these integer values already agree at their endpoints. Then $`|z|-|z^{-1}y|=m`$ at each such endpoint $`y`$. Appending any shortest continuation to $`z`$ proves the assertion.

## 4. Why the distinction is necessary

Sharp edge expansion alone need not imply (4). For example take the product of two 3-regular tree groups with the six standard involutions, moving in one of the factors per step. Here $`q=2`$, $`c=1/3`$ and $`\rho=2\sqrt2/3`$ by [the product calculation](../tree-quotient/PROOF.md) and the drift comparison. Its entropy is $`(\log 2)/3`$. By [the relative realization theorem](../quotient-entropy/VIRTUAL.md) applied to the covering free product of six involutions, all entropies from this value to, but excluding, $`(2/3)\log 5`$ occur with an elementary amenable kernel over that same product. All the [energy bottoms](CHAIN.md#2-monotonicity-equalities-and-small-changes), in particular $`c`$ and $`\rho`$, remain unchanged.

For any such strict entropy increase the law obtained in Section 1 has Furstenberg entropy $`c\log q`$ by (2), so it cannot be the full Poisson boundary. This also explains why finding a sharp Cheeger example with a nonintegral $`q`$ alone would not establish [the two-value entropy equality](../tree-quotient/CONVERSE.md). $`\square`$

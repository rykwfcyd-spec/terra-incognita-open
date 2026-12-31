# A prime in the denominator would give extra boundary information

[One connected arc per step](ARCS.md) · [The general equality problem](CONVERSE.md)

## 1. The circle obstruction

Suppose a group with a symmetric finitely supported generating probability acts by homeomorphisms on a circle with a nonatomic probability of full support. Suppose this is the **full Poisson boundary**, and each supported step has density $`q`$ on a finite union of arcs and $`1/q`$ on the remainder, for one $`q>1`$.

**Then $`q`$ is an integer.** There is no requirement on the individual numbers of arcs, the coincidences of their endpoints, the orientations of the homeomorphisms or faithfulness. In mass coordinates the probability is Lebesgue measure $`\lambda`$. Every step and inverse is piecewise affine with slopes of absolute value $`q`$ and $`1/q`$, by integrating its inverse's density. Write $`S`$ for the supported steps. The [finite game argument](ARITHMETIC.md#1-the-obstruction) makes $`q`$ rational.

For a nonintegral $`q`$, we will construct a further random variable from the positions of the walk and their limiting boundary observation. It is invariant under deleting any initial segment of positions. We then show that it **cannot** be a function of the circle observation. This identifies an obstruction even when that observation really is a $`\mu`$-boundary. The [five-arc example](ARCS.md#5-explicit-construction) is one such case.

## 2. An affine calculation along the realized direction

Assume a prime $`l`$ divides the reduced denominator of $`q`$. Use the field $`\mathbb Q_l`$ with $`|l|_l=1/l`$, and put $`Q=|q|_l>1`$. Only completeness, the ultrametric inequality and total disconnectedness are needed.

Use representatives in $`[0,1)`$, cutting the step maps also at preimages of zero. Each affine piece has formula
```math
                    t\longmapsto a t+b,\qquad
                    a\in\{q,-q,1/q,-1/q\}.
```
All translations $`b`$ of all words belong to the finite-dimensional rational vector space $`W`$ spanned by 1 and the translations of the step pieces. Include all step cut points in $`W`$ as well. Fix a rational linear functional $`L:W\to\mathbb Q`$ with $`L(1)=1`$. Arbitrary real locations of the cuts cause no difficulty. For each product $`g`$ at a point $`t`$ off the countable set of translated cuts use the affine map on $`\mathbb Q_l`$
```math
                      C(g,t)v=a v+L(b).
```
Since the real slopes are rational this satisfies
```math
                   C(gh,t)=C(g,ht)C(h,t).\qquad\text{(1)}
```
The real germ with chosen representatives determines $`a,b`$, so the product does not depend on the expression for the group element.

Write $`X_n`$ for the right random walk from identity and $`Z`$ for its circle boundary point. For this construction it suffices that the circle be a $`\mu`$-boundary. Set
```math
  H_n=\log_q \frac{d(X_n)_*\lambda}{d\lambda}(Z),\qquad t_n=X_n^{-1}Z.
```
Conditional on the prefix and $`Z`$, the next step $`s`$ has probability $`\mu(s) K_s(t_n)`$, with $`K_s=d s_*\lambda/d\lambda`$. At almost every point the total step mass where $`K_s=q`$ equals $`p=1/(q+1)`$ by stationarity. The increments of $`H_n`$ are therefore signs of constant conditional positive probability $`qp=1-p`$. In particular $`H_n/n\to1-2p>0`$ almost surely.

The slope of $`C(X_n,t_n)`$ has $`l`$-adic norm $`Q^{-H_n}`$. By (1), the next term in the sequence $`C(X_n,t_n)0`$ differs from the current one by at most $`M Q^{-H_n}`$ in that norm, where
```math
                        M=\max(1,\max_{\text{step pieces}}|L(b)|_l).
```
Consequently the limit
```math
                            V=\lim_n C(X_n,t_n)0\qquad\text{(2)}
```
exists almost surely. Here we use the affine part at the preimage of the *realized* boundary point. Averaging the drift at a fixed independent point would give the wrong sign.

The variable (2) is unchanged by deleting any finite prefix of the sequence of **positions**, since $`Z`$ is so unchanged. If the circle is full, $`V=F(Z)`$ for a measurable $`F`$ with values in $`\mathbb Q_l`$. In fact we will only assume this last measurability to obtain a contradiction. Prefix an independent walk by the step $`s`$. Its terminal point changes from $`t`$ to $`st`$. The prefixed walk has the law conditional on first step $`s`$. By (1) and the limit,
```math
                F(st)=a F(t)+L(b)\qquad\text{(3)}
```
almost everywhere on each step piece. Work on a conull set closed under the group action, using nonsingularity and countability.

## 3. Upward choices give a uniform bound

At $`t`$ choose a step $`s`$ with $`|s'(t)|=q`$, with probabilities $`\mu(s)/p`$ among those steps, and replace $`t`$ by $`st`$. There is total mass $`p`$ of eligible steps by stationarity and symmetry. This operation preserves $`\lambda`$. Indeed for a given image point, the eligible inverses have derivative of modulus $`1/q`$ and total mass $`1-p`$. The incoming density is $`(1-p)/(qp)=1`$.

Start this chain with law $`\lambda`$. Solving (3) back from its $`n`$-th point $`T_n`$ gives
```math
                 |F(T_0)|_l\le
                 \max\{M/Q,\ Q^{-n}|F(T_n)|_l\}.
```
Since the marginal law is unchanged and $`F`$ is finite almost everywhere, $`|F|\le M/Q`$ in $`l`$-adic norm almost everywhere. No moment is required.

We can now choose the **first** eligible step in a fixed ordering at each point. Iterating $`n`$ times, replacing the terminal value of $`F`$ by zero and solving back makes an error of at most $`M Q^{-n-1}`$. The approximant is a step function on finitely many intervals, because all choices and maps are piecewise affine with finitely many pieces. By choosing half-open intervals the approximants may be taken right-continuous. A uniform essential bound on differences then holds everywhere on $`[0,1)`$, so they converge uniformly. In particular $`F`$ admits limits from both sides at every interior point, as well as at the two ends from within the interval.

Extend the chosen representative to the line by
```math
                         F(t+j)=F(t)+j\qquad(j\in\mathbb Z).
```
Its jumps have uniformly bounded $`l`$-adic norms. For any lift $`\widetilde g`$ of a group element, (3) holds on each piece in lifted coordinates with that piece's translation. This follows from $`L(1)=1`$, rationality of the slopes and (1). We may pass to one-sided limits using the corresponding one-sided slopes. A decreasing map exchanges the sides.

## 4. Why the jumps would have to vanish

Fix a real point $`t`$ at which $`F(t+)\ne F(t-)`$. Extend $`L`$ rationally to $`W+\mathbb Qt`$ if necessary. This space contains the entire lifted orbit of $`t`$. At a point $`v`$ of this orbit write
```math
                   Y(v,\epsilon)=F(v\epsilon)-L(v)
                       \quad(\epsilon=+,-)
```
using $`v\epsilon`$ for the corresponding one-sided limit. These quantities do not change on shifting the lift by an integer. For a group element of signed slope $`a_\epsilon`$ on that side, (3) gives
```math
            Y(gv,g\epsilon)=a_\epsilon Y(v,\epsilon),\qquad\text{(4)}
```
where $`g\epsilon`$ denotes the transported side. This uses continuity of the real homeomorphism at the point, including when the two slopes differ.

At least one of the initial two $`Y`$'s is nonzero. If just one is nonzero, follow expanding steps on its side. At every one-sided point such a step exists by the finite step version of stationarity, taking that one-sided limit. Its $`l`$-adic norm then grows by $`Q`$ each step while the other value stays zero. This contradicts the uniform bound on jumps. Hence both are nonzero throughout the orbit.

On the orbit of the sided point $`(t,+)`$ set
```math
         b(v,\epsilon)=
           \log_Q \frac{|Y(v,\epsilon)|_l}{|Y(v,-\epsilon)|_l}.
```
It is well defined on the circle. By (4) the change along a generator equals
```math
              \log_q |s'(v\epsilon)|-\log_q |s'(v,-\epsilon)| .
```
This vanishes except at the finitely many step breakpoints. In the graph of the sided orbit only finitely many edges can have a nonzero change. Deleting those edges leaves finitely many connected components, so $`b`$ takes only finitely many values.

Now the two functions on the group
```math
                       h_\pm(g)=|(g^{-1})'(t\pm)|
```
are positive harmonic functions for right multiplication. This is the chain rule and the pointwise one-sided version of $`\sum_s\mu(s)|(s^{-1})'|=1`$. Their log ratio to base $`q`$ is $`b(g^{-1}t,g^{-1}(+))-b(t,+)`$, so the ratio attains its maximum. The ratio at each point is a strictly positively weighted average of its neighboring ratios, using weights $`\mu(s)h_-(gs)/h_-(g)`$. The maximum principle and generation force it to be constant, hence one.

Thus **every** group element has equal slopes on both sides of $`t`$, including signs because a circle homeomorphism has a single orientation. Again follow expanding steps on one side. By (4) the original jump is now multiplied in norm by $`Q^n`$ after $`n`$ steps. This is the final contradiction to bounded jumps.

All one-sided limits therefore agree. The right-continuous representative on the line is continuous. Its image in the totally disconnected field $`\mathbb Q_l`$ is a point, impossible since $`F(t+1)=F(t)+1`$. This disproves (3), hence the measurability of (2) on the circle, proving the theorem. $`\square`$

## 5. Comparison and limits

The use of several places to understand random affine transformations is classical. [Brofferio, *The Poisson boundary of random rational affinities*](https://arxiv.org/pdf/math/0403198#page=2) identifies a product of contracting completions for global rational affinities under the hypotheses there. Here the affine formulas are local, their real translations need not be rational, and the affine map for each step depends on the boundary point of the same walk. The uniform bound from the stationary expanding choices, the sided-orbit maximum principle and the contradiction on lifting around the circle are the additional arguments.

[Gilabert Vio, Kravaris and Silva](https://arxiv.org/pdf/2504.01283#page=2) obtain a nonmaximality theorem by different hypotheses on a circle action. We need no interval of fixed points. [Matte Bon and Triestino](https://arxiv.org/pdf/2608.16530#page=1) give a subgroup trichotomy for Thompson's $`T`$. Neither membership in $`T`$ nor virtual freeness is assumed here. The argument does not treat general measurable high sets. It proves a necessary arithmetic condition, not sufficiency of integer ratios. In fact [two offset grids of arcs of length $`1/b`$](ARCS.md#3-a-test-across-one-edge) still violate reciprocity.

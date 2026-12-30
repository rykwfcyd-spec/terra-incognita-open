# The convolution norm on a set of probability tending to one

[The length lemma](DISTANCE.md) · [Consequences](ENTROPY.md)

## 1. Main estimate

Let $`G`$ be a countable group with a finite-index subgroup embedding in a finite direct product of finitely generated word-hyperbolic groups. Let $`\mu`$ be any probability measure of finite Shannon entropy, $`X_n`$ the right walk, $`p_n=\mu^{*n}`$, and $`h=\lim H(p_n)/n`$. For $`f\ge0`$ summable write $`T_f`$ for convolution on $`\ell^2(G)`$ with matrix entries $`f(yx^{-1})`$ at row $`y`$ and column $`x`$.

**Theorem.** There are finite sets $`E_n\subset G`$ with $`p_n(E_n)\to1`$ and

```math
                \|T_{p_n\mathbf1_{E_n}}\|_{2\to2}
                                    =\exp(-nh/2+o(n)).              \qquad\text{(1)}
```

The lower exponential bound holds even for any subprobabilities $`0\le f_n\le p_n`$ with masses bounded away from zero. There is no assumption of symmetry, generation or any moment of the step length.

We use the elementary random-walk asymptotic equipartition property

```math
                          -n^{-1}\log p_n(X_n)\to h
```

almost surely. This follows from Kingman's subadditive ergodic theorem since the probability of a product at the combined time is at least the product of the probabilities at its two successive blocks. The stationary iid shift is ergodic and the one-step information is integrable. This applies also to each projected law. In particular all but vanishing mass lies on sets of size at most $`\exp(nh+o(n))`$. Cauchy–Schwarz there and $`\|T_{f_n}\|\ge\|f_n\|_2`$ give the lower bound.

For the upper bound it suffices to construct $`0\le f_n\le p_n`$ of mass tending to one with the required upper estimate. The set where $`p_n>2 f_n`$ has mass at most twice the missing mass. Outside it use positivity of matrix entries to compare operator norms. One may further intersect with the finite typical sets above.

## 2. Geometry of a row and a column

First let $`G`$ be a subgroup of the indicated product. Call a coordinate active if its projected steps generate a nonelementary subgroup. The other coordinates together have entropy rate zero by [the virtually abelian observation](DISTANCE.md#2-hyperbolic-groups). Thus the joint rate on the active coordinates is $`h`$. If there are none the theorem follows at once. Write $`b`$ for their number, and $`h_I`$ for the entropy rate in any subset $`I`$ of these coordinates, including $`h_\varnothing=0`$. For a partition into two subsets,

```math
                              h_I+h_{I^c}\ge h,                     \qquad\text{(2)}
```

by subadditivity of joint entropy. Dependence among coordinates is allowed throughout.

Take an entry with $`g=yx^{-1}`$. In one active coordinate use the same letters for the projections. Thus $`gx=y`$. The triangle with vertices $`1,g,y`$ has the two lengths

```math
       a=(g|y)_1=(|g|+|y|-|x|)/2,\qquad
       (g^{-1}|x)_1=|g|-a .                                      \qquad\text{(3)}
```

Suppose $`z`$ lies near a geodesic from $`1`$ to $`g`$ in the sense

```math
                 |z|+|z^{-1}g|-|g|\le R .
```

If $`|z|\le a+C`$ then $`z`$ lies within $`O(R+C+1)`$ of the point at radius $`\min(|z|,|y|)`$ on a fixed geodesic from $`1`$ to $`y`$. The constant depends only on hyperbolicity. Indeed $`(z|g)_1\ge |z|-R/2`$, so the Gromov product inequality gives $`(z|y)_1\ge |z|-R/2-C-\delta`$ with $`\delta`$ a hyperbolicity constant. Apply the same inequality with the indicated point of the geodesic to obtain the distance estimate. If $`|z|\ge a-C`$ then $`w=g^{-1}z`$ satisfies $`|w|\le |g|-a+C+R`$ and the same defect bound toward $`g^{-1}`$. It thus lies within $`O(R+C+1)`$ of the corresponding point of a fixed geodesic toward $`x`$.

Consequently the row $`y`$ determines the early positions up to their lengths and a bounded choice, and the column $`x`$ does the same for the **inverses of the remaining products** at late positions. This is used only at a fixed finite number of time cuts.

## 3. Choosing typical paths

Fix an integer $`M>b`$ and take the grid $`t_j=\lfloor nj/M\rfloor`$ for $`0\le j\le M`$. Let $`Z_j=X_{t_j}`$, $`U_j=Z_{j-1}^{-1}Z_j`$ and $`m_j=t_j-t_{j-1}`$ for $`j\ge1`$. The $`U_j`$ are independent. Use the following conditions on paths.

1. In every active coordinate, for every pair of grid times $`i\le j`$, require

```math
                      |Z_i|+|Z_i^{-1} Z_j|-|Z_j|\le R_n .
```

We can take $`R_n\to\infty`$ with $`R_n=o(n)`$ since the defects are uniformly tight by [the independent walks argument](DISTANCE.md#2-hyperbolic-groups). The grid is fixed.
2. Require that the lengths of $`Z_j`$ and of $`Z_j^{-1} Z_M`$ in each active coordinate belong to fixed lists of size $`\exp(o(n))`$ as provided by [the cut lemma](DISTANCE.md).
3. For every block $`j`$ and every subset $`I`$ of active coordinates require that the probability of the observed projection of $`U_j`$ under its marginal law is at most

```math
                              \exp(-m_j h_I+o(n)).
```

Such deterministic error allowances with simultaneous probability tending to one follow from the equipartition property. All estimates at this point are for fixed $`M`$.

Take $`f_n(g)`$ to be the mass of paths satisfying these conditions and ending at $`g`$. It has mass tending to one.

## 4. Splitting a matrix, one cut per coordinate

For each good path contributing to the matrix entry at $`(y,x)`$, take in each active coordinate $`i`$ the first $`k_i\in\{1,\ldots,M\}`$ with

```math
                            |Z_{k_i}^{(i)}|\ge a_i,
```

where $`a_i`$ is (3) for that coordinate. Such an index exists since $`|g^{(i)}|\ge a_i`$. The initial time zero has length at most $`a_i`$. At all grid times before $`k_i`$ the length is at most $`a_i`$, and at all times from $`k_i`$ onward it is at least $`a_i-R_n`$ by condition 1. Split the nonnegative matrix according to the vector $`(k_i)`$, giving at most $`M^b`$ matrices. The split is allowed to depend on the path and on both the row and column.

Fix one of these matrices and put

```math
               I_j=\{i:j\lt k_i\},\qquad J_j=\{i:j>k_i\}.
```

For a fixed row $`y`$, the possible values of $`Z_{j-1},Z_j`$ in coordinates $`I_j`$ belong to lists of size $`\exp(o(n))`$ depending only on that row, the cuts and the fixed deterministic conditions. This follows from Section 2 and the length lists. Balls of radius $`O(R_n+1)`$ have at most $`\exp(o(n))`$ vertices. Hence the projection of $`U_j`$ to $`I_j`$ has at most that many possibilities. Conditions involving other coordinates can be dropped for this upper bound. In one row each path has only one possible column $`x=g^{-1}y`$. By condition 3 and independence of the different blocks the row sum is therefore at most

```math
                           \exp\left(-\sum_j m_j h_{I_j}+o(n)\right).
```

For a fixed column $`x`$ use instead $`g^{-1}Z_{j-1}`$ and $`g^{-1}Z_j`$ in coordinates $`J_j`$. Both lengths are on the lists and both elements are close to the indicated geodesics toward $`x`$ by Section 2. Taking the inverse of the first times the second still gives $`U_j`$. Each path has only one row $`y=gx`$. Thus the column sum is at most

```math
                           \exp\left(-\sum_j m_j h_{J_j}+o(n)\right).
```

A matrix with nonnegative entries has $`\ell^2`$ operator norm at most the square root of the product of the maximal row and column sums by Cauchy–Schwarz. Except in at most $`b`$ blocks, $`I_j,J_j`$ partition the active coordinates. On those blocks use (2), and on the exceptional ones use nonnegativity. Summing the norm bounds for all $`M^b`$ matrices gives

```math
       \limsup_n n^{-1}\log\|T_{f_n}\|
                           \le -\tfrac12(1-b/M) h .
```

Let $`M`$ grow by a diagonal choice, using for each fixed $`M`$ a large enough threshold to give both the claimed norm bound up to $`1/M`$ in the exponent per step and mass at least $`1-1/M`$. This proves (1) in the subgroup case. No sphere cardinality estimate at the actual, possibly very large, displacement appears in this argument.

## 5. Finite extensions

Replace the finite-index subgroup by its normal core $`B`$. Let $`\tau_j`$ be successive positive return times to $`B`$, $`a=\mathbb E\tau_1`$, and $`\nu`$ the first-return product law. The walk on the accessible finite quotient is irreducible, so the iid return times between cuts have finite mean and exponential tails. The induced increments are iid with finite Shannon entropy. Indeed the entropy of the whole stopped list is $`a H(\mu)`$ by summing the information of each step times the indicator that the step was needed, which is determined before taking the step. A stopped list has its ordinary product probability on any valid first-return list.

The induced entropy rate is $`a h`$. To see this compare $`\tau_j`$ with $`m=\lfloor aj\rfloor`$. The expected absolute time difference is $`o(j)`$. The interval of steps between them is selected one step at a time by indicators measurable before the respective steps. The entropy of their ordered list is bounded by the entropy of the list length plus $`\mathbb E|\tau_j-m|H(\mu)`$. Indeed, given its length, compare the conditional distribution to the iid product of that length by nonnegativity of relative entropy. Take expectations and use predictability to sum the resulting cross-entropies. The length entropy is $`O(\log(j+2))`$ by the mean bound. The list with one extra bit for the order of the times transforms either endpoint to the other. This proves the rate identity.

Fix $`0<\theta<1`$ and take $`j=\lfloor(1-\theta)n/a\rfloor`$. In the original $`n`$-step law keep paths for which $`\tau_j\le n`$ and $`X_{\tau_j}`$ belongs to the good set from (1) for the induced walk at $`j`$. Their mass tends to one. Split their law according to $`\tau_j=l`$. Each part is a convolution of a submeasure of the good induced endpoint law with $`\mu^{*(n-l)}`$. By positivity and the unit norm bound for the second factor its operator norm is at most $`\exp(-jah/2+o(j))`$. A measure supported in $`B`$ has the same convolution norm in $`B`$ and $`G`$ by the decomposition into right cosets. Sum over at most $`n`$ times, then let $`\theta\downarrow0`$ diagonally. The reduction in Section 1 completes the proof. $`\square`$

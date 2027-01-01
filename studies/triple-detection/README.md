# How much can all triples of detectors miss?

<!-- summary:start -->
**In short.** With at most J event types and at least 2J−1 stations, two types attain the largest possible relative difference in total rates hidden from every triple of stations.

`self-checked` · `proof` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## The largest hidden difference

Events of each of at most $J\ge2$ types form independent Poisson counts of means $\lambda_a$. Each event is detected independently across stations conditional on its type. Every probability $p_{ia}$ lies in the same interval $[l,u]$ strictly inside $(0,1)$, with $l<u$. We observe the law of counts on every triple, with the same parameters across triples. For each nonempty subset $S$ of at most three stations this gives

$$
M_S=\sum_a\lambda_a\prod_{i\in S}p_{ia}.
$$

Indeed, the log probability generating function on a triple is the sum of $M_S\prod_{i\in S}(z_i-1)$ over its nonempty subsets. Thus matching these numbers is also sufficient.

Write $\lambda$ and $\lambda'$ for two positive total intensities compatible with the same observations. With at least $2J-1$ stations, the maximum over all such pairs is

$$
\max\frac{|\lambda-\lambda'|}{\lambda+\lambda'}=\frac1{4c^3-3c},
\qquad c=\frac{u+l}{u-l}.
$$

At calibration $[1/4,3/4]$ the bound is $1/26$. The [latent class identification threshold](https://arxiv.org/abs/2008.09865) concerns joint capture patterns. Here even adding arbitrarily many stations leaves a positive ambiguity when only triples are observed.

## Why two types attain the bound

Use four probabilities $v_j=(l+u-(u-l)\cos(j\pi/3))/2$ for $0\le j\le3$. At each node all stations have that same probability. Give the node signed weight

$$
w_j=\prod_{i\ne j}\frac{-v_i}{v_j-v_i}.
$$

These are interpolation weights for evaluation at zero. The positive weights and the absolute values of negative weights define two models of two types each. Their total difference is one, and their first three moments agree. Applying interpolation to $4x^3-3x$ with $x=(u+l-2v)/(u-l)$ gives $\sum |w_j|=4c^3-3c$ because the polynomial alternates in sign at the nodes.

[The upper bound](PROOF.md) starts with signed orthogonality. Either one station reproduces the first three moment equalities, or the equalities extend to products of every order on distinct stations. [Exact arithmetic](check.py) gives the two models at the stated calibration.

## Latent types and sparse four-station observations

[Aleshin-Guendel, Theorem 2](https://arxiv.org/pdf/2008.09865#page=4) gives the 2J threshold for full capture patterns in a J-class model. The [moment test](source-many-types.md) treats coincident probabilities at individual stations. For two types and at least four stations, [triple laws](source-two-types.md) leave an open interval of possible totals exactly when the two detection vectors are proportional and distinct.

With rests, even the four-station distribution at every single time can fail. In the two-type model [pairs of all-hit bits](source-two-types-sparse.md) at preselected times suffice alongside the triple laws. The number of extra readings may grow arbitrarily slowly under the [single-run assumptions](source-two-types-sample.md).

For N independent repetitions without rests, fix J, at least 2J stations, a known repeat length and a positive interval containing every total rate. Let efficiencies lie between δ and U, with U bounded below one and U/δ bounded above one by fixed margins. Require nonperiods to change some total by at least ε, below a small fixed constant. The [sharp condition](source-type-rate.md) for uniform period recovery is divergence of N ε² d², where d is δ for one type and δ^(2J−2)/U^(J−2) otherwise.

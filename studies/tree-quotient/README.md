# Sharp entropy without a single tree quotient

<!-- summary:start -->
**In short.** Both sharp entropy bounds for symmetric group walks can be equalities without the conjectured quotient onto a tree. A second equality example retains only square-root order entropy in every bounded-degree tree under Lipschitz observation. Its full entropy requires a growing number of trees.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Counterexample](PROOF.md) · [Edge lamps](LAMPS.md) · [Distinguishing products](BOX.md) · [Two-value boundaries](CONVERSE.md)

## A published conjecture and an eight-move example

After Example 2.2 on [page 716 of their 2015 paper](https://ems.press/content/serial-article-files/29744#page=6), Gouëzel, Mathéus and Maucourant conjecture that equality in their sharp entropy bounds requires a quotient to a group with a tree Cayley graph, carrying the uniform generator walk and preserving the relevant numerical invariants.

Take two four-regular trees. At each step choose one tree uniformly and move to a uniform neighbor in it. This is the simple walk on the usual eight generators of the direct product of two rank-two free groups. Its speed is $`1/2`$, its entropy rate is $`(\log 3)/2`$ and its spectral radius is $`\sqrt{3}/2`$. They give [equality in both bounds](PROOF.md). In a projection onto one tree preserving them, two of the eight moves would have to lead back to the preceding image. Commuting squares force at least four. Thus the necessity conjecture fails. All the inequalities themselves remain valid.

## How many readings can distinguish different products?

Fix a common degree $`d\ge3`$. Choose one tree at each step with probabilities $`\alpha_i`$ and move uniformly in it. All finite products with strictly positive choice probabilities have the same speed, entropy rate, exponential volume growth and return exponent.

Suppose a deterministic map on vertices cannot increase distances. We want its output to agree in distribution, as time grows, with a walk using probabilities $`\beta_j`$.

* For one late observation or two consecutive late observations, agreement in total variation is possible exactly when the entries of $`\beta`$ can be grouped to give $`\alpha`$. For example $`(1)`$ can give $`(1/3,2/3)`$. [One fixed map](SPLIT.md) works at all large times. When grouping is impossible even [the overlap at one time](BOX.md) is exponentially small, allowing a different map each time.
* For three consecutive observations only reordering is possible. A strict split reduces the chance of returning in two steps, and every original return remains a return. Whole paths have exponentially small overlap for any other weights.
* Exact reproduction from one start at all times forces a permutation of coordinates followed by tree isomorphisms.

## Why no fixed number of trees suffices in general

Put a tree on every edge of the integer line. Walk on the line and make one independent tree step on the edge just crossed. This is a [finite-generator group walk](LAMPS.md) with equality in both sharp entropy bounds. Its position has entropy linear in time. Under any uniformly Lipschitz map to a bounded-degree tree, the entropy at time $`n`$ is at most of order $`\sqrt n`$. Reading the tree on the edge next to zero achieves that order. The [upper bound](IMAGE.md) holds for all graphs with uniformly bounded degree and uniformly thin geodesic triangles. In addition, [exponential separation](SHADOWS.md) rules out even approximations to any fixed number of active regular tree walks.

For nonexpanding maps into $`k`$ trees of the original degree, [the maximum retained entropy](NUMBER.md) has order $`\min\{n,k\sqrt n\}`$. To retain the entire leading entropy rate it is necessary and sufficient that $`k/\sqrt n`$ tend to infinity. Every fixed multiple leaves a gap.

## Does the two-value boundary condition suffice?

[On p. 718 of the same paper](https://ems.press/content/serial-article-files/29744#page=8) the authors ask a second question. For the inequality involving the spectral radius the [answer is yes](CONVERSE.md). If the Radon–Nikodym derivative on the Poisson boundary takes only the values $`q,1/q`$ for a symmetric walk of finite Shannon entropy, then $`\rho=2\sqrt q/(q+1)`$ and $`h=(q-1)\log q/(q+1)`$. At a fixed typical direction, the successive log ratios have independent signs and every return balances them.

This criterion is sensitive to exceptional directions. Even at fixed degree $`d\ge3`$, [elementary amenable examples](APPROXIMATION.md) approach the tree's two log values in every finite mean power, while the spectral radius stays one. The same parity construction leads to [the full range of entropy on quotients](../quotient-entropy/README.md).

## Can the branching ratio be a fraction?

At fixed degree $`d`$ only the ratios $`(d-k)/k`$ with integer $`1\le k< d/2`$ can give equality below radius one. [Even approach to equality is constrained](../spectral-interval/JOINT.md#2-a-restriction-at-the-bottom). For hyperbolic groups [the ratio has to be an integer](ARITHMETIC.md), even if one uses nonuniform symmetric finite-support laws.

For all groups in the two-value case the [relative entropy between any two translates of the boundary law is symmetric](RECIPROCITY.md). For finite-support generating laws, if these divergences are squared Hilbert distances, the ratio again has to be an integer. This extra assumption is [equivalent](HILBERT.md) to a gap for the probability of every step event as the starting vertex varies. [Converting the gap into cuts](WALLS.md) and [reducing infinite cuts to finite ones](CHARGES.md) gives the integer obstruction. Whether equality alone implies the gap remains open.

[An identity for sampled paths](PATHS.md) gives mean positivity for coefficients chosen without looking ahead. A reversible example shows the information restriction matters. [Two adjacent levels](LEVELS.md) of a typical height must contain cycles whenever at least two steps go up. This uses the full boundary. Compare [the consequences of sharp Cheeger expansion alone](../spectral-interval/DIRECTIONS.md).

[Finite ambiguity](DECAY.md) gives a different obstruction. At any one vertex allow the whole middle interval of probabilities, provided only finitely many distinct step events stay away from zero and one at each fixed tolerance. The ratio must be integral. Even with infinitely many ambiguous events, [counting the squared responses once per distinct event](SQUARES.md) suffices. More sharply, if $`r_j`$ is the $`j`$-th largest absolute response in a row, then [either some row has divergent $`\sum_j r_j^2/j`$, or all satisfy $`r_j=O(1/j)`$ and $`q`$ is integral](RANK.md). The latter order is attained on a regular tree.

There is also a criterion involving two fixed directions. Suppose that on the same ordinary walk, their decisions eventually agree almost surely, for each pair in the support. Then [the total number of disagreements has uniform exponential tails](SYNCHRONY.md). Qualitative decay of each response row alone now suffices for integrality. Even without decay, [the log likelihood at any word has an exact reversal law](LAW.md) and [bounded relative entropy balls of translated measures are finite](PROPER.md). Finite products of trees satisfy eventual agreement. The edge lamps show that it is an extra assumption.

## What the tail of the common law measures

Count distinct **starting laws** that leave a fixed decision ambiguous. If only finitely many remain at each fixed tolerance, the graph of laws is [quasi-isometric to a tree](TAIL.md), and the common probabilities at levels $`c+2n`$ are exactly $`C q^{-n}`$ for large $`n`$. Conversely, under eventual agreement even boundedness of the normalized masses along a subsequence forces this geometry and an integer ratio.

The opposite end of the distribution has [a test from a single ordinary walk](VISITS.md). Track the largest log likelihood ratio of the original law to the current law. Mark a visit when the chance of this quantity decreasing is strictly less than $`1/(q+1)`$. A positive chance of finitely many marks is equivalent to eventual agreement for every pair and a lower bound for the kernel. In that case the mean total deficit is determined exactly.

For simple walks the latter condition allows [a finite ascending string to specify the entire descending tree](OPPOSITE.md) for almost every direction. Under the stationary law the [waiting time for a determining word](OPPOSITE.md#7-time-to-a-minimum-word-and-entropy-of-the-descending-tree) has an exponential tail, and the descending tree has finite Shannon entropy. If all directions are covered, the ratio must be an integer. In degree five at ratio $`3/2`$, [the local rules already exclude a square](COMPATIBLE.md). The corresponding rules on a hexagon are [consistent in a precise probability interval](HEXAGON.md), certified by [rational arithmetic](hexagon.py). A six-cycle forces a [lower bound at every high level of the common law](HEXAGON.md#4-a-hexagon-forces-a-heavier-tail). The [word weights](OPPOSITE.md#6-only-finitely-many-word-weights-occur) have only finitely many values, all rational. In degree five [every reduced string of three labels](COMPATIBLE.md#5-the-first-three-steps-in-degree-five) can ascend.

There is [another way to obtain the reversal law](TILTS.md). If the endpoint probabilities attain the operator norm rate at infinitely many Rényi orders between one and two, the same identity follows without eventual agreement. At one such order, a path reweighted by its endpoint probability has an explicit reversible limiting law on interior blocks. The [edge example attains all the required rates](../one-sided-entropy/PROOF.md#3-orders-at-least-one).

## What breaks on smaller observations?

For the ratio $`3/2`$, [five steps of symmetric pair divergences always admit a Hilbert realization, six need not](SIX.md). The upper threshold uses [exact integer enumeration](finite_signs.py). Every such finite path [extends to an action on a regular tree](EXTENSION.md) in sufficiently high degree. On the five-regular tree itself [a two-peak distribution](TWO-PEAKS.md) gives all the symmetries and the posterior gap, yet fails Hilbert positivity. Its entire state cannot be read from the limiting direction.

On the circle one can read off an actual limiting point with the same two ratios in degree five. It misses information. When each high region is one arc, [testing divergence symmetry up to three steps](ARCS.md) distinguishes exactly the partition case. In that case the ratio is integral and the circle gives the full boundary for a faithful action.

The arithmetic obstruction persists with [finitely many changes of slope on a circle](DENOMINATOR.md) and even with [arbitrary finite cuts, flips and rearrangements](EXCHANGES.md) in Lebesgue coordinates. With a noninteger ratio, **each prime dividing the denominator** supplies a further observation at infinity. Conditional on the observed interval point it [has positive dimension](FIBERS.md). These results do not require Hilbert positivity.

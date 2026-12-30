# Sharp entropy without a single tree quotient

<!-- summary:start -->
**In short.** Both sharp entropy bounds for symmetric group walks can be equalities without the conjectured quotient onto a tree. A second equality example retains only square-root order entropy in every bounded-degree tree under Lipschitz observation. Its full entropy requires a growing number of trees.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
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

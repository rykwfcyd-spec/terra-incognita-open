# When return rates control Shannon entropy

[The single-time bound](ENTROPY.md#1-a-bound-from-one-part-of-a-single-convolution-power)

Let $`\Pi`$ be a countable group, with marked images $`G_j,G`$. Let $`\lambda_j\to\lambda`$ pointwise be probabilities on $`\Pi`$, all of finite entropy. Denote the entropy rates with the pushed-forward steps by $`h_j,h`$. Assume the good-set estimate (1) of [the main theorem](PROOF.md) holds at the limit $`(G,\mu)`$, where $`\mu`$ is the image of $`\lambda`$. There is **no group-class assumption on the approximants**.

Suppose that for every symmetric finitely supported probability $`\eta`$ on $`\Pi`$,

```math
                        \limsup_j \rho_{G_j}(\eta)\le \rho_G(\eta).       \qquad\text{(1)}
```

Then

```math
                                   \liminf_j h_j\ge h .                 \qquad\text{(2)}
```

For a fixed step law it suffices in (1) to use a sequence of symmetric finite tests depending on the limit law. In fact, use the following construction.

Fix $`n`$ and a finite sublaw $`\sigma\le p_n`$ at the limit from a restriction to a finite set. Lift the contributing paths to $`\Pi^n`$ with their original iid weights. Keep a **finite** list approximating their mass arbitrarily well. Write $`\beta`$ for the resulting finite endpoint sublaw on $`\Pi`$, of mass $`m>0`$. Use the same list with weights from $`\lambda_j`$ to obtain $`\beta_j`$. Its image on $`G_j`$ is bounded by the corresponding $`n`$-step law. As $`\|\beta_j-\beta\|_1\to0`$, (1) with

```math
                          \eta=\check\beta*\beta/m^2
```

gives $`\limsup_j\|T_{\beta_j}\|_{2,G_j}\le\|T_\beta\|_{2,G}`$. Indeed the squares of the norms at fixed weights are $`m^2`$ times the respective spectral radii. Now apply [the general lower bound](ENTROPY.md#1-a-bound-from-one-part-of-a-single-convolution-power) on each $`G_j`$. This gives

```math
          \liminf_j h_j\ge\frac{2m}n\log\frac{m}{\|T_\beta\|_{2,G}} .
```

Pass to full lists by norm continuity in $`\ell^1`$ on $`G`$ and use the good sets as $`n\to\infty`$. This proves (2).

## When there is equality

- If $`G_j`$ are further quotients of $`G`$ with fixed law, the reverse inequality holds term by term.
- Suppose the marked groups converge, meaning that every fixed word of $`\Pi`$ is eventually trivial on $`G_j`$ exactly when it is trivial on $`G`$. If in addition $`H(\lambda_j)\to H(\lambda)`$, the reverse limsup inequality follows at each fixed time divided by that time, then by infimizing. Indeed on a finite list of $`n`$-step paths all identifications stabilize. Off that list the entropy cost can be made uniformly small for large $`j`$, since the full path entropies $`nH(\lambda_j)`$ converge and the contributions on the finite list converge. Formally record an off-list symbol in the finite observation, then give the omitted paths only on this event. Its additional cost is bounded by the sum of their individual information contributions. The off-list symbol itself can increase the entropy at the limit by at most the binary entropy of the omitted mass.
- In particular this gives continuity on a fixed group with convergence of the one-step entropies, including at a law that does not generate if the good-set estimate holds there. For fixed groups there is substantial prior work, including [Silva, Theorem 1.5](https://arxiv.org/pdf/2501.01712#page=4) and the discussion of acylindrical hyperbolicity [on p. 5](https://arxiv.org/pdf/2501.01712#page=5). The point of (2) is the test by **return rates in possibly different groups**, without identifying the boundaries of any approximants.

In particular quotienting a walk satisfying the good-set estimate by an amenable normal subgroup cannot change its entropy rate. Every symmetric test then has unchanged radius by the Følner lifting argument in [the common chain](../spectral-interval/CHAIN.md#2-monotonicity-equalities-and-small-changes). For that chain with virtually cyclic terminal factor, at any parameter represented by a finite-stage group, the entropy for **every fixed finite-entropy law** is continuous on approach from larger radii. The auxiliary finite-stage groups have the embedding property, and so do their diagonal products with that factor, by restriction to finite index. We make no general assertion about the other direction at such a parameter.

## What fails in general

For $`G=B=C_2\wr\mathbb Z^3`$ take the symmetric finite law of [the lamp example](ACYLINDRICAL.md#4-failure-if-the-walk-ignores-the-action). Take $`G_j`$ the wreath product over $`(\mathbb Z/j\mathbb Z)^3`$, mapping lamp values to sums modulo two on residue classes. These finite groups converge as marked groups. A given word only uses a finite set of positions, so its distinct positions remain distinct for large periods. All symmetric return rates are identically one on the approximants and the limit. Yet $`h_j=0`$ and $`h>0`$. The same is true of speeds for the word metric from the support, since $`H(p_n)\le\log(n+1)+\mathbb E|X_n|\log|\mathrm{supp}\mu|`$ by coding a shortest word.

Even **infinite** approximants suffice. Keep the diagonal projection onto $`\mathbb Z^3`$ in addition to each finite projection. The groups are virtually abelian and the entropy rates vanish. Their speeds vanish also, as the finite kernel costs bounded length at fixed $`j`$ and the expected displacement of the simple base walk is $`O(\sqrt n)`$. Thus the hypothesis at the limit cannot simply be discarded.

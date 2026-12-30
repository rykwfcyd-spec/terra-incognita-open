# One chain for every symmetric walk and every finite exponent

[The interval theorem](PROOF.md) · [Lifting](LOCALIZE.md)

## 1. Statement

Let $`\Pi`$ be finitely generated with a finite-index subgroup embedded in a finite direct product of finite-rank free groups. Fix any quotient $`\Gamma`$. Choose one symmetric finitely supported generating probability $`\lambda`$ on $`\Pi`$. Assume $`\rho_\Pi(\lambda)<\rho_\Gamma(\lambda)`$.

**Theorem.** There is a **single** family of marked quotients $`G_r`$ indexed by the closed interval between those two radii. It starts at $`\Pi`$, ends at $`\Gamma`$, and $`G_r`$ maps onto $`G_s`$ whenever $`r< s`$. It satisfies

- $`\rho_{G_r}(\lambda)=r`$.
- For every symmetric probability $`\mu`$ the radius $`\rho_{G_r}(\mu)`$ varies continuously and nondecreasingly. If its support generates $`\Pi`$, it varies strictly increasingly.
- For every probability $`\mu`$ and every $`1\le p<\infty`$, the bottom of the normalized $`p`$-energy

```math
   c_p(G,\mu)=\inf_{\|f\|_p=1}
              \frac12\sum_{x\in G}\sum_{s\in\Pi}\mu(s)|f(xs)-f(x)|^p
```

varies continuously and nonincreasingly along the chain. For each $`\mu`$ the continuity is even uniform in $`p`$ in this normalization.
- The residual finiteness conclusions of [the interval theorem](PROOF.md#1-the-theorem) can be imposed simultaneously at **all** parameters.

Here $`xs`$ uses the marked image of $`s`$. Finitely supported nonnegative $`f`$ suffice by density and the reverse triangle inequality. For symmetric $`\mu`$, $`c_2=1-\rho`$. At $`p=1`$ this is the infimum over finite nonempty vertex sets of the probability of leaving in one step from a uniform point of the set. Indeed the equality follows by integrating indicators of the superlevel sets of $`f`$ and using translation invariance of counting measure. For a simple walk this is the normalized edge Cheeger constant.

The continuity is of the numbers, not a continuity assertion for marked presentations. When the endpoint radii for $`\lambda`$ coincide, all the displayed quantities already agree by the amenable-kernel comparison below.

## 2. Monotonicity, equalities and small changes

If $`G\to G'`$ is a quotient, push $`f`$ down by taking its $`\ell^p`$ norm on each fiber. This preserves its norm and cannot increase any contribution to the energy after summing over the fibers, by the reverse triangle inequality and the bijection of fibers given by right translation. Thus $`c_p(G',\mu)\le c_p(G,\mu)`$.

If the kernel is amenable the reverse inequality holds as well. For a finitely supported nonnegative test function on $`G'`$, lift it to one multiple of a common normalized indicator of a large Følner set in each relevant fiber. Use coordinates $`k s(x)`$ with a section $`s`$ and $`k`$ in the kernel. For finitely many steps and sites the right translations then use only finitely many right translations in the kernel coordinates. For fixed $`p`$ the differences from translating the lifted test exactly as on the quotient tend to zero in $`\ell^p`$, since the $`p`$-th power of the indicator error is the relative symmetric difference. Truncate the step law first, since for nonnegative unit inputs the half-energy per step is bounded by one, by $`|a-b|^p\le a^p+b^p`$ for $`a,b\ge0`$.

[Kesten's theorem as stated by Tamuz and Zheng on p. 893](https://ems.press/content/serial-article-files/51221#page=15) says equality of the radii for one symmetric generating law under a quotient is equivalent to amenability of its kernel. Thus two comparable groups tied for $`\lambda`$ agree in all these quantities, and two that differ for $`\lambda`$ differ strictly in the same direction for every other symmetric generating law.

Now take a pair of groups and random retained transitions as in [the lifting comparison](LOCALIZE.md#1-a-comparison-by-retaining-labeled-transitions), with finite symmetric list $`T`$ and per-transition deletion probability at most $`\epsilon`$ inside the list. For **every** law $`\mu`$ and **every** $`p`$ in our range,

```math
       0\le c_p(G,\mu)-c_p(G',\mu)
                               \le \epsilon+\mu(\Pi\setminus T).\qquad\text{(1)}
```

To see the upper bound, place a nonnegative unit test on $`G'`$ at its lifted vertices in $`G`$. Its retained energy there equals the retained energy below. For each omitted edge from a lifted vertex, charge half the $`p`$-th power of its value to that vertex. Charge the analogous amount for edges arriving at lifted vertices, including from outside the lift. This bounds the omitted energy since a retained incoming label always has its unique lifted source. For each label and each vertex both the outgoing and incoming deletion probabilities satisfy the same bound. Expectation and the infimum now give (1). Equivalently one can symmetrize $`\mu`$ without changing $`c_p`$.

## 3. Refining a whole finite chain

We use auxiliary marked quotients $`A`$ of $`\Pi`$ that are admissible as in [Section 3](PROOF.md#3-the-class-preserved-by-refinement). Write $`B(A)`$ for the diagonal image with the **fixed** $`\Gamma`$. Our finite chains are ordered by surjections already on the $`A`$'s. Start with $`A=\Pi`$ and $`A=1`$. Then the resulting endpoints for $`B`$ are $`\Pi`$ and $`\Gamma`$.

For each adjacent $`A\to A'`$ with a strict increase of the radius of $`B`$ for $`\lambda`$, one may refine between them as finely as desired. Keep $`B(A')`$ as the fixed factor and apply [the two localizations](LOCALIZE.md) to $`A`$. The inserted auxiliary images are diagonals of $`A'`$ and successive quotients of $`A`$, hence admissible and ordered. The final image in this refinement maps onto $`A'`$ with amenable kernel, so we may include the final step to $`A'`$ itself with no numerical change.

For clarity we include a precaution that will preserve residual finiteness on the whole chain. At round $`j`$ first replace the right endpoint of each strict gap for purposes of refinement by the diagonal of $`A'`$ with a finite image of $`A`$ separating all distinct images in $`A`$ of the radius-$`j`$ ball of $`\Pi`$. Choose a finite 2-group in the version at two. This diagonal is still an image of $`A`$, and its projection to $`A'`$ has finite kernel. **Keep** the original $`A'`$ just after it. These last two endpoints have equal numerical values. On the strict part to be refined all words on that ball that survived on the left now still survive on the right, and are detectable in the specified finite image.

Choose finite symmetric lists $`T_j`$ increasing to $`\Pi`$, all containing the support of $`\lambda`$. At round $`j`$ refine each of the finitely many strict gaps by the preceding construction, with list $`T_j`$ and deletion bound $`2^{-j}`$ for each new step. Keep ties without refining them. By (1) the mesh of the $`\lambda`$-radii is at most $`2^{-j}`$. For each law $`\mu`$ the oscillation of all $`c_p`$ across any new adjacent pair is at most $`2^{-j}+\mu(\Pi\setminus T_j)`$, simultaneously for the whole range of $`p`$.

## 4. Taking all cuts

For each radius attained at a finite stage select one corresponding group, using the original endpoints at the extremes. For a radius $`r`$ never attained at a finite stage take the quotient by the union of the kernels of all $`B(A)`$ at smaller radii in the finite chains. The kernels form a chain, and the resulting group sits between the endpoints of the gap containing $`r`$ at **each** stage. The selected groups are ordered, and the mesh estimate gives the prescribed radius by squeezing. In particular no continuity of the norm on the full space of marked groups has been assumed.

For fixed $`\mu`$, on every closed interval between consecutive distinct radii at level $`j`$ the variation of any $`c_p`$ is at most $`2^{-j}+\mu(\Pi\setminus T_j)`$, including endpoints since ties agree. Given $`j`$, sufficiently close parameters lie in at most two consecutive such intervals by finiteness. Let $`j`$ grow. This proves the asserted continuity and uniformity, and Kesten's theorem gives strictness for every symmetric generating law.

Finally suppose $`\Gamma`$ is residually finite, with the corresponding condition at two when required. The finite-stage groups have this property. For an unlisted parameter let a word survive in $`G_r`$. If it survives in $`\Gamma`$ it can already be separated there. Otherwise choose $`j`$ at least its length. At the beginning of round $`j`$ the word survives in the left auxiliary endpoint of the strict gap containing $`r`$. It is detected in the finite image introduced for that gap. The right endpoint with this image attached is still at a radius strictly above $`r`$. Every group in the chain at a smaller radius than $`r`$ maps onto it. Thus the detecting finite image is a quotient also of $`G_r`$. This proves the last assertion. $`\square`$

## 5. At fixed degree

Take the involutions and infinite virtually cyclic quotient of [the fixed-degree construction](DEGREE.md). The resulting one chain contains every normalized edge Cheeger constant in $`[0,(d-2)/d]`$, at every degree $`d\ge3`$, with the same girth and residual restrictions. Indeed the tree has constant $`(d-2)/d`$ by counting the edges of a finite forest and taking larger connected sets, and the virtually cyclic endpoint has constant zero. The tree bound also follows for all connected infinite $`d`$-regular graphs by taking arbitrarily large finite connected sets.

[Kassabov and Pak, Section 6.1](https://www.math.ucla.edu/~pak/papers/Nonamenable24.pdf#page=14) discuss the cardinality problem and strict monotonicity. [A preprint contributed by Luca Blanchi](https://hexagonmath.org/2612.03720v1) reports a joint range with speed when the degree varies and intervals at particular degrees. Here the Cheeger and spectral constants run continuously along a common chain at every fixed degree. This does not prescribe their two values independently.

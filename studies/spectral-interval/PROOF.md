# An interval for the spectral radius of a fixed walk

[Edge records](RECORDS.md) · [Two localizations](LOCALIZE.md) · [At fixed degree](DEGREE.md)

## 1. The theorem

Let $`\Pi`$ be a finitely generated virtually free group, and let $`\mu`$ be **any symmetric probability law** on it. For every quotient use the pushed-forward law without changing the step probabilities. Denote by $`\rho`$ the norm of convolution on $`\ell^2`$ of the group, equivalently the exponential rate of even return probabilities. No moment or generation hypothesis is needed.

**Theorem.** For any fixed marked quotient $`\Gamma`$ the values of $`\rho_Q`$ for diagrams of marked surjections

```math
                    \Pi\twoheadrightarrow Q\twoheadrightarrow\Gamma
```

form the full interval $`[\rho_\Pi,\rho_\Gamma]`$. In particular the spectrum on all normal quotients is $`[\rho_\Pi,1]`$.

If $`\Gamma`$ is residually finite, all the intermediate groups can be required to be residually finite. For $`\Pi`$ free, or a free product of finitely many infinite cyclic and order-two groups, one may similarly retain residual finiteness at the prime two if $`\Gamma`$ has it. Residually finite at two means that every nonidentity element survives in some finite group of order a power of two.

The proof works for any finitely generated $`\Pi`$ with a finite-index subgroup embedding in a finite product of free groups of finite rank. In the statement at two it suffices that such a subgroup be normal with 2-group quotient. We use no residual finiteness assumption on $`\Gamma`$ in the interval assertion itself.

[On p. 882, following Theorem 1.4](https://ems.press/content/serial-article-files/51221#page=4), Tamuz and Zheng leave open whether the set of spectral radii on free-group quotients is closed. The theorem gives closedness for the same fixed symmetric walk. [The degree consequence](DEGREE.md) concerns simple walks and includes degree three.

## 2. Elementary norm facts

For a symmetric probability, the convolution matrix has nonnegative entries. Its norm is the supremum of its Rayleigh quotients on nonnegative finitely supported vectors, by taking absolute values. It is also

```math
                  \rho=\sup_{n\ge1}\mu^{*2n}(1)^{1/(2n)}.
```

For example, each even return is bounded by the corresponding power of the norm. Conversely compress to a finite set. The trace of its even power is at least the corresponding power of its top eigenvalue and at most the cardinality of the set times the unrestricted even return from identity by translation invariance. Take roots and exhaust the group. In particular the radius increases weakly on taking a quotient. It is unchanged on quotienting by an amenable normal subgroup, by [the Følner comparison](../quotient-entropy/RELATIVE.md#4-why-the-spectral-radius-stays-fixed).

For increasing normal subgroups $`N_j`$ of $`\Pi`$,

```math
                 \rho_{\Pi/\bigcup_jN_j}=\sup_j\rho_{\Pi/N_j}.\qquad\text{(1)}
```

Indeed at every fixed even time the return probabilities increase to the return probability for the union by monotone convergence. The two suprema commute. Equality (1) is a reason for insisting on a chain of **actual quotients**.

## 3. The class preserved by refinement

Call a countable group admissible here if it has a normal subgroup of finite index embedded in a finite product of free groups of finite rank. For the version at two require the index to be a power of two. Subgroups inherit the condition, by intersection with the normal subgroup. Finite products preserve it. So does a finite extension with the same proviso on the index for a normal extension. If $`B\triangleleft A`$ has finite index and $`C\triangleleft B`$ is a suitable normal subgroup, intersect the finitely many $`A`$-conjugates of $`C`$. Its index in $`B`$ divides a product of the indices by the diagonal embedding into the product of finite quotients. The intersection still embeds in the original direct product of free groups.

Every admissible group embeds in

```math
                          F^m\rtimes P\qquad\text{(2)}
```

for a free group $`F`$ of finite rank and a finite permutation group $`P`$ permuting the $`m`$ factors. In the version at two, $`P`$ is a 2-group. To see this, choose the normal subgroup $`B`$ as above and a section $`s`$ of the quotient $`P_0=A/B`$ with $`s(1)=1`$. For $`g\in A`$ keep $`\bar g\in P_0`$ and the $`B`$-coordinates

```math
                        s(x)g\,s(x\bar g)^{-1}\qquad (x\in P_0).
```

In a product the second array is reindexed by $`x\mapsto x\bar g`$ before multiplication with the first. This is an injective homomorphism. Embed the $`B`$-coordinates in their direct products, enlarging to a common free rank if necessary. The resulting permutations act on the copies and require no automorphism inside any free group. This elementary version of the wreath embedding is also why the later construction may be repeated.

Admissible groups are residually finite, with the corresponding assertion at two. Free groups have finite 2-group quotients separating arbitrary finite balls by [truncated polynomials](../quotient-entropy/BOUNDARY.md#2-initial-systems-close-to-the-free-entropy). Use the product for the normal subgroup and intersect the finitely many conjugates of a separating normal subgroup of finite index there, as above. A virtually free group has the required normal free subgroup by taking a finite-index core. For the indicated free products take the kernel of reduction modulo two on all generators. It acts freely on the tree without inversions, as it contains no conjugate of an involutory generator.

## 4. The finite refinement lemma

Suppose the current group is the diagonal image of $`\Pi`$ in $`\Gamma\times A`$ where $`A`$ is an admissible marked image. The diagonal image always means the subgroup of pairs obtained from the same group element. For any $`\eta>0`$ there is a finite sequence of further quotients, starting at this group, of the form of diagonal images in $`\Gamma\times A_i`$ such that

- each $`A_i`$ is admissible and is a quotient of the preceding auxiliary image,
- the spectral radii increase by less than $`\eta`$ at each step,
- the final radius is $`\rho_\Gamma`$.

Here is how the two other parts of the proof give the lemma. Embed $`A`$ in (2). Fix a finite symmetric list of steps carrying all but an arbitrarily small mass of $`\mu`$. On this list the sum of the spelled lengths in the $`m`$ free coordinates is bounded by some $`L\ge1`$. The permutation components can be arbitrary. Apply the **same** homomorphisms of $`F`$ in all $`m`$ coordinates and retain the permutation. This gives a quotient at every step. Keep the $`\Gamma`$-component untouched.

Use [the edge records](RECORDS.md) with finitely many colors of edges and a finite pointer group of very large girth. The complete record of one color is a freely reduced word in the names of the edges of that color. Then disallow one translation orbit of pairs of edges at a time within colors, retaining the freely reduced subsequence on **each** still permitted set of edges. The auxiliary groups are admissible at every stage, including at two when applicable. At the end only single edges remain, giving a virtually abelian auxiliary group. Thus the projection to $`\Gamma`$ has amenable kernel at the last stage.

[The first norm estimate](LOCALIZE.md#2-the-first-loss-of-information) makes the initial change arbitrarily small by choosing the girth after the number of colors. [The second estimate](LOCALIZE.md#3-removing-one-orbit-of-pairs) makes every later change small by choosing the distance separating same-color edges large at the outset. It is uniform in the girth, the current family and the number of later changes. Both estimates allow the fixed extra coordinate in $`\Gamma`$ and arbitrary finite permutations in (2). The order of choices is spelled out in [the localization proof](LOCALIZE.md#4-order-of-choices). This proves the lemma. In particular no rapid decay theorem or estimate depending on the order of the pointer group is needed.

## 5. Exact realization and finite separation

Let $`\rho_\Pi< t<\rho_\Gamma`$. Begin with $`A=\Pi`$, so the starting diagonal is $`\Pi`$ itself. Apply the lemma with $`\eta=2^{-j}`$ at stage $`j`$. If an intermediate value equals $`t`$, take that group. Otherwise take the last group with radius below $`t`$ before the first crossing. Its radius is greater than $`t-2^{-j}`$. It is again of the required form and is a quotient of the current group. Repeating, we get increasing normal kernels. Formula (1) realizes **exactly** $`t`$ on their union, still mapping onto $`\Gamma`$. The endpoints themselves are immediate.

Here are details to retain residual finiteness, since this property does not automatically pass to a union of kernels. At the end of stage $`j`$, keep permanently an additional finite quotient of the chosen auxiliary image separating all distinct images of the radius-$`j`$ word ball of $`\Pi`$ in that auxiliary image. Use a 2-group quotient in the version at two. Such a quotient exists by Section 3. Keeping it now does not change the group, since the finite component is a function of the auxiliary image. At future finite stages include all the permanent finite components so far in the **fixed** diagonal factor alongside $`\Gamma`$. Its image still has radius $`\rho_\Gamma`$ by the amenable-kernel comparison, so the same construction applies. Each new group is still a quotient of its predecessor.

If a word survives in the limit it survives at every finite stage. It either survives in $`\Gamma`$, survives in a permanent component, or, once its length is at most $`j`$, its survival in the auxiliary image at stage $`j`$ is detected in the new permanent component. All permanent maps descend to the limit. This gives the residual assertion when $`\Gamma`$ has the indicated property. In case of exact equality at a finite stage use that subgroups of finite products of residually finite groups have the same property, also at two. $`\square`$

# An integer ratio in hyperbolic groups

[Two-value criterion](CONVERSE.md) · [The fixed-degree question](../spectral-interval/JOINT.md)

## 1. The obstruction

Let $`\mu`$ be a symmetric, finitely supported generating probability on a nonelementary word-hyperbolic group $`G`$. Suppose equality holds in the sharp lower bound for entropy in terms of the spectral radius,
```math
               h=2\sqrt{1-\rho^2}\mathrm{atanh}\,\sqrt{1-\rho^2}.
```
Then $`G`$ is virtually free, and for an **integer** $`b\ge2`$,
```math
                     \rho=\frac{2\sqrt b}{b+1},\qquad
                     h=\frac{b-1}{b+1}\log b .\qquad\text{(1)}
```
Every such pair occurs on a tree. For a simple walk of degree $`d`$ there must also be $`b+1\mid d`$. In particular the two-high, three-low possibility in degree five cannot occur on any hyperbolic group.

By [Gouëzel, Mathéus and Maucourant, Proposition 2.4](https://ems.press/content/serial-article-files/29744#page=7), the generator likelihood ratios on the Poisson boundary take values $`q,1/q`$ for one $`q>1`$. We have positive entropy since $`G`$ is nonamenable. The boundary identifies with the geometric boundary by [Kaimanovich, Theorem 7.6](https://arxiv.org/pdf/math/9802132#page=23). The harmonic measure has full support, for instance by minimality of the boundary action and stationarity with generating steps. Its translated densities have continuous representatives given by the Martin kernels, which distinguish points. Here we use the classical identification of the Martin boundary, see [Blachère, Haïssinsky and Mathieu, Theorem 3.7 and Section 3.4](https://arxiv.org/pdf/0806.3915#page=19). The convention of inverse in the acting element does not affect the collection of functions.

By continuity the two-value condition holds everywhere, and by the cocycle rule all translated densities have values in $`q^{\mathbb Z}`$. A connected subset of the boundary must have just one point since all the kernels are constant there. Thus $`G`$ is virtually free by the standard characterization recalled in [Gouëzel, Mathéus and Maucourant, Section 3](https://arxiv.org/pdf/1501.05082#page=19). This direct observation avoids having to apply their nonarithmetic cocycle proposition or assume equality in the Guivarc'h inequality.

The ratio $`q`$ is rational even with arbitrary real step weights. Put $`p=1/(q+1)`$. Form a finite binary matrix whose rows are steps of positive probability and whose columns are the joint high-ratio patterns of positive boundary measure. Mark a one at each high ratio. Every row averaged with the column probabilities has mean $`p`$ by normalization of the translated measure. Every column averaged with the fixed step probabilities has mean $`p`$ by stationarity. Solving the row equations with the column weights and their common value unknown, together with total weight one, gives a rational solution by elimination. Any such solution has the same common value by the original weighted average of the rows. Hence $`p`$, and therefore $`q`$, is rational. This also gives the divisibility assertion once $`q`$ is an integer.

It remains to show that $`q`$ is an algebraic integer. Restrict to a finite-index free subgroup $`F`$ of rank at least two. Its boundary is the same compact space with the action restricted to $`F`$, by the finite-index quasi-isometry. Use the next lemma with $`C`$ a point. This proves integrality by the rational root theorem and gives (1) by [the two-value calculation](CONVERSE.md).

## 2. A cylinder lemma without a prescribed visual measure

Let $`F`$ be free of finite rank at least two, and let it act on $`\partial F\times C`$ by the usual action on infinite reduced words and trivially on a nonempty compact metrizable space $`C`$. Suppose a full-support probability $`\nu`$ has continuous translated densities with values in $`q^{\mathbb Z}`$ for every free letter and its inverse, with $`q>1`$. Then $`q`$ is an algebraic integer. No product assumption on $`\nu`$ is required.

Use the density for $`a^{-1}_*\nu`$ when prefixing a letter $`a`$, so that $`\nu(aE)`$ equals its integral over $`E`$. The finite list of densities is locally constant. Fix a point of $`C`$, and by compactness of the word boundary take a common nonempty open neighborhood $`U`$ of that point and a length $`m\ge1`$ such that every such density is constant on each $`[w]\times U`$ with $`|w|=m`$. Here $`[w]`$ denotes a prefix cylinder. To see this, cover the boundary slice by finitely many products of cylinders with neighborhoods on which the densities are constant, then intersect those neighborhoods and use the maximum cylinder length.

Put $`v_w=\nu([w]\times U)>0`$. For each reduced word $`aw`$ of length $`m+1`$ let $`u`$ be its length-$`m`$ prefix. Then
```math
               \nu([aw]\times U)=q^{-j(a,w)}v_w
```
for an integer $`j(a,w)`$, possibly nonpositive. Make a directed edge $`u\to w`$ with weight $`q^{-j(a,w)}`$ for each such word. Summing over the last letter gives $`M v=v`$ for the matrix of these weights. Each summand is strictly less than $`v_u`$ since there are at least two possible last letters and each cylinder has positive measure. On multiplying around any directed cycle we obtain
```math
                         q^{-\sum j}<1,
```
so the sum of the exponents $`j`$ on each cycle is strictly positive.

Form the matrix $`M(z)`$ with the same edges now weighted by $`z^{-j}`$. In the expansion of $`\det(I-M(z))`$ every nonconstant term comes from disjoint cycles and therefore has strictly negative power of $`z`$. The constant term is precisely one, all coefficients are integers, and this Laurent polynomial vanishes at $`z=q`$. Clearing powers gives a monic integer polynomial. This proves the lemma. $`\square`$

In particular the argument still works on a product of boundaries if the translated densities in the free direction are continuous with the indicated discrete range. A direct product group by itself does not supply this continuity for a correlated law.

## 3. What the result uses

Arguments assuming a finite list of densities relative to a uniform tree measure compare products along a path. Here the measure on the free boundary need not be uniform or have a finite list of density profiles. The positivity that makes the integer polynomial monic comes from strict inclusion of cylinders. This argument does not decide the arithmetic of a merely measurable cocycle on a general Poisson boundary.

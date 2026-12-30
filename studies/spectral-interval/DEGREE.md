# Every degree, including three

[Interval proof](PROOF.md) · [Entropy at fixed degree](../quotient-entropy/DEGREE.md)

For every integer $`d\ge3`$ the set of spectral radii of simple walks on infinite $`d`$-regular Cayley graphs equals

```math
                    \left[\frac{2\sqrt{d-1}}d,1\right].\qquad\text{(1)}
```

This still holds if we require the group to be residually finite at two, the generators all to be involutions, and the girth to exceed **any prescribed finite bound**. In particular the statement does not require large degree. Taking the union over $`d`$ gives $`(0,1]`$.

## The bounds

The $`d`$-regular tree covers any connected $`d`$-regular graph. All tree returns project to distinct return paths from a given vertex by unique path lifting, so the tree is a lower bound. The upper bound one follows from averaging translations.

For the tree put $`q=d-1`$ and take the positive function $`f(x)=q^{-|x|/2}`$ using distance from a root. The ratio $`Pf/f`$ is $`2\sqrt q/d`$ off the root and $`1/\sqrt q`$ there, which is no larger. Iterating bounds the even returns from above by the corresponding powers of $`2\sqrt q/d`$. Conversely truncate $`f`$ to the radius-$`n`$ ball. Each nonzero level contributes $`d/q`$ to its squared norm. The Rayleigh quotient therefore converges to $`2\sqrt q/d`$, since only the first and last levels can lose a bounded contribution. This proves the lower endpoint.

## Construction

Use $`\Pi=*_{i=1}^d C_2`$ on the standard involutions $`s_i`$. Its Cayley graph is the tree. We first build an infinite amenable quotient $`\Gamma`$ with residual finiteness at two that preserves any chosen finite ball. Take a finite 2-group quotient of $`\Pi`$ separating all words in this ball, possible by [Section 3 of the interval proof](PROOF.md#3-the-class-preserved-by-refinement). Combine it diagonally with the infinite dihedral quotient sending the first two letters to the two standard reflections and the others to identity. The dihedral group is residually finite at two by reducing its translations modulo powers of two. The diagonal image is infinite and virtually cyclic, hence has radius one. Choose the separated ball large enough that there is no reduced relation up to the girth bound or of length one or two.

Apply [the theorem](PROOF.md) with the fixed quotient $`\Gamma`$ and uniform steps on $`s_1,\ldots,s_d`$. Every intermediate image is infinite, still projects to $`\Gamma`$, has exactly $`d`$ distinct nonidentity involutions in the marking and obeys the girth restriction. This realizes (1), including the residual assertion. $`\square`$

## Literature comparison

[Kassabov and Pak, Theorem 1.2 and Section 1.3](https://www.math.ucla.edu/~pak/papers/Nonamenable24.pdf#page=2) obtain the absence of isolated values and discuss realization with varying degree. A [preprint contributed by Luca Blanchi, 28 December 2026](https://hexagonmath.org/2612.10263v1) states (1) with residual finiteness for sufficiently large degree and deduces the varying-degree union. The proof here is independent of that preprint and applies at every degree $`d\ge3`$; it controls the cost of removing an orbit of allowed pairs by lifting transitions in a random restriction within a class closed under iteration.

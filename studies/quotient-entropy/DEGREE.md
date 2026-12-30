# Fixed degree, arbitrary girth and a sharp discontinuity

[Full theorem](VIRTUAL.md) · [Boundary derivatives](../tree-quotient/APPROXIMATION.md)

Let $`d\ge3`$. Put $`h_d=\frac{d-2}{d}\log(d-1)`$. Among the simple random walks on infinite $`d`$-regular Cayley graphs, even with any prescribed finite lower bound on the girth, the exact set of entropy rates is

```math
                                [0,h_d].
```

All values below $`h_d`$ occur on elementary amenable groups. Among **amenable** groups the interval is exactly $`[0,h_d)`$.

## Upper bound and its equality case

Any connected $`d`$-regular Cayley graph is covered by the regular tree with that degree, and the projected simple walk has the original law. The tree walk has entropy rate $`h_d`$ by [the radius calculation](../tree-quotient/PROOF.md#2-calculation), hence this is an upper bound.

For strict loss if the graph has a cycle, use as covering group $`\Lambda`$ the free product of one infinite cyclic factor per inverse pair of distinct generators and one factor of order two per involutory generator. Its standard tree projects by a group homomorphism. The group $`\Lambda`$ is virtually free. Indeed the kernel of reduction of the factor coordinates modulo two acts freely without edge inversions on the tree, hence is free of finite index. The kernel of the covering homomorphism acts trivially on the quotient boundary. If nontrivial it contains a nonidentity element, cyclically conjugate either to a generating involution or to an infinite-order element. The first is impossible because no generator maps to identity. The second fixes only its two ends on the tree. The tree hitting law is nonatomic by uniformity on spheres. Equality of entropy would identify the boundaries by [the same boundary argument](PROOF.md#4-recovering-prefixes-and-passing-to-entropy), contradicting this action. The tree is nonamenable, for example by counting edges leaving a finite subtree.

## Lower construction

For all degrees use $`\Lambda=*_{i=1}^d C_2`$ with its $`d`$ standard generators. For any large $`R`$, take the finite permutation image injective on the radius-$`R`$ ball described in [the boundary construction](../tree-quotient/APPROXIMATION.md#2-the-construction-works-also-in-odd-degree). Take its diagonal product with the infinite dihedral image sending the first two generators to distinct standard reflections and the rest to identity. Call this quotient $`\Gamma_R`$. It is infinite, virtually cyclic and has zero entropy rate. Distinct letters stay distinct, no generator is killed, and no nonempty reduced relation of length at most $`R`$ holds.

By [the finite-index theorem](VIRTUAL.md), every $`0\le t< h_d`$ occurs on a quotient above $`\Gamma_R`$ with elementary amenable kernel. That quotient itself is elementary amenable. It still maps onto $`\Gamma_R`$, so remains infinite and retains the required local ball if $`R`$ was chosen large enough. It has no cycle of length at most $`R`$. The maximum is given by $`\Lambda`$.

Thus in the topology of marked groups, fix any one of these values $`t< h_d`$. The regular tree is a limit of Cayley graphs all with entropy **exactly** $`t`$, and simultaneously with spectral radius one. In the tree the spectral radius is $`2\sqrt{d-1}/d`$. In particular no modulus of continuity of either parameter at the tree can follow from agreement of arbitrarily large balls. $`\square`$

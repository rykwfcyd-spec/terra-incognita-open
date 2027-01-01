# Critical pairs need not give linear sets of minimum size

<!-- summary:start -->
**In short.** A family of counterexamples separates critical products from minimum point counts. Below prime extension degree, a determinant identity classifies minimum sets with complementary weights.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## A critical pair with too many points

Work over $F=\mathrm{GF}(q)$ inside $K=\mathrm{GF}(q^n)$. The points of a rank $k$ subspace $U$ of $K^2$ over $F$ are the $K$-lines meeting it nontrivially. Weight means the dimension of the intersection over $F$. For sets with a point of weight one the [minimum size](https://arxiv.org/abs/1804.07388) is $q^{k-1}+1$.

[Napolitano, Polverino, Santonastaso and Zullo](https://arxiv.org/pdf/2201.02003v1#page=19) ask whether a critical pair $S,T$ can give a larger set for $U=S^\perp\times T$. Here orthogonality uses the trace pairing and criticality means the span of products has dimension $\dim S+\dim T-1$.

**Yes.** Take $n\ge6$ and $A$ spanned by $1,t,t^3$ for an element of degree $n$, requiring nonzero trace at degree six. Set $S=A^\perp$ and $T=A$. The product span has dimension $n-1$. But $A\times A$ gives $q^5+q^4-q^2+1$ points. The six pairwise products of basis elements with repetition are linearly independent. Unique factorization then forces every direction outside the base subline to have weight one. A relative trace construction extends the example to unequal complementary weights in composite degree.

## What changes at equal weights?

For $n=7$ the example has $q+1$ points of weight three. Even after removing one, at least two remain. This meets the threshold of [the prime-degree theorem on page 12 of version one](https://arxiv.org/pdf/2201.02003v1#page=12) at $k=6,r=3$ and contradicts its size conclusion.

For prime $n$ and $2\le r\le k/2$, take $U=X\times Y$ with dimensions $k-r,r$. For $k<n$, among sets with a weight-one point, minimum size is equivalent to both spaces having bases of consecutive powers of a common element up to separate scalar factors. No count of weight-$r$ points is needed. For $k=n$ the argument using the [linear Vosper theorem](https://arxiv.org/pdf/1501.00602#page=2) on $XY$ stops one dimension short. The [proof](PROOF.md) treats the additional point-count hypothesis separately.

The key [determinant identity](MINIMAL-DETERMINANT.md) applies even without complementary points. For minimum size with a weight-one point, all determinants of pairs of vectors in $U$ span a space of dimension $k-1$. For a product this is the span of $XY$.

## Five examples

[Direct enumeration](check.py) tests each finite slope against all nonzero denominators. Over the binary field the moduli $t^6+t^5+1$ and $t^7+t+1$ both give 45 points. Their quadratic lifts give 2817 and 5633 points respectively. Over the ternary field $t^6+t^5+2$ gives 316 points. These examples cover both base fields, the trace condition in degree six, prime degree seven and unequal weights in the lifts.

## Can one section lower all weights by one?

No. In the [binary examples](SECTIONS.md) of degrees six, seven and eight, each point set has minimum size. A codimension-two subspace misses the required weight change at no fewer than three, eleven and twenty-four points respectively. The original prediction that taking the largest field of linearity would suffice fails even in prime degree. The [enumeration](radical_check.py) visits every two-dimensional space of constraints once.

## Five alternating forms in binary degree seventeen

Let A be an eight-dimensional binary subspace of GF(2^17) whose products span the field. Group ratios outside GF(2) into six-element fractional-linear orbits by the dimension of the intersection of A and its rescaling. Under the [product and count hypotheses](RATIO-VECTOR.md), the sum of the orbit counts at weights two through seven with coefficients 1, 4, 11, 25, 53 and 109 is at most 2449. A proposed distribution with 3804, 2027 and 130 orbits of weights one through three, no higher weights and one rank-three relation gives 2547 and is impossible. The argument requires many weight-one ratios and uses no minimum-size assumption.

The proof uses [fixed-ratio determinants](MIXED-BORDERS.md) and [exclusion of a common curve](MIXED-INTERSECTION.md).

## Removing the weight-r point count for base size at least three

Keep the weight-one point, prime degree n and product dimensions n−r and r from the full-rank case above. For q ≥ 3, minimum size forces consecutive powers of a common generator without prescribing the number of points of weight r. The [pairing argument](PAIRING.md) splits a polynomial at its highest digit. The [rank calculation](PAIRING-RANK.md) turns proportionality into a product space of dimension 2r−1. This is where [Bachoc, Serra and Zémor, Theorem 3](https://arxiv.org/pdf/1501.00602#page=2) applies. The [character sum](HANKEL.md) also handles r at most five in characteristic two, including the binary field.

The [earlier classification, Theorem 3.12](https://arxiv.org/pdf/2201.02003v1#page=12) uses at least q^(n−2r)+1 points of weight r other than the distinguished point to derive minimum size and the classification. Here minimum size and a weight-one point are assumptions. For q = 2 and r ≥ 6, individual degrees can reach two and the digit separation in this proof fails.

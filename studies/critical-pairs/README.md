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

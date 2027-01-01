# Recovering finite linear sets from their points

<!-- summary:start -->
**In short.** A list of directions determines whether a subspace realizes it. The recognition algorithm runs in polynomial time in the explicit list length and the field and dimension parameters. Over the largest admissible base field, one basis of directions works for every representation.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Reconstruction and counting

Fix a finite extension K of F. A subspace over F gives one point for each K-line it meets away from zero. The weight of that point is the dimension of the intersection over F. All lists here have at least two distinct points.

The [recognition algorithm](POINTS.md) starts from the list alone. It recovers adjacent conjugate coordinates, constructs candidates and compares their exact images with the input. The [factorization lemma](BIAFFINE.md) bounds the search. The output lists scalar classes over the largest field. For the smaller field it specifies families by subspaces of prescribed codimension.

Starting with a representation, the [classification](PROOF.md) and [sharp bounds](ALL-SUPPORT-MAX.md) separate the choices in a common quotient. [Prescribed weights](ALL-WEIGHTS.md) give a different maximum. [Complementary ranks](AMBIENT.md) are paired by trace duality.

## Common bases

Over the maximum field, [projection](PROJECTION.md) supplies enough weight-one directions to span. A particular selection can lose independence when the representation changes. The [common basis theorem](COMMON-BASIS.md) gives a simultaneous selection avoiding any one prescribed point.

## Additive spaces and inversion

The [additive case](CLUB.md) fixes a point at infinity. [Two heavy points](TWO-HEAVY.md) can exchange weights under specific subfield conditions. For directions over an intermediate field E in K, [inversion](UNWEIGHTED-INVERSION.md) preserves linearity precisely for sets inside a scaled quadratic extension of E or the entire direction set of a scaled subfield containing F.

The [checks](check.py) compare recognition with subspace enumeration, test simultaneous bases, and compare inverse sets across ranks.

## Prior work

Li describes dimensions of joint projection images in Theorem 1.1. The recognition problem starts with finite directions and no generating space.

[Source 1](https://arxiv.org/pdf/1310.8453#page=2) · [Source 2](https://arxiv.org/pdf/2403.01551v2#page=15)

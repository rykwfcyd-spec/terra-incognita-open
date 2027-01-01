# A quadratic derivation forces a connected hyperplane

<!-- summary:start -->
**In short.** A connected family of linear forms can fall apart every time its rank drops by one. A quadratic derivation with distinct cofactors prevents this if every hyperplane leaves at least three forms outside it.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Why the cofactors matter

A hyperplane here is a maximal subfamily of rank one less than the full family. Connected means that the spans of two nonempty parts never form a direct sum. A derivation assigns to each form R a product Rg with a linear cofactor g.

The [proof](PROOF.md) compares cofactors on normals to hyperplanes. It chooses a largest connected component on which the normal distinguishes the cofactor from those outside the hyperplane. Moving the normal forces a linear dependence if that component does not fill the hyperplane.

The [enumeration](check.py) includes the coordinate basis in every family. It exhausts the remaining projective choices in binary rank four and ternary rank three, and adds up to four forms in rank three over the field of five elements and rank four over the field of three elements. The test for simultaneous separation of the cofactors takes place over the algebraic closure. Allowing two forms outside a hyperplane gives counterexamples in all four searches.

## Prior work

[Tohăneanu, Theorem 2.4](https://arxiv.org/pdf/1405.2122#page=7) and [Burity and Tohăneanu, Theorem 2.5](https://arxiv.org/pdf/2005.14367#page=5) classify rank-three arrangements with a minimal quadratic relation in characteristic zero.

Distinct cofactors exclude proportional forms. Over the binary field, sending basis forms to their squares automatically gives distinct cofactors for distinct forms. [Oxley and Singh, Theorem 3.5](https://www.math.lsu.edu/~oxley/main_10.pdf#page=10) give at least four connected hyperplanes in this case. Their Corollary 3.8 for ternary matroids requires at least four forms outside every hyperplane. The cofactor condition allows three.

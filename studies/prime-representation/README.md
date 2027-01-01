# A point set fixes its representation below prime degree

<!-- summary:start -->
**In short.** Take the lines met by a vector space over a smaller field. If the extension degree is prime and exceeds the rank, the entire point set of size at least two determines that space up to one common scalar. At full rank this fails for prime degrees at least three.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## From missing indices to point weights

The point list fixes [one determinant factor](../spread-overlap/INTRINSIC-THEOREM.md). The [proof](PROOF.md) tracks the missing indices under sums and intersections. A change of weights forces invariance under a nontrivial Frobenius power, hence under Frobenius itself. Once weights agree, the [residue calculation](COPRIME.md) leaves only one scalar.

The [enumeration](check.py) groups every binary rank-two subspace in degree three by its point set and compares scalar orbits. The full-rank comparison uses the two nonidentity Frobenius powers.

## Prior work

The product bound of Hou, Leung and Xiang (Corollary 2.5) controls the dimension lost under multiplication. The additional step recovers weights from the unweighted set.

[Source 1](https://bpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/Kneser-167tfeu.pdf#page=5)

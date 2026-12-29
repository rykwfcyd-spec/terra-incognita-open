# With one loop, counting and memory measure the same twist; with two loops they do not

<!-- summary:start -->
**In short.** For a connected cover of a single cycle, the shortest winding that returns to its starting phase nearly equals the state count needed to reproduce the record. With several loops the shortest winding can be much smaller. Distinguishing two covers may take more observations than this length when their shortest cycle counts agree.

`self-checked` · `proof` · `no match found` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![Shortest winding length and hidden states needed, against the number of phases N. With one loop both grow in proportion to N. With two loops the states grow in proportion and the largest shortest winding length only like the square root.](figure.svg)

## Setting

Take a connected simple graph B with b independent loops. Give each edge a shift in Z_N and replace each vertex by N copies, its *phases*; walking along an edge changes the phase by its shift. The result is a cover G of B. A closed walk of B closes in G only if its shifts add up to zero. Let λ be the length of the shortest closed walk that goes round the loops of B on balance and has total shift zero.

- **Counting.** The vertices of G are servers and its edges are services. Servers fail independently with probability p. A service stops only if both its servers have failed. We pick k services at random and learn how many of them stopped, without names.
- **Memory.** A Markov chain in equilibrium walks on G. We see the vertex of B but not the phase. Only at one vertex does the phase influence which of two marks appears.

## Results

1. **Counting has a lower bound from λ.** Take two covers of the same B with the same N but different shifts, and let L be the smaller of their λ. For k < L the two give exactly the same distribution. For k = L the total variation distance is |c − c′|·(2p(1−p))^L / (2·C(E, L)). Here E is the number of services, and c and c′ count the cycles of length L that go round on balance.
2. **Memory is decided by N.** If the shifts generate Z_N and N ≥ 3, every stationary finite Markov chain that reproduces the record exactly, in equilibrium or not, has at least N|B| + 2 states, and this number suffices.
3. **One loop.** For a cycle B with generating shift, λ = N|B|. The two costs agree up to the 2 marks.
4. **Several loops.** λ is at most a constant times N^(1/b), and the exponent cannot be improved. This bounds the shortest relation. If the two counts agree, the first distinguishing sample can instead grow linearly in N, even for two loops.

## Example

Join two loops of length 3 at one vertex and choose the second shift as well as possible:

| N | largest shortest winding length | hidden states needed |
|---|---|---|
| 5 | 9 | 27 |
| 13 | 15 | 67 |
| 41 | 27 | 207 |
| 145 | 51 | 727 |

For N = 13, the second shifts 1 and 2 differ first at 6 services, 2 and 3 at 9, and 3 and 5 at 12. Shifts 3 and 4 give isomorphic graphs and never differ.

## Why they separate

Counting detects a difference at the shorter length exactly when the cycle counts there differ (for nontrivial failure probability). Memory has to keep all phases apart. On a cycle with a generating shift, a winding must pass through every phase to close. This compares length with memory. Two generating shifts on that cycle give isomorphic covers. A second loop offers shortcuts that close after a few phases.

## Prior work

- That shortest cycles of such covers are given by shifts that add up to zero, and that commuting shifts limit their length, is known from the study of voltage graphs, for example [Exoo](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1n2/pdf).
- The proof of result 1 applies the [loop expansion of Chertkov and Chernyak](https://arxiv.org/abs/cond-mat/0603189) to covers.
- [Zhang and co-authors](https://arxiv.org/abs/2607.27132) determine the memory needed in decision processes whose visible steps permute hidden modes. Result 2 allows every chain that reproduces the law of the record as a competitor.
- [Churilov](https://arxiv.org/abs/2610.13951) treats the smallest linear completion of such dynamics.
- [anonymous-sampling](../anonymous-sampling/) and [rotation-states](../rotation-states/) contain the two questions separately, for other systems.

# How much information fits in a tree?

<!-- summary:start -->
**In short.** One bit flip moves an answer by at most one tree edge. Minimizing the probability of the most likely answer changes the best collision probability from order 1/n to order n^(-2/3). A sharp separator bound and a stability theorem explain the cost.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Entropy formulas](PROOF.md) · [A single separating set](WAIST.md) · [A tradeoff](SLACK.md) · [Motivation from random walks](../tree-quotient/IMAGE.md)

## Two ways to spread the output disagree

Start with $`n`$ independent fair bits. The output is a vertex of an infinite regular tree of fixed degree at least three. Changing a bit may move it at most one edge. Write $`p(v)`$ for the probability of vertex $`v`$.

The smallest possible largest probability is

```math
                   m=2^{-n}\binom n{\lfloor n/2\rfloor}.
```

Returning the number of ones along a path attains it. Now draw two inputs independently. How rarely can the answers coincide? Without any other restriction the best probability is of order $`1/n`$. Requiring the best possible largest probability changes this to $`n^{-2/3}`$. The ordinary weight map gives order $`n^{-1/2}`$.

More generally, if every $`p(v)\le (1+\gamma)m`$ with $`0\le\gamma\le1`$, the [minimum collision probability](SLACK.md) satisfies

```math
                        \min \sum_v p(v)^2\asymp
                              \frac1{n(\gamma+n^{-1/3})}.
```

A vanishing relative tolerance always costs an unbounded number of nats in order-two entropy. At zero tolerance [a path of order $`n^{1/3}`$ heavy vertices is compulsory](TRUNK.md). A [two-count construction](SWEEP.md) improves on the order achieved by the ordinary weight map. [Interpolating monotone heights](RAMPS.md) then gave a matching example.

## What can a cut of a cube look like?

Delete vertices so that each remaining component has size at most half the **original** cube. Their number and the sizes of the components are otherwise unrestricted. The deleted set and each of its closed Hamming neighborhoods are at least as large as [the corresponding neighborhoods of a middle layer](WAIST.md). This yields the exact bound $`m`$ by deleting the preimage of a median vertex. In even dimension [all the smallest cuts](SHAPE.md) come from the middle layer or a projection to one fewer bit, by either dropping a bit or replacing two bits by their sum modulo two.

Suppose the deletion has mass at most $`(1+\gamma)m`$. For small $`\gamma+1/n`$ there are [two large components](STABILITY.md) that agree with the two sides of an oriented majority up to mass $`O(\sqrt{\gamma+1/n})`$. All other components together have mass $`O(\gamma+1/n)`$. The square root has sharp order. The proof uses a many-color version of a binomial polygon inequality, [conditioning on random coordinates](FLUX.md), and counting edges whose orientation is inconsistent with the majority. The closeness conclusion concerns the surviving sides. The fraction of the deletion lying on any one oriented full layer can tend to zero.

## One map for all information measures

For Rényi entropy of fixed order below one, the maximum grows linearly in $`n`$. For Shannon entropy it has order $`n^{1/3}`$. For fixed order $`a>1`$ it is $`a\log n/(2(a-1))+O_a(1)`$. [The estimates for varying order](PROOF.md) include both sides of the window of width $`n^{-1/3}`$ around one.

A single map for each $`n`$ attains all these estimates with their stated precision. One can decide **afterward** how many candidate vertices to name. Let $`A(s)`$ be the probability covered by the $`\lfloor e^s\rfloor`$ most likely vertices. For $`1\le s\le c n`$ the [same construction](UNIVERSAL.md) achieves

```math
                          -\log(1-A(s))\asymp s^{3/2}/\sqrt n .
```

Every map satisfies the lower bound. This simultaneous result allows a constant factor in the largest probability. The collision theorem explains why making that factor exactly one changes the answer.

The construction picks directions using the [gap between the two best scores](SCORES.md) among candidate strings. Small gaps keep the output near a branching point. [Several competitions](PREFIXES.md) protect successive parts of an address. [Erosion of small sets](BOUNDARY.md) bounds the information in very unlikely outputs.

## Proofs and earlier work

All results here have analytic proofs. The score books come from a finite existence argument.

* [Harper's vertex theorem, as stated by Räty](https://arxiv.org/pdf/1806.11061#page=2), gives the one-set neighborhood inequalities. [Keevash and Long](https://arxiv.org/pdf/1807.09618#page=3) give the two types of generalized Hamming balls at the relevant size and stability for very small boundary excess. Our reduction from an arbitrary number of components and the estimates for relative excess are separate arguments.
* [The hypercontractive inequality](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=250) is classical. The proof includes the special case needed here. The [Gaussian dimension-free stability problem](https://arxiv.org/abs/1409.2106) has a separate literature with Euclidean perimeter and arbitrary orientations.
* [Treewidth and bandwidth of the cube](https://www.sciencedirect.com/science/article/abs/pii/S0166218X24005195) concern entire decompositions or orderings. The separator statement asks about any single deletion. [Funano](https://arxiv.org/abs/0801.1371) studies concentration into real trees. Distances of order $`\sqrt n`$ are possible on a path alone. Entropy also needs control of how the mass is spread among individual vertices.

The sharp leading Shannon coefficient and efficient constructions for the full list profile are left open.

# Fourteen causes at any cut, but no limit on the hidden states

<!-- summary:start -->
**In short.** In this family of records, 14 causes always explain the link between past and future at any moment. Yet the number of hidden states needed to produce the records grows without limit. Telling the record indexed by a positive multiple n of three from everything that 13 states can produce takes an observation time of order n^4.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Setting

A stationary Markov chain in continuous time runs on finitely many hidden states. Each state shows A or B, and only the letter is seen. A *model* of a record is any such chain that gives the same probabilities for all finite sets of observation times.

## The example

Let n ≥ 3 be a multiple of 3 and θ = 2π/n. Four layers A₀, B₀, A₁, B₁ have n states each, numbered by j, and two single states P₊ and P₋ show B. Undirected edges carry these weights:

    A₀(j) — B₀(j) — A₁(j) — B₁(j) — A₀(j+1)     1 each
    A₁(j) — P₊     1 + cos(jθ)/2
    A₁(j) — P₋     1 − cos(jθ)/2

The total exit rates are 1 for A₀ and B₀, 2 for A₁ and B₁, 3 for P₊ and 4 for P₋. Moves follow the edges in proportion to their weights. The chain Mₙ has 4n + 2 states and is in equilibrium.

## Results

1. Cutting the record at one time, 14 hidden causes are necessary and sufficient to explain all dependence between past and future, for every n.
2. Every model of the record has at least 2n + 8 states, in or out of equilibrium. So the number in 1 gives no upper limit on the states a model needs.
3. To tell Mₙ from every chain with at most 13 states, with both errors at most 1/4, one stationary path with exact switching times must be observed for a time of order n⁴, and this suffices. Telling the known models Mₙ and Mₙ₊₁ apart takes a time of order n⁶.

Results 1 and 2 are proved in [unbounded-memory](proofs/unbounded-memory.md), result 3 in [detection](proofs/detection.md).

## Why it works

**Fourteen.** Functions with frequencies 0 and ±1 on each layer and the two single states span 14 dimensions that the dynamics preserves. Products of two of them have frequencies up to 2, which three equally spaced phases average exactly.

**Many states.** Long stays in one letter pick out the slowest layers A₀ and B₀. From there, going round the layers advances the phase. Written as a product of operations on the record, this has the eigenvalue (2 + e^(iθ))/8 next to the spectral radius 3/8. A non-negative matrix with these two needs at least n states. This holds separately for each letter, and states that decay faster must be added: 3 for A and 5 for B.

**Slow detection.** Up to five switches, all Mₙ have the same probabilities. The difference sits in how the sign of P is carried from one visit to the next, through cos(Wθ), where W is the net number of turns between visits. Since 1 − cos θ is of order n^(−2), each visit gives information of order n^(−4). In the other direction, averages of bounded functions of the record form a 14 × 14 matrix. Its smallest singular value is 6(1 − cos θ)/91 for Mₙ and 0 for any chain with 13 states or fewer.

## What the script checks

`python studies/fourteen-causes/check.py`, for n = 6, 12, 60 and 300:

- equilibrium, rank 14 and the three-phase mixture,
- the product of operations and its eigenvalue,
- the smallest singular value and a closed formula for the probability of B at both ends of an exponential time,
- the comparison process with ten states, and the moments of W.

The lower bound on states and the times in result 3 rest on the written proofs.

## Limits

- One constructed family, and exact equality of all probabilities in result 2.
- The smallest number of states lies between 2n + 8 and 4n + 2.
- The test in result 3 rules out 13 states or fewer, not 2n + 7.

## Prior work

- That positive realizations can need many more states than the rank is known: [Benvenuti and Farina](https://doi.org/10.1016/S0167-6911(98)00098-X), [Vidyasagar's survey](https://doi.org/10.1007/s00498-011-0066-7).
- The limits on eigenvalues of non-negative matrices go back to Dmitriev and Dynkin; see [Johnson and Paparella](https://arxiv.org/abs/1611.06970).
- [Lehéricy](https://arxiv.org/abs/1606.00622) estimates the number of hidden states from singular values.
- [rotation-states](../rotation-states/) gives the exact number of states for a related family.

# Could an equilibrium machine have made this record? A test for any number of hidden states

<!-- summary:start -->
**In short.** Some records look the same forwards and backwards but still cannot come from a machine in equilibrium. This study gives a sequence of finite tests. Passing every test is necessary and sufficient, even if the machine may have infinitely many hidden states. When the test fails, it also gives a lower limit on the energy that every finite machine must waste.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Setting

A record is a stationary random sequence of letters from a finite set, observed in continuous time and continuous in probability. An *equilibrium realisation* is a stationary Markov process that is statistically identical when run backwards, with a function that turns its present state into the letter shown. It may have infinitely many states. Dissipation is the entropy production rate with natural logarithms, and total variation is the largest difference in the probability of an event.

A record that changes under time reversal cannot come from equilibrium. The converse is false, so a finer test is needed.

## The test

Read the record at times 0, δ, …, Lδ. Choose whole numbers K ≥ 1 and d ≥ 2, and take the tree in which every vertex has d neighbours. Keep the vertices within distance R = 2KL of the two ends of one edge. The unknowns are the probabilities of all ways to put letters on these vertices, with two linear conditions:

1. exchanging the two ends of the edge leaves the probabilities unchanged;
2. around one end, all rotations and reflections of the tree leave them unchanged.

The letters read along a path, every 2K steps, form a window of L + 1 letters. The programme asks whether the observed window can arise in this way.

**Theorem 1.** An equilibrium realisation exists if and only if the record passes the programme for every window, K and d.

Each stage has an explicit error. Any window law that the programme allows is produced by a finite equilibrium machine up to total variation

    1 − (1 − 1/d)^(2KL−1) + 2L·q^(⌊(L+1)/2⌋/2)/K,

with q the number of letters. For a fixed window, d = K² + 1 makes this tend to zero as K grows. So a record without equilibrium realisation fails at some finite stage.

## A lower limit on waste

**Theorem 2.** If the record of a finite machine misses the programme for a window of total length T by total variation ρ, the machine dissipates at least 8ρ²/T.

So every record without an equilibrium realisation comes with a positive bound from some finite window. For example, two letters that differ after a time δ with probability x > 1/2 fail for large K and d, because in equilibrium two such readings can differ with probability at most 1/2.

## One certificate

Suppose that the probabilities of the record have the form of products of a symmetric matrix exponential exp(tH) and projections, in finitely many dimensions. Then an explicit compact set K contains the possible predictions of a hidden state. Membership alone does not guarantee realizability.

**Theorem 3.** There is no equilibrium realisation if and only if some symmetric matrix A and some polynomial vector field F, strongly monotone on a fixed ball around K, satisfy

    xᵀAx − tr A + F(x)·Hx > 0      for all x in K.

The coefficients can be taken rational. If at most n hidden states are allowed, an equilibrium machine exists exactly when n points of K with suitable weights can be held in place by springs of non-negative strength: at each point the pull of the springs equals the weight times Hx.

## Why it works

In equilibrium, a hidden path can be extended into a tree: let every branch run independently from the state at its root. This gives the two symmetry conditions. In the other direction, the neighbourhood of a vertex serves as a hidden state, and moving to a random neighbour is a reversible step. For the certificate, the velocities that balanced jumps between points can produce form a convex cone, and a field outside its closure is detected by a monotone vector field.

## What the script checks

`python studies/equilibrium-test/check.py`

- A tree programme solution for d = 4 whose readings two steps apart agree with probability 1/3. The equilibrium machine built from it gives 1/2, within the stated error.
- The spectral inequality behind the error term and the entropy inequality behind Theorem 2, on a fine grid.
- Theorem 2 on driven rings with 8 to 40 states: their two readings differ more often than equilibrium allows, and their dissipation is above the bound.
- The spring condition on random equilibrium machines: from the record's matrix H and the prediction points alone, a linear programme finds non-negative springs, and the rebuilt machine gives the same probabilities.

## Prior work

- [Aldous](https://www.stat.berkeley.edu/~aldous/Papers/me22.pdf) (1985, section 13) proves for discrete time that functions of reversible chains are the limits of invariant processes on trees.
- [Petkov](https://hexagonmath.org/2611.00658v1) uses monotone fields to exclude equilibrium realisations and symmetrisation to bound dissipation.
- [Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/1111) treats readings on a fixed time grid, for records known to come from a finite machine.
- [Bouchitté and co-workers](https://arxiv.org/abs/1810.12421) and [Cavalletti and Westdickenberg](https://arxiv.org/abs/1305.2692) study balanced spring networks and monotone maps without hidden states.

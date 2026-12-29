# The finer you read a two-letter record, the more hidden states it needs

<!-- summary:start -->
**In short.** In this family of records, 24 causes always explain the link between past and future, except for rotations by multiples of half a turn. Producing the record takes 8n hidden states when the built-in rotation is the fraction p/n of a turn, and infinitely many when it is irrational. Read only at regular intervals, finitely many are enough, but finer reading needs more.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![Hidden states needed for a record with a built-in rotation of p/n of a turn. It is 8n for each fraction in lowest terms, so nearby angles need very different numbers. The number of causes stays at 24.](figure.svg)

## Setting

A hidden Markov process runs in continuous time and is stationary. An observer sees only one of two letters, A or B, which is a fixed function of the current hidden state. A *model* of a record is any such process that gives exactly the same probabilities for all finite sets of observation times. When the record is read only at multiples of t, a model is a chain that moves one step per reading with fixed probabilities, and it must match reading sequences of every length. *Equilibrium* means detailed balance; nothing changes sign under time reversal.

The question is how large a model must be, and what limits it: the statistics themselves, the time resolution, or the wish to dissipate little.

## The record

Eight layers 0, …, 7 are arranged in a ring. Each carries a phase x on the circle. Even layers show A, odd layers show B. Moves go to neighbouring layers and keep the phase, except that the step from 7 to 0 adds a fixed angle θ (and the step back subtracts it). On layer 2 the phase can also be redrawn; the observer does not see that.

Let H be the symmetric operator with

- diagonal −(4, 4, 8, 8, 4, 4, 5, 5) on layers 0 to 7,
- weights 1, 2, 1, 2, 1, 1, 1, 1 on the edges 0–1, 1–2, …, 7–0,
- on layer 2, an added projection onto w(x) = 1 + cos(x)/2.

It has a positive top eigenfunction h with eigenvalue λ, and Q = h⁻¹(H − λ)h is the generator of an equilibrium process with stationary density proportional to h². The functions 1, cos x, sin x on each layer span a space V of dimension 24 that H preserves, so every probability of the record can be computed in 24 dimensions.

Assume that θ is not a multiple of half a turn.

## Results

1. Cutting the record at one time, 24 hidden causes are necessary and sufficient to explain all dependence between past and future, for every θ. See [rotation-memory](proofs/rotation-memory.md).

2. If θ is p/n of a turn (lowest terms), the smallest model has exactly 8n states. If θ is an irrational part of a turn, no finite model exists. Models that violate detailed balance are included. See [rotation-memory](proofs/rotation-memory.md).

3. For irrational θ/2π no model with countably many states is in equilibrium. Countable driven models exist, and their entropy production can be made as small as wanted but never zero. See [rotation-dissipation](proofs/rotation-dissipation.md).

4. Read only at multiples of t, the record has a finite equilibrium chain for every t > 0, although for irrational θ/2π no finite equilibrium process in continuous time gives even these readings. For θ = √2 − 1 turns the smallest discrete-time equilibrium chain has order t^(−1/3) states as t → 0. See [rotation-sampling](proofs/rotation-sampling.md), [bound](proofs/rotation-sampling-bound.md).

5. For θ = √2 − 1 turns, let C(t, s) be the infimum of the Shannon entropy of the stationary hidden state among finite or countable models read at interval t with entropy production at most s per unit time (for t = 0, continuous-time models with a finite mean jump rate). Models need not be in equilibrium. Then C(t, s) is of order log(1/(t + s)) as t + s → 0. See [rotation-entropy](proofs/rotation-entropy.md).

Result 4 has a version for every irrational angle α = θ/2π: the order is min{m ≥ 3 : ‖mα‖ ≤ t m²}, where ‖·‖ is the distance to the nearest integer. Models outside equilibrium are bounded less sharply for this record, with a possible logarithmic loss.

6. The logarithm is not a general price for allowing models outside equilibrium. A longer ring with twelve layers, in which the phase is redrawn four steps away from the layers used to single out one round, needs a number of states of the order in result 4 in all discrete-time models, in equilibrium or not. For √2 − 1 turns this is t^(−1/3). See [rotation-log-free](proofs/rotation-log-free.md).

Result 5 says that time resolution and dissipation act together. Either coarse reading or enough dissipation allows a small memory; making both small forces it to grow.

## Why it works

**Upper bound in 2.** For θ = 2πp/n, replace the circle by n equally spaced points. The averages of 1, cos and sin and of their products are unchanged for n ≥ 3, so nothing in V changes.

**Why 24 causes suffice in 1.** Products of two functions from V contain only frequencies up to 2. Three equally spaced phases per layer average these exactly. The three points need not be closed under the rotation, which is why a cut is cheap while running the process is not.

**Lower bound in 2.**

1. From the letters and waiting times alone one can form non-negative combinations of observations that single out layers 0, 1, 4 and 5. They use long stays in one letter, which favour the slowest layers, and pairs of rapid switches, which favour one layer over another.
2. Chaining them gives an operation "go once round the ring". On V it has the eigenvalues e^(±iθ) and spectral radius 1.
3. Any finite model must represent the same operation by a non-negative matrix with these eigenvalues and spectral radius 1. By Perron–Frobenius, every cycle in the corresponding block turns the phase by a whole number of turns. This is impossible for irrational θ/2π and needs at least n states for p/n.
4. Cutting the ring at eight different places gives eight such blocks. For any two, one of the two products is zero in the record and therefore in the model, so the blocks share no state. The total is at least 8n.

**No countable equilibrium in 3.** In equilibrium, V embeds isometrically into the functions on the hidden states. The loop then yields a probability distribution on hidden states whose image in the plane is invariant under an irrational rotation. A countable distribution can be invariant only if it sits at the origin, which contradicts its mean square of 1.

**Small dissipation in 3.** Label phases by (j, k) with x = 2πj/3 + kθ. The step 7 → 0 raises k by one. When the phase is redrawn, choose k with weight e^(−η|k|). For every η > 0 the record is exactly the same, and the entropy production is positive and at most Rη²/2, where R is the mean jump rate, bounded independently of η.

**Sampling in 4.** With m phases per layer, approximate the rotation by interpolation between neighbouring phases, then replace the action on V by the exact one. The correction keeps all entries non-negative once the interpolation error is small compared with t, that is ‖mα‖ ≤ c·t·m². The lower bound builds a nearly rotating probability matrix from the model and compares it with the possible eigenvalues of an m-state chain.

**Entropy in 5.** For the lower bound, replace forward and backward transition probabilities by their geometric mean. Non-negative combinations of observations have norms no larger in the model than in V, whatever the number of states. Errors from finite t and s therefore stay controlled, and the approximate rotation must spread a fixed share of the probability over many states.

## What the script checks

`python studies/rotation-states/check.py` (about 30 seconds):

- For 2/5, 3/8 and 1/7 of a turn: detailed balance of the 8n-state model, rank 24 by singular values, agreement of 400 random observation probabilities, and that the eight loop operations rotate correctly and are pairwise disjoint.
- For √2 − 1 turns: driven models with η = 1, 0.5, 0.25, cut off far out in k. Probabilities agree with the record to 10⁻¹¹ or better, entropy production is positive and below the bound, and the state entropy rises.
- For readings at interval t: the finite equilibrium model at t = 0.2, and the number of phases at which the construction first becomes non-negative:
  - At t = 1, m = 10 and m·t^(1/3) = 10.0.
  - At t = 0.3, m = 12 and m·t^(1/3) = 8.0.
  - At t = 0.1, m = 24 and m·t^(1/3) = 11.1.
  - At t = 0.03, m = 29 and m·t^(1/3) = 9.0.
  - At t = 0.01, m = 41 and m·t^(1/3) = 8.8.
  - At t = 0.003, m = 70 and m·t^(1/3) = 10.1.

- For the ring with twelve layers of result 6: one round built from readings at interval t differs from the exact rotation by 10.45 t at t = 0.01 and by 8.75 t at t = 0.0003. With a logarithmic loss the factor would grow as t falls.

The m listed above belong to our construction. They are upper bounds, not computed minima.

**Not checked by computation:** the lower bounds in 2, 4, 5 and 6 and the non-existence statements in 2 and 3. No finite calculation can settle them. They rest on the written proofs.

## Limits

- One constructed family of records.
- All statements require exactly equal probabilities.
- The constants in 4 and 5 are not determined.
- Entropy production is counted from the microscopic flows of the model.

## Prior work

- That statistical rank and the number of hidden states can differ is known; see [Vidyasagar's survey](https://doi.org/10.1007/s00498-011-0066-7). Rotations as an obstacle to finite classical models appear in [Fanizza, Lumbreras and Winter](https://doi.org/10.1007/s00220-023-04913-4).
- [Tripodo](https://hexagonmath.org/2612.06401v1) (preprint) has a quantum record whose cuts all need three causes while the classical state count grows as the 1/3 power of the record length. The exponent and the use of rational approximation are the same as in 4; the variable there is length, here the reading interval.
- [Petkov](https://hexagonmath.org/2611.00658v1) (preprint) separates the absence of an equilibrium model from a positive lower bound on dissipation.
- [Dobrynin and Stroujkova](https://arxiv.org/abs/2611.24898) (preprint) show time-symmetric two-letter records that force hidden dissipation in every finite model.
- [Aznagulov](https://arxiv.org/abs/2609.14623) (preprint) minimises dissipation over finite models and asks whether it can be positive in each and still tend to zero. Our record has no finite model, so it does **not** answer that question. A different record with finite models is treated in [hidden-dissipation](../hidden-dissipation/).

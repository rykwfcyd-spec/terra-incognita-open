# Every finite machine must dissipate, yet no smallest amount exists

<!-- summary:start -->
**In short.** A machine with hidden states must reproduce exactly a record that shows only A or B. For the record built here, every finite machine wastes some energy, yet adding states makes the waste as small as desired. So there is no most efficient machine. With a third letter the waste has a positive lower limit, which no finite machine reaches.

`self-checked` · `Lean` · `proof` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Entropy production against the number of states on logarithmic scales for two families of machines that give the same record. The second family falls much faster than the first.](figure.svg)

## Setting

A machine is a stationary continuous-time Markov chain with finitely many hidden states, each showing one letter. It *produces* a record if all probabilities of the letters at all times agree exactly. Its dissipation is the entropy production rate σ, the sum over pairs of states of (F − F′)·log(F/F′) with F and F′ the stationary flows in the two directions. Nothing changes sign under time reversal. Let V(m) be the infimum of σ over machines with at most m states that produce a given record.

[Aznagulov](https://arxiv.org/abs/2609.14623) showed that V(m) is reached for each fixed m, and separated three possibilities for growing m: some finite machine is best; none is and the infimum is positive; none is and the infimum is zero. For his renewal record he excluded the third and left the first two open. The present records are different ones, built so that the second and third occur.

## Results

Fix an irrational number α.

1. **Zero infimum.** There is a two-letter record that no finite equilibrium machine produces, so every finite machine producing it has σ > 0. Finite machines with arbitrarily small σ exist. See [vanishing-dissipation](proofs/vanishing-dissipation.md).
2. **How fast.** The number of states needed for σ ≤ s is of the same order as min{n ≥ 3 : ‖nα‖ ≤ √s·n²}, where ‖·‖ is the distance to the nearest integer. For α = √2 − 1 this gives V(m) of order m^(−6). With a price κ per state, the best number of states is of order κ^(−1/7). See [dissipation-scale](proofs/dissipation-scale.md).
3. **Positive infimum.** Adding a third letter gives, for each 0 < ρ < 1, a time-symmetric record whose infimum is 2ρ·artanh ρ > 0 and is reached by no finite machine. For α = √2 − 1 the excess is again of order m^(−6). See [positive-dissipation-floor](proofs/positive-dissipation-floor.md).

## Why it works

**An equilibrium machine is forced to rotate.** In equilibrium, inner products of functions on the hidden states equal observable probabilities. The rates to twelve side states must be non-negative, and together with these inner products this forces the hidden states of a centre to fall into exactly three types. One type carries a point in the plane that must turn by an irrational angle on each round. Finitely many states cannot do that.

**A driven machine can avoid it.** Out of equilibrium the prediction coordinates may leave the allowed corner by a small amount δ while all actual rates stay non-negative. This leaves room to place the rotation on n equally spaced phases, with δ = 8‖nα‖/n².

**Second order cost.** In the second construction the imbalance sits in a hidden quantity that never enters any reading. All flows that carry it have both directions of similar size, so the cost is of order δ², not δ.

**Lower bound.** Replace forward and backward transition weights by their geometric mean. For a machine with small σ this is close to an equilibrium description, with errors that do not depend on how fast its hidden states move. The three types and the rotation can then be recovered up to an error of order √σ, and a nearly rotating probability matrix on m states can only come so close to an irrational angle.

**Positive floor.** The third letter forces a cost on the edges into and out of it, by a direct inequality. The remaining edges carry the first record and are charged separately.

## What the script checks

`python studies/hidden-dissipation/check.py`

- The generators of both families for 29 and 70 phases: rates, stationarity, reversible support, and that the coordinates evolve as the record requires.
- All four machines give the same probabilities for random readings, also when the reading is reversed.
- The dissipation falls as n^(−3) in the first family and n^(−6) in the second.
- The three-letter machines give identical readings and have dissipation 2ρ·artanh ρ + σ/2.
- The boundary inequality on random chains, and the inequality that forces the three types on random points.

## What Lean checks

[lean](lean/) contains machine-checked proofs, over all finite machines, of

- result 1, for every irrational α;
- the order m^(−6) in result 2 for α = √2 − 1, and the bounds in terms of ‖nα‖/n² behind the general statement;
- result 3: the infimum 2ρ·artanh ρ, that no finite machine reaches it, and the order m^(−6) of the excess for α = √2 − 1.

Some steps differ from the written proofs; the [Lean notes](lean/README.md) list them.

**Not checked by Lean:** the restatement of result 2 as a number of states for general α, and the order κ^(−1/7). These are proved on paper only.

## Prior work

- [Aznagulov](https://arxiv.org/abs/2609.14623) (preprint) poses the distinction used here and proves that the minimum is reached at each fixed number of states.
- An [anonymous preprint](https://zenodo.org/records/23721621) of October 2026 shows an infimum that no finite model reaches when only the entry rate, the mean dwell time and the initial dwell density are prescribed. Nonattainment as such is therefore not new. Here the complete record is prescribed.
- [Dobrynin and Stroujkova](https://arxiv.org/abs/2611.24898) and [Petkov](https://hexagonmath.org/2611.00658v1) (preprints) show time-symmetric records that need hidden dissipation.
- [Fathi](https://zenodo.org/records/25439141) (preprint, December 2026) studies the same minimisation in discrete time.
- The value of the boundary cost in result 3 agrees with known formulas; see the [note](proofs/positive-dissipation-floor.md).

## Limits

- The records are constructed for the purpose.
- Exact equality of all probabilities is required.
- The renewal record of Aznagulov's paper is treated in [another study](../no-cheapest-machine/): its infimum is positive and no finite machine reaches it.

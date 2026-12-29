# When does a best finite machine exist? An exact test for hidden clocks

<!-- summary:start -->
**In short.** To produce a random waiting time, a hidden machine may have to waste energy, and sometimes more hidden states always help a little more. For waiting times with two decay rates, this study gives a formula that tells whether three states are already the best possible. With more decay rates it shows what every best machine must look like.

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![Map of waiting times by net flow r and total traffic tau. Above a rising curve the three-state machine is the best of all. Below it every finite machine can be beaten.](figure.svg)

## Setting

A machine is a stationary, irreducible Markov chain in continuous time with finitely many hidden states, each showing letter A or B. No state changes its name under time reversal. Its dissipation is the entropy production rate: the sum over pairs of states of (F − F′)·log(F/F′), with F and F′ the stationary flows in the two directions and natural logarithms. In every record here the stays in A and B are independent and alternate, and A is exponential. Costs are per visit to B, and the mean stay in B is the unit of time. Machines must reproduce the whole record exactly; the number of states and the rates are free.

## Two decay rates

If both decay rates have positive weight, a balanced machine costs nothing. Otherwise the law of B can be written with two numbers 0 < r < 1 and τ > r:

    E exp(−pT) = ((1−r²)p + M) / (p² + 2(1+τ)p + M),      M = 1 + 2τ + r².

A machine with one A state and two B states produces it. Here r is the net flow between the two B states per visit and τ the total traffic between them. Its cost is E₀ = 4r·artanh r + 2r·artanh(r/τ). Put θ = r/(τ−r) and

    γ = (2·artanh r + artanh(r/τ) − θ)/r,
    F(r, τ) = 1 − (1+r)²θ²/r − ((1−r²)γ/2)².

**Theorem 1.** If F ≥ 0, the three-state machine is the best of all finite machines. If F < 0, a machine with three B states is cheaper, and no finite machine is best.

For each r the sign changes once, so the best machine is finite exactly from some τ on. For r = 3/5 this threshold lies between 2.3226914 and 2.3226915.

- The result is the same if hidden states may use only the two visible decay rates. Unseen rates can lower the cost, but they do not decide whether a best finite machine exists.
- The record P_q of [the previous study](../no-cheapest-machine/) is the case τ = 1, always below the threshold.
- For r = 3/5 and τ = 20 the best cost is 1.699564 per visit. Such a record looks the same in both time directions, must dissipate, and has a best machine with three states.

## Just below the threshold

Let ε be the distance below the threshold, scaled so that it is proportional to −F. Then

    saving over the three-state machine = C·ε³ + smaller terms,

and exactly half of this if only the visible decay rates are allowed. For r = 3/5, C = 0.0071233. The factor two comes from two groups of extra states: one helps forwards in time, the other backwards. If a fixed number of B states is available, the two groups should be as equal in size as possible, and an explicit recursion gives the best positions. With n states in one group, the remaining gap falls like 1/n².

## More decay rates

Write the survival function of B, the probability that a visit lasts longer than t, as a sum of exponentials. Suppose that a best finite machine exists and that the record forces dissipation. Then:

1. All rates are real, and the fastest one has a negative coefficient. No rate cancels between parts of the machine.
2. Exactly as many B states as decay rates are enough.
3. Read the rates from slow to fast. Each negative one forms a pair with the last unused positive one before it, as in a stack. Each pair is a two-state part that passes Theorem 1. The remaining positive rates are single balanced states. So there is only one candidate.

If the coefficients read plus, minus, plus, there is no best finite machine, even if the third rate has an arbitrarily small weight.

Passing all these conditions is not enough. Two pairs can each be best alone, while no finite machine is best for their mixture, in any proportion. This happens for the pair with rates 1 and 8, whose integrated survival function is proportional to exp(−t) − exp(−8t)/256, combined with a copy that runs 9 or 20 times as fast.

**One pair and one slower rate.** Add a single balanced state with rate c below both rates of the pair. There is exactly one threshold c†. Above it no finite machine is best. Below it, no three-state B part close to the candidate is cheaper. The [four-state construction](proofs/slow-state.md) improves on that candidate even on part of this locally stable side. In the example with rates 43/40 and 29/5, and coefficients in the ratio 1 : −1/64 in the integrated survival function, c† lies between 0.759 and 0.760.

## Why it works

For F ≥ 0, give each hidden state the coordinate x = the mean of an exponentially weighted remaining time, with the weight exp((1−r)t). Two functions of x then bound the cost of every machine from below, and the bound is met by the three-state machine. A key concavity step reduces to two polynomials whose integer coefficients all have one sign. For F < 0, a new state with a little weight, at a suitable place between the two old ones, saves energy. The conditions for more rates come from exchanging decay rates between two parts of the machine, which leaves the record unchanged and must not save energy.

## What the script checks

`python studies/when-finite-is-enough/check.py`

- The two integer polynomials and the threshold for r = 3/5, in exact arithmetic.
- An optimisation that does not use the criterion: all machines with the two visible rates and exit rates on a grid of 33 values, solved as a linear programme. It finds savings at τ = 1.8 (r = 3/5) and τ = 1.6 (r = 3/10), and none above 10⁻⁶ at τ = 2.6 and 2.2.
- Machines just below the threshold, rebuilt from their rates with 70 or more digits; their savings agree with the cubic law.
- The exchange of rates in exact fractions, for the examples with three and four rates.

## Prior work

- [Aznagulov](https://arxiv.org/abs/2609.14623) asked when a best finite machine exists and proved that one exists for each fixed number of states. [Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/7582) asked the two questions for records with two decay rates.
- [He, Zhang and Vera](https://www.engineering.uwaterloo.ca/~q7he/Z_PDF_PS_Published/2010_PHD_JAP_Mark_Peter_Hanqin_Qiming.pdf) study how many states a phase-type law needs without regard to energy.

No match was found for the criterion, the pairing rule or the cubic law.

# What extra hidden states are worth close to equilibrium

<!-- summary:start -->
**In short.** Take a hidden clock that needs only a little energy. This study computes exactly how much energy extra hidden states can save, to the first order at which they save anything. Machines that come close to the best possible must all behave alike inside: the hidden exit rate follows one particular random process.

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Setting

A machine is a stationary, irreducible Markov chain in continuous time with finitely many hidden states, each showing letter A or B. No state changes its name under time reversal. Its dissipation is the entropy production rate: the sum over pairs of states of (F − F′)·log(F/F′), with F and F′ the stationary flows in the two directions and natural logarithms. In every record here the stays in A and B are independent and alternate, and A is exponential. Costs are per visit to B, and the mean stay in B is the unit of time. Machines must reproduce the whole record exactly; the number of states and the rates are free.

The law of B has two decay rates and is described by r and τ:

    E exp(−pT) = ((1−r²)p + M) / (p² + 2(1+τ)p + M),      M = 1 + 2τ + r².

One A state and two B states produce it, with a net flow r and total traffic τ between the B states, at the cost E₀ = 4r·artanh r + 2r·artanh(r/τ). For r = 0 the machine is in equilibrium. Here r is small and τ is fixed. V is the infimum over all finite machines for the same record.

## The threshold

For every fixed τ and all sufficiently small r:

- if τ > 3/2, the three-state machine is the best of all finite machines;
- if τ ≤ 3/2, no finite machine is best.

## The saving

For τ < 3/2, with s = √(1+2τ),

    E₀ − V = C(τ)·r⁴ + o(r⁴),      C(τ) = s⁶(2−s)² / (6τ³(2s−1)²).

The leading part of the cost, of order r², cannot be reduced by any number of states. The saving is the same to this order if hidden states may use only the decay rates visible in the record. For τ = 7/18 the constant is 2.547561; a machine with 362 B states at r = 1/500 already saves 2.5475 in the same units.

## What a near-best machine looks like inside

Let τ < 3/2. Let xᵢ be the rate at which hidden state i leaves B, and read u = (1 − xᵢ)/r during a visit. Take any machines whose cost is within o(r⁴) of V. Their number of states and wiring are free. As r → 0:

- The stationary distribution of u tends to one symmetric Beta distribution. With c = 1/(2−s) and q(u) = c − (c−1)u², its density is proportional to q(u)^(1/(2(c−1)) − 1) on the interval where q is positive.
- Over time, u moves like a stationary Jacobi diffusion with generator −2τu·φ′ + 2τq(u)·φ″, until an independent exponential exit time.
- Rare short spikes of u are not excluded. A machine with the same record and nearly the same cost can have them, so the largest value of u during a visit is not determined.

The number of different exit rates must therefore grow without limit.

## The price of few states

Again let τ < 3/2. With n B states, let Dₙr⁴ be the leading gap to V. Then n²Dₙ tends to an explicit constant. The best positions of the states are denser where the net flow is larger, with a density proportional to the cube root of that flow. For τ = 1 the visit time concentrates near the ends of the interval, while the best positions thin out there.

## Why it works

To fourth order, the cost of any machine is at least a quadratic expression in one unknown distribution on a line. A one-parameter family of test functions gives the lower bound, and the best parameter solves a quadratic equation. Machines whose states lie on a line, with adjacent states linked, reach the same value. The conditions for equality fix the distribution first, and then the mean and the variance of small steps, which are the two ingredients of a diffusion.

## What the script checks

`python studies/near-equilibrium-savings/check.py`

- The fourth-order coefficients on both sides of τ = 3/2, from truncated series in exact fractions.
- Machines with 7, 26, 97 and 362 B states at r = 1/500, rebuilt from their balance equations.
- The formula for a fixed number of states on an unsymmetric example, and the 1/n² law up to n = 1024.
- The drift of the first three powers of u for growing machines, and the machine with spikes.

## Prior work

- [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/7388) gave the leading r² term for τ = 1. [Aznagulov](https://arxiv.org/abs/2609.14623) posed the question of attainment.
- The Beta distributions here belong to the [integrated Pearson family](https://arxiv.org/abs/1007.3662), and the process is one of the [Pearson diffusions](https://doi.org/10.1111/j.1467-9469.2007.00592.x). Cube-root densities are known from [optimal quantisation](https://www.numdam.org/article/PS_2008__12__127_0.pdf).

No match was found for their appearance as a consequence of least dissipation.

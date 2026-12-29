# Nearly balanced links do not mean nearly no waste

<!-- summary:start -->
**In short.** Inside a hidden machine, every single link may carry almost equal traffic in both directions. The machine can still waste as much energy as before: the waste moves into the number of internal steps. If the speed of the machine is limited as well, the least waste rises, and this study gives the rate at which it rises.

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![Machines with the same record in which two links are split into 4 to 64 parts. The bias of each link falls and the number of internal steps rises. The dissipation hardly changes.](figure.svg)

## Setting

A machine is a stationary, irreducible Markov chain in continuous time with finitely many hidden states, each showing letter A or B. No state changes its name under time reversal. Its dissipation is the entropy production rate: the sum over pairs of states of (F − F′)·log(F/F′), with F and F′ the stationary flows in the two directions and natural logarithms. In every record here the stays in A and B are independent and alternate, and A is exponential. Costs are per visit to B, and the mean stay in B is the unit of time. Machines must reproduce the whole record exactly; the number of states and the rates are free.

For each pair of linked states inside B compare the stationary flows in the two directions. The *bias* of the link is the absolute logarithm of their ratio. Let δ be a cap on the bias of every link inside B. With δ = 0 the inside of B would be in detailed balance.

## A cap on bias costs nothing

**Theorem 1.** For every δ > 0, the least dissipation of a record is the same with the cap as without it.

The energy does not disappear; it shows up as traffic. Let V₀ be the least dissipation inside B. If B is a mixture of exponentials, no internal steps are needed. In all other cases V₀ > 0, and the least mean number of internal steps per visit is asymptotic to

    2V₀/δ²      as δ → 0.

So finding every link almost balanced says nothing by itself about the waste. The number of steps must be counted too. The internal waste can also be bounded from the record alone: a combination of five Laplace averages shows V₀ > 0.00388 in an example whose variance is so large (298/175 of the squared mean) that mean and variance alone would allow cost zero.

## A cap on bias and speed costs a definite amount

Now let the total exit rate of each B state be at most R as well, and put H = Rδ². Take the [clocks with two decay rates](../when-finite-is-enough/) given by r and τ, with τ ≥ 20 and τ − 1 ≥ 5/r + 5r/√(1−r²), for which a three-state machine is best and costs E₀.

**Theorem 2.** As δ → 0, the least cost tends to E₀ exactly when H → ∞. The excess over E₀ is then of order 1/H.

A bounded H is enough to produce the record at all. It is not enough to produce it at nearly the least cost. If hidden states may use only the two visible decay rates, H times the excess tends to an explicit integral, 0.00215536 for r = 3/5 and τ = 20.

## Unseen decay rates help

Without caps, the three-state machine is best for these clocks, and decay rates that cancel in the record bring no gain. With both caps they do. For r = 3/5 and τ = 14703/700, H times the excess is

    below 0.00180  in the limit, with unseen decay rates,
    above 0.00199  in the limit, without them.

## Why it works

A link with a large bias can be replaced by a chain of many small steps. A small amount of time is spent at each new state, and a balanced back-and-forth flow is added so that the record stays exactly the same. The total dissipation changes as little as desired. For the lower bound, dissipation per link is at most half the traffic times δ². With limited speed, each step takes time, and that time must be taken from the states where the best machine spends it.

## What the script checks

`python studies/nearly-balanced-links/check.py`

- Subdivided machines with up to 64 parts per link, in exact fractions: the record, positivity and the bias.
- Machines with limited bias and speed, with up to 256 steps, and the integral for the limit.
- The two bounds 0.00180 and 0.00199, in exact fractions.

## Prior work

- [Altaner and Vollmer](https://arxiv.org/abs/1112.4745) remove intermediate states while keeping cycle forces.
- [Shiraishi, Funo and Saito](https://arxiv.org/abs/1802.06554) and [later work](https://arxiv.org/abs/2110.13050) relate dissipation to the number of transitions.

No match was found for these limits with the complete record held fixed.

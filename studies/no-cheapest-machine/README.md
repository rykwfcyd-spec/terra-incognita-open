# A two-letter record with a positive energy cost that no finite machine can reach

<!-- summary:start -->
**In short.** A known two-letter record looks the same forwards and backwards, yet every hidden machine that produces it must waste a minimum of energy. Is there a best machine? No. For each finite machine there is another one that produces exactly the same record and wastes less, although the waste never falls below a positive limit.

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Setting

A machine is a stationary, irreducible Markov chain in continuous time with finitely many hidden states, each showing letter A or B. No state changes its name under time reversal. Its dissipation is the entropy production rate: the sum over pairs of states of (F − F′)·log(F/F′), with F and F′ the stationary flows in the two directions and natural logarithms. In every record here the stays in A and B are independent and alternate, and A is exponential. Costs are per visit to B, and the mean stay in B is the unit of time. Machines must reproduce the whole record exactly; the number of states and the rates are free. The restriction to finitely many states applies to each machine, with no common limit.

[Aznagulov](https://arxiv.org/abs/2609.14623) introduced the record P_q, 0 < q < 1, in which B has two decay rates. He showed that every machine for it dissipates at least a positive amount. He left open whether some finite machine is best.

## Results

**Theorem 1.** For every q between 0 and 1 and every finite machine that produces P_q, another finite machine produces exactly the same record with strictly less dissipation.

So the infimum V is positive and no finite machine reaches it. By Aznagulov's theorem the minimum for each fixed number of states is reached. It is therefore always above V, and any sequence of machines whose cost approaches V has a growing number of states. If each state has a price and the price tends to zero, the best number of states tends to infinity.

**Theorem 2.** A hidden state may have a remaining-time law with decay rates that cancel in the record. For q = 1/20, forbidding this has a strict cost, per unit time:

    V  <  2.72684  <  2.72732  <  least cost with only the two visible rates.

The first inequality is a machine with 97 states and a third decay rate that never appears in the record. Within the restricted class, too, no finite machine is best, for every q.

With the [bound from an exponential average](../early-exit-bound/), 2.62623 < V < 2.72684 at q = 1/20.

## Why no machine is best

Suppose a finite machine is best.

1. Any finite set of nearby hidden states can be added to it with small positive flows, keeping the record exact. So the cost must be stationary in all these directions, which gives an inequality for every pair of states, with equality on the links in use.
2. Equality spreads. If state i has equality with j and with k, then j and k have equality too. It follows that all internal flow ratios come from one function on the states.
3. Comparing the machine with its time reversal leaves two possibilities for each internal component: all flows are balanced, or the component is equivalent to two states. States that cannot leave B directly need a separate argument and do not change this list.
4. Mixtures of such components cost at least as much as the simple three-state machine for P_q.
5. Splitting off a small third state from B gives a four-state machine that is cheaper than the three-state one, for every q. This contradicts the assumption.

Steps 1 to 3 hold for any finite phase-type law of B. A record with a different law can have a best finite machine; [another study](../when-finite-is-enough/) finds out which do.

## What the script checks

`python studies/no-cheapest-machine/check.py`

- The 97-state machine in exact fractions: balance, the decay equations that give the exact record, and the cost.
- The lower bound for two decay rates on 152 intervals, in exact fractions.
- The four-state machine and its saving for q = 1/20, 1/2 and 9/10.
- The matrix identities used for states without a direct exit, on a chain with exits only at its ends.

## Prior work

- [Aznagulov](https://arxiv.org/abs/2609.14623) posed the question and proved that the minimum is reached for a fixed number of states.
- An [anonymous preprint](https://zenodo.org/records/23721621) of October 2026 found the best three-state machine and, for every q, a cheaper four-state machine for the same record. It leaves the minimum over all machines open. Step 5 above uses a four-state machine of this kind; steps 1 to 4 carry the conclusion to every finite machine.
- [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/7388) and [Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/7582) gave lower bounds and the reduction of A to one state.
- [Every finite machine must dissipate, yet no smallest amount exists](../hidden-dissipation/) builds other records, where the infimum is zero, or positive with three letters.

No match was found for an answer to the question about P_q.

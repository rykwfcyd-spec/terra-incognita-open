# What do all equilibrium machines behind one record share?

<!-- summary:start -->
**In short.** Many hidden machines in equilibrium can produce the same record. We describe all of them at once through the predictions carried by their hidden states, including machines that move continuously. The description tells when a whole hidden chain must be present. Two colors never force a connected three-state chain with unequal red rates, and they can force one with four states.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Offline calculation](check.py)

A record shows letters over time. The machine that makes it is hidden. Suppose we know the full probability law of the record and we know that the machine is in equilibrium. It may have any number of states, move by jumps or move continuously. **Which facts about the inside are the same in every such machine?**

## One description of every machine

Give each hidden state its list of predictions: the probability of every possible future string, starting from that state. A machine in equilibrium then gives a probability law on lists of predictions. The [theorem](PROOF.md#1-setting-and-results) says exactly which laws occur. A law occurs if and only if, for arbitrarily short waits, two lists can be drawn from it so that

- exchanging the two lists does not change their joint law, and
- the average of the second list, given the first, is the prediction already contained in the first.

This covers finite machines, diffusions and machines with infinitely many jumps in a finite time. It also covers records that need infinitely many independent predictions.

When finitely many predictions determine the rest, the condition becomes concrete. The second moments of the list are fixed by the record. One further inequality must hold for every **monotone** vector field, a field whose change never points against the displacement. These two conditions are complete.

## Proving that a fact is shared

The possible laws form a compact convex set. For an average over the hidden list, its largest value over all machines equals the best bound provable from a quadratic form and one monotone field. The two ends can be computed by a sequence of semidefinite programs. If they meet, every equilibrium machine has that value.

A bound of this type survives small errors. For a machine fitting a fixed grid of readings with small error and small dissipation, the bound changes by at most a constant times the fourth root of the total error, however many states it has.

## When a whole chain is forced

Let r be the number of independent predictions. Some r-state chain sits inside every equilibrium machine, as a grouping of its states that predicts its own future, **if and only if** only one law of predictions is possible and it has exactly r points.

Seven sites on a line show that this goes further than the test used for the [pentagon](../finite-motion/README.md). Sites 1, 3, 5, 7 show the letters a, b, c, d. The other three sites all show one further letter, "room". Every step has rate one. The middle room can never be singled out from its future alone, because everything it can do next is shared with a neighbor. The past and the future together single it out: the record never crosses the room from a to c, from a to d or from b to d. Those zeros leave three kinds of room, and the seven-site chain is inside every equilibrium machine.

## Three states are never forced

Take a lamp with two red states and one blue state, in equilibrium and connected, with different rates from the two red states into blue. **Some other equilibrium machine always gives the same colors and does not contain the three-state machine.** Two colors can force a chain with four states, by the [two-vertex case](../finite-motion/PROOF.md#theorem-and-construction) of the pentagon construction.

The [lamp of the foundations study](../foundations/README.md) has red rates 2 and 4 into blue. A machine with red rates 1, 3 and 5 gives the same color law. So does a machine whose hidden rate moves continuously between 1 and 5 while the lamp is red. The variance of the rate is one in all three, as the theorem requires.

## Why the monotone inequality is needed

One record uses three hidden room states and two visible sites. Turning the room coordinates one way gives a second equilibrium machine with the same record, with room rates 104/49, 10/49 and 33/49. Turning them the other way keeps every prediction nonnegative and keeps every second moment. One rate would be −6/49, so no equilibrium machine corresponds to it. The monotone inequality is what separates the two.

## Limits

The results need equilibrium in the sense that reversing time leaves each hidden state in place. The concrete form with monotone fields needs finitely many independent predictions. The semidefinite programs converge to the exact range, and no bound on the number of steps is given. A finite procedure deciding from rational data whether exactly one law is possible is an open problem here.

## Prior work

[Heller](https://doi.org/10.1214/aoms/1177700000) described finite hidden realizations through cones of predictions. [Cavalletti and Westdickenberg](https://arxiv.org/abs/1305.2692) represented the functionals that are nonnegative on monotone maps, which gives the separation step here for one convex block. [Petkov](https://hexagonmath.org/pdf/2611.00658v1#page=3), [Chen](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md) and [Aznagulov](https://arxiv.org/abs/2609.14623) study when one equilibrium machine exists and what it costs. The question here concerns all of them together. The [proof](PROOF.md#8-relation-to-prior-work) gives the comparison.

## What the script checks

`python -B check.py` uses exact fractions and the standard library. It replaces 64 three-state lamps by four-state machines and verifies equality of the complete laws. It checks the drift and moments of the continuously moving copy, the three kinds of room on the line, and both turns of the room.

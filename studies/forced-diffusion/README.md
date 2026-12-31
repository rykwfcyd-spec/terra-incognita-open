# Can two colors force a hidden Brownian motion?

<!-- summary:start -->
**In short.** A lamp shows only red or blue. For one pattern of probabilities, every machine in equilibrium must have a hidden angle that moves like Brownian motion on a circle during certain stretches of constant color. Outside equilibrium, a machine that only jumps among finitely many states gives exactly the same probabilities at all times.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Hidden mechanisms · Part 3 of 6](../../series/hidden-mechanisms/README.md) · [全6編の案内](../../series/hidden-mechanisms/README.ja.md)

[Mathematical proof](PROOF.md) · [Offline calculation](check.py)

Imagine a lamp wired to a hidden machine. The lamp shows only red or blue. Could the machine stand still between jumps, with a finite exit rate from each state?

**For the color probabilities below, the answer depends on equilibrium.** In every equilibrium model there are four regions in which a hidden angle follows Brownian motion on a circle, conditional on starting there and keeping the same color. Jumps alone at finite rates cannot do this, even with uncountably many states. Outside equilibrium, a finite Markov chain with jumps in both directions on every edge gives exactly the same color probabilities at all times.

## What information suffices?

Pick **any one positive sampling interval**. Give the exact probability of every string of **91 consecutive colors** at that interval. Agreement with this one joint distribution suffices for the equilibrium conclusion. Watching the lamp 91 times gives just one outcome.

A candidate is a stationary, time-homogeneous, continuous-time Markov process on a standard Borel space. The color is a fixed function of the current state. All models use the same physical clock. If the interval were unknown, speeding up all the dynamics and shortening the interval by the same factor would leave the distribution of the readings unchanged.

At **equilibrium**, the hidden states at any two times have the same joint distribution in either order. Time reversal reverses the order without transforming the states themselves. We assume a strongly continuous self-adjoint Markov semigroup on the square-integrable functions of the stationary state. On the finite prediction span, [agreement between readings](PROOF.md#4-why-one-grid-of-91-times-is-sufficient) follows from the sampled law and symmetry alone, without invoking strong continuity on the full space. For a finite chain, this means equal stationary flows in both directions on each edge. Merely allowing both directions leaves those flows free to differ.

Read one color string backwards from a central time and another forwards from it. Put their joint probability in a matrix, with one row per backward string and one column per forward string. This matrix has **rank 46**. At equilibrium its entries are inner products of the probabilities of the two strings given the present hidden state.

The two color indicators already give two linearly independent predictions. Each extra step increases the dimension until all 46 directions are available, so at most 44 steps per side suffice. Now allow the starting times of the two strings to be separated by zero, one or two steps. The longest block uses $44+2+44+1=91$ times, counting the first reading. The extra probabilities show that advancing a prediction by one sampling step keeps it in the same space. Self-adjointness and continuity then fix the evolution of those predictions between readings. This [length bound](PROOF.md#4-why-one-grid-of-91-times-is-sufficient) does not establish the shortest possible window.

## The lamp

Put a circle at each corner of a square. A particle diffuses around its circle and can jump to either neighboring corner. A jump between corners carries the angle along. On one edge the angle changes by √2 − 1 turns, with the sign reversed on the return trip. At one corner the particle can also visit any of three dead ends, called leaves. The rates to the leaves depend on the angle. Each leaf is a single state. A return to the corner draws a fresh angle with density proportional to the corresponding outward rate.

Each of these seven locations also has a private waiting room. Entering the room freezes any angle until return. The four corners alternate colors, the leaves have the color opposite their parent, and every room has the color opposite its host. The lamp hides the location, the angle and the distinction between a room and its host.

Every room has the same return rate. What differs is how long the particle spends at the host after leaving its room. At a host with exit rate $d$, the stay has density $de^{-dt}$. The next jump goes straight back to that room with probability $1/2$, independently of the duration. The joint density for a stay of length $t$ and a return to the room is therefore $(d/2)e^{-dt}$. For a fixed $t$, this expression peaks at $d=1/t$. This lets us separate the hosts in the calculation.

Next take short-time limits to isolate the angular shift of each jump. Composing the four shifts takes one lap around the square. Repeating that calculation tests the leaf rates in a dense set of orientations. A physical lap would also include time spent diffusing. The [proof](PROOF.md#2-a-reference-process-and-its-finite-linear-representation) specifies all rates and the initial stationary distribution.

This also explains the rank. On each of the eight circles, including the waiting rooms, we use five functions. They are the constant and the sine and cosine at each of the first two frequencies. The six remaining locations are single points, so each needs only the constant. These functions suffice to calculate every color probability, and [the strings span all of them](PROOF.md#3-what-the-words-span). Thus the dimension is $8\cdot5+6=46$.

## Why diffusion follows

The rates to two leaves are proportional to $1-\cos x$ and $(1-\cos x)^2$. In the reference process the waves in these rates are $Z=e^{\mathrm i x}$ and $W=e^{2\mathrm i x}$. In another equilibrium model the probability calculation supplies two functions $Z,W$, each with mean squared magnitude 1 within a corner. We still have to show they describe one angle. Testing the first rate in all orientations gives $|Z|\le 1$, so $|Z|=1$ almost surely. Testing the second rate where the first vanishes then forces $W$ to be **the square of $Z$**.

Why is this [pointwise relation](PROOF.md#53-the-pointwise-relation) necessary? Two independent pointers, each jumping among the four compass directions, can have the same mean squares and decay rates. But when the first points right and the second left, the expression for the second leaf would be negative.

The proof also gives a [formula for the angle](PROOF.md#54-evaluating-the-angle-from-conditional-predictions). Take 46 selected color strings starting at the present. Given their probabilities conditional on the hidden state, linear combinations tell us which of the four regions, if any, contains that state and give the sine and cosine of the angle there. The coefficients work in every matching equilibrium model, up to stationary null sets. The observed distribution averages over hidden states.

Start in one of the four regions and condition on no change of color during an interval. The second harmonic decays **four times** as fast as the fundamental. At this ratio the term linear in time in the fourth moment of the displacement on the unit circle vanishes, while the second moment still grows linearly. Iterating short steps then determines every Fourier mode and hence the circular heat kernel.

Start at the corner with the leaves and take the twisted edge first. In this order the diffusion coefficients are **2/3, 4, 16 and 64**. With coefficient $a$, a step of duration $t$ adds a centered normal angle in radians of variance $2at$, reduced modulo a turn. These conditional joint laws hold for each fixed list of times, even given the initial hidden state, up to stationary null sets. [A continuous version exists](PROOF.md#63-what-is-continuous) under the stationary law conditioned on starting in that region and keeping the same color.

No change of color means agreement on a countable dense set including both endpoints. Matching only the sampled colors can miss a switch and a return. A constant-color spell can also occur in a waiting room. Even if we know the starting region, its stationary angle is uniform. A deterministic guess based on a finite color string can take only finitely many values, so its chance of being exactly right is zero.

With only jumps and a finite exit rate at each state, the machine could stay put for the whole interval with positive probability. Under the heat kernel the probability of ending at the exact starting angle is zero. [Section 7](PROOF.md#7-jump-obstructions-and-a-boundary-example) also rules out a pure jump representation of the energy with an infinite jump measure if three test functions obey their pointwise identities at both ends of almost every jump. For a [regular symmetric Dirichlet form](PROOF.md#when-the-endpoint-condition-is-automatic) this condition holds automatically.

Yet [equilibrium jump models on circles](PROOF.md#a-jump-model-at-every-smaller-ratio) can have the same rank and exactly the same probability of no color change for every duration. Let $b$ be the ratio of second to first harmonic decay rates. As $b$ rises to the diffusion value 4, the [largest error in the probability of a single color string](PROOF.md#how-close-can-all-individual-words-be) is of order $4-b$, even when the length and all observation times are free to vary. At each fixed positive spacing the total variation distance for the 91 readings has the same order.

Even a [finite equilibrium chain](PROOF.md#what-a-finite-equilibrium-chain-can-approximate) can approximate the whole color path on a fixed time interval, including all switch times. Replace each circle by $n\ge5$ equally spaced points. The resulting $8n+6$ states give total variation error $O(n^{-2})$ as $n$ increases. The mean rate of hidden jumps grows quadratically while the rate of color changes stays fixed. No finite equilibrium chain matches the full 91-time distribution exactly. **Exact equality matters.**

## What changes without equilibrium?

Rank 46 already requires at least 46 states in a finite Markov chain matching the 91-time distribution, regardless of equilibrium. For a chain with reciprocal edges matching **all times**, the [conditional predictions given the hidden state](PROOF.md#why-a-finite-chain-needs-extra-functions) must span more than 46 dimensions. Both the past and the future must contain directions that the other side cannot detect.

How much room do these extra directions need? By isolating paths that go around the square in only one direction, we get a [lower bound of **56 states**](PROOF-2.md#appendix-b-why-reciprocal-finite-chains-need-at-least-56-states) for reciprocal chains matching all times. This stronger bound uses gaps outside the sampling grid.

[When one-way edges are allowed](PROOF-2.md#appendix-c-what-one-way-edges-allow), a finite chain can match all times with exactly 46 linearly independent predictions of the future given the hidden state. It mixes two locations of the same color in a single prediction. Its entropy production rate is infinite because at least one positive stationary flow has no reverse. The 46 here counts prediction directions, leaving the state count unspecified.

In the explicit finite chain each corner and its waiting room carry two polygons of 128 vertices each and a flag with two values. Every vertex pair is allowed, so one coordinate can change while the other stays fixed. Extra functions supported on locations of the same color cancel from every observable probability. Adding the leaves and their rooms, the [construction](PROOF.md#8-a-finite-realization-without-equilibrium) uses $8\cdot 2\cdot 128^2+6$ or **262150 states**. This is an upper bound.

For a concrete effect of the flag, start at the corner opposite the one with the leaves. In the reference process the probability of keeping the same color throughout an interval of length $t$ is $y=e^{-64t}$. In the finite chain, fix the starting pair of polygon vertices. One value of the flag raises this probability by $(4/59)y(1-y)$ and the other lowers it by $(8/29)y(1-y)$. [The cancellation in the proof](PROOF.md#11-normalizing-the-finite-chain-and-comparing-laws) uses the stationary average over locations of the same color.

The finite chain's stationary entropy production rate is positive and finite. One [four-state cycle](PROOF.md#11-normalizing-the-finite-chain-and-comparing-laws) shows the imbalance directly. The product of the forward rates divided by the product of the reverse rates is **6887/7475**. Detailed balance would give 1.

The cancellation depends on which locations share a color. If the lamp also reports [which corner, leaf or waiting room is occupied](PROOF.md#if-the-location-is-also-reported), no finite stationary chain can match that finer law at all times, even with one-way edges. The angle is still hidden in this comparison.

How close to equilibrium can a finite chain get? [A separate family](PROOF-2.md#appendix-a-how-little-dissipation-suffices-for-exact-agreement) matches **every color probability exactly** while its entropy production rate tends to zero. The state count and the mean jump rate both grow. At zero entropy production the chain would be in equilibrium and exact agreement would be impossible. Thus even a small positive allowance for entropy production changes the answer when both size and activity are unrestricted.

Fix the sampling interval. If both the total variation error in the 91-time distribution and the entropy production rate tend to zero, [two quantities must grow without bound](PROOF.md#why-the-mean-jump-rate-must-grow). Every sequence of finite chains needs both more states and more hidden jumps per unit time on average. Letting just one of them grow cannot suffice. The rate of visible color changes can stay bounded.

The equilibrium example and the explicit 262150-state chain give exactly the same color law, even when the readings are taken in reverse order. Time symmetry of a record alone cannot establish that its hidden mechanism is in equilibrium. The reversal convention matters too. Put the finite chain beside its time reverse and join the two copies of one waiting room by a two-way link. Both copies predict the same colors from that room, so the link leaves the color law unchanged. If reversal may [swap the two copies while preserving the colors](PROOF.md#if-reversal-may-change-the-hidden-state), this irreducible chain of 524300 states has that weaker symmetry. The conclusion about diffusion needs reversal that keeps each hidden state in place.

## Prior work

[Chen's fixed-window formula](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block) already gives the length 91 for rank 46 and two colors. The step specific to this example is passing from these probabilities to a coordinate and its motion.

[Petkov](https://hexagonmath.org/pdf/2611.00658v1) analyzes reflected probabilities and exhibits a different law with no symmetric Markov extension on the same clock. [His proof](https://hexagonmath.org/pdf/2611.00658v1#page=19) uses nonnegative rates and a second moment to force points onto the vertices of a polygon. Here an equilibrium model exists, and the same argument leaves a whole circle of possible points. The [rotation example](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/rotation-states/proofs/rotation-dissipation.md) already excludes countable equilibrium models for another law, but admits a jump model with a continuous state space. The two leaf inequalities and the harmonic decay rates here determine the motion itself.

[Hidden dissipation](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/hidden-dissipation/proofs/vanishing-dissipation.md#L1-L13) already gives another law with positive entropy production in every finite chain and an infimum of zero. The [comparison in the proof](PROOF.md#12-scope-relative-to-earlier-results) covers these arguments and the relevant realization criteria.

## What the script checks

Run `python check.py` in this directory. It uses the standard library and exact arithmetic. [The guide to the matrices](PROOF.md#reading-a-word-probability-from-the-matrices) shows how to calculate the probability of any chosen color string from the reference data.

The script verifies the span calculation, the error coefficients for the equilibrium approximation, the feasibility inequalities and the action of the explicit finite chain on all required functions. It enumerates the four-step paths used in the state bound and checks that the extra flag functions have equal return multipliers. For the family with vanishing entropy production it checks the two layer decay rates and the matrix used to choose return probabilities. It also checks the mixed predictions and exit rates in the example with one-way edges. The arguments for arbitrary realizations, conditioning on survival and the heat semigroup are in [the proof](PROOF.md).

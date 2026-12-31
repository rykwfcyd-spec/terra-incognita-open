# Choosing marks while observing pairs of services

<!-- summary:start -->
**In short.** An observer sees two random services at a time and must tell two similar networks apart. With a fixed number of mark types, marks placed at random in advance reveal less and less as the network grows. Marks moved in response to what is seen gave the right answer in all 40 trials at each of four sizes.

`self-checked` · `proof` · `computation` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Setting

The two networks of [anonymous-sampling](../anonymous-sampling/): a ladder with m ≥ 3 rungs and its twisted version, 3m services, servers failing with probability 1/2. Each round uses fresh independent server failures and draws a uniformly random unordered pair of distinct services. Only their marks and running states are visible. That alone never tells the networks apart. Now the observer can also leave a lasting mark, one of c values, on a service it is shown, and remove it later.

## What one random marking can reveal through pairs

Assign each service an independent mark with probabilities q₁,…,q_c and keep the assignment fixed. Distance here means total variation between the two laws of the observed record, averaging over the unseen assignments. For pair observations the entire one-round law is determined by the mark counts and, for each unordered pair of marks, the number of service pairs sharing a server. Each service stops with probability 1/4. Two services stop together with probability 1/8 if they share a server and 1/16 otherwise. Given a marking, rounds are independent.

Couple the markings on the two ladders. Choose the first gap between successive rungs where the two side services have the same mark. By swapping the top and bottom server names on a consecutive stretch of rungs, place the twist at that gap. Carry the marks along with the services. The swaps only permute side services within gaps, preserve the first matching gap and are reversible. Thus they preserve the independent marking law conditional on that choice of gap.

At the chosen gap, exchanging the two endpoints changes which services share a server. Both exchanged services bear the same mark, so every count of sharing pairs by mark is unchanged. The two pair records can therefore be coupled to agree for any number of rounds. Only markings without a matching gap can contribute to total variation. The gaps use disjoint side services, giving the bound

    TV ≤ (1 − Σᵢ qᵢ²)^m ≤ (1 − 1/c)^m.

For T independent repetitions with fresh markings and separate pair records, a union bound multiplies the right side by T. At fixed c ≥ 2, a fixed positive distance requires exponentially many such markings as m grows.

For two marks, the counts distinguish the two cases whenever every gap has one service of each mark. Count the pairs of mark-1 services that share a server. A mark-1 rung contributes two such pairs. At each rung the two incident mark-1 side services contribute one more pair if they meet on the same side. On a circuit the number of side changes is even for the ordinary ladder and odd for the twisted one. Thus the two counts have opposite parity on this event. The matching-gap part of the two distributions is identical by the coupling above. This gives equality for the count distributions, with distance [2q(1−q)]^m when mark 1 has probability q. Exact enumeration covers m = 3 to 6 at q = 1/2 and 1/5. Three uniform marks give smaller distances than the bound at m = 3 and 4.

## Counterexample to the unrestricted prediction

[Prediction 1](PREDICTIONS.md) also claimed the bound for any number of services per round. Take m = 3, a single mark and all nine services in one round. Its proposed upper bound is zero. Among the 64 equally likely server configurations, exactly one service stops in 15 cases on the ordinary ladder and 9 on the twisted ladder. Even that event distinguishes them. The [anonymous sampling formula](../anonymous-sampling/) gives total variation (1/2)³ = 1/8. Equality of the pair counts does not imply equality of these larger samples.

## Marks made while looking

The observer finds which marked services share a server, because those disagree in 1/4 of the rounds instead of 3/8. It walks along the ladder with a few marks, reuses them, and checks at the end whether the two sides have swapped.

The procedure used ten mark values including the unmarked state. At each of 6, 12, 24 and 48 rungs, all 40 trials were correct, with 20 trials per wiring. Mean rounds were approximately 7.4 × 10⁷, 7.8 × 10⁸, 8.0 × 10⁹ and 9.1 × 10¹⁰, respectively.

A power law fitted to these four means gives an exponent of about 3.4. Blind marks with the same ten values have a distance of at most 0.9^m per marking, 0.6% for m = 48. The simulation draws how often each pair was seen and disagreed, rather than playing every round.

## Other networks

Take any graph instead of a ladder: points are the services, and joined points share a server. Marks with two values, assigned blindly and read by pairs, tell all graphs with up to 7 points apart. Among the 12,346 graphs with 8 points, 29 pairs stay hidden however often one repeats.

An observer who marks while looking separates all 29 pairs, with the same two values (marked, unmarked). It may mark a random unmarked point or clear a random marked one, and learns after each step how many points are marked and how many marked pairs are joined. For each pair of graphs some sequence of steps and readings has different probabilities. The script finds these by linear algebra over all histories.

## Limits

- The procedure for the ladder was written with knowledge of the ladder.
- It needs many rounds. Whether fewer suffice is open.

## Predictions

[Predictions 1 to 5](PREDICTIONS.md) preceded enumeration. The seven-vertex result and the known eight-vertex examples motivated prediction 6, fixed before the adaptive test. Prediction 1 was **refuted** in its stated generality; its pair-only version holds. Predictions 2 to 4 held in the tested cases. In 5, we expected two values to fail already with up to 7 points; they do not, so that half **failed**, and the other half held. Prediction 6, that looking separates the hidden pairs with 8 points, held.

## Prior work

[Markström](https://arxiv.org/abs/1401.6335) studies the polynomial that describes what blind marks reveal through pairs, and reports the smallest graphs it cannot distinguish: 8 points for two values, as found here. Exploration of nameless graphs with movable markers ("pebbles") is an established field, for example [Bender and others](https://salil.seas.harvard.edu/publications/power-pebble-exploring-and-mapping-directed-graphs).

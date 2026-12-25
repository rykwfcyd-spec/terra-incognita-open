# Ideas and predictions, written before any computation (2026-12-23)

## Question

N services have no names. Every round, two of them are drawn at random; the observer sees whether each is running or stopped, and nothing else. In `anonymous-sampling` this never tells the ladder from its twisted version. A mark made it possible, but whoever placed it knew the answer.

Now the observer may put a lasting mark, one of c values, on the two services drawn, and sees marks later. It does not know which service is where. What does it take to find the difference?

"Blind" marking: each service gets an independent random mark, chosen without looking at outcomes. "Looking" marking: marks may depend on everything seen so far.

## Derived on paper, to be checked by enumeration

Ladder with m rungs, N = 3m.

1. **Limit for blind marks.** If the two side services between some pair of neighbouring rungs carry the same mark, the twist can be moved there by renaming, and the two marked networks are the same up to names. So for any observation, however many services per round and however many rounds, the distance between the two cases is at most (1 − Σq²)^m ≤ (1 − 1/c)^m for one marking. T independent markings give at most T times that. Hence blind marks need about m values, or exponentially many repetitions.
2. **Two values reach the limit.** What pairs can reveal in the long run is the number of marked services and the number of marked pairs sharing a server. The distance between the laws of these two numbers is exactly [2q(1−q)]^m.

## Predictions

3. For c = 3 the pair counts do not reach (2/3)^m for m = 3 and 4; they stay strictly below.
4. **Looking breaks the barrier.** With a fixed number of mark values (at most 12, the same for every m) a sweep along the ladder decides between the two cases with at least 95% success for m = 6, 12, 24, 48. The number of rounds grows like a power of m, with a fitted exponent of at most 5.
5. **Blindness of few values in general.** Take any graph instead of a ladder: objects are vertices, "sharing" is an edge. Among all graphs with up to 7 vertices there are different graphs that blind marks with 2 values can never tell apart by pairs, however long one repeats. With 3 values there are none up to 7 vertices.

## Strongest ordinary explanation

Pebbles for exploring anonymous graphs, partition functions of spin models and counts of homomorphisms probably contain most of this. The search follows after this file is committed.

# Addendum, written after the first run and a first search (2026-12-23)

Points 1 and 2 agreed with enumeration (2 up to m = 6). 3 held. 4 held: 40 of 40 for every size, 10 mark values, rounds growing like m^3.4. In 5 the first half **failed**: no pair up to 7 vertices is hidden from 2 values. The second half held.

The search explains it. What blind marks with c values can ever reveal by pairs is the homomorphism polynomial P_c of Markström (arXiv:1401.6335), a relative of the Potts model. That paper reports the smallest different graphs with equal P_2 at 8 vertices, and with equal P_3 at 10.

New question: these 8-vertex pairs are hidden from blind marks with 2 values forever. Are they also hidden from an observer who uses the same 2 values (marked, unmarked) while looking? It may mark a random unmarked object or clear a random marked one, and knows after each step how many marked objects there are and how many marked pairs are joined.

Prediction: 6. Looking separates every such pair on 8 vertices.
Decision by exact linear algebra on all possible histories, not by simulation.

# Result of prediction 6 (2026-12-26)

Held. There are 29 such pairs on 8 vertices, and looking separates all of them. `check.py` repeats this calculation and the one for point 5.

## Correction to prediction 1 (2026-12-24)

Prediction 1 is **refuted as written**. The enumeration in the earlier addendum covered only pair counts. With m = 3, c = 1 and all nine services observed, the proposed bound is zero and the actual distance is 1/8. The [revised argument](README.md#what-one-random-marking-can-reveal-through-pairs) applies to two services per round and fixed c. The original wording above records what was predicted.

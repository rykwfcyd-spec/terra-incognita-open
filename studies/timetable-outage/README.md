# Timetables that look alike until a departure is cancelled

<!-- summary:start -->
**In short.** Two timetables can have the same gaps and the same time differences between departures, yet behave differently when one departure is cancelled. In an example with period 12, the longest wait becomes 5 in one and 6 in the other. Two timetables can also agree after any run of consecutive cancellations and still differ after two separate ones.

`self-checked` · `proof` · `computation` · `partly known` · [Games, ratings and schedules](../../README.md#games-ratings-and-schedules) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Two clocks with period 12 and six departures each. Gaps and time differences agree. After the worst single cancellation the longest gap is 5 in the first and 6 in the second.](figure.svg)

## Example

Period 12: departures {0,1,2,4,7,8} and {0,1,2,5,6,8}. The gaps agree as a multiset, and so does the number of departure pairs at every time difference. After the worst single cancellation the longest gap is 5 in the first and 6 in the second.

## General bound

Let M be the longest gap and cancel s − 1 departures in the worst way. The longest new gap D is the largest sum of s consecutive gaps, so M + s − 1 ≤ D ≤ sM for integer gaps. Two timetables with the same gaps therefore differ by a factor of at most sM/(M + s − 1).

**The factor is reached for every s ≥ 2 and M ≥ s² + 1**, even when all pair counts agree. Put L = M − 1 and write [x]×k for k copies of x:

- a = (s, [1]×(s−1), [s]×s, [L]×s)
- b = ([L]×s, [1]×(s−1), [s]×(s+1))

Around a circle, write a₁ ones, b₁ zeros, a₂ ones, b₂ zeros, and so on. The ones form timetable A, the zeros timetable B.

1. Both have half of the points, so their pair counts agree (the hexachord theorem: a set of half size and its complement have equal pair counts).
2. The gaps of A are bᵢ + 1 and otherwise 1; those of B are aᵢ + 1 and otherwise 1. a and b contain the same numbers, so the gaps agree, with maximum M.
3. In A, the s long blocks of zeros are separated by single ones, so M occurs s times in a row and D = sM.
4. In B, each gap M has at least s − 1 unit gaps on both sides, so a window of s gaps containing M sums to M + s − 1. A window without M sums to at most s(s + 1) ≤ M + s − 1. Hence D = M + s − 1. ∎

## Which is safer can depend on the threshold

Period 14: {0,1,2,4,5,7,11} and {0,1,2,4,5,9,12} agree in gaps, pair counts, the worst case for every number of cancellations, and the mean longest gap after one random cancellation. A longest gap of 5 or more is less likely in the first; 6 or more is less likely in the second.

## Neighbouring cancellations do not predict separate ones

Period 12: A = {0,1,3,6,7,10} and B = {0,1,3,6,8,9}. For every s, the sums of s consecutive gaps agree as a multiset. So if any number of consecutive departures is cancelled, starting at a random one, the longest gap has the same distribution in both.

Cancel two departures chosen at random from all 15 pairs, and the distributions differ:

| longest gap | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| A, number of pairs | 0 | 4 | 6 | 4 | 1 |
| B, number of pairs | 1 | 2 | 7 | 4 | 1 |

A gap of 4 or more is more likely in A, a gap of 5 or more is more likely in B.

**What is missing.** Let T exceed the longest normal gap. Mark each departure whose single cancellation gives a gap of at least T. Let m be the number of marked departures out of n ≥ 5, e the number of neighbouring marked pairs, and q the number of runs of three gaps with sum at least T. Then the number of pairs whose cancellation gives a gap of at least T is

    C(n,2) − C(n−m,2) − (2m − e) + q.

A pair that is not neighbouring reaches T exactly when it contains a marked departure; C(n,2) − C(n−m,2) counts pairs with a marked member, 2m − e the neighbouring ones among them, and q the neighbouring pairs that reach T. The sums of consecutive gaps fix m and q but not e.

**Three different gap lengths are needed.** With two lengths a < b the sums also fix e:

- T ≤ 2a: every departure is marked and e = n.
- 2a < T ≤ a + b: only departures between two gaps a are unmarked, so e = n − 2(n − m) + the number of runs aaa.
- a + b < T ≤ 2b: e is the number of runs bbb.
- T > 2b: e = 0.

For n ≤ 4 two cancelled departures are neighbours or leave two complementary sums of two gaps, so nothing new can appear. ∎

**A single passenger cannot tell the difference.** Let every departure be cancelled independently with probability p. A passenger who arrives at a random time waits longer than t with the same probability in A and in B, for all p and t, because this probability depends only on the sums of consecutive gaps. Yet the timetables differ in the chance that the longest gap is at least T: A minus B is p²(1−p)⁴ for T = 4 and −p²(1−p)⁴ for T = 5.

## Prior work

Sets with equal pair counts are studied as homometric or Z-related sets ([classification for five points](https://arxiv.org/abs/2412.08997), [structure](https://arxiv.org/abs/1304.6608)). A [graph-theoretic framework](https://arxiv.org/abs/2605.22948) compares such sets by their cyclic step sequences, including permuted ones. No match was found for the bound on sums of consecutive gaps or the pairs that reach it.

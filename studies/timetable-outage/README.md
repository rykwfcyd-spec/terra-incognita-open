# Timetables that look alike until a departure is cancelled

**日本語要約**：普段の間隔も時差の分布もまったく同じ二つの時刻表が、1便欠けると違う結果になります。周期12の例では、最悪の間隔が5と6に分かれます。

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

## Prior work

Sets with equal pair counts are studied as homometric or Z-related sets ([classification for five points](https://arxiv.org/abs/2412.08997), [structure](https://arxiv.org/abs/1304.6608)). A [graph-theoretic framework](https://arxiv.org/abs/2605.22948) compares such sets by their cyclic step sequences, including permuted ones. New here is the bound on sums of consecutive gaps and the pairs that reach it.

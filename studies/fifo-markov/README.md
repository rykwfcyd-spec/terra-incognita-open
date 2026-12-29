# A bigger cache that misses more, without blaming the start

<!-- summary:start -->
**In short.** A larger cache can miss more often, an effect known since 1969 as Belady's anomaly. It happens even for a request stream in which only the last request determines what comes next, and whatever the cache held at the start. For such streams, one extra page can multiply the miss rate by as large a factor as desired.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![For two request streams the miss rate rises from 41.19% to 46.23% and from 40.11% to 48.85% when capacity grows from four pages to five.](figure.svg)

## Example

Pages 0–6, with these transitions: 0→1→2→3; 3→0 (3/5) or 4 (2/5); 4→5 (99/100) or 6 (1/100); 5→0 (7/10), 1 (1/30) or 2 (4/15); 6→0.

With room for 4 pages the cache misses 41.19% of requests. With room for 5 it misses 440699/953250, or 46.23%.

For both sizes the full set of cache states has a single closed class, so the long-run rate does not depend on the initial cache. The script verifies the exact rates and the independence of the start.

Starting the next transition from the actual page requested, replacing each request by a uniform one with probability 0.3% keeps the effect in both chains; with 1% it is gone.

A second chain widens the gap: 40.11% for size 4 and 48.85% for size 5, a ratio of 1.218 instead of 1.122. It uses 3→0 (23/40) or 4 (17/40); 4→5 (9999/10000) or 6 (1/10000); 5→0 (293/400), 1 (1/100) or 2 (103/400).

## No limit on the loss

**Theorem.** For every M there are a request stream that remembers only its last request and a cache size k such that, whatever the initial cache, FIFO with k + 1 pages misses at least M times as often in the long run as FIFO with k pages. The [proof](unbounded.md) is in Japanese.

The idea, with n pages on a ring, k = n − 2, and requests that go around the ring:

1. With room for n − 1 pages exactly one page is missing. The missing page and the queue form a cyclic order that never changes. Filled in ring order, the cache misses on every step.
2. With room for n − 2 pages two pages are missing. If the one that left later is requested first, the two swap places in the cyclic order. Let the order run W times around the ring. Then the cache misses once in W steps.
3. Rarely, a request skips a page. One skip, or two close together, leave W unchanged. Three skips in the right places raise W by one, and it takes at least four close together to lower it. So W grows, and the smaller cache misses ever less.
4. A rare excursion through n other pages resets both caches. It makes the result independent of the start, and it is so rare that W has time to grow.

The chain of the proof is too slow to simulate. The effect is visible in a simpler walk: go one step, or two steps with probability 1/n. Here both caches are first filled once in ring order.

| k | misses with k pages | misses with k + 1 pages | ratio |
|---|---|---|---|
| 10 | 0.448 | 0.520 | 1.16 |
| 20 | 0.295 | 0.511 | 1.73 |
| 40 | 0.183 | 0.506 | 2.77 |
| 80 | 0.111 | 0.503 | 4.55 |

## Where it cannot happen

- Independent requests: the miss rate is (k+1)e₍k+1₎/e₍k₎ with elementary symmetric polynomials (Fagin and Price, 1978), and Newton's inequality makes it fall with k.
- From size 2 to 3, no request sequence shows the effect. This is a case of the 1969 result; the script checks a short potential argument on all 10 joint states.

## When one more page on the ring reverses the ranking

Keep all but one page in a FIFO cache. Arrange the missing page and the queue in clockwise order on a ring. After each miss the next missing page lies one step ahead. The mean time to reach it gives the reciprocal of the miss rate.

Suppose requests move forward by short steps or occasionally jump a third of the way around the ring, rounded down. Compare two step distributions that agree through their fifth moment. Can those moments tell us which stream misses more often?

Fix the probabilities of step 1 and of the long jump. For the six remaining steps 2 through 7, total mass and the first five moments determine all six probabilities. Allow step 8 and the answer changes. There are two streams with identical moments through order five for which the first misses more often on $3S+1$ pages and less often on $3S+2$ pages for every sufficiently large $S$. For example, the ranking reverses between 28 and 29 pages with a long jump of 9. The cache grows with the ring. The two request laws stay fixed between those sizes.

The gap is of order $1/n^4$ for these two remainders. Three long jumps cover $3S$ pages. The one or two pages left over make the probabilities of short steps 2 and 3 matter separately. The [proof and counterexamples](ring.md) give the exact limits, including why the split disappears for jumps of a quarter of the ring. This comparison fixes the cyclic queue order and varies the request stream. The seven-page example above fixes the stream and varies the cache capacity.

## Prior work

[Fornai and Iványi](https://arxiv.org/abs/1003.1336) show that the ratio is unbounded for arbitrary request sequences, and with a plain cycle when the initial caches may be chosen. The theorem above needs neither: the stream has one step of memory and the start does not matter.

[Zhang](https://arxiv.org/pdf/2302.01963#page=6) gives the hitting-time formula on finite abelian groups. [Tanaka](https://arxiv.org/pdf/2310.16571v3#page=3) gives the exact answer for steps 1 and 2. The [finite-difference identity](https://dlmf.nist.gov/26.8.E6) supplies distributions with matching moments.

The ring comparison asks when rounding a long jump changes the fourth-order difference in miss rates. With the short-step mass and its first two moments fixed, the three limits are not all equal exactly when the two laws assign different probabilities to step 2 or step 3. This criterion yields the ranking reversal above.

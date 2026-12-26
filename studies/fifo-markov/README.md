# A bigger cache that misses more, without blaming the start

**日本語要約**：キャッシュを大きくすると失敗が増える「ベラディの異常」は1969年から知られています。ここでは、直前の要求だけで次が決まる単純な要求列でも、初期状態に関係なく起きる例を示します。既知の現象の小さな拡張です。

## Example

Pages 0–6, with these transitions: 0→1→2→3; 3→0 (3/5) or 4 (2/5); 4→5 (99/100) or 6 (1/100); 5→0 (7/10), 1 (1/30) or 2 (4/15); 6→0.

With room for 4 pages the cache misses 41.19% of requests. With room for 5 it misses 440699/953250, or 46.23%.

For both sizes the full set of cache states has a single closed class, so the long-run rate does not depend on the initial cache. The script verifies the exact rates and the independence of the start.

Replacing each request by a uniform one with probability 0.3% keeps the effect in both chains; with 1% it is gone.

A second chain widens the gap: 40.11% for size 4 and 48.85% for size 5, a ratio of 1.218 instead of 1.122. It uses 3→0 (23/40) or 4 (17/40); 4→5 (9999/10000) or 6 (1/10000); 5→0 (293/400), 1 (1/100) or 2 (103/400).

## Where it cannot happen

- Independent requests: the miss rate is (k+1)e₍k+1₎/e₍k₎ with elementary symmetric polynomials (Fagin and Price, 1978), and Newton's inequality makes it fall with k.
- From size 2 to 3, no request sequence shows the effect. This is a case of the 1969 result; the script checks a short potential argument on all 10 joint states.

## When one more page on the ring reverses the ranking

Keep all but one page in a FIFO cache. Arrange the missing page and the queue in clockwise order on a ring. After each miss the next missing page lies one step ahead. The mean time to reach it gives the reciprocal of the miss rate.

Suppose requests move forward by short steps or occasionally jump a third of the way around the ring, rounded down. Compare two step distributions that agree through their fifth moment. Can those moments tell us which stream misses more often?

Fix the probabilities of step 1 and of the long jump. For the six remaining steps 2 through 7, total mass and the first five moments determine all six probabilities. Allow step 8 and the answer changes. There are two streams with identical moments through order five for which the first misses more often on $3S+1$ pages and less often on $3S+2$ pages for every sufficiently large $S$. For example, the ranking reverses between 28 and 29 pages with a long jump of 9. The cache grows with the ring. The two request laws stay fixed between those sizes.

The gap is of order $1/n^4$ for these two remainders. Three long jumps cover $3S$ pages. The one or two pages left over make the probabilities of short steps 2 and 3 matter separately. The [proof and counterexamples](ring.md) give the exact limits, including why the split disappears for jumps of a quarter of the ring. This comparison fixes the cyclic queue order and varies the request stream. The seven-page example above fixes the stream and varies the cache capacity.

**日本語要約**　輪に並べたページのうち、キャッシュに入らないのは常に1枚。要求がときどき輪の3分の1だけ先へ飛ぶとき、歩幅の分布の5次までのモーメントが一致する二つの要求列でも、ページ数が $3S+1$ から $3S+2$ に増えると、ミス率の高低が逆転する。例えば、9枚先へ飛ぶ場合は28枚と29枚で逆転する。長い跳躍3回で一周に足りない距離が変わり、歩幅2と3の確率が別々に効くためだ。

## Prior work

[Fornai and Iványi](https://arxiv.org/abs/1003.1336) show that the ratio is unbounded when the initial caches may be chosen, using a plain cycle.

[Zhang](https://arxiv.org/pdf/2302.01963#page=6) gives the hitting-time formula on finite abelian groups. [Tanaka](https://arxiv.org/pdf/2310.16571v3#page=3) gives the exact answer for steps 1 and 2. The [finite-difference identity](https://dlmf.nist.gov/26.8.E6) supplies distributions with matching moments.

The ring comparison asks when rounding a long jump changes the fourth-order difference in miss rates. With the short-step mass and its first two moments fixed, the three limits are not all equal exactly when the two laws assign different probabilities to step 2 or step 3. This criterion yields the ranking reversal above.

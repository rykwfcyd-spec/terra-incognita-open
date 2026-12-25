# A bigger cache that misses more, without blaming the start

**日本語要約**：キャッシュを大きくすると失敗が増える「ベラディの異常」は1969年から知られています。ここでは、直前の要求だけで次が決まる単純な要求列でも、初期状態に関係なく起きる例を示します。既知の現象の小さな拡張です。

## Example

Pages 0–6, with these transitions: 0→1→2→3; 3→0 (3/5) or 4 (2/5); 4→5 (99/100) or 6 (1/100); 5→0 (7/10), 1 (1/30) or 2 (4/15); 6→0.

| FIFO size | Long-run miss rate |
|---|---|
| 4 | 41.19% (exact fraction in `check.py`) |
| 5 | 440699/953250 = 46.23% |

For both sizes the full set of cache states has a single closed class, so the long-run rate does not depend on the initial cache. The script verifies the exact rates and the independence of the start.

Replacing each request by a uniform one with probability 0.3% keeps the effect in both chains; with 1% it is gone.

A second chain widens the gap: 40.11% for size 4 and 48.85% for size 5, a ratio of 1.218 instead of 1.122. It uses 3→0 (23/40) or 4 (17/40); 4→5 (9999/10000) or 6 (1/10000); 5→0 (293/400), 1 (1/100) or 2 (103/400).

## Where it cannot happen

- Independent requests: the miss rate is (k+1)e₍k+1₎/e₍k₎ with elementary symmetric polynomials (Fagin and Price, 1978), and Newton's inequality makes it fall with k.
- From size 2 to 3, no request sequence shows the effect. This is a case of the 1969 result; the script checks a short potential argument on all 10 joint states.

## Prior work

[Fornai and Iványi](https://arxiv.org/abs/1003.1336) show that the ratio is unbounded when the initial caches may be chosen, using a plain cycle. What remains here is the version independent of the start.

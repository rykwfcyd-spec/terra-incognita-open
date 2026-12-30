"""The weight map to a geodesic has middle-layer maximal fiber."""
from collections import Counter
from itertools import product
from math import comb

for n in range(1, 13):
    fibers = Counter(map(sum, product(range(2), repeat=n)))
    assert max(fibers.values()) == comb(n, n // 2)
    collisions = sum(v * v for v in fibers.values())
    assert collisions == comb(2 * n, n)
    print(n, max(fibers.values()), collisions, "ordered pairs")

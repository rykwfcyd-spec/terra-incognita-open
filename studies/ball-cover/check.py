"""Two disjoint Hamming balls and their enlarged neighborhoods."""
from itertools import product
from math import comb

n, radius, extra = 12, 1, 2
cube = list(product(range(2), repeat=n))
distance = [min(sum(x), n - sum(x)) for x in cube]
size = distance.count(0) + distance.count(1)
volume = [sum(comb(n, j) for j in range(i + 1)) for i in range(n + 1)]
R = next(i for i, v in enumerate(volume) if v >= size)
assert R == 2 and radius <= R
assert sum(x <= radius + extra for x in distance) == 2 * volume[radius + extra]
assert n > 2 * R + 2 * radius  # no R-ball meets both components
print("size, reference radius, enlarged size", size, R, 2 * volume[radius + extra])

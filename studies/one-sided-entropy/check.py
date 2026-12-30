"""Two crossings can leave one lamp at zero or two separate signs."""
from collections import Counter
from itertools import product
from math import sqrt

out = Counter()
for moves in product((-1, 1), repeat=2):
    for signs in product((-1, 1), repeat=2):
        x, lamps = 0, Counter()
        for dx, sign in zip(moves, signs):
            lamps[min(x, x+dx)] += sign
            x += dx
        out[x, tuple(sorted((k,v) for k,v in lamps.items() if v))] += 1
assert out[0, ()] == 4 and sum(out.values()) == 16
assert sum(sqrt(c/16) for c in out.values()) > 1 + sqrt(0.5)
print("Two crossings, endpoint multiplicities", sorted(out.values()))

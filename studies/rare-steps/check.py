"""Check the block comparison at finite length with a random boundary."""
from math import log
from itertools import product
from collections import Counter

# A fair original letter. A block is empty or the prescribed letter 1.
for k in range(1, 13):
    lengths = Counter(map(sum, product((0, 1), repeat=k)))
    entropy = -sum(c/2**k * log(c/2**k) for c in lengths.values())
    cost = sum(n*c/2**k * log(2) for n,c in lengths.items())
    assert entropy <= log(k+1) + 1e-12
    assert abs(cost - k*log(2)/2) < 1e-12
    print(k, entropy, cost)

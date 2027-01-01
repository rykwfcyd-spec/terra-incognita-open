from fractions import Fraction as F
from itertools import product

def rest(h):
    return F(2,3) if h == 0 else F(1,3*2**h)

for d in range(1,65):
    assert sum(rest(h)*F(3,4**(d-h)) for h in range(d)) == F(1,2**d)
print("equal gap probabilities through",d)

# Count opportunities at every start phase independently.
for period in range(1,6):
    for lengths in ((0,2,5),(1,7,3),(3,4,4)):
        def minimum(starts):
            return min(sum((s+i)%period==j for s,w in zip(starts,lengths)
                           for i in range(w)) for j in range(period))
        assert max(map(minimum, product(range(period),repeat=3))) == sum(lengths)//period
print("phase allocations verified")

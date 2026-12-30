"""At degree twice the mean, all roots of this example equal -1."""
from math import comb
from fractions import Fraction

for n in range(1, 33):
    weights = [comb(2*n, k) for k in range(2*n + 1)]
    assert sum(weights) == 4**n
    mean = Fraction(sum(k*w for k, w in enumerate(weights)), 4**n)
    variance = Fraction(sum((k-n)**2*w for k, w in enumerate(weights)), 4**n)
    assert mean == n and 2 * variance == n
print("Binomial endpoint through mean", mean, "variance", variance)

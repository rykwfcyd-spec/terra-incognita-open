"""Positive words on two free generators have no cancellations."""
from itertools import product
from math import isclose, log

for n in range(1, 13):
    mass = dict.fromkeys(product("ab", repeat=n), 2**-n)
    h = -sum(p*log(p) for p in mass.values())
    norm_squared = sum(p*p for p in mass.values())  # apply convolution to delta_e
    assert isclose(h, n*log(2)) and isclose(log(norm_squared), -h)
    # Haagerup's sphere bound has only a polynomial loss.
    print(n, norm_squared**0.5, (n+1)*norm_squared**0.5)

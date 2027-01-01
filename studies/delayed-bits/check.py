from fractions import Fraction
from itertools import product
from math import comb

for m in range(1, 21):
    # A rational trial value above the root and below 2^(1/m).
    x = 1 + Fraction(1, 2*m)
    r = 1
    while (x-1)*x**(r-1) < 1:
        r += 1
    assert x**m < 2
    print(m, r)
for n in range(1, 13):
    counts = [0]*(n+1)
    for row in product((0,1), repeat=n):
        counts[1+sum(a!=b for a,b in zip(row,row[1:]))] += 1
    assert counts[1:] == [2*comb(n-1,j) for j in range(n)]

from fractions import Fraction as F
from math import comb

for rates in ([F(0), F(1), F(2, 3)], [F(1, 2)] * 4, [F(0), F(0), F(1)]):
    N = len(rates)
    c = [sum(r**j for r in rates)/N for j in range(14)]
    a = c[1]
    for j in range(12):
        b = sum((r-a)**2*r**j for r in rates)/N
        assert b == c[j+2]-2*a*c[j+1]+a*a*c[j]
        assert (b == 0) == (len(set(rates)) == 1)

for N in (4, 16, 64, 256):
    n = N*N
    # Frozen zero component and a count model with iid redraws after time zero.
    overlap = sum(min(comb(N,k), comb(N-1,k)) for k in range(N+1))
    assert F(overlap, 2**N) == F(1,2)
    signal_sq_lower = n*(n-1)*(1-F(1,N))**4/N**2
    assert signal_sq_lower > N*N/4
    print(N, signal_sq_lower)

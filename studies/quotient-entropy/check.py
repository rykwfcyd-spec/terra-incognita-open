"""For a positive free walk, projecting to exponent sums gives a binomial."""
from math import comb, log

for n in (2, 8, 32, 128, 512):
    p = [comb(n,k)/2**n for k in range(n+1)]
    h = -sum(q*log(q) for q in p)
    assert h <= log(n+1) < n*log(2)
    print(n, "projected and original entropy per step", h/n, log(2))

"""Two-state information and the bound for a common continuation."""
from math import exp, log, isclose, isqrt

for t in (0.25, 0.5, 1, 2):
    r = exp(-2*t)
    same, flip = (1+r)/2, (1-r)/2
    info = same*log(2*same) + flip*log(2*flip)
    fisher = r*r*(1/same + 1/flip)
    assert isclose(fisher, 4/(exp(4*t)-1))
    assert 0 < info < log(2) and 2*t*t*fisher <= log(2)
    print(t, info, fisher)

# The dyadic bound for independent observations with a common continuation.
scale = 10**8
weights = [0, 20, 15] + [10]*10


def lower(a, b, d):
    total = 0
    for j, w in enumerate(weights):
        h = (1 << j)*d
        term = 0
        for i in range(255, -1, -1):
            term = 2*scale//(2*i+1) + term*h//(b+h)
        total += (a+d)*(term-w*scale//10)//(a+h)
    return total


parts = [(i, i+1, 64) for i in range(4*64)]
parts += [(i, i+1, 8) for i in range(32, 128)]
parts += [(i, i+1, 1) for i in range(16, 64)]
bound = min(lower(*p) for p in parts)
end = sum(65*scale//(64+2**j) for j in range(3, 13))
print(len(parts), bound, end)
assert min(bound, 2*scale + end) >= 51*scale//10

unit = 10**10
terms = [(51, 10, 2), (2, 1, 4), (3, 2, 8), (1, 1, 8)]
root = sum(isqrt(a*unit**2//b)//d for a, b, d in terms)
assert root**2 * 10000 > 31004 * unit**2
print("Worst mean squared error times the log state count, lower bound",
      f"{root**2 * 10000 // unit**2 / 10000:.4f}")

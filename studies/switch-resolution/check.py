from fractions import Fraction as Q

for m in (1, 2, 5, 10, 20):
    p = [0, 0, 1]
    for j in range(1, m+3):
        for _ in range(2):
            p = [j*x-y for x,y in zip(p+[0],[0]+p)]
    for j in range(m+3):
        v = d = 0
        for a in reversed(p):
            d, v = v+j*d, a+j*v
        assert v == d == 0
    # Normalize each factor by its denominator at zero.
    from math import factorial
    assert Q(2*p[2],factorial(m+2)**2) == 2
    print(m, len(p)-1)

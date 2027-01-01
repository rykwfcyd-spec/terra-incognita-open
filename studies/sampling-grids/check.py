"""Exact phases on two grids, as coefficients of 1, sqrt(2), sqrt(3), sqrt(6)."""
from fractions import Fraction as Q

# Steps 1, sqrt(2), starts sqrt(3), 1. Frequencies (1 +/- sqrt(2)/2)/2.
# Phase offsets solve phi+psi=-sqrt(3), phi-psi=-sqrt(2)/2.
def phases(a, b, c):
    # t = a + b sqrt(2) + c sqrt(3)
    return [tuple(Q(x,4) for x in (2*a+s*2*b, 2*b+s*(a-1), 2*c-2, s*c))
            for s in (1,-1)]


for n in range(10):
    for t, sign in [((n,0,1),1), ((1,n,0),-1)]:
        f,g=phases(*t)
        assert [x+sign*y for x,y in zip(f,g)]==[n,0,0,0]
print('Cosines coincide at both sets of endpoints. Their derivatives integrate equally.')

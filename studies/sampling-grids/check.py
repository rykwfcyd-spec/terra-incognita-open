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

# A hidden half-interval sign cancels the full perturbation.
from itertools import product as sign_patterns
for width in range(2, 10):
    weights = {}
    for row in sign_patterns((-1, 1), repeat=width):
        sign = 1
        for bit in row:
            sign *= bit
        weights[row] = 2 + sign
    for row, weight in weights.items():
        for i in range(width):
            assert weight + weights[row[:i]+(-row[i],)+row[i+1:]] == 4
print("constant marginals through nine intervals")

def boston_alias():
    import csv
    import math
    from pathlib import Path
    with Path(__file__).with_name("boston.csv").open() as f:
        rows = [(int(i), float(y)) for i,y in list(csv.reader(f))[1:]]
    assert [i for i,y in rows] == list(range(0,8760,3))
    def fit(h):
        x,s,y = zip(*[(math.cos(a), -math.sin(a), y) for i,y in rows if i%12==h
                       for a in [math.pi*(2-28.984104/15)*i/12]])
        def cov(u,v):
            return math.fsum(a*b for a,b in zip(u,v))-math.fsum(u)*math.fsum(v)/len(u)
        a,b,c,d,e = cov(x,x),cov(x,s),cov(s,s),cov(x,y),cov(s,y)
        assert a*c>b*b
        return complex(c*d-b*e,a*e-b*d)/(a*c-b*b)
    z,w,u,v = map(fit,(0,6,3,9))
    l,h = (z+w)/2,(z-w)/2
    scores = (abs(z),abs(w+z)/abs(z),abs(w-z)/abs(z),abs(h),abs(l),
              abs(u-l+1j*h),abs(v-l-1j*h))
    assert scores[0]>.5 and scores[1]<.2 and scores[2]>1
    assert abs(h)>5*abs(l) and max(scores[-2:])<.1*abs(h)
    print("Boston", [round(x,5) for x in scores])
    assert [round(x,5) for x in scores] == [1.34429,.03002,1.97210,1.32553,.02018,.00728,.02259]

boston_alias()

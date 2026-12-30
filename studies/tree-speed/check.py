"""The expected distance equals tree drift plus the correction at zero."""
from fractions import Fraction

for d in (3, 4, 7):
    counts = [1]
    visits = Fraction()
    drift = Fraction(d-2, d)
    for k in range(80):
        visits += Fraction(counts[0], d**k)
        new = [0]*(len(counts)+1)
        for r, c in enumerate(counts):
            new[r+1] += c*(d-1 if r else d)
            if r:
                new[r-1] += c
        counts = new
    mean = Fraction(sum(i*c for i,c in enumerate(counts)), d**80)
    assert mean == 80*drift + (1-drift)*visits
    assert visits <= Fraction(d-1, d-2)
    print(d, float(mean/80), drift)

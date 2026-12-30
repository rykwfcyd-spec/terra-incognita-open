"""Return counts on the regular tree from the radial recurrence."""
from math import sqrt

for d in (3, 4, 8):
    counts = [1]
    for step in range(1, 101):
        new = [0]*(step+1)
        for r,c in enumerate(counts):
            if r:
                new[r-1] += c
            new[r+1] += c*(d if not r else d-1)
        counts = new
        assert sum(counts) == d**step
        if step == 4:
            assert counts[0] == d*(2*d-1)
    root = counts[0]**(1/step)/d
    rho = 2*sqrt(d-1)/d
    assert 0 < root < rho < 1
    print(d, root, rho)

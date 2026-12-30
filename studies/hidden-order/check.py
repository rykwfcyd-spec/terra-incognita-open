"""Check that shorter correlations match equilibrium and the m-point one does not."""
from math import exp, prod
import numpy as np
from scipy.linalg import expm
from itertools import product
from collections import Counter
for m in range(3,10):
    blocks = [x for x in product((0,1), repeat=m) if sum(x)%2 == 0]
    for i in range(m):
        counts = Counter(x[:i]+x[i+1:] for x in blocks)
        assert len(counts)==2**(m-1) and max(counts.values())==1
    print(m, "states", len(blocks)*m)

r, h = .5, .7
for m in (3, 4, 5):
    blocks = [x for x in product((1, -1), repeat=m) if prod(x) == -1]
    states = [(x, i) for x in blocks for i in range(m)]
    index = {s: k for k, s in enumerate(states)}
    n = len(states)
    P = np.zeros((n, n))
    for (x, i), k in index.items():
        if i < m-1:
            P[k, index[x, i+1]] = 1
        else:
            for y in blocks:
                P[k, index[y, 0]] = 1/len(blocks)
    step = expm(h*(P - np.eye(n) + r*(np.ones((n, n))/n - np.eye(n))))
    sign = np.array([x[i] for x, i in states], float)
    flip = expm(h*(1+r)/2*np.array([[-1., 1], [1, -1]]))

    def moment(S, y, chosen):
        v = np.ones(len(y))
        for k in reversed(range(m)):
            v = y**chosen[k]*v
            if k:
                v = S @ v
        return v.mean()

    gap = {c: moment(step, sign, c) - moment(flip, np.array([1., -1]), c) for c in product((0, 1), repeat=m)}
    shorter = max(abs(v) for c, v in gap.items() if sum(c) < m)
    expected = -(h*exp(-(1+r)*h))**(m-1)/m
    assert shorter < 1e-12 and abs(gap[(1,)*m] - expected) < 1e-12
    print(m, "readings, first difference", gap[(1,)*m])

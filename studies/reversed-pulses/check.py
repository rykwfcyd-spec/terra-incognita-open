"""Count the polynomial pairings and test the extremal systems directly."""
import numpy as np
from scipy.linalg import expm
from itertools import combinations
for n in range(3, 25):
    pairs = list(combinations(range(1,n),2))
    assert max(i+j for i,j in pairs) == 2*n-3
    print(n, "largest pulse count", 2*n-3)

rng = np.random.default_rng(1)
for n in (3, 4, 5):
    x = np.linspace(.1, .9, n)**1.3
    q, _ = np.linalg.qr(np.vander(x, n, increasing=True))
    K = np.outer(q[:, n-2], q[:, n-1])
    K -= K.T
    Q = np.ones((n, n))/n - np.eye(n) + .9/n*K
    assert (Q - np.diag(np.diag(Q))).min() >= 0 and abs(Q.sum(0)).max() < 1e-12

    def survivors(A, dose, wait):
        v = np.ones(n)
        for k in reversed(range(len(dose))):
            v = (1 - dose[k] + dose[k]*x)*v
            if k:
                v = expm(wait[k-1]*A) @ v
        return v.mean()

    largest = {}
    for pulses in (2*n-4, 2*n-3):
        largest[pulses] = max(abs(survivors(Q, d, w) - survivors(Q.T, d, w))
                              for d, w in ((rng.random(pulses), 2*rng.random(pulses-1)) for _ in range(300)))
    assert largest[2*n-4] < 1e-14 < 1e-12 < largest[2*n-3]
    print(n, "states: no difference with", 2*n-4, "pulses, difference with", 2*n-3)

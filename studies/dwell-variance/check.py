"""The formula for the least dissipation at a given dwell-time variance. NumPy only.

Optimal rings are rebuilt and measured; random chains of any shape try to beat the bound.
The proof covers all chains; the random search is only an attempt to refute it.
"""
import math

import numpy as np

from dwell_precision import generator, measure, optimum

if __name__ == "__main__":
    for spec in [((.55, 2), (1., 1)), ((.55, 6), (1., 1)), ((.2, 24), (.55, 6)), ((.35, 8), (2., 2)), ((1.3, 2), (1.8, 2))]:
        Q, pi, size, r, value = generator(spec, (1., 2.))
        stats, cost = measure(Q, pi, size)
        assert abs(pi @ Q).max() < 1e-10 and abs(cost - value) < 1e-10
        assert all(abs(m - t) < 1e-9 and abs(v - b[0]) < 1e-9 for (m, v), t, b in zip(stats, (1., 2.), spec))
        print(f"(variance, states) {spec}: least cost per change of letter {value:.6f}, reached by a ring")

    rng = np.random.default_rng(0)
    worst, used = math.inf, 0
    for _ in range(30000):
        a, b = rng.integers(1, 5), rng.integers(1, 5)
        n = a + b
        Q = np.exp(rng.normal(0, rng.uniform(.2, 2.5), (n, n)))
        if n > 2 and rng.random() < .7:  # push the chain round a cycle, where low variance is found
            i = np.arange(n)
            Q[i, (i + 1) % n] *= math.exp(rng.uniform(0, 5))
        Q[np.diag_indices(n)] = 0
        Q[np.diag_indices(n)] = -Q.sum(1)
        pi = np.linalg.lstsq(np.vstack([Q.T, np.ones(n)]), np.r_[np.zeros(n), 1], rcond=None)[0]
        stats, cost = measure(Q, pi, a)
        v = [s[1] for s in stats]
        if min(v) > .995:
            continue
        used += 1
        # Treat a variance of 1 up to rounding as 1.
        bound = optimum([(1. if abs(x - 1) < 1e-9 else x, k) for x, k in zip(v, (a, b))])[1]
        worst = min(worst, cost / bound)
    assert worst > 1 - 1e-9
    print(f"{used} random chains below variance 1: smallest cost / bound = {worst:.4f}")

    # Three states: the published two-state constant 2^(2/3) cannot be the best one.
    r = 1 - 1e-7
    v, cost = (3 - r*r) / (3 + r*r), 3 * r * math.atanh(r)
    c = (v - .5) * math.exp(2 * cost / 3)
    assert abs(c - 1.5) < 1e-5 and c < 2 ** (2 / 3)
    print(f"three-state ring: constant {c:.5f}, below 2^(2/3) = {2**(2/3):.5f}")
    print("OK")

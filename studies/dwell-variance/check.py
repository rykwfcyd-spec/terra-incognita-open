"""The formula for the least dissipation at a given dwell-time variance. Needs numpy and scipy.

Optimal chains are rebuilt and measured; random chains of any shape try to beat the bound.
The proof covers all chains; the random search is only an attempt to refute it.
"""
import math

import numpy as np
from scipy.optimize import minimize

from dwell_precision import generator, measure, optimum

def search(spec, rng, starts=8):
    """Least cost over all rates of a fully connected chain, by constrained optimisation that does not use the formula."""
    (_, a), (_, b) = spec
    n = a + b

    def chain(x):
        Q = np.zeros((n, n))
        Q[~np.eye(n, dtype=bool)] = np.exp(x)
        Q[np.diag_indices(n)] = -Q.sum(1)
        pi = np.linalg.solve(np.vstack([Q.T[:-1], np.ones(n)]), np.r_[np.zeros(n - 1), 1.])
        return measure(Q, pi, a)

    fixed = [{"type": "eq", "fun": lambda x, i=i, v=v: chain(x)[0][i][1] - v} for i, (v, _) in enumerate(spec) if v is not None]
    best = math.inf
    for _ in range(starts):
        r = minimize(lambda x: chain(x)[1], rng.normal(0, 1, n * (n - 1)), method="SLSQP", constraints=fixed,
                     bounds=[(-14, 14)] * (n * (n - 1)), options={"maxiter": 600, "ftol": 1e-13})
        if max(abs(c["fun"](r.x)) for c in fixed) < 1e-8:
            best = min(best, r.fun)
    return best


if __name__ == "__main__":
    for spec in [((.55, 2), (1., 1)), ((.55, 6), (1., 1)), ((.2, 24), (.55, 6)), ((.35, 8), (2., 2)), ((1.3, 2), (1.8, 2))]:
        Q, pi, size, r, value = generator(spec, (1., 2.))
        stats, cost = measure(Q, pi, size)
        assert abs(pi @ Q).max() < 1e-10 and abs(cost - value) < 1e-10
        assert all(abs(m - t) < 1e-9 and abs(v - b[0]) < 1e-9 for (m, v), t, b in zip(stats, (1., 2.), spec))
        print(f"(variance, states) {spec}: least cost per change of letter {value:.6f}, reached by a {'ring' if max(v for v, _ in spec) <= 1 else 'chain with a two-state mixture'}")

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

    rng = np.random.default_rng(3)
    for spec in [((.6, 2), (None, 1)), ((.75, 2), (.8, 2)), ((.45, 3), (None, 1)), ((.6, 3), (None, 1)), ((.6, 3), (.8, 2))]:
        value = optimum([(1. if v is None else v, n) for v, n in spec])[1]
        found = search(spec, rng)
        assert abs(found / value - 1) < 1e-6
        print(f"(variance, states) {spec}: optimisation over all rates finds {found:.6f}, formula {value:.6f}", flush=True)

    # Three states: the published two-state constant 2^(2/3) cannot be the best one.
    r = 1 - 1e-7
    v, cost = (3 - r*r) / (3 + r*r), 3 * r * math.atanh(r)
    c = (v - .5) * math.exp(2 * cost / 3)
    assert abs(c - 1.5) < 1e-5 and c < 2 ** (2 / 3)
    print(f"three-state ring: constant {c:.5f}, below 2^(2/3) = {2**(2/3):.5f}")
    print("OK")

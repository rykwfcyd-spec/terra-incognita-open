"""Least cost with the two visible decay rates, on a grid of exit rates, without using the criterion.

By the reduction in ../no-cheapest-machine/proofs/two-rates.md, sections 1 and 2, a machine is a set of
exit rates x with flows between neighbours and with A. The flow ratios are added as columns of a linear
programme. Every value found is the cost of an actual machine.
"""
import math

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.sparse import csc_matrix


def J(p, q):
    return (p - q) * np.log(p / q)


def best_ratio(u, v):
    """The k that maximises k*u + v - J(k, 1), and the maximum."""
    lo, hi = np.full_like(u, -40.), np.full_like(u, 40.)
    for _ in range(80):
        m = (lo + hi) / 2
        up = u > m + 1 - np.exp(-m)
        lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    k = np.exp((lo + hi) / 2)
    return k, k * u + v - J(k, 1)


def criterion(r, tau):
    th = r / (tau - r)
    g = (2 * math.atanh(r) + math.atanh(r / tau) - th) / r
    return 1 - ((1 + r) * th) ** 2 / r - ((1 - r * r) * g / 2) ** 2


def saving(r, tau, size=31, rounds=12):
    f, M = 1 - r * r, 1 + 2 * tau + r * r
    three = 4 * r * math.atanh(r) + 2 * r * math.atanh(r / tau)
    x = np.unique(np.r_[np.linspace(max(1e-3, 1 - 2.2 * r), min(1 + 2.2 * r, 1 + tau), size), 1 - r, 1 + r])
    n = len(x)
    p = x * x - 2 * (1 + tau) * x + M
    a, b = np.searchsorted(x, [1 - r - 1e-12, 1 + r - 1e-12])
    I, K = np.r_[np.arange(n - 1), a], np.r_[np.arange(1, n), b]
    links, d = len(I), x[np.r_[np.arange(1, n), b]] - x[np.r_[np.arange(n - 1), a]]
    inner = [(np.arange(links), np.full(links, t)) for t in np.exp(np.linspace(-1.5, 4.5, 121))]
    inner.append((np.array([links - 1]), np.array([(tau + r) / (tau - r)])))
    outer = [(np.arange(n), np.full(n, t)) for t in np.exp(np.linspace(-4, 4, 161))]
    outer.append((np.array([a, b]), np.array([(1 + r) / (1 - r), (1 - r) / (1 + r)])))
    for it in range(rounds):
        e, k = (np.concatenate(v) for v in zip(*inner))
        s, t = (np.concatenate(v) for v in zip(*outer))
        c1, c2 = np.arange(len(e)), len(e) + np.arange(len(s))
        i, j, D = I[e], K[e], d[e]
        rows = np.concatenate([i, j, n + i, n + j, s, n + s, 0 * s + 2 * n, 0 * s + 2 * n + 1])
        cols = np.concatenate([c1] * 4 + [c2] * 4)
        vals = np.concatenate([(k - 1) / (1 + k), (1 - k) / (1 + k), k * D / (1 + k), -D / (1 + k), (1 - t) / (1 + t),
                               -p[s] / x[s] / (1 + t), t / (1 + t), t * x[s] / (1 + t)])
        A = csc_matrix((vals, (rows, cols)), shape=(2 * n + 2, len(e) + len(s)))
        done = linprog(np.r_[J(k, 1) / (1 + k), J(t, 1) / (1 + t)], A_eq=A, b_eq=np.r_[np.zeros(2 * n), 1, f], method="highs")
        assert done.status == 0
        y = done.eqlin.marginals
        P, Q, g, h = y[:n], y[n:2 * n], y[2 * n], y[2 * n + 1]
        k1, v1 = best_ratio(P[I] - P[K] + Q[I] * d, P[K] - P[I] - Q[K] * d)
        k2, v2 = best_ratio(-P + g + h * x, P - p / x * Q)
        if max(v1.max(), v2.max()) < 1e-8:
            break
        for w in (1, 1 + .03 * .6 ** it, 1 - .03 * .6 ** it):
            inner.append((np.arange(links), k1 * w))
            outer.append((np.arange(n), k2 * w))
    return three - done.fun


def compare():
    for r, low, high in ((.6, 1.8, 2.6), (.3, 1.6, 2.2)):
        limit = brentq(lambda t: criterion(r, t), r + .05, 50)
        one, two = saving(r, low), saving(r, high)
        assert low < limit < high and one > 1e-6 and two < 1e-6
        print(f"r={r}: threshold {limit:.5f}; saving {one:.2e} at tau={low}, {two:.1e} at tau={high}")


if __name__ == "__main__":
    compare()

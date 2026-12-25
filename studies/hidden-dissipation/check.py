"""Finite checks for the three dissipation results. NumPy only, about a minute.

The absence of a finite equilibrium machine is proved in lean/. The lower
bounds over all finite machines and the statements "no finite machine reaches
the infimum" are proved in proofs/. No finite calculation settles them.
"""
from itertools import permutations
from math import atanh

import numpy as np

import dissipation_scale as scale
import vanishing_dissipation as first


def evolve(Q, v, t):
    """exp(tQ) v by uniformisation."""
    top = -Q.diagonal().min()
    steps = int(np.ceil(top * t))
    for _ in range(steps):
        term, total, h = v, v, t / steps
        for k in range(1, 30):
            term = h / k * (Q @ term)
            total = total + term
        v = total
    return v


def probability(Q, pi, label, word, gaps):
    v = (label == word[-1]).astype(float)
    for s, t in zip(word[-2::-1], gaps):
        v = (label == s) * evolve(Q, v, t)
    return pi @ v


def with_third_symbol(Q, pi, color, rho):
    """Add the two hidden states that both show the letter H."""
    sign = 2 * color - 1
    lam = np.where(sign > 0, 1 / (2 * pi[sign > 0].sum()), 1 / (2 * pi[sign < 0].sum()))
    n = len(Q)
    R = np.zeros((n + 2, n + 2))
    R[:n, :n] = Q - np.diag(lam)
    for k, tau in enumerate((1, -1)):
        R[:n, n + k] = lam * (1 + rho * tau * sign) / 2
        R[n + k, :n] = lam * (1 - rho * tau * sign) * pi
        R[n + k, n + k] = -1
    p = np.r_[pi / 2, .25, .25]
    assert abs(R.sum(1)).max() < 1e-11 and abs(p @ R).max() < 1e-13
    return R, p, np.r_[color, 2, 2]


def cost(Q, p):
    F = p[:, None] * Q
    a, b = np.nonzero(np.triu(F > 0, 1))
    return (F[a, b] - F[b, a]) @ np.log(F[a, b] / F[b, a])


def boundary_test(rng, trials=20000):
    """Random chains: cost of the edges into and out of H against the bound."""
    worst, used = np.inf, 0
    for _ in range(trials):
        nx, nh = rng.integers(2, 5), rng.integers(1, 4)
        n = nx + nh
        Q = np.exp(rng.normal(0, rng.uniform(.3, 3), (n, n)))
        Q[np.diag_indices(n)] = 0
        Q[np.diag_indices(n)] = -Q.sum(1)
        p = np.linalg.lstsq(np.vstack([Q.T, np.ones(n)]), np.r_[np.zeros(n), 1], rcond=None)[0]
        F = p[:, None] * Q
        letter = np.where(np.arange(nx) % 2, 1, -1)
        after = np.linalg.solve(-Q[nx:, nx:], Q[nx:, :nx] @ letter)
        inward, outward = F[:nx, nx:], F[nx:, :nx].T
        r = inward.sum()
        c = letter @ inward @ after / r
        if c < 0:
            used += 1
            rho = np.sqrt(-c)
            paid = ((inward - outward) * np.log(inward / outward)).sum()
            worst = min(worst, paid / (4 * r * rho * atanh(rho)))
    return worst, used


def corner_test(rng, trials=100000):
    """Inequality (6) of dissipation-scale.md on random admissible points."""
    G = np.array(list(permutations((0, 1, 3))))
    P = rng.normal(size=(trials, 3)) * rng.choice([.01, .05, .3, 1], size=(trials, 1))
    P[::2] += np.eye(3)[rng.integers(3, size=len(P[::2]))]
    P += (1 - P.sum(1, keepdims=True)) / 3
    P = P[(P @ G.T >= 0).all(1)]
    near = np.abs(P[:, None] - np.eye(3)).sum(2).min(1)
    return ((1 - (P**2).sum(1)) / (near / 6)).min()


if __name__ == "__main__":
    rng = np.random.default_rng(0)
    machines = []
    for module, build, power in ((first, first.base_chain, 3), (scale, scale.build, 6)):
        for n in (29, 70):
            parts = build(n)
            Q, pi, _, _, A, _, _ = first.binary(*parts[:-1])
            error = max(first.check(*parts[:-1]), first.check(*first.binary(*parts[:-1])[:-1]))
            s = cost(Q, pi)
            assert s > 0 and error < 1e-11
            print(f"m^-{power} family, {len(Q)} states: dissipation {s:.6g}, n^{power} x dissipation = {n**power * s:.5g}")
            machines.append((Q, pi, A, s))
    assert machines[1][3] < machines[0][3] / 10 and machines[3][3] < machines[2][3] / 100

    gap = 0
    for _ in range(12):
        size = rng.integers(2, 6)
        word, gaps = rng.integers(0, 2, size), rng.uniform(.02, .6, size - 1)
        p = [probability(Q, pi, A, word, gaps) for Q, pi, A, _ in machines]
        back = probability(*machines[0][:3], word[::-1], gaps[::-1])
        gap = max(gap, np.ptp(p), abs(back - p[0]))
    assert gap < 1e-11
    print(f"12 random readings: all four machines and the reversed record agree to {gap:.1g}")

    rho = .5
    floor = 2 * rho * atanh(rho)
    three = [with_third_symbol(Q, pi, A, rho) + (s,) for Q, pi, A, s in machines[2:]]
    for Q, p, _, s in three:
        total = cost(Q, p)
        assert abs(total - floor - s / 2) < 1e-11 and total > floor
        print(f"three letters, {len(Q)} states: dissipation - log(3)/2 = {total - floor:.6g}")
    gap = 0
    for _ in range(8):
        size = rng.integers(2, 6)
        word, gaps = rng.integers(0, 3, size), rng.uniform(.02, .6, size - 1)
        p = [probability(*m[:3], word, gaps) for m in three]
        gap = max(gap, np.ptp(p), abs(probability(*three[0][:3], word[::-1], gaps[::-1]) - p[0]))
    assert gap < 1e-11
    print(f"8 random three-letter readings agree, also reversed, to {gap:.1g}")

    worst, used = boundary_test(rng)
    assert worst > 1 - 1e-9
    print(f"boundary bound held on {used} random chains, smallest ratio {worst:.6f}")
    worst = corner_test(rng)
    assert worst >= 1
    print(f"corner inequality held on random points, smallest ratio {worst:.4f}")
    print("OK")

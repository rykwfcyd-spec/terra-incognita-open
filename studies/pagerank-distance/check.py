"""Personalized PageRank on networks where all points look alike: can distance 2 beat distance 1? Needs numpy."""
from math import sqrt

import numpy as np

PAIR = np.array([[0, 1], [1, 0]])


def doubled(a):
    """Two copies of a network, each point joined to its copy."""
    return np.kron(a, np.eye(2)) + np.kron(np.eye(len(a)), PAIR)


def party(m):
    """2m points, each joined to all but its one opposite."""
    a = 1 - np.eye(2 * m)
    return a - np.kron(np.eye(m), PAIR)


def sides(m):
    return np.kron(PAIR, np.ones((m, m)))


def degree_four():
    """Seven copies of K33; point j on the left of copy i is also joined to point j on the right of copy i + (1, 2 or 4)."""
    a = np.kron(np.eye(7), sides(3))
    for i in range(7):
        for j, s in enumerate((1, 2, 4)):
            x, y = 6 * i + j, 6 * ((i + s) % 7) + 3 + j
            a[x, y] = a[y, x] = 1
    return a


def pagerank(a, alpha):
    return alpha * np.linalg.inv(np.eye(len(a)) - (1 - alpha) * a / a.sum(1)[:, None])


def lead(a, alpha, start=0):
    """Best score among points not joined to the start, minus the worst score among its neighbours."""
    p = pagerank(a, alpha)[start]
    far = a[start] == 0
    far[start] = False
    return p[far].max() - p[a[start] == 1].min()


def turning(a):
    lo, hi = 1e-6, .9
    if lead(a, lo) <= 0:
        return 0
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if lead(a, mid) > 0 else (lo, mid)
    return lo


if __name__ == "__main__":
    for m in (3, 4, 5, 8, 20):
        a = doubled(party(m))
        for x in (.05, .15, .3, .6):
            f = x * (1 - x) * (2 * m - 1) * (2 * m - 6 - (4 * m - 7) * x) / ((2 * m - 2 + x) * (2 * m + 2 - 3 * x) * (2 + (2 * m - 3) * x))
            assert abs(lead(a, x) - f) < 1e-12
        t = turning(a)
        assert abs(t - 2 * (m - 3) / (4 * m - 7)) < 1e-6
        print(f"first family, {len(a)} points: distance 2 ahead for restart probability below {t:.4f}")
    for m in (4, 5, 8, 40):
        t = turning(doubled(sides(m)))
        f = (3 * m * m - 3 * m - 4 - (m + 1) * sqrt(m * (5 * m - 8))) / (2 * (m * m - m - 1))
        assert abs(t - max(f, 0)) < 1e-6
        print(f"second family, {4 * m} points: below {t:.4f}")
    a = degree_four()
    assert (a.sum(1) == 4).all()
    p = np.sort(pagerank(a, .003), 1)
    assert np.allclose(p, p[0])
    t = turning(a)
    assert abs(t - .005485) < 1e-5
    print(f"four links per point, {len(a)} points: below {t:.6f}")
    print("OK")

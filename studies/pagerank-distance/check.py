"""Personalized PageRank on networks where all points look alike: can distance 2 beat distance 1? Needs numpy."""
from itertools import permutations, product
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


TWELVE = [(0, 1), (0, 3), (0, 4), (0, 7), (0, 8), (1, 5), (1, 6), (1, 9), (1, 10), (2, 3), (2, 5), (2, 6), (2, 9), (2, 10), (3, 7),
          (3, 8), (3, 11), (4, 5), (4, 7), (4, 8), (4, 11), (5, 9), (5, 10), (6, 7), (6, 9), (6, 10), (7, 11), (8, 9), (8, 11), (10, 11)]


def network(n, links):
    a = np.zeros((n, n))
    for i, j in links:
        a[i, j] = a[j, i] = 1
    return a


def same_position(a):
    """Is there a symmetry taking point 0 to every other point? Search by backtracking."""
    n = len(a)

    def extend(image):
        k = len(image)
        if k == n:
            return True
        return any(all(a[k, i] == a[v, image[i]] for i in range(k)) and extend(image + [v]) for v in range(n) if v not in image)

    return all(extend([v]) for v in range(n))


def groups(n):
    """Multiplication tables of all groups with n <= 15 elements; element 0 is the identity."""
    def table(elements, times):
        at = {x: i for i, x in enumerate(elements)}
        return np.array([[at[times(x, y)] for y in elements] for x in elements])

    def cyclic(*sizes):
        return table(list(product(*map(range, sizes))), lambda x, y: tuple((a + b) % s for a, b, s in zip(x, y, sizes)))

    def twisted(m, square):
        """Pairs (r, s): the second generator inverts the first and has the given square."""
        return table(list(product(range(m), range(2))), lambda x, y: ((x[0] + (-1) ** x[1] * y[0] + square * (x[1] & y[1])) % m, x[1] ^ y[1]))

    out = [cyclic(n)]
    out += [cyclic(*s) for s in {4: [(2, 2)], 8: [(4, 2), (2, 2, 2)], 9: [(3, 3)], 12: [(6, 2)]}.get(n, [])]
    if n % 2 == 0 and n >= 6:
        out.append(twisted(n // 2, 0))
    if n in (8, 12):
        out.append(twisted(n // 2, n // 4))
    if n == 12:
        even = [p for p in permutations(range(4)) if sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4)) % 2 == 0]
        out.append(table(even, lambda x, y: tuple(x[i] for i in y)))
    return out


def all_networks(n):
    """Every network with n <= 15 points in the same position, many of them repeatedly."""
    for g in groups(n):
        inverse = (g == 0).argmax(1)
        steps = sorted({tuple(sorted({x, int(inverse[x])})) for x in range(1, n)})
        for mask in range(1, 1 << len(steps)):
            chosen = [x for i, s in enumerate(steps) if mask >> i & 1 for x in s]
            a = np.zeros((n, n))
            a[np.arange(n)[:, None], g[:, chosen]] = 1
            yield a

    def pairs(m, meet):  # points are pairs from m letters, linked by the size of their overlap
        p = [set(x) for x in product(range(m), repeat=2) if x[0] < x[1]]
        return np.array([[float(len(x & y) == meet) for y in p] for x in p])

    extra = {10: [pairs(5, 0)], 15: [pairs(6, 1)]}.get(n, [])
    if n == 15:
        links = [(i, j) for i in range(10) for j in range(i) if pairs(5, 0)[i, j]]
        extra.append(np.array([[float(len({*x} & {*y}) == 1) for y in links] for x in links]))
    for a in extra:
        yield a
        yield 1 - np.eye(n) - a


def ahead(a, grid):
    n, d = len(a), a[0].sum()
    if d == n - 1:
        return False
    b = np.zeros((n, 1))
    b[0] = 1
    p = np.linalg.solve(np.eye(n) - (1 - grid)[:, None, None] * a / d, np.broadcast_to(b, (len(grid), n, 1)))[:, :, 0]
    far = a[0] == 0
    far[0] = False
    return bool((p[:, far].max(1) - p[:, a[0] == 1].min(1) > 1e-10).any())


if __name__ == "__main__":
    a = network(12, TWELVE)
    assert same_position(a) and (a.sum(1) == 5).all() and abs(turning(a) - .0233766) < 1e-6
    print(f"smallest network, 12 points: below {turning(a):.4f}")
    grid = np.r_[np.geomspace(1e-4, .02, 12), np.linspace(.03, .97, 30)]
    for n in range(3, 16):
        found = [b for b in all_networks(n) if ahead(b, grid)]
        assert bool(found) == (n == 12)
        assert all(np.allclose(np.linalg.eigvalsh(b), np.linalg.eigvalsh(a)) for b in found)
    print("up to 15 points: the effect appears on the grid only at 12 points, always with the spectrum of the network above")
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

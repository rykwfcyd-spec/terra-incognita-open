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


COUNTS = (1, 2, 2, 4, 3, 8, 4, 14, 9, 22, 8, 74, 14, 56, 48)  # OEIS A006799, including the network without links


def distinct(n):
    """One copy of every network with n points in the same position and at least one link."""
    found = {}
    for a in all_networks(n):
        m = a.astype(np.int64)
        walks = [np.eye(n, dtype=np.int64)]
        for _ in range(n):
            walks.append(walks[-1] @ m)
        key = (tuple(int(np.trace(w)) for w in walks), tuple(sorted(tuple(int(w[0, j]) for w in walks[:8]) for j in range(n))))
        same = found.setdefault(key, [])
        if not any(isomorphic(a, b) for b in same):
            same.append(a)
    return [a for same in found.values() for a in same]


def isomorphic(a, b):
    """Backtracking; point 0 may be sent to point 0 because all points have the same position."""
    n = len(a)

    def extend(image):
        k = len(image)
        return k == n or any(all(a[k, i] == b[v, image[i]] for i in range(k)) and extend(image + [v]) for v in range(n) if v not in image)

    return extend([0])


def differences(a):
    """Exact, for every restart probability in (0, 1): the scores of unlinked points minus those of neighbours of point 0.

    With t = d / (1 - alpha) > d the scores are proportional to row 0 of adj(tI - A), and det(tI - A) > 0. Each score difference is an
    integer polynomial in t - d > 0; its coefficients are returned, highest power first.
    """
    n, d = len(a), int(a[0].sum())
    m = np.array([[int(x) for x in row] for row in a], dtype=object)
    one = np.array([[int(i == j) for j in range(n)] for i in range(n)], dtype=object)
    b, rows = one, [one[0]]
    for k in range(1, n):   # Faddeev-LeVerrier
        mb = m.dot(b)
        b = mb - sum(mb[i, i] for i in range(n)) // k * one
        rows.append(b[0])
    for v in range(1, n):
        for u in range(1, n):
            if a[0, v] == 0 and a[0, u] == 1:
                c = [r[v] - r[u] for r in rows]
                for i in range(1, n):   # expand in powers of t - d
                    for j in range(1, n - i + 1):
                        c[j] += d * c[j - 1]
                yield c


def can_win(a):
    """If no coefficient is positive, the unlinked point never wins. If one is, a positive value is exhibited."""
    n, undecided = len(a), False
    for c in differences(a):
        if max(c) > 0:
            undecided = True
            for q in range(1, 1000):   # t - d = q / 100
                if sum(x * q ** (n - 1 - i) * 100**i for i, x in enumerate(c)) > 0:
                    return True
    assert not undecided
    return False


def eight_points():
    """The two connected networks with 8 points and three links each: the neighbour is strictly ahead, also in the limit t = 3."""
    for name, steps in (("ring with opposite points linked", [(1, 7, 4)] * 8), ("cube", None)):
        a = np.zeros((8, 8))
        for i in range(8):
            a[i, [(i + s) % 8 for s in steps[i]] if steps else [i ^ 1, i ^ 2, i ^ 4]] = 1
        # The determinant has a simple zero at t = 3, so the constant term is 0 and the linear one decides the limit.
        assert all(max(c) <= 0 and c[-1] == 0 and c[-2] < 0 for c in differences(a))
        print(f"8 points, {name}: every neighbour strictly ahead for all restart probabilities")


def three_links():
    """The theorem on three links, its inequalities included, on networks with up to 78 points."""
    nets = []
    for k in range(3, 40):   # generalized Petersen networks, some of which do not come from a group
        for s in range(1, (k + 1) // 2):
            if s * s % k in (1, k - 1) or (k, s) == (10, 2):
                nets.append([[(i + 1) % k, (i - 1) % k, k + i] for i in range(k)] + [[k + (i + s) % k, k + (i - s) % k, i] for i in range(k)])
    rings = len(nets)
    for m in range(3, 30):   # three reflections of a regular polygon, or a rotation and a reflection
        for i in range(1, min(m, 6)):
            for j in range(i + 1, min(m, 9)):
                nets.append([[m + (x + y) % m for y in (0, i, j)] for x in range(m)] + [[(x - y) % m for y in (0, i, j)] for x in range(m)])
        nets.append([[(x + 1) % (2 * m), (x - 1) % (2 * m), (x + m) % (2 * m)] for x in range(2 * m)])
    checked = 0
    for nb in nets:
        n = len(nb)
        a = np.zeros((n, n))
        a[np.arange(n)[:, None], nb] = 1
        assert (a == a.T).all() and (a.sum(0) == 3).all()
        if np.linalg.matrix_rank(3 * np.eye(n) - a) < n - 1:
            continue   # not connected
        checked += 1
        for lam in (1e-3, .1, .53, 3, 30):
            mu = 3 + lam
            f = np.linalg.inv(mu * np.eye(n) - a)[0]
            r, near = f[0] - f, a[0] == 1
            far = ~near
            far[0] = False
            assert abs(r[near].sum() - (1 - lam * f[0])) < 1e-8 and f[0] > mu / (mu * mu - 1) and r[near].min() > 1 / (mu + 1)
            assert r[far].min() >= 1 / mu - 1e-12 and r[near].max() < r[far].min()
    print(f"three links per point: {checked} networks ({rings} generalized Petersen), neighbours always ahead")


if __name__ == "__main__":
    a = network(12, TWELVE)
    assert same_position(a) and (a.sum(1) == 5).all() and abs(turning(a) - .0233766) < 1e-6
    print(f"smallest network, 12 points: below {turning(a):.4f}")
    for n in range(3, 16):
        nets = distinct(n)
        assert len(nets) + 1 == COUNTS[n - 1]
        winners = [b for b in nets if can_win(b)]
        assert len(winners) == (n == 12) and all(isomorphic(a, b) for b in winners)
    print("up to 15 points: every network counted (as in OEIS A006799); exact arithmetic for all restart probabilities leaves only the network above")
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
    m = 10**6
    assert abs((3 * m * m - 3 * m - 4 - (m + 1) * sqrt(m * (5 * m - 8))) / (2 * (m * m - m - 1)) - (3 - sqrt(5)) / 2) < 1e-5
    print(f"second family, large m: limit {(3 - sqrt(5)) / 2:.4f}")
    a = degree_four()
    assert (a.sum(1) == 4).all()
    p = np.sort(pagerank(a, .003), 1)
    assert np.allclose(p, p[0])
    t = turning(a)
    assert abs(t - .005485) < 1e-5
    print(f"four links per point, {len(a)} points: below {t:.6f}")
    eight_points()
    three_links()
    print("OK")

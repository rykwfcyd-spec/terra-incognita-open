"""Update order in Gibbs sampling of small Ising models: full transition matrices in floating point. Needs numpy."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb

import numpy as np


def complete(m):
    return [(i, m + j) for i in range(m) for j in range(m)]


def grid(a, b):
    return [(x * b + y, x * b + y + 1) for x in range(a) for y in range(b - 1)] + [(x * b + y, x * b + b + y) for x in range(a - 1) for y in range(b)]


CUBE = [(x, x | 1 << i) for x in range(8) for i in range(3) if not x >> i & 1]


class Model:
    def __init__(self, n, edges, beta):
        self.n = n
        spin = np.array(list(product((-1, 1), repeat=n)))
        near = np.zeros((n, n))
        for x, y in edges:
            near[x, y] = near[y, x] = 1
        field = spin @ near
        self.up, self.down = 1 / (1 + np.exp(-2 * beta * field)), 1 / (1 + np.exp(2 * beta * field))
        code = np.arange(2**n)
        self.hi = [code | 1 << (n - 1 - i) for i in range(n)]
        self.lo = [code & ~(1 << (n - 1 - i)) for i in range(n)]

    def scan(self, order):
        """Transition matrix of one sweep; only sums and products of positive numbers."""
        p = np.eye(2**self.n)
        for i in reversed(order):
            p = self.up[:, i, None] * p[self.hi[i]] + self.down[:, i, None] * p[self.lo[i]]
        return p

    def gap(self, order):
        return 1 - np.sort(abs(np.linalg.eigvals(self.scan(order))))[-2]


def crossing_time(p):
    """Mean number of sweeps from all-down to all-up, by elimination without subtraction (accurate for tiny rates)."""
    a = p.copy()
    n = len(a)
    t = np.ones(n)
    keep = [0, n - 1]
    for k in [k for k in range(n - 1, -1, -1) if k not in keep]:
        rest = np.r_[0:k, n - 1]
        out = a[k, rest].sum()
        w = a[rest, k] / out
        a[np.ix_(rest, rest)] += np.outer(w, a[k, rest])
        t[rest] += w * t[k]
    return t[0] / a[0, n - 1]


def turn(n, edges, one, two, lo, hi):
    """Inverse temperature at which order `one` overtakes order `two`."""
    f = lambda b: (lambda m: m.gap(one) - m.gap(two))(Model(n, edges, b))
    assert f(lo) < 0 < f(hi)
    for _ in range(30):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if f(mid) > 0 else (mid, hi)
    return lo


def seidel(n, edges, order, c):
    """Convergence factor of the Gaussian counterpart (Gauss-Seidel sweep)."""
    near = np.zeros((n, n))
    for x, y in edges:
        near[x, y] = near[y, x] = c
    p = np.eye(n)
    for i in order:
        g = np.eye(n)
        g[i] = near[i]
        p = g @ p
    return max(abs(np.linalg.eigvals(p)))


def classes(n, edges, beta):
    m, out = Model(n, edges, beta), {}
    for rest in permutations(range(1, n)):
        out.setdefault(round(m.gap((0, *rest)), 9), (0, *rest))
    return dict(sorted(out.items()))


def limit(word):
    """Mean number of places where a chosen B is followed by a chosen A, for k + 1 random points of each side (m = 2k + 1)."""
    m = len(word) // 2
    k, total = m // 2, 0
    for p in (p for p in range(2 * m) if word[p] == "B"):
        i = j = 0
        for y in (word + word)[p + 1:p + 2 * m]:
            if y == "A":
                total += comb(m - 1 - i, k) * comb(m - 1 - j, k)
                i += 1
            else:
                j += 1
    return Fraction(total, comb(m, k) ** 2)


def alternating_limit(m):
    k = m // 2
    return Fraction(m * sum(comb(j, k) ** 2 for j in range(k, 2 * k + 1)), comb(m, k) ** 2)


def by_choice(word):
    """The same mean by listing all choices."""
    m = len(word) // 2
    side = {c: [p for p in range(2 * m) if word[p] == c] for c in "AB"}
    count = total = 0
    for u in combinations(side["A"], m // 2 + 1):
        for v in combinations(side["B"], m // 2 + 1):
            s = "".join(word[p] for p in sorted(u + v))
            total += (s + s[0]).count("BA")
            count += 1
    return Fraction(total, count)


def words(m):
    """Every cyclic order of m letters A and m letters B, starting with A."""
    for c in combinations(range(1, 2 * m), m - 1):
        yield "".join("A" if i == 0 or i in c else "B" for i in range(2 * m))


def cold_limit():
    for m in (3, 5, 7, 9):
        two, alt = "A" * m + "B" * m, "AB" * m
        turns = lambda w: {w[i:] + w[:i] for i in range(2 * m)}
        value = {w: limit(w) for w in words(m)}
        assert limit(alt) == alternating_limit(m) == max(value.values()) and min(value.values()) == 1
        assert {w for w, x in value.items() if x == limit(alt)} <= turns(alt) and {w for w, x in value.items() if x == 1} <= turns(two)
        if m <= 5:
            assert all(by_choice(w) == x for w, x in value.items())
        print(f"K{m}{m}, cold limit over all {len(value)} orders: two-block slowest (1), alternating fastest ({limit(alt)} = {float(limit(alt)):.3f})")
    for m in (101, 1001):
        print(f"m = {m}: alternating limit minus m/3 = {float(alternating_limit(m) - Fraction(m, 3)):.4f} (16/27 = {16 / 27:.4f})")
        assert abs(alternating_limit(m) - Fraction(m, 3) - Fraction(16, 27)) < Fraction(1, m)


def cold_rates():
    """The limit against passage times from the full transition matrix, for random orders."""
    rng, worst = np.random.default_rng(1), 0
    for m, beta, number in ((3, 6, 20), (5, 5, 4)):
        model = Model(2 * m, complete(m), beta)
        block = crossing_time(model.scan(range(2 * m)))
        for _ in range(number):
            o = rng.permutation(2 * m)
            worst = max(worst, abs(block / crossing_time(model.scan(o)) / float(limit("".join("A" if i < m else "B" for i in o))) - 1))
    print(f"24 random orders on K33 and K55: passage rates agree with the limit to {worst:.1e}")
    assert worst < 1e-3


if __name__ == "__main__":
    block = {m: list(range(2 * m)) for m in (3, 4, 5)}
    alt = {m: [x for i in range(m) for x in (i, m + i)] for m in block}
    for name, n, e, one, two, lo, hi, expect in (
            ("K33", 6, complete(3), alt[3], block[3], .2, 1, .418982), ("K44", 8, complete(4), alt[4], block[4], .2, .5, .300605),
            ("cube", 8, CUBE, [0, 1, 3, 2, 6, 7, 5, 4], [0, 3, 5, 6, 1, 2, 4, 7], .3, .9, .491813)):
        b = turn(n, e, one, two, lo, hi)
        print(f"{name}: alternating order overtakes the two-block order at beta = {b:.6f}", flush=True)
        assert abs(b - expect) < 2e-5
    c = classes(6, complete(3), 1.0)
    print("K33 at beta 1, gap per class of orders:", {k: v for k, v in c.items()})
    red = Model(6, grid(2, 3), 1.0).gap([0, 2, 4, 1, 3, 5])
    g = classes(6, grid(2, 3), 1.0)
    print(f"grid 2x3 at beta 1: two-block {red:.6f}, classes {list(g)}")
    assert len(c) == 3 and abs(min(g) - red) < 1e-8
    for x in (.05, .15, .25, .3, .33):
        assert seidel(6, complete(3), block[3], x) < seidel(6, complete(3), alt[3], x)
    print("Gaussian counterpart on K33: the two-block order is faster at every tested coupling")
    for m, energy, betas, expect in ((3, 10, (2, 4, 6), (36, 60)), (4, 16, (2, 3, 4), (60, 72.9155)), (5, 26, (2, 3, 5), (400, 920))):
        for beta in betas:
            model = Model(2 * m, complete(m), beta)
            c = [2 / crossing_time(model.scan(o)) * np.exp(beta * energy) for o in (block[m], alt[m])]
            print(f"K{m}{m} beta {beta}: (2 / mean passage time) x exp({energy} beta) = {c[0]:.4f} two-block, {c[1]:.4f} alternating, ratio {c[1] / c[0]:.5f}", flush=True)
        assert np.allclose(c, expect, rtol=1e-3)
    cold_limit()
    cold_rates()
    print("OK")

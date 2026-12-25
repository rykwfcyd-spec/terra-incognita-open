"""Marks on nameless services: blind marking against marking while looking. Needs numpy."""
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations

import numpy as np


def sharing(m, twist):
    """Services: 3i and 3i+1 are the side services after rung i, 3i+2 is rung i. Pairs that share a server."""
    pairs = set()
    for i in range(m):
        for side in (0, 1):
            back = side ^ (twist and i == 0)
            here = (3 * i + side, 3 * i + 2, 3 * ((i - 1) % m) + back)
            pairs |= {tuple(sorted((here[x], here[y]))) for x, y in ((0, 1), (0, 2), (1, 2))}
    return sorted(pairs)


def profile(n, pairs, c):
    """For every marking with c values: class sizes and sharing pairs by classes. Returns {counts: number of markings per size}."""
    code = np.arange(c**n)
    marks = np.stack([(code // c**i % c).astype(np.int8) for i in range(n)])
    key = np.zeros(c**n, np.int64)
    for a in range(c - 1):
        key = key * (n + 1) + (marks == a).sum(0)
    for a in range(c):
        for b in range(a, c):
            if (a, b) != (c - 1, c - 1):
                count = np.zeros(c**n, np.int64)
                for x, y in pairs:
                    count += ((marks[x] == a) & (marks[y] == b)) | ((marks[x] == b) & (marks[y] == a))
                key = key * (len(pairs) + 1) + count
    return Counter(dict(zip(*(x.tolist() for x in np.unique(key, return_counts=True)))))


def blind():
    nine_services()
    for m in range(3, 7):
        n = 3 * m
        a, b = (profile(n, sharing(m, t), 2) for t in (0, 1))
        size = (2 * n + 1) ** 2   # the key starts with the number of services marked 0
        for q in (F(1, 2), F(1, 5)):
            tv = sum(abs(a[k] - b[k]) * q ** (k // size) * (1 - q) ** (n - k // size) for k in a | b) / 2
            assert tv == (2 * q * (1 - q)) ** m, (m, q, tv)
        print(f"  2 values, m={m}: distance exactly [2q(1-q)]^m for q = 1/2 and 1/5", flush=True)
    for m in (3, 4):
        a, b = (profile(3 * m, sharing(m, t), 3) for t in (0, 1))
        tv = F(sum(abs(a[k] - b[k]) for k in a | b), 2 * 3 ** (3 * m))
        print(f"  3 values, m={m}: distance {tv} = {float(tv):.5f}, limit (2/3)^m = {(2 / 3) ** m:.5f}", flush=True)
        assert 0 < tv < F(2, 3) ** m


def nine_services():
    """All nine services of the 3-rung ladder at once: how often does exactly one stop, among the 64 server configurations?"""
    counts = []
    for twist in (0, 1):
        edges = [(2 * i, 2 * i + 1) for i in range(3)]
        edges += [(2 * i + z, 2 * ((i + 1) % 3) + (z ^ (twist and i == 2))) for i in range(3) for z in (0, 1)]
        stopped = [sum(x >> a & x >> b & 1 for a, b in edges) for x in range(64)]
        counts.append([stopped.count(k) for k in range(10)])
    assert (counts[0][1], counts[1][1]) == (15, 9)
    assert F(sum(abs(a - b) for a, b in zip(*counts)), 128) == F(1, 8)
    print("  nine services at once, m=3: exactly one stops in 15 and 9 of 64 configurations, distance 1/8")


GRAPHS = (1, 1, 2, 4, 11, 34, 156, 1044, 12346)     # OEIS A000088, by number of points


def subsets(n):
    return np.arange(1 << n)[:, None] >> np.arange(n) & 1


def small_graphs():
    """Do two mark values tell all graphs with up to 8 points apart by pairs, blindly? And with marks made while looking?"""
    graphs = [np.zeros((1, 1), int)]
    for n in range(2, 9):
        near, s, found = subsets(n - 1), subsets(n), {}
        for old in graphs:      # add one point in every possible way
            g = np.zeros((len(near), n, n), int)
            g[:, :-1, :-1], g[:, -1, :-1], g[:, :-1, -1] = old, near, near
            both = np.einsum("si,gij,sj->gs", s, g, s, optimize=True) // 2
            one = np.einsum("si,gij->gs", s, g) - 2 * both
            for law, a in zip(np.sort((s.sum(1) * 64 + both) * 64 + one, 1), g):
                w = a @ a
                x = w @ a
                d = a.sum(1)
                fine = tuple(sorted((d[i], x[i, i], tuple(sorted(zip(w[i], a[i], d, x[i])))) for i in range(n)))
                found.setdefault(law.tobytes(), {}).setdefault(fine, a)
        graphs = [a for same in found.values() for a in same.values()]
        assert len(graphs) == GRAPHS[n] and (len(found) == GRAPHS[n]) == (n < 8)
        print(f"  {n} points: {len(graphs)} graphs, {len(found)} different laws of blind marks", flush=True)
    hidden = [p for same in found.values() for p in combinations(same.values(), 2)]
    assert all(separable(a, b) for a, b in hidden)
    print(f"  {len(hidden)} pairs with 8 points are hidden from blind marks; marks made while looking separate all of them")


def separable(a, b, prime=2147483629):
    """Is there a history of moves (mark a random unmarked point, clear a random marked one) whose probability differs on a and b?

    After each move the observer knows how many points are marked and how many marked pairs are joined. The vectors below carry the
    probability of a history, split by the hidden set of marked points, up to a factor that depends only on the moves. Arithmetic is
    modulo a prime, so a difference found is a true difference.
    """
    s = subsets(8)
    size = len(s)
    up = np.array([[(x | y) == y and (x ^ y).bit_count() == 1 for y in range(size)] for x in range(size)], int)
    seen = np.concatenate([s.sum(1) * 64 + np.einsum("si,ij,sj->s", s, g, s) // 2 for g in (a, b)])
    start = np.zeros(2 * size, int)
    start[0] = start[size] = 1
    basis, todo = {}, [(0, start)]
    for label, v in todo:
        rows = basis.setdefault(label, [])
        for i, r in rows:
            v = (v - v[i] * r) % prime
        if not v.any():
            continue
        i = np.flatnonzero(v)[0]
        v = v * pow(int(v[i]), -1, prime) % prime
        if (v[:size].sum() - v[size:].sum()) % prime:
            return True
        rows.append((i, v))
        for move in (up, up.T):
            w = np.concatenate([v[:size] @ move, v[size:] @ move]) % prime
            todo += [(m, np.where(seen == m, w, 0)) for m in np.unique(seen[w > 0])]
    return False


class World:
    """The observer handles marks only. `roles` maps a mark value to its single holder; the holder is never shown."""

    def __init__(self, m, twist, rng):
        self.n, self.rng, self.roles, self.rounds, self.values = 3 * m, rng, {}, 0, 1
        self.adj = np.zeros((self.n, self.n), bool)
        for x, y in sharing(m, twist):
            self.adj[x, y] = self.adj[y, x] = True
        self.pairs = self.n * (self.n - 1) // 2

    def compare(self, x, others, times):
        """Watch until each pair of marks was drawn about `times` times. A pair sharing a server disagrees in 1/4, else in 3/8 of the rounds."""
        rounds = times * self.pairs
        self.rounds += rounds
        k = len(others)
        seen = self.rng.multinomial(rounds, [1 / self.pairs] * k + [1 - k / self.pairs])[:k]
        p = [.25 if self.adj[self.roles[x], self.roles[o]] else .375 for o in others]
        return self.rng.binomial(seen, p) / seen < .3125

    def mark_random(self, value):
        """Wait for a round with an unmarked service and mark it."""
        self.erase(value)
        taken = set(self.roles.values())
        free = [s for s in range(self.n) if s not in taken]
        miss = len(taken) * (len(taken) - 1) / 2 / self.pairs
        self.rounds += self.rng.geometric(1 - miss)
        self.roles[value] = free[self.rng.integers(len(free))]
        self.values = max(self.values, len(self.roles) + 1)

    def erase(self, *values):
        for v in values:
            if self.roles.pop(v, None) is not None:
                self.rounds += self.rng.geometric(2 / self.n)

    def rename(self, old, new):
        self.erase(new)
        self.rounds += self.rng.geometric(2 / self.n)
        self.roles[new] = self.roles.pop(old)

    def find(self, value, near, far=()):
        """Mark an unmarked service that shares with all of `near` and none of `far`. False if none turns up."""
        want = np.array([True] * len(near) + [False] * len(far))
        for _ in range(12 * self.n):
            self.mark_random(value)
            if all((self.compare(value, near + far, t) == want).all() for t in (300, 2000)):
                return True
        self.erase(value)
        return False


def decide(w):
    """Sweep around the ladder with a fixed set of marks. Returns True for the twisted version."""
    while True:
        w.erase(*list(w.roles))
        w.mark_random("A0")
        if not (w.find("R0", ("A0",)) and w.find("B0", ("R0",), ("A0",)) and w.find("r", ("A0", "B0"))):
            continue
        a, b, steps = "A0", "B0", 0
        while True:
            if not (w.find("a+", (a, "r")) and w.find("b+", (b, "r"))):
                break
            if a == "A0":
                a, b = "a", "b"
            w.rename("a+", "a")
            w.rename("b+", "b")
            w.rename("r", "back")
            steps += 1
            if steps > 1 and w.compare("R0", ("a", "b"), 2000).all():
                return bool(w.compare("a", ("B0",), 2000)[0])
            if not w.find("r", ("a", "b")):
                break


def trial(job):
    m, seed = job
    rng = np.random.default_rng([m, seed])
    w = World(m, seed % 2, rng)
    return decide(w) == bool(seed % 2), w.rounds, w.values


def looking(sizes=(6, 12, 24, 48), trials=40):
    mean = []
    with ProcessPoolExecutor(4) as pool:
        for m in sizes:
            r = list(pool.map(trial, [(m, s) for s in range(trials)]))
            ok, rounds, values = sum(x[0] for x in r), np.mean([x[1] for x in r]), max(x[2] for x in r)
            mean.append(rounds)
            print(f"  m={m:2d}: right in {ok} of {trials}, {values} mark values, {rounds:.2e} rounds", flush=True)
            assert ok >= .95 * trials and values <= 12
    slope = np.polyfit(np.log(sizes), np.log(mean), 1)[0]
    print(f"  rounds grow like m^{slope:.2f}; blind bound with ten values at m = 48: {.9**48:.4f}")
    assert slope <= 5


if __name__ == "__main__":
    for p in sys.argv[1:] or ("blind", "graphs", "looking"):
        print(p, flush=True)
        {"blind": blind, "graphs": small_graphs, "looking": looking}[p]()
    print("OK")

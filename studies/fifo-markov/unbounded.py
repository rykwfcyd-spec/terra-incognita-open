"""Checks for unbounded.md: pages on a ring, a FIFO cache with room for all but one or two of them, and a walk that rarely skips a page."""
import random
from collections import deque

import numpy as np


def winding(order, n):
    """How many times the cyclic order runs around the ring."""
    return sum((order[(i + 1) % len(order)] - x - 1) % n + 1 for i, x in enumerate(order)) // n


def valid(order, n):
    m = len(order)
    d = [(order[(i + 1) % m] - order[i]) % n for i in range(m)]
    return all(d[i] + d[(i + 1) % m] < n for i in range(m))


def turned(order):
    i = order.index(min(order))
    return order[i:] + order[:i]


class Cache:
    """Room for n - 2 pages. The first page of the order has just been loaded, the next two are missing."""

    def __init__(self, order, n):
        self.n, self.at = n, order[0]
        self.queue, self.missing = deque(order[3:] + order[:1]), [order[1], order[2]]

    def due(self):
        return (self.at + 1) % self.n in self.missing

    def step(self, skip=False):
        self.at = (self.at + 1) % self.n
        if self.at in self.missing and not skip:
            self.missing.remove(self.at)
            self.missing.append(self.queue.popleft())
            self.queue.append(self.at)

    def order(self, laps):
        for _ in range(laps * self.n):
            self.step()
        return self.missing + list(self.queue)


def dense(n, w, rng):
    """A random valid order with winding number w in which every arc of length n / 5 has at least five pages of every lap."""
    while True:
        lap = [rng.randrange(w) for _ in range(n)]
        order = [c for v in range(w) for c in range(n) if lap[c] == v]
        if winding(order, n) == w and valid(order, n) and all(sum(lap[c % n] == v for c in range(a, a + n // 5)) >= 5 for a in range(n) for v in range(w)):
            return order, lap


def few_skips(per=150):
    """Lemmas 2 and 4: up to three skips close together keep the order of all other pages and never lower the winding number."""
    rng, rise, total = random.Random(11), 0, 0
    for w in (1, 2, 3):
        n = 60 * w
        for m in (1, 2, 3):
            for i in range(per):
                if i % 50 == 0:
                    order, _ = dense(n, w, rng)
                span = max(m + 3, rng.choice((6, n // w // 2, n // w + 3, 2 * n // w, n)))
                first = rng.randrange(3, 20)
                pick, seen, skipped, c = set(rng.sample(range(first, first + span), m)), 0, set(), Cache(order, n)
                for _ in range(n * (span * w // n + w + 4)):
                    due = c.due()
                    skip = due and seen in pick
                    if skip:
                        skipped.add((c.at + 1) % n)
                    seen += due
                    c.step(skip)
                after = c.order(3 * (w + 2))
                assert valid(after, n) and turned([x for x in after if x not in skipped]) == turned([x for x in order if x not in skipped])
                up = winding(after, n) - w
                assert up == 0 or (up, m) == (1, 3)
                rise, total = rise + up, total + 1
    print(f"skips close together: {total} cases, the order of the other pages never changes; winding number up by one in {rise}, never down")


def three_skips():
    """Lemma 3: skip c and g, then z between them one round later."""
    rng, count = random.Random(5), 0
    for w in (1, 2, 3):
        n = 100 * w
        for _ in range(30):
            order, lap = dense(n, w, rng)
            same = [x for x in order[3:n // w] if lap[x] == lap[order[3]]]
            c = rng.choice([x for x in same if x < .3 * n])
            z = rng.choice([x for x in same if c + .08 * n <= x <= c + .4 * n])
            late = [x for x in same if z + .08 * n <= x <= c + .5 * n]
            if not late:
                continue
            g, cache, stage = rng.choice(late), Cache(order, n), 0
            for t in range(n * (w + 4)):
                skip = cache.due() and stage < 3 and (cache.at + 1) % n == (c, g, z)[stage] and (stage < 2 or t > 1.05 * n)
                cache.step(skip)
                stage += skip
            after = cache.order(3 * (w + 2))
            assert stage == 3 and valid(after, n) and winding(after, n) == w + 1
            count += 1
    print(f"three skips c, g, z: the winding number rises by one in all {count} cases")


def walk(k, steps, runs=1000, seed=1):
    """Miss rates with room k and k + 1 for k + 2 pages, skip probability 1 / (k + 2), from caches filled once in ring order."""
    n, rng, r = k + 2, np.random.default_rng(seed), np.arange(runs)
    x = np.full(runs, n - 1)
    q, i, a, b = np.tile(np.arange(2, n), (runs, 1)), np.zeros(runs, int), np.zeros(runs, int), np.ones(runs, int)
    big, j, z = np.tile(np.arange(1, n), (runs, 1)), np.zeros(runs, int), np.zeros(runs, int)
    small = np.zeros((2, runs))
    large = 0
    for t in range(steps):
        x = (x + 1 + (rng.random(runs) < 1 / n)) % n
        first = x == a
        hit = np.flatnonzero(first | (x == b))
        out = q[hit, i[hit]]
        q[hit, i[hit]] = x[hit]
        i[hit] = (i[hit] + 1) % k
        a[hit] = np.where(first[hit], b[hit], a[hit])
        b[hit] = out
        miss = np.flatnonzero(x == z)
        z[miss] = big[miss, j[miss]]
        big[miss, j[miss]] = x[miss]
        j[miss] = (j[miss] + 1) % (k + 1)
        if 2 * t >= steps:
            small[int(4 * t >= 3 * steps), hit] += 1
            large += len(miss)
    half = steps - (steps + 1) // 2
    parts = small.mean(1) / (half / 2)
    return small.sum(0).mean() / half, large / runs / half, parts


def unbounded():
    few_skips()
    three_skips()
    ratios = []
    for k, steps in ((10, 20000), (20, 40000), (40, 100000), (80, 1000000)):
        s, l, parts = walk(k, steps, 1000 if k < 80 else 100)
        ratios.append(l / s)
        print(f"ring walk, room {k}: {s:.3f} misses, room {k + 1}: {l:.3f}, ratio {l / s:.2f}; third and fourth quarter {parts[0]:.4f} {parts[1]:.4f}", flush=True)
        assert abs(parts[0] / parts[1] - 1) < .03
    assert all(y > 1.3 * x for x, y in zip(ratios, ratios[1:]))


if __name__ == "__main__":
    unbounded()

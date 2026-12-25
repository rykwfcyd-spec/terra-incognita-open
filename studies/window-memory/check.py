"""Window-length study: exact orbits, tournament, noise, window shape. Needs numpy. About 30 s."""
import random
import sys

import numpy as np


def check_theorem(trials=400, seed=1):
    r, sgn = random.Random(seed), lambda z: (z > 0) - (z < 0)
    for _ in range(trials):
        w2 = r.choice(range(1, 16, 2))
        w1 = r.choice(range(1, 80, 2))
        p, lo, d = w1 + w2 + 2, (w2 + 3) // 2, (w2 + 1) // 2
        kmax = p // (w2 + 3)
        if kmax < 1:
            continue
        k = r.randint(1, kmax)
        halves = []
        for _ in range(2):
            runs = [lo] * k
            for _ in range(p // 2 - lo * k):
                runs[r.randrange(k)] += 1
            halves.append(runs)
        u = [s for a, b in zip(*halves) for s in [1] * a + [-1] * b]
        v = [-u[(t - d) % p] for t in range(p)]
        for t in range(p):
            assert sgn(sum(v[(t - j) % p] for j in range(1, w1 + 1))) == u[t]
            assert -sgn(sum(u[(t - j) % p] for j in range(1, w2 + 1))) == v[t]
        assert sum(x * y for x, y in zip(u, v)) == 2 * k * (w2 + 1) - p


def all_cycles(w1, w2):
    """Every periodic orbit of the rule, from all 2^(W1+W2) histories: {(period, payoff sum over it): number of orbits}."""
    s = np.arange(1 << (w1 + w2))
    ones = np.array([bin(x).count("1") for x in range(1 << max(w1, w2))])
    v, u = s & (1 << w1) - 1, s >> w1
    a, b = (2 * ones[v] > w1).astype(int), (2 * ones[u] < w2).astype(int)
    step = ((v << 1 | b) & (1 << w1) - 1) | ((u << 1 | a) & (1 << w2) - 1) << w1
    pay, seen, out = np.where(a == b, 1, -1), np.zeros(len(s), int), {}
    for x in range(len(s)):
        path, y = [], x
        while not seen[y]:
            seen[y] = x + 1
            path.append(y)
            y = step[y]
        if seen[y] == x + 1:
            loop = path[path.index(y):]
            key = len(loop), int(pay[loop].sum())
            out[key] = out.get(key, 0) + 1
    return out


def play(k1, k2, trials, steps, rng, eps=0.0):
    """Mean payoff of player 1 (matcher) over the second half, one value per trial. k[0] weights the latest move."""
    n = max(len(k1), len(k2))
    u = np.empty((trials, n + steps), np.float32)
    v = np.empty_like(u)
    u[:, :n] = rng.choice([-1, 1], (trials, n))
    v[:, :n] = rng.choice([-1, 1], (trials, n))
    a1, a2 = (np.asarray(k[::-1], np.float32) for k in (k1, k2))
    for t in range(n, n + steps):
        x, y = v[:, t - len(a1):t] @ a1, u[:, t - len(a2):t] @ a2
        a = np.where(x > .5, 1, np.where(x < -.5, -1, u[:, t - 1]))   # a tie keeps the previous move
        b = np.where(y > .5, -1, np.where(y < -.5, 1, v[:, t - 1]))
        if eps:
            a = np.where(rng.random(trials) < eps, rng.choice([-1, 1], trials), a)
            b = np.where(rng.random(trials) < eps, rng.choice([-1, 1], trials), b)
        u[:, t], v[:, t] = a, b
    h = steps // 2
    return (u[:, -h:] * v[:, -h:]).mean(1)


def match(w1, w2, trials, rng, eps=0.0, kernel=np.ones):
    """Payoff of window w1 against w2, half of the trials in each seat."""
    steps = 40 * (w1 + w2)
    return np.concatenate([play(kernel(w1), kernel(w2), trials // 2, steps, rng, eps),
                           -play(kernel(w2), kernel(w1), trials // 2, steps, rng, eps)])


def report(name, g):
    se = g.std(ddof=1) / len(g) ** .5
    print(f"{name:34s} wins {100 * (g > 0).mean():5.1f}%  mean {g.mean():+.4f} (s.e. {se:.4f})", flush=True)
    return g.mean(), se


def triangle(w):
    return np.minimum(np.arange(1, w + 1), np.arange(w, 0, -1))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check_theorem()
    print("exact orbits: 400 random cases, no mismatch")
    print(f"111 against 41 on the orbit with K = 2: payoff {(4 * 42 - 154) / 154:+.4f}")
    for w1, w2, extra in ((9, 5, (4, 0)), (9, 7, (6, -2))):
        found = all_cycles(w1, w2)
        p = w1 + w2 + 2
        listed = [2 * k * (w2 + 1) - p for k in range(1, p // (w2 + 3) + 1)]     # payoff sums over p in the statement
        assert [x for x in found if p % x[0] or x[1] * p // x[0] not in listed] == [extra]
        print(f"windows {w1} and {w2}: all periodic orbits as (period, payoff sum): number {found}")
    rng = np.random.default_rng(20261223)
    cycle = ((41, 65), (65, 111), (111, 41))
    for a, b in cycle:
        m, se = report(f"{a} vs {b}", match(a, b, 1000, rng))
        assert m > 4 * se
    for a, b in ((123, 195), (195, 333), (333, 123)):
        m, se = report(f"{a} vs {b} (three times longer)", match(a, b, 300, rng))
        assert m > 3 * se
    for eps in (.001, .003, .01, .05):
        m, se = report(f"111 vs 41, noise {eps}", match(111, 41, 400, rng, eps))
    assert m < 0
    m, se = report("111 vs 41, triangular windows", match(111, 41, 200, rng, kernel=triangle))
    assert m < 0
    print("OK")

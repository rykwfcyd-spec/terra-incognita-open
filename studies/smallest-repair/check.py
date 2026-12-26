"""Repairing with the fewest changes: where does it leave the system? Exact enumeration. Needs numpy."""
from itertools import combinations, product
from math import comb
from pathlib import Path

import numpy as np

COUNT = np.array([bin(x).count("1") for x in range(1 << 14)], np.int8)


def push(weight, target):
    """Move the weight of every state outside `target` to its nearest states inside, ties split evenly."""
    inside = np.flatnonzero(target)
    out = np.where(target, weight, 0.0)
    move = np.flatnonzero(~target & (weight > 0))
    if len(move):
        d = COUNT[move[:, None] ^ inside[None]]
        best = d == d.min(1, keepdims=True)
        np.add.at(out, inside, (best * (weight[move] / best.sum(1))[:, None]).sum(0))
    return out


def formula(h, ra, rb):
    """Share of the cube that is nearest to B, for two subcubes at distance h with ra and rb free directions of their own."""
    s = 0
    for a in range(h + 1):
        for y in range(ra + rb + 1):
            w = (2 * a - h) - (y - rb)
            s += comb(h, a) * comb(ra + rb, y) * ((w > 0) + (w == 0) / 2)
    return s / 2 ** (h + ra + rb)


def check_formula():
    n = 10
    states = np.arange(1 << n)
    bit = lambda i: states >> i & 1
    for h, ra, rb in product(range(1, 6), range(4), range(4)):
        if h + ra + rb > n:
            continue
        a = np.all([bit(i) == 0 for i in range(h)] + [bit(h + ra + i) == 0 for i in range(rb)], 0)
        b = np.all([bit(i) == 1 for i in range(h)] + [bit(h + i) == 0 for i in range(ra)], 0)
        assert abs(push(np.full(1 << n, 2.0**-n), a | b)[b].sum() - formula(h, ra, rb)) < 1e-12
    print(f"two-cluster formula agrees with enumeration; 1 state against 2^50, 950 apart in 1000: {formula(950, 50, 0):.6f}")


def broken(n, c):
    s = np.arange(1 << n)
    return np.all([(s >> i & 1) != v for i, v in c], 0)


def next_repair(sol, weights, clauses):
    """Mean distance to the nearest remaining state after one more random clause that leaves something."""
    inside = np.flatnonzero(sol)
    d = COUNT[inside[:, None] ^ inside[None]]
    total, used = np.zeros(len(weights)), 0
    for b in clauses:
        bad = b[inside]
        if bad.all():
            continue
        used += 1
        if bad.any():
            r = d[bad][:, ~bad].min(1)
            total += [w[inside][bad] @ r for w in weights]
    return total / used


def random_rules(n=12, trials=60, ratios=(2.5, 3.0), seed=1):
    rng = np.random.default_rng(seed)
    all_c = [broken(n, tuple(zip(v, s))) for v in combinations(range(n), 3) for s in product((0, 1), repeat=3)]
    flat = np.full(1 << n, 2.0**-n)
    for ratio in ratios:
        rows = []
        for _ in range(trials):
            sol, w, rules = np.ones(1 << n, bool), flat, []
            while len(rules) < round(ratio * n):
                c = all_c[rng.integers(len(all_c))]
                if (sol & ~c).any():
                    sol = sol & ~c
                    w = push(w, sol)
                    rules.append(c)
            other, s = flat, np.ones(1 << n, bool)
            for i in rng.permutation(len(rules)):
                s = s & ~rules[i]
                other = push(other, s)
            uniform, once = sol / sol.sum(), push(flat, sol)
            pick = [all_c[i] for i in rng.choice(len(all_c), 400, replace=False)]
            rows.append([*next_repair(sol, (uniform, once, w), pick), abs(w - other).sum() / 2])
        r = np.array(rows)
        a, b = r[:, 1] - r[:, 0], r[:, 2] - r[:, 1]
        se = lambda x: x.std(ddof=1) / len(x) ** .5
        print(f"n={n}, {ratio} rules per variable: next repair {r[:, 0].mean():.4f} for a random valid state; one repair at the end adds {a.mean():+.4f} "
              f"(s.e. {se(a):.4f}); repairing step by step adds {b.mean():+.4f} more (s.e. {se(b):.4f}); order changes the outcome by {r[:, 3].mean():.3f}", flush=True)
        assert a.mean() > 4 * se(a) and a.mean() > abs(b.mean())


def totals(name, n=12, trials=400, rules=48, seed=2, kind="three variables", keep=None):
    """Total number of changes while rules arrive: fewest changes each time, against one extra change that buys room.

    Room is the number of valid states within one change (first rule) or within two changes (second rule).
    With `keep` set, only the newest `keep` rules are in force.
    """
    rng = np.random.default_rng(seed)
    states, one = np.arange(1 << n), 1 << np.arange(n)
    two = np.r_[one, [a | b for a, b in combinations(one, 2)]]
    signs = 1 - 2 * (states[:, None] >> np.arange(n) & 1)

    def rule():
        if kind == "half-spaces":
            return signs @ rng.normal(size=n) >= -1.5 * n ** .5
        return broken(n, tuple(zip(rng.choice(n, 3, replace=False), rng.integers(0, 2, 3)))) == 0

    rows = []
    for _ in range(trials):
        live, m = [], 0
        x, cost = np.full(3, rng.integers(1 << n)), np.zeros(3)
        while m < rules:
            old = live[1 - keep:] if keep else live
            new = old + [rule()]
            sol = np.logical_and.reduce(new)
            if not sol.any():
                continue
            live, m = new, m + 1
            for k, room in enumerate((None, one, two)):
                if not sol[x[k]]:
                    d = np.where(sol, COUNT[states ^ x[k]], 99)
                    near = np.flatnonzero(d <= d.min() + (k > 0))
                    free = sol[near[:, None] ^ room].sum(1) if k else np.zeros(len(near))
                    y = rng.choice(near[free == free.max()])
                    cost[k] += d[y]
                    x[k] = y
        rows.append(cost)
    r = np.array(rows)
    diff = r[:, 1:] - r[:, :1]
    se = diff.std(0, ddof=1) / trials ** .5
    print(f"total changes, {name}: fewest changes {r[:, 0].mean():.2f}, keeping room {r[:, 1].mean():.2f} (first rule), {r[:, 2].mean():.2f} "
          f"(second rule); standard errors of the differences {se[0]:.2f}, {se[1]:.2f}", flush=True)
    assert (diff.mean(0) > 4 * se).all()


def large():
    """Costs per repetition from large.py, with intervals that hold for all 27 comparisons at once."""
    with np.load(Path(__file__).with_name("large.npz")) as f:
        n, ratio, cost = f["variables"], f["rules_per_variable"], f["cost"]
    t = {480: 3.1305, 240: 3.1482, 120: 3.1844}   # Student quantile at 1 - 0.05 / 54
    low, high, choice = [], [], []
    for v in (50, 100, 200):
        for a in (2.5, 3, 3.5):
            c = cost[(n == v) & (ratio == a)]
            base, out = c[:, 1].mean(), []
            for k in (2, 3, 4):
                d = (c[:, k] - c[:, 1]) / base * 100
                e = t[len(d)] * d.std(ddof=1) / len(d) ** .5
                low.append(d.mean() - e)
                high.append(d.mean() + e)
                out.append(f"{d.mean():+.2f}% ({low[-1]:+.2f} to {high[-1]:+.2f})")
            choice.append((c[:, 0].mean() / base - 1) * 100)
            print(f"{v} variables, {a} rules per variable: one extra change if it frees 3, 5, 7 more: {', '.join(out)}; random smallest repair {choice[-1]:+.2f}%")
    print(f"largest saving inside any interval: {-min(low):.2f}%")
    assert min(low) > -1 and all(x > 0 for x in low[::3]) and any(h < 0 for h in high) and min(choice) > 0


if __name__ == "__main__":
    check_formula()
    totals("12 variables, 48 rules")
    totals("14 variables, 56 rules", n=14, rules=56, trials=200)
    totals("12 variables, 48 half-spaces", kind="half-spaces", trials=200)
    totals("12 variables, 144 rules, newest 48 in force", rules=144, keep=48, trials=200)
    random_rules()
    large()
    print("OK")

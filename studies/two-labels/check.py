"""Two people send one label each; the receiver must name two answers, one of them right. Needs numpy."""
from itertools import combinations
from math import ceil, comb

import numpy as np

POLY = {1: 3, 2: 7, 3: 11, 4: 19, 5: 37, 6: 67, 7: 131, 8: 285}


def field(e):
    """Multiplication table of the field with 2^e elements; addition is XOR."""
    s = 1 << e
    a, b = np.meshgrid(np.arange(s), np.arange(s), indexing="ij")
    out = np.zeros((s, s), int)
    for i in range(e):
        out ^= np.where(b >> i & 1, a << i, 0)
    for i in range(2 * e - 2, e - 1, -1):
        out ^= np.where(out >> i & 1, POLY[e] << (i - e), 0)
    assert all(len(set(row)) == s for row in out[1:])
    return out


def exponent(x):
    e = 1
    while 1 << e < x:
        e += 1
    return e


def answer(group, i, j):
    """0 is the common answer, g + 1 the private answer of group g."""
    return group[i] + 1 if group[i] == group[j] else 0


def worst_list(group, label):
    """Largest number of different answers behind one unordered pair of labels."""
    seen = {}
    for i, j in combinations(range(len(group)), 2):
        seen.setdefault((min(label[i], label[j]), max(label[i], label[j])), set()).add(answer(group, i, j))
    return max(map(len, seen.values()))


def exact_scheme(group):
    """Labels for the construction in the README: large groups get one label, the others share the points of lines."""
    n = len(group)
    t = ceil(round(n ** (1 / 3), 9))
    members = [np.flatnonzero(group == g) for g in np.unique(group)]
    label, bundles, now = np.zeros(n, int), [], []
    e = exponent(2 * t)
    s, mul = 1 << e, field(e)
    big = 0
    for m in members:
        if len(m) > t:
            label[m] = s * s + big
            big += 1
            continue
        now = now + m.tolist()
        if len(now) >= t:
            bundles.append(now)
            now = []
    if now:
        bundles.append(now)
    assert len(bundles) <= s * s
    for b, people in enumerate(bundles):
        slope, shift = divmod(b, s)
        for x, person in enumerate(people):
            label[person] = x * s + (mul[slope, x] ^ shift)
    return label, s * s + big, t


def exact():
    rng = np.random.default_rng(1)
    for n in (27, 64, 125, 216, 343):
        most = 0
        for kind in range(6):
            t = round(n ** (1 / 3))   # the hard case has t^2 groups of t people, the others are random
            group = rng.integers(0, int(n ** (kind / 5)), n) if kind else np.repeat(np.arange(t * t), t)
            label, size, t = exact_scheme(group)
            assert worst_list(group, label) <= 2 and size < 17 * t * t
            most = max(most, size)
        print(f"{n} people: at most {most} labels, and never more than two answers behind a pair of labels")


def fewest(groups, size):
    """Smallest number of labels for equal groups, by search over all labelings up to renaming."""
    n = groups * size
    group = np.repeat(np.arange(groups), size)

    def extend(label, seen, q):
        i = len(label)
        if i == n:
            return True
        for c in range(min(max(label, default=-1) + 2, q)):
            new, ok = [], True
            for j in range(i):
                k = (min(c, label[j]), max(c, label[j]))
                a = answer(group, i, j)
                if a not in seen.setdefault(k, []):
                    if len(seen[k]) == 2:
                        ok = False
                        break
                    seen[k].append(a)
                    new.append((k, a))
            if ok and extend(label + [c], seen, q):
                return True
            for k, a in new:
                seen[k].remove(a)
        return False
    q = 1
    while not extend([], {}, q):
        q += 1
    return q


def lower():
    for groups, size in ((4, 2), (6, 2), (9, 2), (4, 3), (6, 3)):
        q = fewest(groups, size)
        # q (q + 1) / 2 pairs of labels, one group each; a group that repeats a label uses up a pair of equal labels
        assert max(groups - q, 0) * comb(size, 2) <= comb(q, 2)
        print(f"{groups} groups of {size}: exactly {q} labels needed, although one known person never needs a label")


def with_errors():
    """Groups send a random point of their line, with 2h possible columns: exact worst error for a pair is 1 / 2h."""
    for n, eps in ((4096, .5), (4096, .25), (4096, .1)):
        h = ceil(1 / eps)
        size = h
        groups = n // size
        e = exponent(max(2 * h, ceil(groups ** .5)))
        s, mul = 1 << e, field(e)
        lines = np.array([[x * s + (mul[b // s, x] ^ (b % s)) for x in range(2 * h)] for b in range(groups)])
        common = max(len(set(lines[i]) & set(lines[j])) for i, j in combinations(range(min(groups, 200)), 2))
        assert common <= 1 and len(set(map(tuple, lines))) == groups and 1 / (2 * h) <= eps
        print(f"{n} people, error at most {eps}: {2 * h * s} labels, two groups share at most {common} point; error {1 / (2 * h):.3f} within a group")


if __name__ == "__main__":
    exact()
    lower()
    with_errors()
    print("OK")

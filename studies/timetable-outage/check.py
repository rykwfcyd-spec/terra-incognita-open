"""Timetables that look the same until a departure is cancelled. Standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb


def gaps(a, n):
    a = sorted(a)
    return [(a[(i + 1) % len(a)] - x) % n or n for i, x in enumerate(a)]


def pairs(a, n):
    return [sum((x + d) % n in a for x in a) for d in range(n)]


def worst(a, n, s):
    """Longest gap after the worst choice of s-1 cancellations."""
    return max(max(gaps(set(a) - set(c), n)) for c in combinations(a, s - 1))


def window(a, n, s):
    g = gaps(a, n)
    return max(sum((g + g)[i:i + s]) for i in range(len(g)))


def sums(g, s):
    return sorted(sum((g + g)[i:i + s]) for i in range(len(g)))


def longest(g, gone):
    """Longest gap after the departures at the given indices are cancelled; departure i ends gap i - 1."""
    left = [i for i in range(len(g)) if i not in gone]
    return max(sum((g + g)[i:j]) for i, j in zip(left, left[1:] + [left[0] + len(g)]))


def two_apart(g):
    return Counter(longest(g, c) for c in combinations(range(len(g)), 2))


def formula(g, t):
    n = len(g)
    mark = [g[i - 1] + g[i] >= t for i in range(n)]
    m, e = sum(mark), sum(mark[i] and mark[i - 1] for i in range(n))
    return comb(n, 2) - comb(n - m, 2) - (2 * m - e) + sum(x >= t for x in sums(g, 3))


def separate():
    a, b = gaps({0, 1, 3, 6, 7, 10}, 12), gaps({0, 1, 3, 6, 8, 9}, 12)
    assert all(sums(a, s) == sums(b, s) for s in range(1, 7))
    assert [[two_apart(g)[h] for h in range(3, 8)] for g in (a, b)] == [[0, 4, 6, 4, 1], [1, 2, 7, 4, 1]]
    print("period 12: same sums of consecutive gaps, different longest gaps after two separate cancellations")
    seen = 0
    for n in range(5, 9):
        for g in product((1, 2, 3), repeat=n):
            h = two_apart(list(g))
            for t in range(max(g) + 1, 8):
                assert formula(list(g), t) == sum(v for k, v in h.items() if k >= t)
            seen += 1
    print(f"formula for pairs of cancellations: exact on {seen} timetables")
    for n in range(3, 13):
        for x, y in ((1, 2), (1, 3), (2, 3), (2, 5)):
            found = {}
            for g in product((x, y), repeat=n):
                key = tuple(tuple(sums(g, s)) for s in range(1, n // 2 + 1))
                assert found.setdefault(key, two_apart(g)) == two_apart(g)
    for n in (3, 4):
        found = {}
        for g in product(range(1, 7), repeat=n):
            assert found.setdefault((sum(g), *(tuple(sums(g, s)) for s in range(1, n))), two_apart(g)) == two_apart(g)
    print("two gap lengths, or at most four departures: the sums of consecutive gaps fix the outcome")


def passenger():
    a, b = gaps({0, 1, 3, 6, 7, 10}, 12), gaps({0, 1, 3, 6, 8, 9}, 12)

    def waits(g, p, t):
        total = p ** 6
        for k in range(6):
            for gone in combinations(range(6), k):
                left = [i for i in range(6) if i not in gone]
                new = [sum((g + g)[i:j]) for i, j in zip(left, left[1:] + [left[0] + 6])]
                total += p ** k * (1 - p) ** (6 - k) * Fraction(sum(max(x - t, 0) for x in new), 12)
        return total

    def risk(g, p, t):
        return p ** 6 + sum(p ** k * (1 - p) ** (6 - k) for k in range(6) for c in combinations(range(6), k) if longest(g, c) >= t)
    for p in (Fraction(i, 8) for i in range(1, 8)):
        assert all(waits(a, p, Fraction(t, 2)) == waits(b, p, Fraction(t, 2)) for t in range(25))
        assert risk(a, p, 4) - risk(b, p, 4) == p**2 * (1 - p)**4 == risk(b, p, 5) - risk(a, p, 5)
    print("independent cancellations: same waiting times for one passenger, different chance of a long gap")


if __name__ == "__main__":
    a, b = {0, 1, 2, 4, 7, 8}, {0, 1, 2, 5, 6, 8}
    assert sorted(gaps(a, 12)) == sorted(gaps(b, 12)) and pairs(a, 12) == pairs(b, 12)
    assert (worst(a, 12, 2), worst(b, 12, 2)) == (5, 6)
    print("period 12: same gaps and pair counts, worst gap after one cancellation 5 and 6")
    for s in range(2, 7):
        for m in range(s * s + 1, s * s + 6):
            low = m - 1
            x = [s] + [1] * (s - 1) + [s] * s + [low] * s
            y = [low] * s + [1] * (s - 1) + [s] * (s + 1)
            bits = [z for p, q in zip(x, y) for z in [1] * p + [0] * q]
            n = len(bits)
            p = {i for i in range(n) if bits[i]}
            q = set(range(n)) - p
            assert sorted(gaps(p, n)) == sorted(gaps(q, n)) and pairs(p, n) == pairs(q, n)
            assert window(p, n, s) == s * m and window(q, n, s) == m + s - 1
    print("general construction: ratio s*M/(M+s-1) reached for s=2..6")
    a, b = {0, 1, 2, 4, 5, 7, 11}, {0, 1, 2, 4, 5, 9, 12}
    assert sorted(gaps(a, 14)) == sorted(gaps(b, 14)) and pairs(a, 14) == pairs(b, 14)
    assert all(worst(a, 14, s) == worst(b, 14, s) for s in range(1, 8))
    h = [sorted(max(gaps(t - {x}, 14)) for x in t) for t in (a, b)]
    assert h == [[4, 4, 4, 4, 4, 6, 7], [4, 4, 4, 4, 5, 5, 7]]
    print("period 14: every worst case agrees, but the safer timetable depends on the threshold")
    separate()
    passenger()
    print("OK")

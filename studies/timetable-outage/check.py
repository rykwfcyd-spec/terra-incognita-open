"""Timetables that look the same until a departure is cancelled. Standard library only."""
from itertools import combinations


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
    print("OK")

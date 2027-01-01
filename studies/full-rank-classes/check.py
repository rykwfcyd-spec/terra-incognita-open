from math import gcd


def scalar(n):
    phi = sum(gcd(i, n) == 1 for i in range(n))
    return phi if n % 2 or not n & (n - 1) else 2 * phi


def semi(n):
    if 2 <= n <= 4:
        return 1
    terms = [sum(gcd(i, n) == 1 for i in range(n)) // 2]
    for r in (2, 3):
        if not n % r:
            terms.append((r - 1) * scalar(n // r))
    return max(terms)


def mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a = (a << 1) ^ (11 if a & 4 else 0)
    return out


def graphs():
    from itertools import product
    groups = {}
    for cols in product(range(8), repeat=3):
        def value(x):
            a, b, c = cols
            return (a if x & 1 else 0) ^ (b if x & 2 else 0) ^ (c if x & 4 else 0)
        graph = [(x, value(x)) for x in range(1, 8)]
        slopes = frozenset(next(t for t in range(8) if mul(t, x) == y) for x, y in graph)
        orbit = min(tuple(sorted((mul(t, x), mul(t, y)) for x, y in graph)) for t in range(1, 8))
        groups.setdefault(slopes, set()).add(orbit)
    assert max(map(len, groups.values())) == scalar(3) == 2


graphs()
assert [semi(n) for n in (9, 12, 15, 18, 30)] == [4, 4, 8, 8, 16]
assert [semi(n) for n in (2, 3, 4)] == [1, 1, 1]
assert scalar(30) == 16
print("Full-rank counts verified")

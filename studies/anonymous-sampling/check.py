"""Anonymous samples of services on a ladder and on its twisted version. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import comb


def edges(m, twist):
    e = []
    for i in range(m):
        e.append(((i, 0), (i, 1)))
        for z in (0, 1):
            e.append(((i, z), ((i + 1) % m, z ^ (twist and i == m - 1))))
    return e


def stopped(m, twist, p):
    """Distribution of the number of stopped services; a service stops when both ends fail."""
    e, out = edges(m, twist), [F(0)] * (3 * m + 1)
    for r in product((0, 1), repeat=2 * m):
        f = sum(r)
        out[sum(r[2 * a + x] & r[2 * b + y] for (a, x), (b, y) in e)] += p**f * (1 - p)**(2 * m - f)
    return out


def sample(dist, k):
    n = len(dist) - 1
    return [sum(w * F(comb(t, j) * comb(n - t, k - j), comb(n, k)) for t, w in enumerate(dist)) for j in range(k + 1)]


if __name__ == "__main__":
    for p in (F(1, 2), F(1, 5)):
        for m in range(3, 7 if p == F(1, 2) else 6):
            a, b = stopped(m, 0, p), stopped(m, 1, p)
            for k in range(1, 3 * m + 1):
                tv = sum(abs(x - y) for x, y in zip(sample(a, k), sample(b, k))) / 2
                assert tv == (2 * p * (1 - p))**m * F(comb(k, m), comb(3 * m, m))
            print(f"p={p} m={m}: identical below {m} services, exact distance matches from {m} on", flush=True)
    print("OK")

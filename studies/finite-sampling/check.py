"""Two exact examples for finite sampling. Uses only rational operations."""

from fractions import Fraction as F
from itertools import product
from math import comb

I = [[F(i == j) for j in range(3)] for i in range(3)]
G = [[F(x) for x in row] for row in ((-1, 1, 0), (1, -2, 1), (0, 1, -1))]
RED = [[F(i == j and i < 2) for j in range(3)] for i in range(3)]
BLUE = [[F(i == j == 2) for j in range(3)] for i in range(3)]
PI = [[F(1, 3) for _ in range(3)] for _ in range(3)]
P1 = [[F(i * j, 2) for j in (1, 0, -1)] for i in (1, 0, -1)]
P3 = [[F(i * j, 6) for j in (1, -2, 1)] for i in (1, -2, 1)]


def linear(*terms):
    return [[sum(c * a[i][j] for c, a in terms) for j in range(3)] for i in range(3)]


def mul(a, b):
    return [[sum(x * y for x, y in zip(u, v)) for v in zip(*b)] for u in a]


def transpose(a):
    return [list(row) for row in zip(*a)]


def diagonal(p):
    return [[p[i] * I[i][j] for j in range(3)] for i in range(3)]


def verify_spectrum():
    assert linear((1, PI), (1, P1), (1, P3)) == I
    for k, a in ((0, PI), (1, P1), (3, P3)):
        assert mul(G, a) == linear((-k, a))
        assert mul(a, a) == a


def synthesize():
    """Span of all masks inside one wait, at successive grid lengths."""
    wait = linear((1, PI), (F(1, 2), P1), (F(1, 8), P3))
    row = [wait]
    ranks = []
    for n in range(1, 5):
        row = [mul(mul(a, mask), wait) for a in row for mask in (RED, BLUE)]
        cols = [sum(a, []) for a in row]
        pivots = {}
        for j, col in enumerate(cols):
            coeff = [F(k == j) for k in range(len(row))]
            for i in range(9):
                if col[i] == 0:
                    continue
                if i not in pivots:
                    z = col[i]
                    pivots[i] = ([t / z for t in col], [t / z for t in coeff])
                    break
                b, c = pivots[i]
                coeff = [x - col[i] * y for x, y in zip(coeff, c)]
                col = [x - col[i] * y for x, y in zip(col, b)]
        ranks.append(len(pivots))
    assert ranks == [2, 4, 7, 9]
    rhs = sum(PI, [])
    coeff = [F(0)] * len(cols)
    for i in range(9):
        b, c = pivots[i]
        coeff = [x + rhs[i] * y for x, y in zip(coeff, c)]
        rhs = [x - rhs[i] * y for x, y in zip(rhs, b)]
    assert all(t == 0 for t in rhs)
    assert linear(*zip(coeff, row)) == PI
    eta = 1 / sum(map(abs, coeff))
    assert eta == F(9161921635685, 214847308256648)
    assert all(1 - eta * t >= 0 for t in coeff)
    print("Ranks for successive interior grid lengths:", *ranks)
    print(f"Full span with {n} interior readings, {len(cols)} words, reset weight {eta}")
    print("Nonzero coefficients:", ", ".join(
        f"{s}={c}" for s, c in zip(map("".join, product("RB", repeat=n)), coeff) if c))


def signed_clock():
    """An exact exponential with a negative infinitesimal rate."""
    u = [[F(7, 6), F(-1, 6), F(0)], [F(1, 8), F(7, 8), F(0)], I[2]]
    weights = [F(6, 25), F(32, 75), F(1, 3)]
    adj = linear((3, mul(transpose(u), diagonal(weights))))
    assert mul(adj, u) == I
    assert mul(u, RED) == mul(RED, u)
    assert mul(u, BLUE) == mul(BLUE, u)
    assert all(sum(row) == 1 for row in u)

    def carry(a):
        return mul(mul(u, a), adj)

    h = carry(G)
    assert h[0][2] == F(-1, 6)
    assert all(sum(row) == 0 for row in h)
    assert mul(diagonal(weights), h) == mul(transpose(h), diagonal(weights))
    # For x=2 exp(-t) the entries are cubic polynomials in x.
    # Convert powers x^i to degree-three Bernstein coefficients.
    a, b, d = carry(PI), carry(P1), carry(P3)
    bernstein = [linear((1, a), (F(k, 6), b), (F(comb(k, 3), 8), d)) for k in range(4)]
    floor = min(x for matrix in bernstein for row in matrix for x in row)
    assert floor == F(21, 400)
    assert all(sum(row) == 1 for matrix in bernstein for row in matrix)
    early = linear((1, a), (F(9, 10), b), (F(729, 1000), d))[0][2]
    assert early == F(-113, 12000)
    print(f"Three sites: H[0,2]={h[0][2]}, entry at log(10/9)={early}, "
          f"Bernstein lower bound from log(2) onward={floor}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    verify_spectrum()
    synthesize()
    signed_clock()

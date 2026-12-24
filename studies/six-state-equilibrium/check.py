"""Exact arithmetic for the six-state example. Standard library only."""
from fractions import Fraction as F

TABLE = """
0      0     10/33  0     56/33  0
0      0     5/6    0     0      7/6
11/10  2/5   0      1/5   0      0
0      0     4/15   0     28/15  7/15
264/7  0     0      60/7  0      0
0      24/7  0      15/7  0      0
"""


def dot(p, q):
    return sum(x * y for x, y in zip(p, q, strict=True))


def times(M, v):
    return [dot(row, v) for row in M]


def add_to_basis(basis, v):
    """Row-reduce v against basis; keep it if it is independent."""
    for pivot, b in basis:
        v = [x - v[pivot] * y for x, y in zip(v, b)]
    pivot = next((i for i, x in enumerate(v) if x), None)
    if pivot is None:
        return False
    basis.append((pivot, [x / v[pivot] for x in v]))
    return True


def main():
    mu = [F(x, 81) for x in (16, 16, 48, 1)]
    L = [[F(0)] * 4 for _ in range(4)]
    for i, out, back in [(0, F(1), F(1, 3)), (1, F(1), F(1, 3)), (3, F(8, 5), F(1, 30))]:
        L[i][2], L[2][i] = out, back
    for i in range(4):
        L[i][i] = -sum(L[i])
    one = [F(1)] * 4
    U = [F(9, 4), F(9, 4), F(0), F(9)]
    Z = [F(9, 4), F(-9, 4), F(0), F(0)]
    W = [x - 1 for x in U]

    def inner(f, g):
        return dot(mu, [x * y for x, y in zip(f, g)])

    for f, rate, square in [(one, 0, 1), (Z, 1, 2), (W, F(9, 5), 2)]:
        assert inner(f, f) == square and times(L, f) == [-rate * x for x in f]
    assert inner(one, Z) == inner(one, W) == inner(Z, W) == 0

    u = [x + y for x, y in zip(U, Z)]
    v = [x - y for x, y in zip(U, Z)]
    h = [5 + F(25, 14) * x + F(3, 2) * y for x, y in zip(W, Z)] + [F(1), F(1)]
    H = [row + [4 * x, y] for row, x, y in zip(L, u, v)]
    for i in range(4):
        H[i][i] -= 1
    H.append([4 * x * p for x, p in zip(u, mu)] + [F(-324, 7), F(0)])
    H.append([y * p for y, p in zip(v, mu)] + [F(0), F(-39, 7)])
    assert min(h) > 0 and not any(times(H, h))

    Q = [[a * h[j] / h[i] for j, a in enumerate(row)] for i, row in enumerate(H)]
    table = [[F(x) for x in line.split()] for line in TABLE.strip().splitlines()]
    mass = [x * x * p for x, p in zip(h, mu + [1, 1])]
    for i in range(6):
        assert sum(Q[i]) == 0
        for j in range(6):
            assert i == j or (Q[i][j] == table[i][j] >= 0)
            assert mass[i] * Q[i][j] == mass[j] * Q[j][i]
    print("rates match the table; detailed balance holds exactly")

    # Smallest space containing h and closed under H and both letter projections.
    parts = [[x if i < 4 else F(0) for i, x in enumerate(h)],
             [x if i >= 4 else F(0) for i, x in enumerate(h)]]
    basis, todo, dims = [], parts, [0, 0]
    while todo:
        f = todo.pop()
        if add_to_basis(basis, f):
            dims[any(f[4:])] += 1
            g = times(H, f)
            todo += [g[:4] + [F(0)] * 2, [F(0)] * 4 + g[4:]]
    assert dims == [3, 2]
    print("rank", sum(dims), "split as", *dims)

    start = [4 * x + y for x, y in zip(u, v)]
    a, b, m = 16 * inner(u, start), inner(v, start), F(15, 16)
    assert (a, b) == (336, 9) and (a - b) / (a + b) == F(109, 115) > m
    assert 2 * m**2 == F(225, 128) > F(7, 4)
    # Left corner: p > 3/4 with p <= (1-z)/(4/5) gives p <= 5/4 and z < 2/5.
    assert 1 - F(4, 5) * F(3, 4) == F(2, 5)
    # Right corner: the gap is affine in z, so its two ends suffice.
    assert min(F(4, 5) - F(36, 35) * z - (1 - z) / 2 for z in (F(0), F(2, 5))) > 0
    print("constants 336, 9, 225/128 and the corner inequalities hold")


if __name__ == "__main__":
    main()

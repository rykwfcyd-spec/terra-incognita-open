"""Offline evidence for the finite factors paper. Python 3.10+, standard library."""

from collections import deque
from fractions import Fraction as F
from itertools import product
from math import isqrt


def transpose(a):
    return [list(row) for row in zip(*a)]


def multiply(a, b):
    cols = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def solve(a, b):
    """Exact square solve with any number of right sides."""
    x = [[F(t) for t in u + v] for u, v in zip(a, b)]
    n = len(x)
    for i in range(n):
        p = next(k for k in range(i, n) if x[k][i])
        x[i], x[p] = x[p], x[i]
        x[i] = [t / x[i][i] for t in x[i]]
        for k in range(n):
            if i != k:
                x[k] = [s - x[k][i] * t for s, t in zip(x[k], x[i])]
    return [row[n:] for row in x]


def seven_sites():
    """Reconstruct the path from two moment matrices and forbidden exit pairs."""
    q = [[int(abs(i - j) == 1) for j in range(7)] for i in range(7)]
    for i in range(7):
        q[i][i] = -sum(q[i])
    # Four single-letter functions and the four first exit derivatives.
    ports = [[int(i == j) for j in range(0, 7, 2)] for i in range(7)]
    rates = [[int(i % 2) * x for x in row] for i, row in enumerate(multiply(q, ports))]
    pair = multiply(transpose(rates), rates)
    # Choose one member of each complementary pair, then impose the zero products.
    candidates = []
    for u, v in product((0, 2), (1, 3)):
        if pair[u][v] > 0:
            candidates.append(([int(j in (u, v)) for j in range(4)], F(pair[u][v], 7)))
    assert len(candidates) == 3
    assert all(p == F(1, 7) for _, p in candidates)
    assert all(row[0] + row[2] == row[1] + row[3] == 1 for row in rates[1::2])
    for i, j in product(range(4), repeat=2):
        assert sum(p * r[i] * r[j] for r, p in candidates) == F(pair[i][j], 7)
    # The features are ports plus rates for a,b,c. Only Gram and its lag derivative
    # are used below. Reconstruct the generator on a different ordering of atoms.
    raw = [p + r[:3] for p, r in zip(ports, rates)]
    gram = multiply(transpose(raw), raw)
    lag = multiply(transpose(raw), multiply(q, raw))
    operator = solve(gram, lag)
    atoms = [row + [0] * 3 for row in ports[::2]]
    atoms += [[0] * 4 + row[:3] for row, _ in candidates]
    recovered = transpose(solve(transpose(atoms), transpose(multiply(atoms, operator))))
    permutation = [raw.index(x) for x in atoms]
    assert recovered == [[q[i][j] for j in permutation] for i in permutation]
    print("Seven-site path: 4 candidate pairs, 3 room types, 7 states, rank 7, all rates recovered")


def add_vector(basis, v, p):
    """Incremental elimination modulo p. The keys are pivot positions."""
    for i in range(len(v)):
        x = v[i]
        if not x:
            continue
        if i not in basis:
            inv = pow(x, -1, p)
            basis[i] = [a * inv % p for a in v]
            return basis[i]
        row = basis[i]
        v = [(a - x * b) % p for a, b in zip(v, row)]
    return None


def network(n, p, w, hub):
    """Build *every* edge before compressing the hidden state space."""
    layers = [1] * 4 + [3, 3, 5, 5, 5] + ([n] if hub else [])
    labels = [(v, j) for v, k in enumerate(layers) for j in range(n // k)]
    idx = {x: i for i, x in enumerate(labels)}
    size = len(labels)
    rows = [{} for _ in labels]

    def edge(a, b, conductance):
        i, j = idx[a], idx[b]
        assert i != j and j not in rows[i]
        rows[i][j] = rows[j][i] = conductance % p

    half = pow(2, -1, p)
    c = (w + pow(w, -1, p)) * half % p
    for j in range(n):
        for v in range(4):
            edge((v, j), ((v + 1) % 4, (j + (v == 3)) % n), 1)
        b = (c - (pow(w, 2 * j - 1, p) + pow(w, 1 - 2 * j, p)) * half) % p
        assert (b == 0) == (j in (0, 1))
        for v, a in enumerate([b, 2 - b, b, b*b, 6 - b - b*b] + ([1] if hub else []), 4):
            if j in (0, 1) and v in (4, 6, 7):
                assert a % p == 0
                continue
            edge((0, j), (v, j % (n // layers[v])), a)
    weights, red = [], []
    rates = [{} for _ in range(2 * size)]
    totals = {}
    for i, (v, _) in enumerate(labels):
        d = sum(rows[i].values()) % p
        assert d
        assert totals.setdefault(v, d) == d
        lam = v + 1
        scale = lam * pow(d, -1, p) % p
        weights.append(d * pow(lam, -1, p) % p)
        red.append(v in (0, 2))
        rates[i].update({j: q * scale % p for j, q in rows[i].items()})
        rates[i][i + size] = lam
        rates[i + size][i] = 1
    weights += [totals[v] for v, _ in labels]
    red += [not a for a in red]
    for i, row in enumerate(rates):
        for j, a in row.items():
            assert red[i] != red[j]
            assert (weights[i] * a - weights[j] * rates[j][i]) % p == 0
        row[i] = -sum(row.values()) % p
    return rates, red, (idx[(9, 0)] if hub else None)


def predictions(rates, red, p):
    """Close the constant under the generator and one color mask."""
    basis = {}
    queue = deque([add_vector(basis, [1] * len(rates), p)])
    while queue:
        v = queue.popleft()
        qv = [sum(v[j] * x for j, x in row.items()) % p for row in rates]
        for candidate in (qv, [x if r else 0 for x, r in zip(v, red)]):
            new = add_vector(basis, candidate, p)
            if new is not None:
                queue.append(new)
    return transpose(basis.values())


def split_reset(rates, h, coordinates, p):
    """Split the reset into two equally likely states, leaving its copy intact."""
    n = 30
    clone = len(rates)
    image = list(range(clone)) + [h]
    split = [row.copy() for row in rates] + [rates[h].copy()]
    half = pow(2, -1, p)
    direct = {0: F(1, 2), 1: F(1, 6)}
    for j in rates[h]:
        if j == h:
            continue
        # Each incoming edge has the same two multiplicative changes of flow.
        for a, sign in ((h, 1), (clone, -1)):
            factor = (1 + sign * (-1)**j * half) % p if j < n else 1
            split[a][j] = rates[h][j] * factor % p
            split[j][a] = rates[j][h] * factor * half % p
            if j < n:
                rate = F(10, n) * (1 + sign * (-1)**j * F(1, 2))
                assert rate == direct[(j + (sign < 0)) % 2]
                assert split[a][j] * rate.denominator % p == rate.numerator
    split[clone][clone] = split[clone].pop(h)
    assert split[h][0] != split[clone][0]
    for i, row in enumerate(split):
        assert sum(row.values()) % p == 0
        old = rates[image[i]]
        for k in range(len(coordinates[0])):
            lhs = sum(a * coordinates[image[j]][k] for j, a in row.items())
            rhs = sum(a * coordinates[j][k] for j, a in old.items())
            assert (lhs - rhs) % p == 0
    print(f"Split reset: {clone} -> {len(split)} states, rates to phase 1 are 1/2 and 1/6")


def polygons():
    """Three grid sizes, followed by the specified full-reset control."""
    for n, hub, p, w in [(15, False, 31, 3), (30, False, 61, 2),
                         (45, False, 181, 4), (30, True, 61, 2)]:
        assert all(p % j for j in range(2, isqrt(p) + 1))
        assert pow(w, 2*n, p) == 1 and all(pow(w, d, p) != 1 for d in range(1, 2*n))
        rates, red, h = network(n, p, w, hub)
        coordinates = predictions(rates, red, p)
        r = len(coordinates[0])
        assert r == 158 + 2 * hub
        assert len(rates) == 158 * (n // 15) + 2 * hub
        assert len(set(map(tuple, coordinates))) == len(rates)
        bad = []
        for i, row in enumerate(rates):
            directions = {}
            for j in row:
                if i != j:
                    add_vector(directions, [(x - y) % p for x, y in zip(coordinates[j], coordinates[i])], p)
            if len(directions) < len(row) - 1:
                bad.append(i)
        assert bad == ([h] if hub else [])
        if hub:
            assert set(range(n)) < set(rates[h])
            for column in transpose(coordinates[:n]):
                assert sum(column[::2]) % p == sum(column[1::2]) % p
            split_reset(rates, h, coordinates, p)
        print(f"n={n}, reset={hub}, states={len(rates)}, rank={r}, "
              f"dependent rows={len(bad)}, prime={p}, root={w}")
    print("Rank 158 gives 315 equally spaced readings. Rank 160 gives 319.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions before running the checks.")
    seven_sites()
    polygons()

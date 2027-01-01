"""Reconstruct a binary first determinant factor from a list of finite points.

Run with Python 3.10+ without -O. No generator or weights go into recover().
Integer field elements use the polynomial basis in gamma_check.py.
Polynomials are lists starting at the constant term. [] denotes zero.
"""

from collections import Counter
from gamma_check import Field


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def add(a, b):
    if len(a) < len(b):
        a, b = b, a
    r = a.copy()
    for i, y in enumerate(b):
        r[i] ^= y
    return trim(r)


def mul(F, a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    terms = [(j, y) for j, y in enumerate(b) if y]
    for i, x in enumerate(a):
        if x:
            for j, y in terms:
                r[i+j] ^= F.mul(x, y)
    return trim(r)


def frob(F, a, i):
    if not a:
        return []
    r = [0] * (((len(a) - 1) << i) + 1)
    for j, x in enumerate(a):
        r[j << i] = F.frob(x, i)
    return r


def hasse(a, k):
    return trim([v if (i & k) == k else 0 for i, v in enumerate(a) if i >= k])


def product(F, mult):
    r = [1]
    for z, n in mult.items():
        for j in range(n.bit_length()):
            if (n >> j) & 1:
                r = mul(F, r, frob(F, [z, 1], j))
    return r


def order(F, a, z):
    assert a
    k = 0
    while True:
        q = a.copy()
        for j in range(len(a)-1, 0, -1):
            q[j-1] ^= F.mul(q[j], z)
        if q[0]:
            return k
        k += 1
        a = q[1:]


def reduction(F, rows):
    pivots = {}
    for row in rows:
        while any(row):
            i = next(j for j, v in enumerate(row) if v)
            if i not in pivots:
                pivots[i] = [F.div(v, row[i]) for v in row]
                break
            row = [x ^ F.mul(row[i], y) for x, y in zip(row, pivots[i])]
    return pivots


def interpolate(F, L, i):
    n = (len(L)+1)//2
    rows = []
    for z in L:
        powers = [1]
        for _ in range(n-1):
            powers.append(F.mul(z, powers[-1]))
        zi = F.frob(z, i)
        rows.append([F.mul(zi, v) for v in powers] + powers)
    pivots = reduction(F, rows)
    v = [0] * (2*n)
    v[next(j for j in range(2*n) if j not in pivots)] = 1
    for j in sorted(pivots, reverse=True):
        for h in range(j+1, len(v)):
            v[j] ^= F.mul(pivots[j][h], v[h])
    g, h = trim(v[:n]), trim(v[n:])
    assert g
    return g, h


def substitute(F, coefficients, changes):
    """Evaluate a multilinear polynomial, clearing all change denominators."""
    values = coefficients
    for g, h in changes:
        values = [add(mul(F, g, values[i]), mul(F, h, values[i+1]))
                  for i in range(0, len(values), 2)]
    assert len(values) == 1
    return values[0]


def recover(F, points):
    L = sorted(set(points))
    s = len(L).bit_length()-1
    assert len(L) % 2 and s >= 1 and all(0 <= z <= F.mask for z in L)
    bits = {z: 1 for z in L}
    indexes = [0]
    rho = {i: interpolate(F, L, i) for i in range(-s-1, 0)}
    for a in range(1, s+1):
        M = 1 << a
        Q = product(F, bits)
        c = [hasse(Q, j) for j in range(2*M)]
        if mul(F, Q, c[M+1]) == mul(F, c[1], c[M]):
            continue
        indexes.append(a)
        changes = []
        for i in range(a+1):
            g, h = [frob(F, p, a+1) for p in rho[i-a-1]]
            changes.append((g, add(h, [0]*(1 << i) + g)))
        # J/Q is an M-th power. The next nonconstant Taylor coefficient
        # of this quotient, divided by its value, has poles at precisely
        # the points that need M added to their current multiplicity.
        num = substitute(F, c, changes)
        den = mul(F, changes[-1][1], substitute(F, c[:M], changes[:-1]))
        assert den
        if num:
            for z in L:
                v = order(F, num, z) - order(F, den, z)
                assert v % M == 0 and v >= -M
                if v < 0:
                    bits[z] += M
    assert sum(bits.values()) == sum(1 << i for i in indexes)
    return indexes, bits, product(F, bits)


def from_vectors(F, basis):
    """Reference via actual vector counts and ranks of row spaces."""
    vectors = [(0, 0)]
    for x, y in basis:
        vectors += [(a ^ x, b ^ y) for a, b in vectors]
    assert len(set(vectors)) == len(vectors)
    counts = Counter(F.div(y, x) if x else -1 for x, y in vectors[1:])
    assert min(counts.values()) == 1
    if -1 in counts:
        t = next(i for i in range(F.mask+1) if i not in counts)
        return from_vectors(F, [(y ^ F.mul(t, x), x) for x, y in basis])
    k = len(basis)
    mask = (1 << k)-1
    for m in range(1, 1 << k, 2):
        rows = [[F.frob(v[j], i) for v in basis]
                for i in range(k) if (m >> i) & 1 for j in range(2)]
        if len(reduction(F, rows)) == m.bit_count():
            mask &= m
    S = [i for i in range(k) if (mask >> i) & 1]
    return counts, S, {z: mask & c for z, c in counts.items()}


def main():
    F = Field(8)
    assert F.poly == 285

    def cross(A, B):
        return [(x, 0) for x in A] + [(0, y) for y in B]

    pair = [cross([1, 38], [1, 10, 68, 146]),
            cross([1, 10, 68, 146], [37, 10])]
    refs = [from_vectors(F, B) for B in pair]
    assert refs[0][0].keys() == refs[1][0].keys()
    assert refs[0][0] != refs[1][0] and refs[0][1:] == refs[1][1:]
    examples = [
        ("subline", cross([1], F.basis(4))),
        ("club", cross([1], [1, 2, 4, 8, 16])),
        ("mixed", [(1, 0), (0, 1), (0, 3), (2, 5), (8, 10), (16, 15)]),
        ("scattered", [(1 << j, F.frob(1 << j, 1)) for j in range(6)]),
        ("two weights swapped", pair[0]),
    ]
    for name, basis in examples:
        counts, S, bits = from_vectors(F, basis)
        actual, recovered, polynomial = recover(F, set(counts))
        assert actual == S and recovered == bits and polynomial == product(F, bits)
        print(name, len(counts), S, sorted(Counter(bits.values()).items()), len(polynomial)-1)


if __name__ == "__main__":
    main()

"""Enumerate fixed-point subspaces; optionally compare a line_census.cpp log.
Python 3.10+, no -O. The input numbers are ordinary prime powers q=p here.
"""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import sys

from support_max import options, gaussian, maximum


def compare(p, n, h, k, hist):
    actual = {}
    for (d, count), freq in hist.items():
        assert freq > 0
        actual[d] = max(actual.get(d, 0), count)
    predicted = {d: factor*base for d, _, factor, base in options(p, n, h, k)}
    assert actual == predicted, (p, n, h, k, actual, predicted)
    assert maximum(p, n, h, k) == max(actual.values())


def line_log(filename):
    hist = {}
    for row in Path(filename).read_text(encoding="utf-8-sig").splitlines():
        tag, *numbers = row.split()
        if tag == "hist":
            n, k, d, size, freq = map(int, numbers)
            hist.setdefault((n, k), Counter())[d, size] += freq
    for n in range(2, 7):
        for k in range(2, n+1):
            compare(2, n, 2, k, hist[n, k])
    print("lines checked", len(hist), "support/rank pairs",
          sum(sum(c.values()) for c in hist.values()), flush=True)


def field(p, n):
    # Monic irreducibles x, x^2+x+1, x^3+x+1, x^4+x+1, x^2+1, x^3-x-1.
    minus_tail = {(2, 1): 0, (2, 2): 3, (2, 3): 3, (2, 4): 3,
                  (3, 2): 2, (3, 3): 4}[p, n]
    Q = p**n

    def add(a, b):
        return sum(((a//(p**j) + b//(p**j)) % p)*p**j for j in range(n))

    def mul(a, b):
        z = 0
        for _ in range(n):
            for _ in range(b % p):
                z = add(z, a)
            b //= p
            b0, a = divmod(a*p, Q)
            for _ in range(b0):
                a = add(a, minus_tail)
        return z
    table = [[mul(a, b) for b in range(Q)] for a in range(Q)]
    assert all(len(set(row)) == Q for row in table[1:])
    return table


def rref(p, m, r):
    for pivots in combinations(range(m), r):
        cells = [(i, j) for i, h in enumerate(pivots)
                 for j in range(h+1, m) if j not in pivots]
        for digits in product(range(p), repeat=len(cells)):
            basis = [p**v for v in pivots]
            for (i, j), c in zip(cells, digits):
                basis[i] += c*p**j
            yield basis


def ambient(p, n, h):
    m = h*n
    Q = p**n
    table = field(p, n)
    multiply = [[sum(table[c][(x//Q**i) % Q]*Q**i for i in range(h))
                 for x in range(p**m)] for c in range(Q)]
    bits = [1 << i for i in range(p**m)]
    inverses = [0] + [row.index(1) for row in table[1:]]
    if p == 2:
        from operator import xor as add
    else:
        def add(x, y):
            return sum(((x//(p**j) + y//(p**j)) % p)*p**j for j in range(m))

    # Point labels by normalized coordinate vector. Use the whole space here,
    # with no rank cutoff at the first occurrence of the full support.
    directions = [0] + [bits[min(row[x] for row in multiply[1:])] for x in range(1, p**m)]
    records, largest = {}, {}
    seen = 0
    for k in range(2, m+1):
        by_support = Counter()
        raw = 0
        for basis in rref(p, m-1, k-1):
            raw += 1
            space = list(range(p))  # include the first coordinate vector
            for x in basis:
                space.extend([add(y, multiply[a][p*x]) for a in range(1, p) for y in space])
            code = sum(bits[x] for x in space)
            stabilizer = 0
            for a in space[1:]:
                if a >= Q:
                    continue
                # All possible rescalings that still contain the first vector.
                row = multiply[inverses[a]]
                v = sum(bits[row[x]] for x in space)
                if v < code:
                    break
                stabilizer += v == code
            else:
                support = 0
                for x in space:
                    support |= directions[x]
                if support.bit_count() < 2:
                    continue
                d = next(i for i in range(1, n+1) if p**i == stabilizer+1)
                largest[support] = max(d, largest.get(support, 0))
                by_support[support] += 1
        assert raw == gaussian(p, m-1, k-1)
        seen += raw
        records[k] = by_support
    for k, by_support in records.items():
        hist = Counter((largest[s], z) for s, z in by_support.items())
        compare(p, n, h, k, hist)
    print("p,n,h", p, n, h, "subspaces", seen, "support/rank pairs",
          sum(len(c) for c in records.values()), "maxima",
          [max(c.values()) for c in records.values()], flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        line_log(sys.argv[1])
    for case in [(2, 1, 4), (2, 2, 3), (2, 2, 4), (2, 4, 2),
                 (3, 2, 3), (3, 3, 2), (2, 3, 3)]:
        ambient(*case)

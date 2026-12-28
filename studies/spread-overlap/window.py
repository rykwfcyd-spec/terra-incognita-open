"""Certify the ten remaining projections for binary rank n-1 supports.

Run as Python 3.10+ with no arguments. Optionally pass the output file of
moments.cpp to compare the representatives before solving the equations.
"""
from collections import Counter
from functools import lru_cache
from heapq import heappop, heappush
from pathlib import Path
import sys


MOD = {6: 67, 8: 285, 10: 1033, 12: 4179}
CASES = [
    (6, 2, 20, 59, 4),
    (8, 2, 12, 197, 118),
    (8, 2, 44, 195, 100),
    (8, 2, 136, 209, 148),
    (8, 2, 160, 158, 6),
    (8, 2, 168, 242, 18),
    (8, 2, 196, 105, 38),
    (8, 6, 34, 124, 28),
    (10, 2, 508, 837, 180),
    (12, 6, 528, 2742, 2930),
]


class Field:
    def __init__(self, n):
        self.n = n
        self.order = (1 << n)-1
        self.log = {}
        self.exp = []
        x = 1
        for i in range(self.order):
            assert x and x not in self.log
            self.log[x] = i
            self.exp.append(x)
            x <<= 1
            if x > self.order:
                x ^= MOD[n]
        assert x == 1
        self.exp *= 2

    def mul(self, x, y):
        return self.exp[self.log[x]+self.log[y]] if x and y else 0

    def inv(self, x):
        return self.exp[self.order-self.log[x]]

    def frob(self, x, i):
        return self.exp[(self.log[x] << (i % self.n)) % self.order] if x else 0


# For i < 0 the variable is the coefficient raised to 2^(-1-i).
# The first four coordinates will be the surviving variables.
NAMES = ('f2', 'f3', 'f-4', 'f4', 'f-3', 'g2', 'g3', 'g-4', 'f-5', 'g4', 'g-5')
ZERO = (0,)*len(NAMES)


def unit(name, power=1):
    return tuple(power if x == name else 0 for x in NAMES)


def constant(a):
    return {ZERO: a} if a else {}


def plus(a, b):
    p = a.copy()
    for term, c in b.items():
        if term in p and p[term] == c:
            del p[term]
        else:
            p[term] = p.get(term, 0) ^ c
    return p


def product(F, a, b):
    p = {}
    for u, c in a.items():
        for v, d in b.items():
            term = tuple(x+y for x, y in zip(u, v))
            z = p.get(term, 0) ^ F.mul(c, d)
            if z:
                p[term] = z
            else:
                del p[term]
    return p


def coefficient(h, row, col):
    t = col-row
    name = ('f' if h == 1 else 'g') + str(t)
    if name not in NAMES:
        assert -1-h <= t <= 1
        return {}
    j = row if t >= 0 else row+t+1
    assert j >= 0
    return {unit(name, 1 << j): 1}


def moment(F, u, D, B, coeff=coefficient):
    """Extract all contributing monomials, treating repeated labels as identical."""
    I = [j for j in range(5) if u >> j & 1]
    h = len(B)
    # Columns 0..5 encode x^(2^j) with j=-1,..,4, then h vertical
    # coordinates, followed by a constant in a trace factor.
    rows = []
    for d in D:
        rows.append([constant(F.frob(d, j)) for j in range(-1, 5)]
                    + [{}]*h + [constant(1)])
    for i in I:
        rows.append([coeff(h, i, j) for j in range(-1, 5)]
                    + [constant(F.frob(b, i)) for b in B] + [{}])

    @lru_cache(None)
    def extract(powers):
        k = sum(powers)
        if k == 0:
            return constant(1)
        p = {}
        for j, c in enumerate(rows[k-1]):
            if not c or not powers[j]:
                continue
            rest = list(powers)
            rest[j] -= 1
            p = plus(p, product(F, c, extract(tuple(rest))))
        return p

    base = [int(i in I) for i in range(-1, 5)] + [1]*h + [0]
    result = {}
    # No carry. Spend the extra factor either on a constant or on a
    # second copy of a vertical coordinate.
    for j in range(6, len(base)):
        v = base.copy()
        v[j] += 1
        result = plus(result, extract(tuple(v)))
    # Exactly one carry in the exponent of x.
    for i in I:
        v = base.copy()
        v[i+1] -= 1
        v[i] += 2
        result = plus(result, extract(tuple(v)))
    return result


def eliminate(F, rep):
    n, a, b, beta, t = rep
    assert n == F.n
    w = F.exp[F.order//3]
    eq = {u: plus(moment(F, u, (1, w), (1,)),
                  moment(F, u, (1, a, b), (beta, F.mul(t, beta))))
          for u in range(1, 32, 2)}
    todo = [5, 7, 11, 13, 17, 19, 25]
    for k, name in enumerate(NAMES[4:]):
        row = todo[k]
        col = unit(name)
        j = NAMES.index(name)
        # Every coefficient used to divide is a nonzero field constant.
        p = eq.pop(row)
        s = F.inv(p.pop(col))
        assert all(v[j] == 0 for v in p)
        p = {v: F.mul(c, s) for v, c in p.items()}

        @lru_cache(None)
        def power(i):
            if i == 0:
                return constant(1)
            return product(F, p, power(i-1))

        for r, poly in eq.items():
            z = {}
            for v, c in poly.items():
                d = v[j]
                w0 = v[:j]+(0,)+v[j+1:]
                z = plus(z, product(F, {w0: c}, power(d)))
            eq[r] = z
    assert all(not eq[k] for k in (1, 3, 9))
    assert all(not any(v[4:]) for p in eq.values() for v in p)
    return {k: {v[:4]: c for v, c in p.items()} for k, p in eq.items() if p}


def contradiction(F, equations):
    """Compute 1 by row operations and variable multiples in the ideal."""
    assert sorted(equations) == [15, 21, 23, 27, 29, 31]
    weights = (1, 1, 1, 4)
    # Packed exponents preserve addition. All weights and all individual
    # exponents of rows used in the computation are at most ten.
    def key(v):
        degree = sum(x*w for x, w in zip(v, weights))
        assert degree <= 10
        return (degree << 32) + sum(x << (8*i) for i, x in enumerate(v))

    variables = [key(tuple(int(i == j) for i in range(4))) for j in range(4)]
    todo = []
    basis = {}
    pushes = 0

    def push(p, shift=0):
        nonlocal pushes
        lead = max(p)+shift
        if (lead >> 32) <= 10:
            pushes += 1
            heappush(todo, (lead, pushes, p, shift))

    for p in equations.values():
        push({key(v): c for v, c in p.items()})
    while todo:
        _, _, p, shift = heappop(todo)
        q = {v+shift: c for v, c in p.items()}
        while q:
            v = max(q)
            if v not in basis:
                t = F.inv(q[v])
                row = {w: F.mul(c, t) for w, c in q.items()}
                if v == 0:
                    assert row == {0: 1}
                    return len(basis)
                basis[v] = row
                for variable in variables:
                    push(row, variable)
                break
            t = q[v]
            for w, c in basis[v].items():
                z = q.get(w, 0) ^ F.mul(t, c)
                if z:
                    q[w] = z
                else:
                    del q[w]
    raise ArithmeticError('no constant obtained')


def main():
    if len(sys.argv) > 1:
        raw = Path(sys.argv[1]).read_bytes()
        text = raw.decode('utf-16' if raw.startswith(b'\xff\xfe') else 'utf-8-sig')
        cases = [tuple(map(int, line.split()[1:])) for line in text.splitlines()
                 if line.startswith('window ')]
        assert Counter(cases) == Counter(CASES)
    for case in CASES:
        F = Field(case[0])
        eq = eliminate(F, case)
        pivots = contradiction(F, eq)
        print(case, 'nonconstant pivots', pivots, 'obtained 1')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run without -O for the assertion checks')
    main()

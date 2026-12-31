"""Exact certificates for the six-cycle calculation in HEXAGON.md."""

from fractions import Fraction
from itertools import product
from math import comb


N = 6
PATTERNS = [x for x in range(1 << N) if x.bit_count() == N // 2]


def sign(x, i):
    return 1 if (x >> (i % N)) & 1 else -1


def high(x):
    return frozenset(i for i in (-1, 1) if sign(x, min(i, 0)) == i)


def turn(x):
    return (x >> 1) | ((x & 1) << (N - 1))


def reflect(x):
    return sum(1 << i for i in range(N) if sign(x, -1 - i) < 0)


def allowed(x, y):
    if high(x) & high(y) or not (high(x) | high(y)):
        return False
    for step in (-1, 1):
        for i in range(N):
            j = i if step == 1 else -1 - i
            if sign(x, j) == sign(y, j):
                if sign(x, j) == step:
                    return False
                break
    return True


def orbit(x, y):
    todo, seen = [(x, y)], set()
    while todo:
        a, b = todo.pop()
        if (a, b) in seen:
            continue
        assert allowed(a, b)
        seen.add((a, b))
        todo.extend([(b, a), (reflect(a), reflect(b))])
        if sign(a, 0) != sign(b, 0):
            todo.append((turn(a), turn(b)))
        if sign(a, -1) != sign(b, -1):
            todo.append((turn_back(a), turn_back(b)))
    return seen


def turn_back(x):
    for _ in range(N - 1):
        x = turn(x)
    return x


def row_basis(equations):
    basis = {}
    for eq in equations:
        v = list(map(Fraction, eq))
        for j, a in enumerate(v):
            if not a:
                continue
            if j not in basis:
                assert j != len(v) - 1
                basis[j] = [z / a for z in v]
                break
            v[:] = [z - a * w for z, w in zip(v, basis[j])]
    return basis


def check_identity(basis, row):
    v = list(map(Fraction, row))
    for j in sorted(basis):
        v = [z - v[j] * w for z, w in zip(v, basis[j])]
    assert not any(v)


def check_tail():
    """Polynomial inequality for disagreement edges in the last section."""
    def edge(x, i):
        for _ in range(i):
            x = turn(x)
        return min(x, turn_back(reflect(x)))

    def lower(x):
        heights = [0]
        for i in range(N):
            heights.append(heights[-1] + sign(x, i))
        return [min(a, b) - min(heights)
                for a, b in zip(heights, heights[1:])]

    # Coefficients from the constant term up, in z.
    coefficients = {
        7: (0, 0, 24, 24), 11: (24, 0, 24), 13: (-24, -24),
        19: (0,), 21: (15, 9, 6), 25: (24, 24), 28: (0, 24, -24),
        37: (0,), 41: (51, 37, 14), 49: (-24, -24)
    }
    # For z=(3+4t)/(2+2t), clear the denominator to degree five.
    def transformed(j):
        return [sum(comb(j, a) * 3**(j-a) * 4**a * comb(5-j, b) * 2**(5-j)
                    for a in range(j+1) for b in range(6-j) if a+b == k)
                for k in range(6)]

    monomial = [transformed(j) for j in range(6)]
    low = {x: lower(x) for x in PATTERNS}
    count = 0
    for x, y in product(PATTERNS, repeat=2):
        if x >= y:
            continue
        out = [0] * 6
        for i in range(N):
            if sign(x, i) == sign(y, i):
                continue
            power = (low[x][i]+low[y][i]) // 2
            for a in (x, y):
                for j, b in enumerate(coefficients[edge(a, i)]):
                    out = [u+b*v for u, v in zip(out, monomial[power+j])]
        assert min(out) >= 0
        if (x, y) == (7, 56):
            assert min(out) > 0
        count += 1

    q = Fraction(3, 2)
    totals, masses = {}, {}
    for x in PATTERNS:
        group = min(edge(x, i) for i in range(N))
        row = totals.setdefault(group, [0]*4)
        masses[group] = masses.get(group, 0) + q**(low[x][0]+(sign(x, 0)<0))
        for i in range(N):
            for j, b in enumerate(coefficients[edge(x, i)]):
                row[j] += b*q**low[x][i]
    assert set(totals) == {7, 11, 13, 21}
    for group, row in totals.items():
        assert row == [masses[group]*Fraction(72, 5)*a - (9*b if group == 7 else 0)
                       for a, b in zip((5, 3, 2, 0), (167, 81, 54, -32))]
    assert count == 190
    print("190 disagreement polynomials and four orbit sums hold exactly.")


def main():
    index = {}
    for x, y in product(PATTERNS, repeat=2):
        if allowed(x, y) and (x, y) not in index:
            group = orbit(x, y)
            for pair in group:
                index[pair] = min(group)
    keys = sorted(set(index.values()))
    assert (len(index), len(keys)) == (140, 19)

    def linear(x, h=None):
        out = [0] * len(keys)
        for y in PATTERNS:
            if h is not None and h != high(y):
                continue
            if (x, y) in index:
                out[keys.index(index[x, y])] += 1
        return out

    r = {x: linear(x) for x in PATTERNS}
    equations = [[sum(col) for col in zip(*r.values())] + [-1]]
    for x in PATTERNS:
        a, b = (3, 2) if sign(x, 0) > 0 else (2, 3)
        equations.append([a * u - b * v for u, v in zip(r[x], r[turn(x)])] + [0])
        for h in (set(), {-1}, {1}, {-1, 1}):
            multiplicity = 0 if high(x) & h else comb(1 + len(high(x)), 2 - len(h))
            equations.append([3 * u - multiplicity * v
                              for u, v in zip(linear(x, h), r[x])] + [0])
    basis = row_basis(equations)
    assert len(basis) == 11

    lower = {(21, 44): 120, (21, 52): 100, (21, 56): 100, (22, 44): 20}
    upper = {(11, 56): 4, (13, 52): 36, (13, 56): 12, (21, 44): 12,
             (21, 52): 16, (22, 44): 12, (22, 50): 12, (22, 52): 20,
             (22, 56): 12, (25, 52): 16, (26, 52): 8, (26, 56): 8}
    check_identity(basis, [225 * v - lower.get(k, 0)
                           for k, v in zip(keys, r[7])] + [-17])
    check_identity(basis, [25 * v + upper.get(k, 0)
                           for k, v in zip(keys, r[7])] + [-2])

    for denom, weights, expected in (
        (1800, {(7, 56): 136, (11, 52): 6, (11, 56): 2, (13, 56): 6,
                (14, 56): 60, (22, 50): 1, (22, 52): 3, (25, 52): 3,
                (25, 56): 3, (28, 56): 93}, Fraction(17, 225)),
        (100, {(7, 56): 8, (14, 56): 4, (21, 42): 1, (21, 56): 1,
               (28, 56): 5}, Fraction(2, 25)),
    ):
        vector = [weights.get(k, 0) for k in keys] + [denom]
        assert min(vector) >= 0
        for row in equations:
            assert sum(a * b for a, b in zip(row, vector)) == 0
        assert Fraction(sum(a * b for a, b in zip(r[7], vector)), denom) == expected
        print(f"Attained {expected} with denominator {denom}")
    print("140 possible ordered pairs, 19 orbits, 11 independent equations")
    print("Both nonnegative certificates hold identically.")
    check_tail()


if __name__ == "__main__":
    main()

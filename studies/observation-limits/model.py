"""The target on its invariant real Fourier space, with dyadic enclosures."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial, isqrt

import numpy as np

BITS = 500
S = 1 << BITS
HIGH = BITS + 132
T = 1 << HIGH
SITES = (0, 2, 4, 6, 8, 9, 10, 12, 14, 16, 18)
ODD = (1, 3, 5, 7, 9)
EVEN = (2, 4, 6, 8)
TAU = Fraction(1, 1 << 12)
RATES = (3, 2, 2, 2, 1, 1, 1)
START = (0, 5, 10, 15, 20, 21, 22)
LEAVES = ((2, -2, 0), (3, -4, 1), (7, 6, -1))


def norm(matrix):
    """Maximum absolute row sum of a Python-integer matrix."""
    return int(abs(matrix).sum(axis=1).max())


def rotation():
    """Cosine and sine of theta to within 2^17/T."""
    def atan(d):
        assert 321 * d**321 > T
        return sum((-1)**j * (T // ((2*j + 1)*d**(2*j + 1))) for j in range(160))

    pi = 16*atan(5) - 4*atan(239)
    angle = 2*pi*(isqrt(2*T*T) - T) // T
    assert 0 < angle < 3*T
    assert 2 * T * 3**257 < factorial(257)
    c, s, term = T, 0, T
    for j in range(1, 257):
        term = term*angle // (j*T)
        if j % 2:
            s += (-1)**(j//2) * term
        else:
            c += (-1)**(j//2) * term
    assert max(abs(c), abs(s)) < 2*T
    return Fraction(c, T), Fraction(s, T)


def generator(c, s):
    """Columns are images of basis functions. Rotation 3 to 0 adds theta."""
    cos = (1, c, c*c - s*s)
    sin = (0, s, 2*c*s)
    q = np.zeros((46, 46), dtype=object)
    color = np.zeros(46, dtype=object)
    one = np.zeros_like(color)
    for i, u in enumerate(START):
        d = 4**(i+1)
        a = Fraction(d, 2*RATES[i])
        one[u] = one[u+23] = 1
        for j in range(5 if i < 4 else 1):
            k = (j+1)//2
            v = u+j
            color[v] = int(i in (0, 2))
            color[v+23] = 1-color[v]
            q[v, v] = -d-a*k*k
            q[v, v+23] = d//2
            q[v+23, v] = 1
            q[v+23, v+23] = -1
            if i >= 4:
                continue
            for neighbor in ((i+1) % 4, (i-1) % 4):
                sign = {(3, 0): 1, (0, 3): -1}.get((i, neighbor), 0)
                w = START[neighbor]+j
                q[v, w] = a * (cos[k] if sign else 1)
                if k and sign:
                    step = 1 if j % 2 else -1
                    q[v, w+step] = step * sign * a * sin[k]
        if i >= 4:
            b = LEAVES[i-4]
            for k, v in enumerate((0, 1, 3)):
                q[u, v] = a * Fraction(b[k], (2 if k else 1)*b[0])
                q[v, u] = Fraction(4, 6) * Fraction(b[k], 12)
    assert not (q @ one).any() and sum(color) == 23
    return q, color, one


@lru_cache(None)
def sample(compressed=False):
    """Compute exp(Q/4096) with row-norm error at most 47/S."""
    q, mask, one = generator(*rotation())
    if compressed:
        # The finite triple chain deletes the sine columns at 0 and its copy.
        removed = [2, 4, 25, 27]
        q[removed] = 0
        q[:, removed] = 0
    return exponential(q, 9), mask, one


def exponential(q, squares):
    """Enclose the full or killed exponential at a step or half a step."""
    assert len(q) <= 46 and squares in (8, 9)
    q = np.array([[int((a * (1 << (HIGH-21))) // 1) for a in row]
                  for row in q], dtype=object)
    assert norm(q) <= T//32 and 2*T < 32**129
    term = np.eye(len(q), dtype=object)*T
    K = term.copy()
    for j in range(1, 129):
        term = ((q @ term) >> HIGH) // j
        K += term
    for _ in range(squares):
        assert norm(K) <= 3*T
        K = (K @ K) >> HIGH
    assert norm(K) <= 3*T
    return K >> (HIGH-BITS)


@lru_cache(None)
def word(x, compressed=False):
    K, mask, one = sample(compressed)
    if not x:
        return one*S
    if x[0] == 0:
        return mask * word(x[1:], compressed)
    return (K @ word(tuple(i-1 for i in x), compressed)) >> BITS


def subsets(items, order):
    return [u for i in range(order+1) for u in combinations(items, i)]


def both(items):
    return items + [(0,) + x for x in items]


def canonical(x, y):
    """Translation and reversal class. The empty observation is already known."""
    points = sorted({-i for i in x} | set(y))
    if not points:
        return (-1,)
    gaps = tuple(b-a for a, b in zip(points, points[1:]))
    return min(gaps, gaps[::-1])


def shift(x):
    return tuple(j+1 for j in x)


G = both(subsets(ODD, 3))
D = both(subsets(EVEN, 3))
X = subsets(ODD[:-1], 3)[1:]
H = list(combinations(ODD, 4))
C = [u for u in G if len(u) == 4]
EZ = (0,) + EVEN
D_PLUS = D + [EVEN, EZ]
BASIS = [u for u in D if len(u) <= 3] + [u for u in D if len(u) == 4]
BASIS += X + [H[0], EVEN]
SEVEN = {canonical((), x) for x in subsets(SITES, 7)}
EIGHT = {canonical((), x) for x in combinations(SITES, 8)}
BASE = {canonical(x, x) for x in H[1:]}
NINE = {canonical(x, x) for x in H}
NINE |= {canonical(H[i], C[j]) for i, j in ((1, 1), (1, 7), (2, 8), (3, 6))}
EXTRA = EIGHT - {canonical(h, g) for h in H for g in H+C}
ORDINARY = sorted(EIGHT - BASE - EXTRA)

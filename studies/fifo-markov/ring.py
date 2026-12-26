"""Circular FIFO requests. Exact series bounds and direct first-passage checks."""
from fractions import Fraction as F
from math import comb
import numpy as np
from scipy.sparse import eye, csr_matrix
from scipy.sparse.linalg import spsolve

BETA = F(9, 10)


def moments(weights, degree):
    return tuple(sum(F(w, 400) * (s - 1)**k for s, w in weights.items())
                 for k in range(degree + 1))


def limits(x, y, beta=BETA):
    """n^4 times the difference of miss rates. Weights in units of 1/400."""
    p, excess, second, third = moments(x, 3)
    assert (p, excess, second) == moments(y, 2)
    mu = 1 + excess
    delta = (third - moments(y, 3)[3]) / 6
    b = beta / mu
    assert 0 < b < 1
    # j=3, followed by the density of a sum of j-2 uniforms at integers.
    total = 4 * delta * beta**3 / mu**5
    density = [F(0), F(1)]
    stop = 160
    for j in range(4, stop + 1):
        m = j - 2
        if m > 2:
            old = density + [F(0)]
            density = [F(0)] + [(i*old[i] + (m-i)*old[i-1])/(m-1)
                                for i in range(1, m)]
        assert sum(density) == 1
        factor = sum((1, -2, 1)[(-i) % 3] * v for i, v in enumerate(density))
        total -= (j+1) * delta * (-b)**j * factor / mu**2
    scale = 27 / p**2
    tail = 2 * scale * abs(delta) / mu**2 * b**(stop+1) * (
        (stop+2)/(1-b) + b/(1-b)**2)
    assert tail < F(1, 10**12)
    d, e = (F(x.get(i, 0) - y.get(i, 0), 400) for i in (2, 3))
    return [scale * (total + beta**3 * shift)
            for shift in (0, 4*d, (16-20*p)*d + 4*e)]


def hitting(n, weights, target=1):
    """Solve h(i) = 1 + E h(i+step), with h(target) = 0."""
    row, col, val = [], [], []
    for i in range(n):
        if i != target:
            for step, prob in weights.items():
                row.append(i)
                col.append((i+step) % n)
                val.append(float(prob))
    matrix = eye(n, format="csr") - csr_matrix((val, (row, col)), shape=(n, n))
    return spsolve(matrix, (np.arange(n) != target).astype(float))[0]


def exact_rate(n, weights):
    """Eliminate the hitting-time equations over the rationals for S = 9."""
    law = {s: F(w, 400) for s, w in weights.items()}
    law[9] = BETA / 9
    law[1] = 1 - sum(law.values())
    matrix = []
    for i in range(n):
        row = [F(0)] * (n+1)
        row[i] = F(1)
        if i != 1:
            row[-1] = F(1)
            for step, prob in law.items():
                row[(i+step) % n] -= prob
        matrix.append(row)
    # Eliminate backwards to leave the equation for h(0) in the top row.
    for j in range(n-1, 0, -1):
        pivot = matrix[j]
        for i in range(j):
            row = matrix[i]
            if row[j]:
                factor = row[j] / pivot[j]
                matrix[i] = [a - factor*b for a, b in zip(row, pivot)]
    return matrix[0][0] / matrix[0][-1]


def scaled(n, x, y):
    def rate(w):
        s = n // 3
        law = {i: F(v, 400) for i, v in w.items()}
        law[s] = BETA / s
        law[1] = 1 - sum(law.values())
        assert min(law.values()) > 0
        return 1 / hitting(n, law)
    return n**4 * (rate(x) - rate(y))


def ring():
    for n in range(4, 25):
        for p in (F(1, n), F(1, 3), F(1, 2)):
            h = n*p/(1-(-p)**n) + 1/(1+p)
            assert abs(hitting(n, {1: 1-p, 2: p}) - float(h)) < 1e-11
    # Hold the short steps fixed and vary the frequency of the long jump.
    x, y = {2: 63, 3: 2, 4: 2, 5: 2, 6: 7}, {2: 64, 4: 2, 5: 4, 6: 6}
    for k, digits in [(5, (253827, -681076, -727821)),
                      (7, (438046, -2127328, -2255597)),
                      (9, (475628, -4976727, -5249344))]:
        values = limits(x, y, F(k, 10))
        for a, target in zip(values, digits):
            assert abs(a - F(target, 10**6)) + F(1, 10**12) < F(1, 2*10**6)
        print("beta", F(k, 10), *(f"{float(a):+.6f}" for a in values))
    # Two pairs of short-step laws, then the two halves of a sixth difference.
    even, odd = ({i+2: comb(6, i) for i in range(k, 7, 2)} for k in (0, 1))
    assert moments(even, 5) == moments(odd, 5)
    for n, sign in ((28, 1), (29, -1)):
        gap = exact_rate(n, even) - exact_rate(n, odd)
        assert sign * gap > 0
        print(n, "pages, exact difference", gap)
    matched = []
    for parity in (even, odd):
        w = {i: F(v, 10) for i, v in parity.items()}
        for i, v in ((2, 633), (4, 38), (6, 57)):
            w[i] = w.get(i, 0) + F(v, 10)
        matched.append(w)
    assert moments(matched[0], 5) == moments(matched[1], 5)
    pairs = [
        ({2: 47, 3: 24, 4: 2, 6: 3}, {2: 56, 4: 20}),
        ({2: 59, 3: 9, 4: 1, 5: 3, 7: 4}, {2: 64, 4: 2, 5: 4, 6: 6}),
        (even, odd),
        tuple(matched),
    ]
    assert moments(matched[0], 2) == moments(pairs[1][0], 2)
    rounded = [(2853768, -46217423, -15956856), (3567210, -23694563, -30510006)]
    for index, (x, y) in enumerate(pairs):
        expected = limits(x, y)
        if index < 2:
            for a, digits in zip(expected, rounded[index]):
                assert abs(a - F(digits, 10**6)) + F(1, 10**12) < F(1, 2*10**6)
        elif index == 2:
            assert expected == [0, F("30.7546875"), F("-73.81125")]
        else:
            assert expected[0] == 0 and expected[1] > 0 > expected[2]
        print("limits", *(f"{float(a):+.8f}" for a in expected))
        for r, a in enumerate(expected):
            n = 1440 + r
            extrap = (n*scaled(n, x, y) - (n-720)*scaled(n-720, x, y))/720
            assert abs(extrap - float(a)) < 0.3
            print("remainder", r, "finite extrapolation", f"{extrap:+.6f}")

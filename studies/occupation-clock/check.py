"""Finite exact checks for the occupation clock. Uses the standard library."""

from fractions import Fraction as F
from math import comb


def add(left, right):
    result = [0] * max(len(left), len(right))
    for poly in (left, right):
        for k, value in enumerate(poly):
            result[k] += value
    return result


def scale(poly, factor):
    return [factor * x for x in poly]


def moments():
    # (1 - T_k(x)) / (1 - x). Ascending powers of x.
    previous, current = [1], [0, 1]
    for k in range(1, 8):
        difference = add([1], scale(current, -1))
        quotient = [sum(difference[:i + 1]) for i in range(k)]
        assert add(quotient, [0] + scale(quotient, -1)) == difference
        assert quotient[-1] == 2 ** (k - 1)
        assert sum(quotient) == k * k
        previous, current = current, add([0] + scale(current, 2), scale(previous, -1))

    # pi < 22/7. Even the global sequence has this separation.
    pi_upper = F(22, 7)
    assert pi_upper**2 / (4 * 2**6) < F(1, 16)
    correction = F(16, 15)**6 * (F(1, 15) + F(1, 4))
    assert correction < F(1, 2)
    assert 18 + 7 * F(3, 2) < 29
    print("Seven basis polynomials. Absolute rate correction at most", correction)


def layers():
    # Laurent degrees before and after averaging over the roots.
    dimensions = [15] * 4
    for length, degree in [(3, 1), (3, 1), (5, 1), (5, 2), (5, 2)]:
        probe_order = (7 + degree) // length
        assert length * probe_order + degree <= 7
        dimensions.append(2 * probe_order + 1)
    assert dimensions == [15] * 4 + [5] * 2 + [3] * 3
    r = 2 * sum(dimensions)
    assert (r, 2 * r - 1) == (158, 315)
    # Use j^2 >= j, so sum 2^(-2j^2) <= 1/3.
    max_loss = 49 * F(22, 7)**2 / (450 * 3)
    assert 1 + max_loss < 2
    for v in range(8):
        assert 2 * (v + 1) + max_loss < 2 * (v + 2)
    print("Rank", r, "window", 2 * r - 1, "angular decay at most", max_loss)


def clock():
    # Exact parity test on a finite list of arbitrary signed counts.
    # Work in half turns of the folded phase. No trigonometric rounding.
    count = [(-1)**j * (j**2 + j // 3 + 1) for j in range(1, 55)]
    net_twists = -5
    total = sum(F(x + 2 * net_twists, 2 ** (j*j)) for j, x in enumerate(count, 1))
    for j, signed in enumerate(count, 1):
        scaled = total * 2 ** (j*j)
        later = sum(F(x + 2 * net_twists, 2 ** (k*k - j*j))
                    for k, x in enumerate(count[j:], j + 1))
        assert (scaled - later) % 2 == abs(signed) % 2
    # Coefficients through degree 16 in exp(-t) exp(-t) = exp(-2t).
    for k in range(17):
        assert sum((-1)**i * (-1)**(k-i) * comb(k, i)
                   for i in range(k + 1)) == (-2)**k
    print("Folded phase parity holds on three complete rounds of 18 indices.")


if __name__ == "__main__":
    layers()
    moments()
    clock()

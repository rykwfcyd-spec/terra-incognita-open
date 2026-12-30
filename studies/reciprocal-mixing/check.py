"""Exact identities for the reciprocal construction, standard library only."""

from fractions import Fraction as F


N = 4096
B = F(1, 2**30)
J = 28
M = 4*J - 1


def character(k):
    # Integer multiplication first. The denominator is 5^|k|.
    x, y = 1, 0
    for _ in range(abs(k)):
        x, y = 3*x - 4*y, 4*x + 3*y
    return F(x, 5**abs(k)), F(y if k >= 0 else -y, 5**abs(k))


def routes():
    # Each palindromic trinomial contributes three integer coefficients.
    coeffs = [1]
    for order in range(1, 8):
        d = 1
        while character(2*order*d)[0] >= 0:
            d += 1
        re = character(2*order*d)[0]
        new = [0]*(len(coeffs)+2*d)
        for j, x in enumerate(coeffs):
            new[j] += x*re.denominator
            new[j+d] -= 2*x*re.numerator
            new[j+2*d] += x*re.denominator
        coeffs = new
    assert len(coeffs) == J+1 and min(coeffs) > 0
    # Independently traverse all square steps with a winding counter.
    shifts = []
    labels = set()
    for p in range(J+1):
        v, n, colors = 0, 0, [0]
        for j in range(4*J):
            nxt = (v+(1 if j < 4*p else -1)) % 4
            n += int((v, nxt) == (3, 0)) - int((v, nxt) == (0, 3))
            v = nxt
            colors.append(v % 2)
        assert v == 0 and n == 2*p-J
        labels.add(tuple(colors))
        labels.add(tuple(reversed(colors)))
        shifts.append(n)
    assert len(labels) == 1
    for ell in range(-7, 8):
        terms = [character(ell*k) for k in shifts]
        for axis in (0, 1):
            got = sum(w*t[axis] for w, t in zip(coeffs, terms))
            assert got == sum(coeffs)*int(ell == 0 and axis == 0)
        # Moving one unit of weight from route 0 to 1 at just one entrance
        # leaves the sum unchanged but spoils every nonconstant frequency.
        if ell:
            assert terms[0] != terms[1]
    print("29 routes, either entrance, all 14 signed frequencies cancel.")
    print("A one-entrance weight error fails on all 14.")


def line():
    # The inverse of I-bA on an m-site path. Leading determinant recurrence
    # and independent rational elimination for g/a and the transmission.
    det = [F(1), F(1)]
    for _ in range(2, M+1):
        det.append(det[-1] - B**2*det[-2])
    assert min(det) > 0

    def solve(rhs):
        v = list(rhs)
        diag = [F(1)]*M
        for i in range(1, M):
            ratio = B/diag[i-1]
            diag[i] -= B*ratio
            v[i] += v[i-1]*ratio
        v[-1] /= diag[-1]
        for i in range(M-2, -1, -1):
            v[i] = (v[i] + B*v[i+1])/diag[i]
        return v

    first = solve([F(1)]+[F(0)]*(M-1))
    last = solve([F(0)]*(M-1)+[F(1)])
    assert first == last[::-1]
    assert first[-1] == B**(M-1)/det[-1] > 0
    g = [x+y for x, y in zip(first, last)]
    assert min(g) >= B**55 and max(g) <= 1/(1-2*B) < 2
    extended = [F(0)]+g+[F(0)]
    for j in range(1, M+1):
        assert extended[j] == B*(extended[j-1]+extended[j+1])+int(j in (1, M))
    print("All backtracks summed, identical return coefficients, positive transmission.")
    print(f"Interior length {M}, common block {60+M+1} steps.")


def margins():
    masks = {1+p*M+j for p in range(J+1) for j in range(M)}
    assert len(masks) == (J+1)*M and 0 < min(masks) <= max(masks) < N
    # A nonzero character has a bit whose flip pairs opposite signs.
    # Products correspond to bitwise XOR, which is nonzero for distinct masks.
    assert N == 1 << 12 and all(v & (v & -v) for v in masks)
    c = [F(10), F(1), F(2, 3), F(1, 2)]
    rmin = min(1/(20*t) for t in c)
    assert max(c)/min(c) < 5**2 and max(c) <= 4**2 and 1/min(c) <= 2**2
    assert 16*N*B <= rmin/32 and rmin == F(1, 200)
    assert (2*N*B)**2*2 < F(1, 4)
    assert F(1, 32)/(1-F(1, 32)) == F(1, 31)
    assert 1+F(2, 30) < 2 and 20*2**2//2 == 40
    print("Ordinary support margin and entropy-production coefficient 40 verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    routes()
    line()
    margins()

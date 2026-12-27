"""Rational proof of the slow-point threshold bracket in proofs/slow-state.md."""
from fractions import Fraction as F
from poles import log_interval


def ln(x):
    assert x >= 1
    n = 0
    while x > 2:
        n += 1
        x /= 2
    a, b = log_interval(x)
    c, d = log_interval(F(2))
    return a+n*c, b+n*d


def bounds(c):
    lam, fast, q = F(43, 40), F(29, 5), F(1, 8)
    z, k = q*fast/lam, F(4)
    B = z/(1-z*z)
    low, high = ln((1+z)/(1-z))
    lk, uk = ln(k)
    D = fast-lam
    values = []
    for H in (low/2, high/2):
        X = 2*D*q*(B-H)/(lam-c)
        Y = 2*D*(B+H)/(fast-c)
        for a in (lk, uk):
            values.append((k-1+a-(X+Y)/(1+q), 1/k-1-a+(Y-X)/(1-q)))
    return [(min(v), max(v)) for v in zip(*values)]


if __name__ == "__main__":
    t = F(125448, 100000)
    l, h = ln(t)
    (a, _), (b, _) = bounds(F(759, 1000))
    assert a+l+1-1/t > F(1, 10000)
    assert b-h+1-t > F(1, 10000)
    (_, A), (_, B) = bounds(F(760, 1000))
    assert (t-1)*h+t*A+B < -F(1, 100)
    print("0.759 < c_dagger < 0.760")

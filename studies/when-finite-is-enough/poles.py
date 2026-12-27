"""Rational similarities for proofs/no-cancellation.md. Standard library only."""
from fractions import Fraction as F
from decimal import Decimal, localcontext


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def inverse(a):
    n = len(a)
    z = [x + y for x, y in zip(a, eye(n))]
    for i in range(n):
        j = next(j for j in range(i, n) if z[j][i])
        z[j], z[i] = z[i], z[j]
        z[i] = [x / z[i][i] for x in z[i]]
        for j in range(n):
            if i != j:
                z[j] = [x - z[j][i]*y for x, y in zip(z[j], z[i])]
    return [row[n:] for row in z]


def log_interval(t):
    assert 1 <= t <= 2
    x = (t-1)/(t+1)
    val = 2*sum(x**(2*i+1)/(2*i+1) for i in range(30))
    return val, val + 2*x**61/(61*(1-x*x))


def cost(s, w):
    n = len(w)
    entry = [-v for v in product([w], s)[0]]
    leave = [-p*sum(row) for p, row in zip(w, s)]
    assert min(entry + leave + w) > 0
    assert sum(entry) == sum(leave)
    pairs = list(zip(entry, leave))
    for i in range(n):
        for j in range(i):
            if s[i][j] or s[j][i]:
                pairs.append((w[i]*s[i][j], w[j]*s[j][i]))
    lo = hi = F(0)
    for p, q0 in pairs:
        assert min(p, q0) > 0
        t = max(p, q0)/min(p, q0)
        bits = 0
        while t > 2:
            t /= 2
            bits += 1
        l, h = log_interval(t)
        a, b = log_interval(F(2))
        lo += abs(p-q0)*(l+bits*a)
        hi += abs(p-q0)*(h+bits*b)
    return lo, hi


def example(c, step):
    r, q = F(3, 5), F(1, 8)
    tau = r*(1+q*q)/(2*q)
    # In increasing order of the forward exit rate.
    s = [[-1-tau, tau+r, F(0)], [tau-r, -1-tau, F(0)], [F(0), F(0), -c]]
    w = [F(1, 2), F(1, 2), F(1)]
    b = [-sum(row) for row in s[:2]]
    entry = [-v for v in product([w], s)[0][:2]]
    inv = inverse([[s[i][j]+(c if i == j else 0) for j in range(2)] for i in range(2)])
    u = product(inv, [[x] for x in b])
    v = product([entry], inv)
    m = eye(3)
    for i in range(2):
        m[i][2] = step*u[i][0]
        m[i][i] -= m[i][2]
        m[2][i] = -step*v[0][i]/w[2]
        m[2][2] -= m[2][i]
    changed = product(inverse(m), product(s, m))
    weights = product([w], m)[0]
    assert all(sum(row) == 1 for row in m)
    assert product(s, m) == product(m, changed)
    assert all(changed[i][j] > 0 for i in range(3) for j in range(3) if i != j)
    before, after = cost(s, w), cost(changed, weights)
    # Compare actions before normalization by the fixed total entry flux.
    return (after[0]-before[1])/step, (after[1]-before[0])/step


def show(t):
    with localcontext() as ctx:
        ctx.prec = 13
        return Decimal(t.numerator)/Decimal(t.denominator)


if __name__ == "__main__":
    for c, sign in ((F(1, 4), 1), (F(1), -1), (F(3), 1), (F(7), -1)):
        ratios = []
        for step in (F(1, 10**4), F(1, 10**8)):
            x, y = example(c, step)
            assert 0 < min(sign*x, sign*y)
            assert 0 <= y-x < F(1, 10**17)
            ratios.append(show(x))
        print("rate", c, "cost difference / step", *ratios)

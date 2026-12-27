"""Exact finite paths with forward and reversed hidden modes of opposite parity."""
from decimal import Decimal, getcontext
from fractions import Fraction as F
from math import factorial

getcontext().prec = 42
q, r = F(1, 70), F(3, 5)
tau, w = r*(1+q**2)/(2*q), r*(1-q**2)/(2*q)
lam, high, kappa = 1+tau-w, 1+tau+w, 2*w
total = 1/(1-q*q)


def dec(x):
    return Decimal(x.numerator)/Decimal(x.denominator)


def j(a, b):
    return dec(a-b)*dec(a/b).ln()


def run(n):
    # A rational grid in u for the finite examples (the asymptotic proof uses s).
    H, step, margin = n*n, 4*q/n, F(2, n)
    delta = step*(1+margin)/(1-q*q)
    interior = (1+margin)*2*r*delta**2/(H*step*(1-q*q))
    end = (total-(n-1)*interior)/2
    pi = [end]+[interior]*(n-1)+[end]
    x = [F(2*i-n, n) for i in range(n+1)]
    u = [q*t for t in x]
    assert min(pi) > 0 and sum(pi) == total
    def dot(v, z):
        return sum(p*y*t for p, y, t in zip(pi, v, z))
    one = [F(1)]*(n+1)
    k = q*q*total/dot(u, u)
    cum = F(0)
    c = []
    for i in range(n):
        cum -= kappa*pi[i]*u[i]
        c.append(cum/(u[i+1]-u[i]))
    assert min(c) > 0 and c == c[::-1]
    left = [F(0)]+[t/p for t, p in zip(c, pi[1:])]
    right = [t/p for t, p in zip(c, pi)]+[F(0)]
    diag = [lam+l+h for l, h in zip(left, right)]
    assert max(diag) <= H/delta**2

    def mul(v):
        return [d*v[i]-left[i]*v[i-1]-right[i]*v[(i+1) % (n+1)]
                for i, d in enumerate(diag)]

    def solve(rhs):
        # Tridiagonal solve for (lambda I - R)^{-1}.
        val = list(rhs)
        piv = list(diag)
        for i in range(1, n+1):
            b = left[i]/piv[i-1]
            val[i] += b*val[i-1]
            piv[i] -= b*right[i-1]
        val[-1] /= piv[-1]
        for i in reversed(range(n)):
            val[i] = (val[i]+right[i]*val[i+1])/piv[i]
        assert mul(val) == rhs
        return val

    assert mul(u) == [high*t for t in u]
    even = [-F(3, 8)*(1-t*t) for t in x]
    odd = [-t*(1-t*t)/3 for t in x]
    even[0] = even[-1] = -dot(one, even)/(2*end)
    odd[-1] = -dot(u, odd)/(2*q*end)
    odd[0] = -odd[-1]
    e, o = solve(even), solve(odd)
    assert e == e[::-1] and o == [-t for t in o[::-1]]
    assert dot(e, one) == dot(o, u) == 0 and any(e) and any(o)
    m = [1-t+b for t, b in zip(u, o)]
    v = [1+k*t+b for t, b in zip(u, e)]
    bm, av = mul(m), mul(v)
    assert min(m+v+bm+av) > 0

    # Full projection and both initial derivatives; no sample-time tolerances.
    assert dot(m, v) == dot(av, m) == 1
    assert dot(av, bm) == 1-r*r
    assert dot(av, o) == dot(bm, e) == 0
    entry = [p*a*t for p, a, t in zip(pi, av, m)]
    exit_ = [p*b*t for p, b, t in zip(pi, bm, v)]
    cap = sum(delta**h/factorial(h) for h in range(6))
    excess = sum(j(a, b) for a, b in zip(entry, exit_))
    current = F(0)
    for i in range(n):
        out = c[i]*v[i]*m[i+1]
        back = c[i]*v[i+1]*m[i]
        assert 0 < max(out, back) < cap*min(out, back)
        current += entry[i]-exit_[i]
        assert out-back == current
        excess += j(out, back)
    optimum = j(1+r, 1-r)+j((tau+r)/2, (tau-r)/2)
    print(f"N={n} d_cap={float(delta):.7g} H*(E-E0)={H*(excess-optimum):.12f}")


if __name__ == "__main__":
    for count in (16, 32, 64, 128, 256):
        run(count)

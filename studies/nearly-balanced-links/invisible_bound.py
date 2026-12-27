"""Rational integral separation. Floats only suggest a tangent; its sign is certified."""
from fractions import Fraction as F
from math import ceil, log

r, q = F(3, 5), F(1, 70)
tau, w = r*(1+q*q)/(2*q), r*(1-q*q)/(2*q)
a, Z, M, det = 1+tau, r*r, 1+2*tau+r*r, w*w
f, lam, high = 1-Z, a-w, a+w
unit = 10**16


def log_half(z):
    # z in [1,2]. Truncate the atanh expansion and round outwards.
    assert 1 <= z <= 2
    x = (z-1)/(z+1)
    y = x
    v = F(0)
    for j in range(17):
        v += 2*y/(2*j+1)
        y *= x*x
    err = 2*y/(35*(1-x*x))
    return F(int(v*unit), unit), F(ceil((v+err)*unit), unit)


ln2 = log_half(F(2))


def log_interval(z):
    assert z > 0
    if z < 1:
        lo, hi = log_interval(1/z)
        return -hi, -lo
    k = 0
    while z > 2:
        k += 1
        z /= 2
    lo, hi = log_half(z)
    return lo+k*ln2[0], hi+k*ln2[1]


def mu_interval():
    t = log_interval((1+r)/(1-r))
    h = log_interval((1+q)/(1-q))
    return [(t[i]+h[i])/r+2/f-a/det for i in (0, 1)]


m0, m1 = mu_interval()
assert F(54, 10) <= m0 <= m1 <= F(55, 10)


def tangent(amount):
    # Choose t with U(t)+amount >= 0, so the term multiplying A can be dropped.
    lo, hi = 0.1, 10.
    for _ in range(45):
        b = (lo+hi)/2
        if log(b)+1-1/b+float(amount) > 0:
            hi = b
        else:
            lo = b
    t = F(ceil(10**8*hi)+1, 10**8)
    l, h = log_interval(t)
    assert l+1-1/t+amount >= 0
    return -h+1-t


def bounds(x):
    u = q*x
    b0 = (lam-high*u)/(1-u)
    b = b0-x*(1-x*x)/(3*(1-u))
    a1 = (lam+high*u-F(3, 8)*(1-x*x))/(1+u)
    assert F(1, 5) < min(a1, b) <= max(a1, b) < 2
    z, zz = 1-b0, 1-(lam+high*u)/(1+u)
    v = z+zz
    assert v == (z*z-Z)/(tau+z)
    s0, s1 = log_interval((1+u)/(1-u))
    alpha_lo, alpha_hi = 2*Z/f-m1+s0-a*z/det, 2*Z/f-m0+s1-a*z/det
    beta_lo, beta_hi = 2*Z/f-m1-s1-a*zz/det, 2*Z/f-m0-s0-a*zz/det
    l, h = log_interval(a1/b)
    trial = (m1*f+M*v/det + alpha_hi*a1+beta_hi*b+
             max(l*(a1-b), h*(a1-b))+m1*a1*b)
    two = m0*f+M*v/det + b0*(beta_lo+tangent(alpha_lo+m0*b0))
    return trial/(1-u*u), two/(1-u*u)


def certify(n=1024):
    upper, lower = 0, 0
    for j in range(n):
        up, low = bounds(F(2*j+1-n, n))
        upper += ceil(up*unit)
        lower += low*unit//1
    # Bound 5000 on both absolute second derivatives, see proofs/unseen-advantage.md.
    err = F(5000, 3*n*n)
    upper = 4*r*q*(F(2*upper, n*unit)+err)
    lower = 4*r*q*(F(2*lower, n*unit)-err)
    print("trial upper", upper, float(upper))
    print("two-mode lower", lower, float(lower))
    assert upper < F(18, 10000) < F(199, 100000) < lower


if __name__ == "__main__":
    certify()

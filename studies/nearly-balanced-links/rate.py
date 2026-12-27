"""Exact flow equations under simultaneous affinity and escape-rate caps.

No external packages. Decimal is used to choose rational points and print costs.
All realization and cap checks are carried out on the resulting fractions.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import factorial

getcontext().prec = 50
r, tau = F(3, 5), F(20)
Z, det = r*r, tau*tau-r*r
f, M = 1-Z, 1+2*tau+Z


def dec(x):
    return D(x.numerator)/D(x.denominator)


def affinity(y):
    return ((1+y)/(1-y)).ln()/2


def cost(p, q):
    return dec(p-q)*dec(p/q).ln()


r0, tau0 = dec(r), dec(tau)
half = affinity(r0/tau0)
optimum = 4*r0*affinity(r0)+2*r0*half
mu = 2*affinity(r0)/r0+2/dec(f)-(1+tau0)/dec(det)+half/r0


def local(z):
    # Minimize the local gap over A, with B=1-z fixed. Newton in log(A/B).
    y, b = tau0+z, 1-z
    v = (z*z-dec(Z))/y
    h = mu*dec(f)+dec(M/det)*v
    ell = (y/dec(det).sqrt()).ln()
    alpha = 2*dec(Z/f)-mu+ell-dec((1+tau)/det)*z
    beta = 2*dec(Z/f)-mu-ell+dec((1+tau)/det)*(z-v)
    t = D(0)
    for _ in range(16):
        e = (-t).exp()
        err = t+1-e+alpha+mu*b
        if abs(err) < D("1e-42"):
            break
        t -= err/(1+e)
    assert abs(err) < D("1e-40")
    a = b*t.exp()
    return a, h+alpha*a+beta*b+(a-b)*t+mu*a*b


def midpoint(n):
    return 4*r0*half*sum(local(dec(det).sqrt()*(
        half*(2*i+1-n)/n).exp()-tau0)[1] for i in range(n))/n


def rounded(x):
    return F(round(x, 28))


def build(n):
    H = n*n
    eta = F(2, n)
    delta = rounded(2*half/n/(1-dec(eta)))
    rate = H/delta**2
    z = [-r]+[rounded((tau0-r0)*(2*half*k/n).exp()-tau0)
              for k in range(1, n)]+[r]
    mid = rounded((1+dec(eta))*2*r0*dec(delta)**2/(H*(2*half/n)))
    w = [F(0)]+[mid]*(n-1)+[F(0)]
    a = [F(0)]+[mid*rounded(local(dec(t))[0]) for t in z[1:-1]]+[F(0)]
    for v, target in ((w, 0), (a, Z)):
        moment = sum(u*t for u, t in zip(v, z))
        left = 1-sum(v)
        v[0] = (left-(target-moment)/r)/2
        v[-1] = left-v[0]
        assert sum(v) == 1 and sum(u*t for u, t in zip(v, z)) == target
    b = [u*(1-t) for u, t in zip(w, z)]
    assert min(w) > 0 and min(a) > 0 and min(b) > 0 and sum(b) == 1

    right, left = [], [F(0)]
    current = F(0)
    for k in range(n):
        dz = z[k+1]-z[k]
        assert dz > 0
        drift = det-(tau+z[k])**2
        current += a[k]-b[k]
        val = (w[k]*drift+left[k]*(z[k]-z[k-1]))/dz
        right.append(val)
        left.append(val-current)
    right.append(F(0))

    # Recompute the killed chain, including the final row, in a different basis:
    # exits x=1-z, and (S^2+2(1+tau)S+M)1=0.
    x = [1-t for t in z]
    assert sum(y*t for y, t in zip(a, x)) == f
    upper = sum(delta**j/factorial(j) for j in range(6))
    for i in range(n+1):
        dr = right[i]/w[i]
        dl = left[i]/w[i]
        total = dr+dl+x[i]
        sx = dl*x[i-1]+dr*x[min(i+1, n)]-total*x[i]
        assert -sx-2*(1+tau)*x[i]+M == 0
        assert total <= rate
        assert a[i] == b[i]+left[i]+right[i]-right[i-1]-left[(i+1) % (n+1)]
        if i:
            u, v = right[i-1], left[i]
            assert 0 < max(u, v) < upper*min(u, v)
    value = sum(cost(u, v) for u, v in zip(right, left[1:]))
    value += sum(cost(u, v) for u, v in zip(a, b))
    print(f"N={n} H={H} delta={float(delta):.7f} H*(E-E0)={H*(value-optimum):.10f}")


if __name__ == "__main__":
    print(f"triangle={optimum:.12f}")
    print(f"two-mode coefficient (midpoint estimates) {midpoint(256):.12f}, {midpoint(512):.12f}")
    for n in (8, 16, 32, 64, 128, 256):
        build(n)

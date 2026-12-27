"""Build finite exact-law machines without integrating the limiting density."""
from fractions import Fraction as F
from special import log_bounds


def costs(edges):
    bounds = [F(0), F(0)]
    for p, q in edges:
        assert min(p, q) > 0
        for i, ell in enumerate(log_bounds(max(p, q)/min(p, q))):
            bounds[i] += abs(p-q)*ell
    return bounds


def coefficients(s):
    tau = (s*s-1)/2
    c = 1/(2-s)
    eta = 2*(s*s+s-1)/((s+1)*(2*s-1))
    k = s**3*(2-s)/(2*tau**3*(2*s-1))
    m = 3*c/(3*c-2)
    bound = (2*tau-3)*(2*tau+1)**3/(48*tau**4)
    a, b = (2*tau+1)**2/(4*tau), tau**2/4+2*tau**3/3
    assert bound+a*k-b*k*k == 0 and a-2*b*k > 0
    loss = 2*tau**3*k*k/3
    boundary = F(4,3)+(eta*eta-2*eta+F(4,3))*(m-1)
    internal = 2*m/(3*tau)*((eta/(2*c)-(2-1/c)/(2*tau))**2+eta/(2*tau*c))
    assert boundary+internal+loss == F(4,3)+2/(3*tau**3)
    return tau, eta, loss


def example(r, n, scale):
    tau, eta, loss = coefficients(F(4,3))  # uniform limiting density
    assert n*n-3*scale*scale == 1
    u = [F(2*i-n+1, scale) for i in range(n)]
    w = F(1,n)
    b = [w*(1-r*v) for v in u]
    a = [w*(1+r*v+eta*r*r*(v*v-1)) for v in u]
    x = [p/w for p in b]
    z = r*r
    M = 1+2*tau+z
    assert sum(a) == sum(b) == 1
    assert sum(p*q for p,q in zip(a,x)) == 1-z

    # Reconstruct edges from the two equations at each node. Directed flows
    # to the left and to the right are solved in order starting on the left.
    pairs = list(zip(a,b))
    left = net = F(0)
    for i in range(n):
        drift = w*(x[i]**2-2*(1+tau)*x[i]+M)
        remaining = drift-left*(x[i-1]-x[i])
        net += a[i]-b[i]
        if i+1 < n:
            right = remaining/(x[i+1]-x[i])
            left = right-net
            pairs.append((right,left))
        else:
            assert net == remaining == 0
    lc, hc = costs(pairs)
    l0, h0 = costs([((1+r)/2,(1-r)/2)]*2+[((tau+r)/2,(tau-r)/2)])
    lo, hi = (l0-hc)/r**4, (h0-lc)/r**4
    assert 0 < lo <= hi and hi-lo < F(1,10**5)
    unit = 10**9
    lower, upper = (lo*unit)//1, -((-hi*unit)//1)
    print(f"n={n}, r={r}, scaled saving in "
          f"[{lower/unit:.9f}, {upper/unit:.9f}], limit {float(loss):.9f}")


if __name__ == "__main__":
    for s in (F(11,10), F(4,3), F(5,3), F(19,10)):
        coefficients(s)
    for n, scale in [(7,4), (26,15), (97,56), (362,209)]:
        example(F(1,500), n, scale)

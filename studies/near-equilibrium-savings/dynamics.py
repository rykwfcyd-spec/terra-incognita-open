"""Check Jacobi regression and the short-spike counterexample on exact paths."""
from fractions import Fraction as F
from quartic import coefficients


def example(n, scale):
    tau, eta, _ = coefficients(F(4,3))
    assert tau == F(7,18) and n*n-3*scale*scale == 1
    r = F(1,n*n)
    u = [F(2*i-n+1, scale) for i in range(n)]
    x = [1-r*v for v in u]
    incoming = [1+r*v+eta*r*r*(v*v-1) for v in u]  # divide by w
    edges = []
    left = net = F(0)
    for i, t in enumerate(x):
        rhs = t*t-2*(1+tau)*t+1+2*tau+r*r
        net += incoming[i]-t
        rhs -= left*(x[i-1]-t)
        if i == n-1:
            assert net == rhs == 0
        else:
            right = rhs/(x[i+1]-t)
            left = right-net
            assert right > 0 and left > 0
            edges.append((right+left)/2)

    def generator(y):
        Gy = [F(0)]*n
        for j, rate in enumerate(edges):
            delta = rate*(y[j+1]-y[j])
            Gy[j] += delta
            Gy[j+1] -= delta
        return Gy

    # For the uniform grid the r=0 symmetric limiting chain has rates
    # tau*j*(n-j) on edge j. Already its quadratic drift is exact.
    drift = [generator([v**p for v in u]) for p in (1,2,3)]
    errors = [F(0)]*3
    for i,v in enumerate(u):
        q = (3-v*v)/2
        a, b = tau*i*(n-i), tau*(i+1)*(n-1-i)
        assert (b-a)*2/scale == -2*tau*v
        assert (b+a)*4/scale**2 == 4*tau*q
        targets = [-2*tau*v, -6*tau*(v*v-1), -6*tau*v**3+12*tau*q*v]
        for j, goal in enumerate(targets):
            errors[j] = max(errors[j], abs(drift[j][i]-goal))
    print(f"n={n}, r={r}, max drift errors for powers 1,2,3: "
          +", ".join(f"{float(z):.7g}" for z in errors))

    # The new hidden variable leaves the projected killed evolution
    # unchanged for *every* input vector with the prescribed tag law.
    ep = r**6
    pi = [1-ep, ep]
    diff = [-ep/(1-ep), F(1)]
    rates = [F(1), (1-ep)/ep-1]
    for j in range(2):
        assert rates[j] > 0 and min(x)+diff[j] > 0
        assert pi[j]*(rates[j]+diff[j]) == pi[1-j]*rates[1-j]
    assert min(x)+diff[1] > 1+F(9,10)
    print(f"exact tag identity, rare mass {float(ep):.6g}, "
          f"scaled excursion exceeds {float(F(9,10)/r):.4g}")


if __name__ == "__main__":
    for n, scale in [(7,4),(26,15),(97,56)]:
        example(n, scale)

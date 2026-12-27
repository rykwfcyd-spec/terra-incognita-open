"""Independent dwell-law calculation. Standard library only. Python 3.12."""
from fractions import Fraction as F
from math import atanh, exp, fsum, log, sqrt

POINTS = (F(1, 4), F(1), F(8))
CASES = ((F(1, 4), F(9, 10)), (F(1, 2), F(4, 5)), (F(4, 5), F(3, 5)))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def exact_solve(matrix, rhs, s=0):
    """Rational Gaussian elimination on the killed generator."""
    rows = [row[:] + [z] for row, z in zip(matrix, rhs, strict=True)]
    for i, row in enumerate(rows):
        row[i] += s
    for i, row in enumerate(rows):
        pivot = row[i]
        assert pivot > 0
        row[:] = [v/pivot for v in row]
        for j, other in enumerate(rows):
            if j == i:
                continue
            f = other[i]
            other[:] = [x-f*y for x, y in zip(other, row, strict=True)]
    return [row[-1] for row in rows]


def rational_ring(v, r, n):
    """n internal edges. Assemble every directed rate, including the reset."""
    h = (1-v)/(1+v)
    traffic = n*(r*r-h)/(2*h)
    w = [(1-v)/n]*(n+1)
    w[0] = w[n] = (w[0]+v)/2
    mass = w + [F(1)]
    reset = n+1
    Q = [[F(0)]*(n+2) for _ in mass]
    for i in range(n+2):
        j = (i+1) % (n+2)
        pair = traffic if i < n else F(1)
        assert pair > r
        Q[i][j] = (pair+r)/(2*mass[i])
        Q[j][i] = (pair-r)/(2*mass[j])
    for i, row in enumerate(Q):
        row[i] = -sum(row)
    assert all(dot(mass, col) == 0 for col in zip(*Q))
    a = Q[reset][:-1]
    ell = [row[reset] for row in Q[:-1]]
    G = [[-val for val in row[:-1]] for row in Q[:-1]]
    x = exact_solve(G, [F(1)]*(n+1))
    half_second = exact_solve(G, x)
    assert sum(w) == sum(a) == dot(a, x) == 1
    assert 2 * dot(a, half_second) - 1 == v
    assert all(x[i]-x[i+1] == (1-v)/(n*r) for i in range(n))
    # The finite-state Jensen step: ratios on all internal edges are equal.
    flows = [[mass[i]*q for q in row] for i, row in enumerate(Q)]
    W = 2*h*r*r/(r*r-h)
    cost = 0.
    for i, row in enumerate(flows):
        j = (i+1) % len(row)
        f, b = row[j], flows[j][i]
        assert (f-b)/(f+b) == (W/(n*r) if i < n else r)
        cost += float(f-b)*log(float(f/b))/2
    assert abs(cost - float(r)*(2*atanh(float(r))+n*atanh(float(W/(n*r))))) < 2e-13
    values = []
    for s in POINTS:
        f = exact_solve(G, ell, s)
        # Same transform by integrating survival, with an independent RHS.
        y = exact_solve(G, [F(1)]*(n+1), s)
        assert dot(a, f) == 1-s*dot(a, y)
        values.append(dot(a, f))
    return values


def minimizer(v):
    h = (1-v)/(1+v)
    lo, hi = sqrt(h), 1.
    for _ in range(65):
        r = (lo+hi)/2
        df = atanh(r)/r + 1/(1-r*r) - 2*(h/(r*r-h))**2
        if df < 0:
            lo = r
        else:
            hi = r
    return (lo+hi)/2


def predicted(v, r, s):
    """Boundary conditions for the forward (remaining life) equation."""
    D = (1-v)/2
    k = r*r/((1-D)*r*r-D)
    length = 2*D/r
    plus = k+sqrt(k*k+2*k*s)
    minus = -2*k*s/plus
    ep, em = exp(-length*plus), exp(length*minus)
    bH, bL = (1-r)/2, (1+r)/2
    H, L, c = bH+s*v/2, bL+s*v/2, r/(2*k)
    a11, a12 = H+c*plus, em*(H+c*minus)
    a21, a22 = ep*(L-c*plus), L-c*minus
    det = a11*a22-a12*a21
    p, q = (bH*a22-bL*a12)/det, (bL*a11-bH*a21)/det
    return bL*(p+em*q)+bH*(ep*p+q)


def solve_path(w, r, traffic, s, rhs):
    # Flow form, no divisions by the tiny mass of a fast state.
    n = len(w)-1
    f, b = (traffic+r)/2, (traffic-r)/2
    diag = [traffic+s*z for z in w]
    diag[0] = (traffic+1)/2+s*w[0]
    diag[-1] = (traffic+1)/2+s*w[-1]
    z = rhs[:]
    for j in range(1, n+1):
        ratio = b/diag[j-1]
        diag[j] -= ratio*f
        z[j] += ratio*z[j-1]
    z[n] /= diag[n]
    for j in reversed(range(n)):
        z[j] = (z[j]+f*z[j+1])/diag[j]
    return z


def make_path(v, r, n, alternating):
    h = (1-v)/(1+v)
    t0 = n*(r*r-h)/(2*h)
    amplitude = (1-1/n) if alternating else 0.
    w = [(1-v)/n*(1+amplitude*(-1)**i) for i in range(n+1)]
    w[0] = w[n] = (w[0]+v)/2
    assert abs(fsum(w)-1) < 1e-14 and min(w) > 0

    def measured(t):
        x = solve_path(w, r, t, 0., w)
        return 2*fsum(y*z for y, z in zip(w, x))-1

    t = t0
    if alternating:
        lo, hi = max((r+t0)/2, t0*0.85), t0
        assert measured(lo) < v < measured(hi)
        for _ in range(56):
            mid = (lo+hi)/2
            if measured(mid) < v:
                lo = mid
            else:
                hi = mid
        t = (lo+hi)/2
    x = solve_path(w, r, t, 0., w)
    err = max(abs(((1+r)*x[0]+(1-r)*x[n])/2-1), abs(measured(t)-v))
    excess = n*r*atanh(r/t)-2*h*r*r/(r*r-h)
    assert t > r and excess > 0
    exit_flow = [(1-r)/2]+[0.]*(n-1)+[(1+r)/2]
    values = []
    for s in POINTS:
        f = solve_path(w, r, t, float(s), exit_flow)
        values.append(((1+r)*f[0]+(1-r)*f[-1])/2)
    return err, excess, values


def main():
    for v, r in CASES:
        for n in (8, 16):
            values = rational_ring(v, r, n)
            approx = make_path(float(v), float(r), n, False)[2]
            assert max(abs(float(x)-y) for x, y in zip(values, approx)) < 1e-12
            print(f"exact v={v} r={r} n={n}  LT", *(f"{float(x):.10f}" for x in values))
    for v, _ in CASES:
        v = float(v)
        r = minimizer(v)
        reference = [predicted(v, r, float(s)) for s in POINTS]
        print(f"v={v} r={r:.12f}  limit", *(f"{x:.12f}" for x in reference))
        for alt in (False, True):
            for n in (16, 64, 256, 1024):
                err, penalty, vals = make_path(v, r, n, alt)
                delta = [x-y for x, y in zip(vals, reference)]
                print(f"  {'alt' if alt else 'std'} n={n:4d} err={err:.2e} "
                      f"gap={penalty:.5e}  LT-limit", *(f"{d:+.5e}" for d in delta))


if __name__ == "__main__":
    main()

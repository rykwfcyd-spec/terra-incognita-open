"""An exact two-colour renewal counterexample, with interval costs.

Run as a script in this directory or from the repository root. Only the
standard library and the local finite-path solver in verify.py are used.
"""
from fractions import Fraction as F
from math import atanh, sqrt
from verify import exact_solve, solve_path, dot


def action(M, v):
    return [sum(c*x for c, x in zip(row, v) if c) for row in M]


def matrix(n):
    return [[F(0)]*n for _ in range(n)]


def endpoint_vector(n, left, right):
    return [left] + [F(0)]*(n-2) + [right]


def log_series(x):
    # For 1 <= x <= 2 a direct evaluation has |z| <= 1/3.
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    t = z
    value = F(0)
    for i in range(18):
        value += 2*t/(2*i+1)
        t *= z*z
    return value, value+2*t/(37*(1-z*z))


LOG2 = log_series(F(2))


def log_bounds(x):
    """Exact rational outward bounds for the natural logarithm."""
    assert x > 0
    if x < 1:
        lo, hi = log_bounds(1/x)
        return -hi, -lo
    shift = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 2**shift:
        shift -= 1
    lo, hi = log_series(x/2**shift)
    scale = 10**16
    lo = (lo+shift*LOG2[0])*scale
    hi = (hi+shift*LOG2[1])*scale
    return F(lo//1, scale), F(-((-hi)//1), scale)


def lower_separate():
    """Two times a lower supporting line at r=3737/4000, v=1/4."""
    h, r = F(3, 5), F(3737, 4000)
    lo, hi = log_bounds((1+r)/(1-r))
    z = r*r
    value = r*lo+2*h*z/(z-h)
    part = 1/(1-z)-2*h*h/(z-h)**2
    slopes = [part+y/(2*r) for y in (lo, hi)]
    bound = 2*(value+min(s*(end-z) for s in slopes for end in (h, 1)))
    assert bound > F(13996, 1000)
    return bound


def full_chain():
    n, r, v = 24, F(14, 15), F(1, 4)
    k = n+1
    P, Q = (1+r)/2, (1-r)/2
    h = (1-v)/(1+v)
    tau = n*(r*r-h)/(2*h)
    fw, bw = (tau+r)/2, (tau-r)/2
    w = [(1-v)/n]*k
    w[0] = w[-1] = (w[0]+v)/2
    S = matrix(k)
    for i in range(k):
        if i < n:
            S[i][i+1] = fw/w[i]
        if i:
            S[i][i-1] = bw/w[i]
        death = (Q if i == 0 else P if i == n else 0)/w[i]
        S[i][i] = -sum(S[i])-death
    c = [F(1, 32)*(bw/fw)**i for i in range(k)]
    T = [[v*(1-c[j])/(1-c[i]) for j, v in enumerate(row)]
         for i, row in enumerate(S)]
    assert all(-sum(row) >= 0 for row in T)
    assert -sum(T[0]) > 0 and -sum(T[n]) > 0
    pi = endpoint_vector(k, P, Q)

    def landing(t, a):
        first = endpoint_vector(k, P-t+c[n]*a, Q+c[0]*t-a)
        second = endpoint_vector(k, (1-c[0])*t, (1-c[n])*a)
        row = first+second
        assert sum(row) == 1 and min(row) >= 0
        assert all(row[i] > 0 for i in (0, n, k, k+n))
        return row

    mu = landing(F(9, 10), F(1, 1000))
    nu = landing(F(9, 10000), F(1, 1000000))
    G = matrix(3*k)
    for block, K in enumerate((S, S, T)):
        for i, row in enumerate(K):
            pos = block*k+i
            G[pos][block*k:(block+1)*k] = row
            if block == 0:
                G[pos][k:] = [-sum(row)*u for u in (mu if not i else nu)]
            else:
                G[pos][:k] = [-sum(row)*u for u in pi]
    assert all(sum(row) == 0 for row in G)
    assert all(G[i][j] >= 0 and (G[i][j] > 0) == (G[j][i] > 0)
               for j in range(3*k) for i in range(j))

    # Re-extract all blocks and landing laws from the constructed generator.
    A = [row[:k] for row in G[:k]]
    B = [row[k:] for row in G[k:]]
    for row in G[k:]:
        out = sum(row[:k])
        assert row[:k] == [out*p for p in pi]
    rows = []
    for row in G[:k]:
        out = sum(row[k:])
        if out:
            rows.append([p/out for p in row[k:]])
    assert rows == [mu, nu]
    # All derivatives through order dim(A)+dim(B)-1. Cayley-Hamilton
    # on the direct sum extends the identities to every t >= 0.
    f, g = [F(1)]*k, [F(1)]*(2*k)
    for _ in range(3*k):
        assert dot(pi, f) == dot(rows[0], g) == dot(rows[1], g)
        f, g = action(A, f), action(B, g)
    neg_A = [[-v for v in row] for row in A]
    x = exact_solve(neg_A, [F(1)]*k)
    assert dot(pi, x) == 1 and 2*dot(pi, exact_solve(neg_A, x))-1 == v

    # Derive stationary visit masses by two rational linear solves.
    def occupation(K, initial):
        return exact_solve([[-z for z in col] for col in zip(*K)], initial)

    wA = occupation(A, pi)
    entrance_B = [dot(wA, col) for col in zip(*(row[k:] for row in G[:k]))]
    wB = occupation(B, entrance_B)
    masses = wA+wB
    assert sum(entrance_B) == sum(wA) == sum(wB) == 1
    assert min(masses) > 0 and all(dot(masses, col) == 0 for col in zip(*G))

    lower, upper = F(0), F(0)
    for i, row in enumerate(G):
        for j in range(i+1, len(G)):
            if row[j]:
                a, b = masses[i]*row[j], masses[j]*G[j][i]
                lo, hi = log_bounds(max(a, b)/min(a, b))
                lower += abs(a-b)*lo/2
                upper += abs(a-b)*hi/2
    assert F(13930, 1000) < lower <= upper < F(13931, 1000)
    separate = lower_separate()
    assert separate-upper > F(65, 1000)
    print(f"states={3*k}  common survival verified at orders 0..{3*k-1}")
    print("mean=1  variance=1/4  stationary masses exact")
    print(f"joint cost in [{float(lower):.12f}, {float(upper):.12f}] (rounded)")
    print(f"separate lower certificate={float(separate):.12f} (rounded)")
    print("strict rational comparison: joint < 13.931 < 13.996 < separate")


def shared_optimum(vs):
    hs = [(1-v)/(1+v) for v in vs]
    lo, hi = sqrt(max(hs)), 1.
    for _ in range(60):
        r = (lo+hi)/2
        df = atanh(r)/r+1/(1-r*r)-sum(2*(h/(r*r-h))**2 for h in hs)
        if df < 0:
            lo = r
        else:
            hi = r
    return (lo+hi)/2


def means(v, n, r):
    h = (1-v)/(1+v)
    traffic = n*(r*r-h)/(2*h)
    w = [(1-v)/n]*(n+1)
    w[0] = w[-1] = (v+w[0])/2
    future = solve_path(w, r, traffic, 0., w)
    past = solve_path(w, -r, traffic, 0., w)
    return (future[0], future[n]), (past[0], past[n])


def covariance():
    for v, w in ((.5, .5), (.25, .8), (.8, .8)):
        r = shared_optimum((v, w))
        expected = (1-v)*(1-w)*(1-r*r)/(4*r*r)
        rA, rB = shared_optimum((v,)), shared_optimum((w,))
        for n in (32, 128):
            _, y = means(v, n, r)
            x, _ = means(w, n, r)
            value = ((1-r)*y[0]*x[1]+(1+r)*y[1]*x[0])/2-1
            _, py = means(v, n, rA)
            px, _ = means(w, n, rB)
            other = sum((1-i*rA)*(1+j*rB)*a*b/4
                        for i, a in zip((1, -1), py)
                        for j, b in zip((1, -1), px))-1
            assert abs(value-expected) < 1e-11 and abs(other) < 1e-11
            print(f"v={v},{w}  n={n}  shared={value:.10f}  product={other:.2e}")


if __name__ == "__main__":
    full_chain()
    covariance()

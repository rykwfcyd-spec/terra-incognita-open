"""Check FOLD.md, the 16 probabilities, the tail bounds and the five-word rank.

Use Python 3.10+ with assertions on. No external modules or network are used.
"""
import json
from pathlib import Path
from math import isqrt

if not __debug__:
    raise RuntimeError("The certificate requires assertions. Run without -O.")

SCALE = 208
S = 1 << SCALE
LOW = (-2200, -650, 650, 2200)
HIGH = (7645, 7422, 7565, 10000)
A = [a * S // 10000 for a in LOW]
B = [b * S // 10000 for b in HIGH]
G = (2, 1, 1, 2)  # twice gamma
C = (54, 50, 50, 54)  # 25 times quadratic coefficient
D = (28, 0, 0, -28)  # 25 times linear coefficient


def power(p):
    """Convert integer Chebyshev coefficients to ordinary powers exactly."""
    prev, cur = [], [1]
    co = [0]*len(p)
    for t in p:
        for k, v in enumerate(cur):
            co[k] += t*v
        nxt = [0] + [(int(bool(prev))+1)*i for i in cur]
        for k, v in enumerate(prev):
            nxt[k] -= v
        prev, cur = cur, nxt
    return co


def read_polys(rows, bounds):
    assert len(rows) == 4
    result = []
    for j, row in enumerate(rows):
        assert len(row) == 65 and all(type(x) is int for x in row)
        co = power(row)
        derivs = []
        width = HIGH[j] - LOW[j]
        for order, bound in enumerate(bounds):
            num, den = 20000**order, width**order
            assert sum(abs(x) for x in co)*num < bound*S*den
            derivs.append([x*num//den for x in co])
            co = [k*v for k, v in enumerate(co) if k]
        result.append(derivs)
    return result


def horner(co, t):
    value = 0
    for x in reversed(co):
        value = ((value*t) >> SCALE) + x
    return value


def norm(j, z):
    return (20000*z-(HIGH[j]+LOW[j])*S)//(HIGH[j]-LOW[j])


def ev(j, z, k=0):
    return horner(P[j][k], norm(j, z))


def cosine(n):
    """Approximate cos(j pi / n) for j=0,...,n by interval bisection in angle."""
    row = [S, 0, -S]
    while len(row) <= n:
        h = [isqrt((S + v)*S // 2) for v in row]
        row = h + [-v for v in h[-2::-1]]
    assert len(row) == n+1
    return row


def sample_residual():
    n = 8192
    maxima = [0]*4
    for u in cosine(n):
        for j in range(4):
            k = (j+1) % 4
            z = ((HIGH[j]+LOW[j])*S + (HIGH[j]-LOW[j])*u)//20000
            t = horner(T[j][0], u)
            v = norm(k, t)
            assert abs(v) <= S
            U = horner(P[j][0], u)
            V = horner(P[j][1], u)
            W = horner(P[j][2], u)
            H = M + horner(P[k][0], v) - ((2*z*t) >> SCALE)
            dy = horner(P[k][1], v)
            d2y = horner(P[k][2], v)
            g = G[j]
            h = 2*S + g*z
            f = 2*S - g*z
            # Cleared of all denominators except the common scale.
            r0 = (h*U-f*H)//S - 2*z*(C[j]*z+D[j]*S)//(25*S)
            r1 = (h*V+2*f*t)//S + g*(U+H) - 2*(2*C[j]*z+D[j]*S)//25
            r2 = ((h*W//S+2*g*V-4*g*t-4*C[j]*S//25)*d2y)//S + 4*f
            for i, value in enumerate((dy-2*z, r0, r1, r2)):
                maxima[i] = max(maxima[i], abs(value))
    assert all(x*10**p < S for x,p in zip(maxima, (29,31,28,24)))
    print("Residual sample bounds passed.")


data = json.loads(Path(__file__).with_name("fold.json").read_text(encoding="utf-8"))
assert data["bits"] == SCALE and all(type(data[key]) is int for key in ("middle", "score"))
M = data["score"]
U0 = data["middle"]
P = read_polys(data["phi"], [2, 3, 4, 8, 85])
T = read_polys(data["next"], [2, 2])

W = ((1000, 707, 728, 889), (1000, 958, 997, 901), (1000, 1299, 1364, 913))


def check_domains():
    # Use bins of radius at most 1/20000. 10^-40 reserved for roundoff.
    e = S // 10**40
    n = 10000
    dz = S // 20000 + e
    for j in range(4):
        k = (j+1) % 4
        for i in range(n):
            x = ((2*i+1-n)*S)//n
            z = (A[j]+B[j])//2 + ((B[j]-A[j])*x)//(2*S)
            t = horner(T[j][0], x)
            tlo, thi = t-2*dz-e, t+2*dz+e
            assert tlo > A[k]+S//10000 and thi < B[k]-S//10000
            dlo = horner(P[j][2], x) - 8*dz-e
            assert 10*dlo > 14*S
            mlo = ev(k, t, 2) - 16*dz - 10*e
            # Bound r(z) * (2 / P''_k(t))**order * omega_k(t) / omega_j(z).
            # Include a further 10^-12 of positional error in t and curvature.
            mlo -= S//10**12
            tlo -= S//10**12
            zlo, zhi = z-dz, z+dz
            for order, w in enumerate(W):
                lhs = (2*S-G[j]*zlo) * (2*S)**order * w[k] * (4*S-3*tlo)
                rhs = (2*S+G[j]*zlo) * mlo**order * w[j] * (4*S-3*zhi)
                assert 100*lhs < 99*rhs
    print("Interior maps, curvature and three weighted contraction bounds passed.")


def inverse(j, target, start):
    """Propose a root only. The final residual bounds its error."""
    y = start
    for _ in range(10):
        v = ev(j, y, 1) - target
        if abs(v)*10**45 < S:
            break
        y -= v*S//ev(j, y, 2)
    assert A[j]-S//100000 < y < B[j]
    assert abs(ev(j, y, 1)-target)*10**37 < S
    return y


def check_endpoints():
    err = S//10**40
    assert 54*S < 1000*M < 55*S
    assert 747*S < 10000*U0 < 748*S
    assert abs(ev(2, U0, 1)+2*U0) < err
    assert abs(M+2*ev(2, U0)+(2*U0*U0)//S) < err
    # Bound the opposite join using feasible points in two Legendre suprema.
    def test(j):
        k = (j+1) % 4
        t = inverse(k, 2*A[j], A[k])
        assert t > A[k]+S//1000
        if j == 1:
            assert t > 84*S//1000
        return 2*A[j]*t//S-ev(k, t)
    for j in range(4):
        b = (2-j) % 4
        assert test(j)+test(b)+2*A[j]*A[b]//S-M > S//4000
    # Curvatures of the three quadratic extensions in tenths.
    cur = [14, 16, 18, 20]
    for j in range(3):
        k = j+1
        t = inverse(k, 2*B[j], B[k])
        assert 0 < B[k]-t < S//700
        assert 10*ev(k, B[k], 2) > cur[k]*S+S
        assert cur[j]*cur[k] < 400
        part = (C[j]*S//25 - G[j]*ev(j, B[j], 1)//2
                - cur[j]*(2*S+G[j]*B[j])//40 + G[j]*t
                - 10*(2*S-G[j]*B[j])//cur[k])
        assert part > S//10
    print("Score center, opposite joins and outer extensions passed.")


def check_joins():
    # Only ordered joins j=0,1,3 are needed. The other one is the transpose of j=0.
    for j, top in [(0, 243490), (1, 84394), (3, -187833)]:
        l, k = 3-j, (j+1) % 4
        end = top*S//10**6
        assert ev(l, end, 1)+2*A[k] > S//10**7
        inverse(k, -2*end, A[k])
        y = A[k]
        # Use smaller cells for the central Hessian.
        radius = (S//10**6 if j == 1 else S//50000)
        n = (end-A[l])//(2*radius)+1
        for i in range(n):
            x = A[l]+(2*i+1)*(end-A[l])//(2*n)
            y = inverse(k, -2*x, y)
            h = ev(k, y, 2)
            b2 = ev(l, x, 2)-4*S*S//h
            b3 = ev(l, x, 3)-8*ev(k, y, 3)*S**3//h**3
            # Taylor about the center, outward rounding built into the slack below.
            if j == 1:
                assert (b2 - abs(b3)*radius//S
                        - 5000*radius**2//S > 2*S//10**8 + S//10**25)
            else:
                b0 = M+ev(l, x)+ev(k, y)+2*x*y//S
                b1 = ev(l, x, 1)+2*y
                assert (b0-abs(b1)*radius//S-abs(b2)*radius**2//(2*S**2)
                        - abs(b3)*radius**3//(6*S**3) - 500*radius**4//S**3
                        > S//10**12 + S//10**25)
    print("Central curvature and other join margins passed.")


def tail():
    """Bounds for four moves and their attracting point in HORIZON.md."""
    def step(j, x, e):
        t = horner(T[j][0], norm(j, x))
        # Includes polynomial error and coordinate rounding.
        f = (144*e+99)//100 + S//10**16
        k = (j+1) % 4
        assert A[k] < t < B[k]
        h = ev(k, t, 2)
        extra = 8*f + S//10**10
        return t, f, h-extra, h+extra

    for i in range(10000):
        x = A[2] + (B[2]-A[2])*(2*i+1)//20000
        e = S//20000
        prod = 1
        for j in (2,3,0,1):
            x, e, h0, h1 = step(j, x, e)
            assert h0 > S
            prod *= h0
        assert 100*(2*S)**4 < 98*prod
    # Posterior enclosure of the fixed point via the contraction.
    y = 734655519*S//10**9
    x, e = y, S//10**20
    for j in (2,3,0,1):
        x, e, _, _ = step(j, x, e)
    r = 50*(abs(y-x)+e)
    assert r*10**8 < S
    x, e = y,r
    lo, hi, denlo, denhi = S, S, 1, 1
    for j in (2,3,0,1):
        assert 70*S < 100*(x-e) < 100*(x+e) < 99*S
        lo = lo*(2*S-G[j]*(x+e))//(2*S+G[j]*(x+e))
        hi = hi*(2*S-G[j]*(x-e))//(2*S+G[j]*(x-e))+1
        x,e,h0,h1 = step(j,x,e)
        denlo *= h0
        denhi *= h1
    assert 3541941*S < lo*10**10 <= hi*10**10 < 3541943*S
    assert 8661876*denhi < 10**7*(2*S)**4 < 8661879*denlo
    # Enclose -log(x) by range reduction and the positive atanh series.
    from fractions import Fraction as F

    def log_bounds(x):
        assert 0 < x < 1
        shifts = 0
        while x < F(1, 2):
            x *= 2
            shifts += 1

        def series(z):
            return 2*sum(z**i/i for i in range(1, 32, 2))

        lower = shifts*series(F(1, 3)) + series((1-x)/(1+x))
        return lower, lower + (shifts+1)*F(2, 3**33*33)*F(9, 8)

    a = log_bounds(F(3541943, 10**10))[0]
    Amax = log_bounds(F(3541941, 10**10))[1]
    t = log_bounds(F(8661879, 10**7))[0]
    Tmax = log_bounds(F(8661876, 10**7))[1]
    assert F(193019, 200000) < a/(a+2*Tmax)
    assert Amax/(Amax+2*t) < F(193021, 200000)
    print("Extrapolation exponent 0.96510")
    print("Fourth iterate, tail ratio and derivative bounds passed.")


def words():
    """Interval propagation along the folded half-path. Return four-word enclosures."""
    from itertools import product

    # All mass intervals here are for unnormalized weights.
    def mul(x, y):
        return x[0]*y[0]//S, -((-x[1]*y[1])//S)

    def add(x, y):
        return x[0]+y[0], x[1]+y[1]

    N = 60
    colors, prob, mass = [], [], []
    prev = (S, S)
    x = U0
    err = S//10**16
    norm0 = (0, 0)
    for n in range(N+3):
        j = (n+2) % 4
        assert A[j]+err < x < B[j]-err
        colors.append(int(j in (1,2)))
        p0 = (2*S-G[j]*(x+err))//4
        p1 = (2*S-G[j]*(x-err)+3)//4
        assert 0 < p0 < p1 < S
        prob.append(((S-p1, S-p0), (p0, p1)))
        ratio = (p0*S//(S-p0), (p1*S-1)//(S-p1)+1)
        following = mul(prev, ratio)
        if n < N:
            mass.append(add(prev, following))
            norm0 = add(norm0, mass[-1])
            prev = following
        x = horner(T[j][0], norm(j, x))
        # Invert Phi' on a region where Phi'' >= 1.39.
        err = (144*err+99)//100 + S//10**16
    tail = 2500*prev[1]
    block = {key: (0, 0) for key in product(range(2), repeat=4)}
    for n in range(N):
        for steps in product((0, 1), repeat=3):
            pos, p = n, mass[n]
            key = [colors[n]]
            for right in steps:
                p = mul(p, prob[pos][right])
                pos = pos+1 if right else max(0, pos-1)
                key.append(colors[pos])
            block[tuple(key)] = add(block[tuple(key)], p)
    for key, (lo, hi) in sorted(block.items()):
        den = 10**12
        m = lo*den//(norm0[1]+tail)
        M1 = ((hi+tail)*den-1)//norm0[0]+1
        assert M1 == m + 1 and 0 < m < den
        print(f"P({''.join(map(str, key))}) is in [{m}, {M1}] times 10^(-12)")



def tangent_matrix():
    """Derivative of unnormalized five-word masses by nine incident edge weights."""
    prob = []
    den = 10**12
    z, e = U0, S//10**16
    for n in range(14):
        j = (n+2) % 4
        assert e < S//10**12 and A[j]+e < z < B[j]-e
        p = ((2*S-G[j]*z)*den+2*S)//(4*S)
        assert 0 <= p <= den
        prob.append((den-p,p))
        z = horner(T[j][0], norm(j, z))
        e = (144*e+99)//100 + S//10**16

    def color(x):
        return int(x%4 in (0,3))

    def routes(x, count):
        if count == 0:
            yield (), 1
            return
        for right, y in enumerate((max(0,x-1),x+1)):
            for suffix, w in routes(y, count-1):
                yield (color(y),)+suffix, prob[x][right]*w

    mat = [[0]*9 for _ in range(32)]
    def add(word, col, w):
        row = 0
        for bit in word:
            row = row*2+bit
        mat[row][col] += w

    for j in range(9):
        edges = [(j-1,j),(j,j-1)] if j else [(0,0)]
        for x,y in edges:
            for l in range(4):
                for a, p in routes(x,l):
                    for b,q in routes(y,3-l):
                        add(a[::-1]+(color(x),color(y))+b,j,den*p*q)
            for l in (1,2,3):
                for a, p in routes(x,l):
                    for b, q in routes(x,4-l):
                        add(a[::-1]+(color(x),)+b,j,-p*q)
    return mat, den**4


def check_rank():
    from fractions import Fraction
    matrix, unit = tangent_matrix()
    rows = [31,21,2,9,17,19,6,4,3]
    aug = [[Fraction(z,unit) for z in matrix[n]]+[Fraction(int(i==j)) for j in range(9)]
           for i,n in enumerate(rows)]
    for j in range(9):
        k = next(k for k in range(j,9) if aug[k][j])
        aug[j],aug[k] = aug[k],aug[j]
        pivot = aug[j][j]
        aug[j] = [v/pivot for v in aug[j]]
        for i in range(9):
            if i != j:
                aug[i] = [u-aug[i][j]*v for u,v in zip(aug[i],aug[j])]
    assert max(sum(abs(v) for v in row[9:]) for row in aug) < 200000
    print("Five-word derivative rank passed.")


def three_colors():
    """Equation (3) in THREE-COLORS.md, keeping the phase in rational coordinates."""
    from fractions import Fraction as F
    from itertools import product

    def vector(a, offset):
        x, y = (F(-4, 48), F(-3*a, 48)) if a else (F(1, 6), 0)
        s = 24 if offset > 0 else -24
        for _ in range(abs(offset)):
            x, y = (7*x-s*y)/25, (s*x+7*y)/25
        return x, y

    def dot(v, w):
        return v[0]*w[0] + v[1]*w[1]

    d = {-1: F(20, 48), 0: F(1, 6), 1: F(20, 48)}
    counts = []
    for a, b, c in product(d, repeat=3):
        v, w, u = vector(a, 0), vector(b, a), vector(c, a+b)
        mass = (d[a]*d[b]*d[c] + (d[a]*dot(w,u) + d[b]*dot(v,u) + d[c]*dot(v,w))/2)/3
        counts.append(mass*829440)
    assert counts == [19823,7622,20975,6470,4160,6650,21875,6650,20975,
                      7622,3008,6650,4160,3200,4160,6650,3008,7622,
                      20975,6650,21875,6650,4160,6470,20975,7622,19823]
    assert 3*sum(counts) == 829440
    print(3*len(counts), "positive probabilities with denominator 829440")


if __name__ == "__main__":
    three_colors()
    check_domains()
    sample_residual()
    check_endpoints()
    check_joins()
    tail()
    check_rank()
    words()

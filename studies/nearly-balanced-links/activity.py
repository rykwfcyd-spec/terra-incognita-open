"""Stationary flow subdivision and an independent transform witness, over Q."""
from fractions import Fraction as R
from math import log, fsum, prod
from collections import defaultdict


def witness():
    # One slow exponential and a two-phase visit with a negative fast residue.
    a, b, c = R(1, 4), R(6, 5), R(14, 5)
    p = [R(1, 16), R(1, 4), R(1), R(4), R(16)]
    d = [(s+a)**2*(s+b)**2/prod(t-s for t in p if t != s) for s in p]
    # Check the partial-fraction identity as polynomials by interpolation.
    for x in range(5):
        assert sum(y*prod(x+t for t in p if t != s) for s, y in zip(p, d)) == (
            (x-a)**2*(x-b)**2)
    def transform(t):
        # Rate 1/4, or the direct two-state resolvent with f=16/25, C=84/25.
        return (a/(a+t)+(16*t+84)/(25*t*t+100*t+84))/2
    for s in p:
        assert transform(s) == a/(2*(a+s))+27*b/(40*(b+s))-7*c/(40*(c+s))
    mean = R(1, 2)/a+R(27, 40)/b-R(7, 40)/c
    second = 1/a**2+R(27, 20)/b**2-R(7, 20)/c**2
    v = second/mean**2-1
    assert v == R(298, 175)
    lower = -4*sum(t*transform(s) for t, s in zip(d, p))/sum(t for t in d if t > 0)
    assert lower > R(388, 100000)
    print(f"CV^2={v} internal lower={lower} ({float(lower):.9f})")


def partition(n):
    # Split a flow ratio 9 by an upward rational approximation to its n-th root.
    den = 10**10
    lo, hi = den, 9*den
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**n < 9*den**n:
            lo = mid
        else:
            hi = mid
    q = R(hi, den)
    t = [R(9, 8)*(1-1/q**k) for k in range(n)]+[R(1)]
    assert all(l < r for l, r in zip(t, t[1:]))
    return t, q*(1+R(1, n*n))


def subdivision(n):
    # Each nonstationary step has a third, off-segment, original neighbor.
    t, q = partition(n)
    base = [[R(k, 200) for k in r] for r in [[0, 72, 5], [8, 0, 36], [5, 4, 0]]]
    w = [R(1, 3)]*3
    x = [R(3, 5), R(9, 10), R(3, 2)]
    s = [[z/w[i] for z in row] for i, row in enumerate(base)]
    for i in range(3):
        s[i][i] = -sum(s[i])-x[i]
    a0 = [-sum(w[i]*s[i][j] for i in range(3)) for j in range(3)]
    assert min(a0) > 0 and sum(a0) == 1

    # Convex predictions P and corrected occupation.
    p = [[R(i == j) for j in range(3)] for i in range(3)]
    chains = {}
    for i, j in ((0, 1), (1, 2)):
        chains[i, j] = [i]
        for u in t[1:-1]:
            chains[i, j].append(len(p))
            p.append([(1-u)*(k == i)+u*(k == j) for k in range(3)])
        chains[i, j].append(j)
    count = len(p)
    eps = R(1, 100*n**4)
    mass = [w[i]-eps*sum(row[i] for row in p[3:]) for i in range(3)]+[eps]*(count-3)
    hazard = [sum(u*v for u, v in zip(row, x)) for row in p]
    f = [defaultdict(R) for _ in p]
    for k in range(3, count):
        for j in range(3):
            # (S+4I) is strictly positive, so all three connections exist.
            drift = sum(p[k][i]*s[i][j] for i in range(3))
            z = eps*(drift+4*p[k][j])
            assert z > 0
            f[k][j] = f[j][k] = z
    corrected = [[mass[i]*s[i][j]-sum(f[i][k]*p[k][j] for k in range(3, count))
                  for j in range(3)] for i in range(3)]
    f[0][2] = corrected[0][2]
    f[2][0] = corrected[2][0]
    for (i, j), path in chains.items():
        def c(u):
            return (1-u)*corrected[i][j]+u*corrected[j][i]
        for l, r, y, z in zip(t, t[1:], path, path[1:]):
            f[y][z] += c(l)/(r-l)
            f[z][y] += c(r)/(r-l)

    # Reconstruct the actual generator and check S_new P=P S, a_new P=a_old.
    a = [mass[i]*hazard[i] for i in range(count)]
    for i, row in enumerate(f):
        assert mass[i] > 0 and hazard[i] > 0
        for j, val in row.items():
            assert val > 0 and val <= q*f[j][i]
            a[i] += val-f[j][i]
        for h in range(3):
            left = sum(val*(p[j][h]-p[i][h]) for j, val in row.items())/mass[i]
            left -= hazard[i]*p[i][h]
            assert left == sum(p[i][j]*s[j][h] for j in range(3))
    assert min(a) > 0 and sum(a) == sum(mass) == 1
    for j in range(3):
        assert sum(y*row[j] for y, row in zip(a, p)) == a0[j]
        assert sum(y*row[j] for y, row in zip(mass, p)) == w[j]
    activity = sum(sum(row.values()) for row in f)
    internal = fsum(float(u-f[j][i])*log(float(u/f[j][i]))
                    for i, row in enumerate(f) for j, u in row.items() if j > i)
    delta = log(float(q))
    print(f"n={n} delta={delta:.7f} I={internal:.9f} delta^2 A/2={delta**2*float(activity)/2:.9f}")


if __name__ == "__main__":
    witness()
    print(f"initial I={0.48*log(9):.9f}")
    for parts in (4, 8, 16, 32, 64):
        subdivision(parts)

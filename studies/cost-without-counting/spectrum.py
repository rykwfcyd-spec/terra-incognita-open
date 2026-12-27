"""Replace a complex pair by one real exponent with polynomial coefficients.

All equalities and strict inequalities in the model are checked over Q.
Only the entropy values printed at the end use floating-point logarithms.
"""
from fractions import Fraction as F
from math import fsum, log

U, V, S = F(1, 20), F(1, 10), -F(1, 10)
C, ETA = 2, F(1, 8)
P = 1/(4*(1+5*S*U))
TURN = [1, 0, -1, 0]


def column_drift(q, k):
    """Apply the independent derivative in the prescribed basis, at one node."""
    if not k:  # exp(-t), exp(-5t), exp(-7t/2) cos(t), exp(-7t/2) sin(t)
        x, y, z, w = q
        return [-x, -5*y, -F(7, 2)*z+w, -z-F(7, 2)*w]
    # exp(-t), exp(-5t), and exp(-4t) (2t)^j / j!
    return [-q[0], -5*q[1]] + [-4*x+C*y for x, y in zip(q[2:], q[3:]+[0])]


def build(k):
    n = 4+2*k
    r = [{} for _ in range(n)]
    rho, coeff = [], []
    eps = F(4, 5)**k if k else F(0)
    for i in range(4):
        sign = (-1)**i
        rho.append(P*(1+sign*S)-k*eps/2)
        for d, rate in enumerate([0, F(3, 2), F(1, 4), F(1, 2)]):
            if d:
                r[i][(i+d) % 4] = rate-eps**2/4
        x, y = V*TURN[i], V*TURN[(i+1) % 4]
        a = [F(1), sign*U]
        if not k:
            coeff.append(a+[x, y])
            continue
        for _ in range(k):
            a.append(x)
            x, y = (x/2+y)/C, (y/2-x)/C
        coeff.append(a)
        for s in (1, -1):
            r[i][n-2+(s < 0)] = (eps**2-s*C*x/ETA)/2

    def idx(j, s):
        return 4+2*(j % k)+(s < 0)

    for j in range(k):
        for s in (1, -1):
            i = idx(j, s)
            assert i == len(rho)
            rho.append(eps)
            coeff.append([F(1), F(0)] + [s*ETA*(h == j) for h in range(k)])
            for t in (1, -1):
                r[i][idx(j-1, t)] = F(1, 8)+(C*(s == t) if j else F(C, 2))
                r[i][idx(j+1, t)] = F(1, 8)
            r[i][idx(j, -s)] = (F(1, 2)-eps*(j == k-1))/2
            if j == k-1:
                for h in range(4):
                    r[i][h] = eps/4
    return r, rho, coeff


def verify(k):
    r, rho, coeff = build(k)
    n = len(r)
    m = [q[0]+q[1]+q[2] for q in coeff]
    w = [u*v for u, v in zip(m, rho)]
    assert min(rho) > 0 and min(m) > 0
    # Construct the actual killed generator and entrance law.
    gen = []
    for i, row in enumerate(r):
        assert all(z > 0 and i in r[j] for j, z in row.items())
        gen.append({j: z*m[j]/m[i] for j, z in row.items()})
        gen[i][i] = -1-sum(row.values())
    x = [-sum(row.values()) for row in gen]
    a = [F(0)]*n
    for i, row in enumerate(gen):
        for j, z in row.items():
            a[j] -= w[i]*z
    b = [u*v for u, v in zip(w, x)]
    assert min(x) > 0 and min(a) > 0 and sum(a) == sum(b) == 1
    assert sum(w) == 4*P*(1+S*U)
    # f(t)=exp(t gen)1, including all powers of t. No truncation of the test.
    f = [[z/m[i] for z in q] for i, q in enumerate(coeff)]
    for i, row in enumerate(gen):
        df = column_drift(f[i], k)
        assert f[i][0]+f[i][1]+f[i][2] == 1
        for h, val in enumerate(df):
            assert sum(rate*f[j][h] for j, rate in row.items()) == val
    target = [4*P, 20*P*S*U]+[0]*(k or 2)
    assert [sum(u*v for u, v in zip(a, vcol)) for vcol in zip(*f)] == target
    assert any(q[-1] for q in f)
    def cost(u, v):
        return float(u-v)*log(float(u/v))
    return fsum(cost(u, v) for u, v in zip(a, b)) + fsum(
        cost(w[i]*rate, w[j]*gen[j][i])
        for i, row in enumerate(gen) for j, rate in row.items() if j > i)


if __name__ == "__main__":
    base = verify(0)
    print(f"complex pair, phases=4 cost={base:.12f}")
    for k in (20, 32, 48, 64, 80):
        cost_k = verify(k)
        print(f"N={k} phases={4+2*k} cost={cost_k:.12f} difference={cost_k-base:+.10g}")

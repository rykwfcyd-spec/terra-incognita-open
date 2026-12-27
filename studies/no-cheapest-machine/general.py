"""Exact checks of the two identities used at zero-exit states in proofs/no-finite-optimum.md.

The synthetic potentials need not solve stationarity. Keeping its full residual
tests the signs and factors in both identities also away from equality.
"""
from fractions import Fraction as F
from math import prod


def mat(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(zip(*a))


def mul(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def apply(a, x):
    return [sum(y*z for y, z in zip(row, x)) for row in a]


def chain():
    # Unequal residence times. Current circulates from the left entrance
    # to the right exit, crossing nine states without direct access to A.
    n = 11
    w = [F(i+1, n*(n+1)//2) for i in range(n)]
    b = [F(1, 3)] + [F(0)]*(n-2) + [F(2, 3)]
    a = b[::-1]
    L = mat(n, lambda i, j: F(0))
    for i in range(n-1):
        L[i+1][i] = F(i+2, 3)
        L[i][i+1] = L[i+1][i]+a[0]-b[0]
    x = [bi/wi for bi, wi in zip(b, w)]
    z = [ai/wi for ai, wi in zip(a, w)]
    S = mat(n, lambda i, j: L[i][j]/w[i])
    for i, row in enumerate(S):
        row[i] = -sum(row)-x[i]
    rev = mat(n, lambda i, j: S[j][i]*w[j]/w[i])
    assert [-sum(row) for row in rev] == z
    return w, x, z, S, rev, L


def residual(S, rev, x, z, u, alpha, beta):
    # Evaluate the matrix equation (1), with no assumption of stationarity
    # of the supplied multipliers.
    n = len(S)
    r = [sum(si*ui for si, ui in zip(row, col))+zi*ai
         for row, col, zi, ai in zip(rev, transpose(u), z, alpha)]
    s = [sum(si*ui for si, ui in zip(row, ur))+xi*bi
         for row, ur, xi, bi in zip(S, u, x, beta)]
    first, second = mul(u, transpose(S)), mul(rev, u)
    return mat(n, lambda i, j: first[i][j]-second[i][j]+r[i]-s[j]
               +beta[i]*x[j]-z[i]*alpha[j])


def atom(p, q):
    # Rational coefficient of log(p). Slot 0 is the rational part.
    assert isinstance(q, F) and q > 0
    if not p:
        return F(0)
    k = 0
    for sign, value in [(1, q.numerator), (-1, q.denominator)]:
        while value % p == 0:
            k += sign
            value //= p
    return F(k)


def verify():
    w, x, z, S, rev, L = chain()
    n = len(w)
    count = 0
    for p in [0, 2, 3, 5, 7, 11]:
        def U(t):
            return atom(p, t) if p else 1-1/t

        def potential(A, B, flows, seed):
            alpha = [U(b/a) if a else -F(i+seed, 13)
                     for i, (a, b) in enumerate(zip(A, B))]
            beta = [U(a/b) if a else F(i-seed, 17)
                    for i, (a, b) in enumerate(zip(A, B))]
            u = mat(n, lambda i, j: U(flows[i][j]/flows[j][i]) if flows[i][j]
                    else F((i-j)*(i+seed), 19))
            return u, alpha, beta

        for i in range(1, 6):
            # Positive k=0 contacts i. The triangle through k's used edge
            # must close. Values on the far side are deliberately unrelated.
            k = 0
            u, alpha, beta = potential(x, z, L, 4)
            R = prod(L[j][j-1]/L[j-1][j] for j in range(1, i+1))
            for j, ratio in [(0, R), (1, R*L[0][1]/L[1][0])]:
                if L[i][j] or i == j:
                    assert u[i][j] == U(ratio)
                u[i][j], u[j][i] = U(ratio), U(1/ratio)
            C = residual(S, rev, x, z, u, alpha, beta)
            q = z[k]/(x[k]*R)
            towards, away = F(0), F(0)
            for j in range(n):
                if L[i][j]:
                    t = R*L[j][i]/L[i][j]
                    towards += L[j][i]*(U(t)-u[j][k])
                    away += L[i][j]*(U(1/t)-u[k][j])
            assert towards == w[i]*(x[k]*(U(1/q)-beta[i])+C[i][k])
            assert away == w[i]*(z[k]*(U(q)-alpha[i])-C[k][i])
            gap = (q-1)*atom(p, q)-q*alpha[i]-beta[i]
            assert towards+away/R == w[i]*(x[k]*gap+C[i][k]-C[k][i]/R)
            # Trace the difference with an independently assigned reverse
            # potential. The trace of the commutator vanishes exactly.
            ur, ar, br = potential(z, x, transpose(L), 9)
            Cr = residual(rev, S, z, x, ur, ar, br)
            err = mat(n, lambda a, b: w[a]*(C[a][b]+Cr[b][a]))
            X, Z = x, z
            for m in range(6):
                assert all((X[a] == Z[a] == 0 if m < min(a, n-a-1)
                            else X[a] > 0 and Z[a] > 0)
                           for a in range(n) if m <= min(a, n-a-1))
                rhs = sum(w[a]*((ar[a]-beta[a])*X[a]+(alpha[a]-br[a])*Z[a])
                          for a in range(n))
                assert rhs == -sum(row[a] for a, row in enumerate(err))
                err = mul(err, transpose(S))
                X, Z = apply(S, X), apply(rev, Z)
            count += 1
    print(f"Exact local and trace identities passed: {count} coefficient cases, "
          "zero-exit depths 1 to 5.")


if __name__ == "__main__":
    verify()

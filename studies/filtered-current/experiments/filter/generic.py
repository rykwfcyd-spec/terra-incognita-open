"""既知の出力を (0,y,1) としたときの二つの終結式を有理数で照合する。"""
from itertools import permutations

import sympy as sp


z1, z2, z3, U, V, r, y = sp.symbols("z1 z2 z3 U V r y")
Z = z1, z2, z3


def symmetric_polynomial(poly):
    """z1*z2*z3=1 で対称な式を U,V に直す。"""
    coeff = {}

    def subtract(p, multiplier):
        for power, value in sp.Poly(p, *Z).terms():
            m = min(power)
            key = tuple(exponent-m for exponent in power)
            coeff[key] = coeff.get(key, 0) - multiplier*value

    subtract(poly, -1)
    out = 0
    while coeff:
        key = max(coeff)
        value = sp.expand(coeff[key])
        if value == 0:
            del coeff[key]
            continue
        i, j, k = key
        assert i >= j >= k == 0
        # この積の辞書式最大の単項式は z1^i*z2^j。
        out += value*U**(i-j)*V**j
        subtract((z1+z2+z3)**(i-j)*(z1*z2+z2*z3+z3*z1)**j, value)
    return sp.expand(out)


def obstruction(P):
    identity = sp.eye(3)
    pi = (P-identity).T.nullspace()[0]
    pi = pi.T/sum(pi)
    X = sp.Matrix([0, y, 1])
    f = X-sp.ones(3, 1)*(pi*X)[0]
    F = sp.diag(*f)

    def moment(i,j):
        return (pi*F*P**i*F*P**j*f)[0]

    tau, q = P.trace()-1, P.det()
    a = sp.expand(moment(0,0))
    b = sp.expand(moment(1,0)-tau*a)
    c = sp.expand(moment(0,1)-tau*a)
    d = sp.expand(moment(1,1)-tau*(moment(1,0)+moment(0,1))+tau**2*a)

    def D(z):
        return 1-tau*z+q*z**2

    def E(z):
        return z**2-tau*z+q

    def both(z):
        return D(z)*E(z)

    # Δ B に (z1*z2*z3)^2 を掛け、負の指数をなくす。
    poly = a*both(z1)*both(z2)*both(z3)
    for i, j, k in permutations(Z):
        poly += (a*i**2+b*i+c*j*i**2+d*i*j)*D(i)*E(j)*both(k)
        poly -= ((a*i**2+b*i)*D(i)+(a+c*i)*E(i))*both(j)*both(k)/2
    N = symmetric_polynomial(poly)
    assert sp.Poly(N, U, V).total_degree() <= 3
    top = sum(N.coeff(U,i).coeff(V,3-i)*r**i for i in range(4))
    intercept = sp.cancel(r**3*N.subs({U:(1-r**3)/r, V:0}))
    assert sp.degree(top,r) == 3 and sp.degree(intercept,r) == 9
    return sp.Poly(sp.resultant(top, intercept, r), y, domain=sp.QQ)


if __name__ == "__main__":
    first = obstruction(sp.Matrix([[3,2,1],[1,3,2],[2,1,3]])/6)
    second = obstruction(sp.Matrix([[4,2,1],[1,3,3],[4,1,2]])/7)
    print("degrees", first.degree(), second.degree())
    print("monic gcd", first.gcd(second).as_expr())

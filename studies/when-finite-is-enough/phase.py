"""Integer coefficient check for the concavity lemma in proofs/criterion.md.

After r=R/(1+R), theta=r X/(1+X), d=2r Y/(1+Y), both
negated endpoint second derivatives have nonnegative coefficients.
"""
from collections import defaultdict
from itertools import product
from math import comb
from fractions import Fraction as F


class Polynomial:
    # Integer polynomials in r, x, w, y.
    def __init__(self, terms):
        if isinstance(terms, int):
            terms = {(0, 0, 0, 0): terms}
        self.terms = {exp: z for exp, z in terms.items() if z}

    def __add__(self, other):
        if isinstance(other, int):
            other = Polynomial(other)
        res = defaultdict(int, self.terms)
        for exp, v in other.terms.items():
            res[exp] += v
        return Polynomial(res)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({e: -v for e, v in self.terms.items()})

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if isinstance(other, int):
            other = Polynomial(other)
        res = defaultdict(int)
        for e, v in self.terms.items():
            for q, z in other.terms.items():
                res[tuple(i+j for i, j in zip(e, q))] += v*z
        return Polynomial(res)

    __rmul__ = __mul__

    def __pow__(self, k):
        assert k >= 0
        res = Polynomial(1)
        for _ in range(k):
            res *= self
        return res

    def coeff_y(self, k):
        return Polynomial({e[:3]+(0,): z for e, z in self.terms.items() if e[3] == k})


def nonnegative(poly):
    # Expand prod (1+t_i)^deg_i P(t_i/(1+t_i)).
    degrees = [max(e[j] for e in poly.terms) for j in range(3)]
    out = defaultdict(int)
    for (i, j, k, t), v in poly.terms.items():
        assert t == 0
        a, b, c = degrees[0]-i, degrees[1]-j, degrees[2]-k
        for p, q, s in product(range(a+1), range(b+1), range(c+1)):
            out[i+p, j+q, k+s] += v*comb(a, p)*comb(b, q)*comb(c, s)
    assert all(y >= 0 for y in out.values())
    positive = [y for y in out.values() if y]
    assert positive
    print("degrees", degrees, "positive", len(positive),
          "min, max", min(positive), max(positive))


def concavity():
    r, x, w, y = [Polynomial({tuple(int(i == j) for i in range(4)): 1})
                  for j in range(4)]
    t, d = r*x, 2*r*w
    b, f, W = 1+r, 1-r*r, 4-d
    v = W-2*b*y
    e = 2*b*(t*t-(2+2*t)*y)+W*y
    n = W*d+(2*b*W-4*f)*y
    p = r*r*v*(n*e-4*r*r*y*v)-(2*b*W*r+f*f*y)*e**2
    assert max(u[3] for u in p.terms) == 3
    assert not (p.coeff_y(0)-2*b*W*r*t*t*(r*W*d-4*b*b*t*t)).terms
    nonnegative(-p.coeff_y(2))
    nonnegative(-2*p.coeff_y(2)-3*r*r*p.coeff_y(3))


def log_bounds(z):
    # Used only for the example at r=3/5.
    assert 1 <= z <= 4
    u = (z-1)/(z+1)
    lo = sum(2*u**(2*k+1)/(2*k+1) for k in range(40))
    return lo, lo+2*u**81/(81*(1-u*u))


def threshold():
    r, f = F(3, 5), F(16, 25)
    lo, hi = log_bounds((1+r)/(1-r))
    # Show the sign change in the curvature itself, with exact rational bounds.
    for tau, sign in ((F(23226914, 10**7), -1), (F(23226915, 10**7), 1)):
        L = tau-r
        a, b = log_bounds((tau+r)/L)
        results = []
        for c, e in ((lo, a), (hi, b)):
            k = (c+e/2)/r
            assert L*k > 1
            curvature = -2*r+2*L*L/(1+r)**2-(1-r)**2*(1-L*k)**2/2
            criterion = 1-r*(1+r)**2/(L*L)-(f*(k-1/L)/2)**2
            assert curvature == 2*L*L*criterion/(1+r)**2
            assert sign*curvature > 0
            results.append(float(curvature))
        print("tau", float(tau), "curvature bounds", results[::-1])


if __name__ == "__main__":
    concavity()
    threshold()

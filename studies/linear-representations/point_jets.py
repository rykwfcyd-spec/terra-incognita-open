"""Exact truncated series and multiaffine divisors used in POINTS.md."""
from itertools import product
from math import comb
from point_field import add_scaled


class Jets:
    """Sparse polynomials. The leading digit of an exponent stores total degree."""
    def __init__(self, F, n, cap):
        self.F, self.n, self.cap = F, n, cap
        self.base = cap+1
        self.unit = self.base**n
        self.x = [self.unit+self.base**i for i in range(n)]

    def exponent(self, key, i):
        return (key//(self.x[i]-self.unit)) % self.base

    def scale(self, a, c):
        return {j: self.F.mul(x, c) for j, x in a.items()} if c else {}

    def diff(self, a, b):
        return add_scaled(self.F, a.copy(), self.F.neg(1), b)

    def mul(self, a, b, through=None):
        cap = self.cap if through is None else through
        top = (cap+1)*self.unit
        mul, add = self.F.mul, self.F.add
        z = {}
        for i, x in a.items():
            for j, y in b.items():
                if i+j < top:
                    k = i+j
                    v = add(z.get(k, 0), mul(x, y))
                    if v:
                        z[k] = v
                    else:
                        z.pop(k, None)
        return z

    def div(self, a, b, through=None):
        """Expand a/b where b(0) != 0."""
        cap = self.cap if through is None else through
        inv = self.F.inv(b[0])
        residual = self.scale({i: x for i, x in a.items() if i < (cap+1)*self.unit}, inv)
        u = self.scale({i: x for i, x in b.items() if i}, self.F.neg(inv))
        result = {}
        while residual:
            add_scaled(self.F, result, 1, residual)
            residual = self.mul(residual, u, cap)
        return result

    def translate(self, f, i, value, specialize=False):
        """T_i -> value + T_i, or T_i -> value if specialize=True."""
        F = self.F
        g = {}
        for k, a in f.items():
            d = self.exponent(k, i)
            for j in range(1 if specialize else d+1):
                v = F.mul(F.mul(comb(d, j) % F.p, F.power(value, d-j)), a)
                h = k - (d-j)*self.x[i]
                y = F.add(g.get(h, 0), v)
                if y:
                    g[h] = y
                else:
                    g.pop(h, None)
        return g

    def part(self, f, i, j):
        return {k-j*self.x[i]: x for k, x in f.items() if self.exponent(k, i) == j}

    def monomials(self, values):
        polys = [{0: 1}]
        for v in values:
            polys.extend([self.mul(g, v) for g in polys])
        return polys

    def multilinear(self, coefficients, polys):
        g = {}
        for index, x in coefficients.items():
            add_scaled(self.F, g, x, polys[index])
        return g

    def masks(self, count):
        keys = [0]
        for i in range(count):
            keys.extend([k+self.x[i] for k in keys])
        return keys


def split_product(F, d, R):
    """R is a polynomial in Jets(F,d,4*d) with individual degrees <= 2.
    Yield all first sides as sparse multiaffine mask dictionaries, up to constants.
    """
    if not R:
        return
    if d == 0:
        yield {0: 1}
        return
    if F.size <= 4*d+2:
        raise ValueError("use a larger field for the expansion point")

    J = Jets(F, d, 4*d)
    tests = [R]
    separate = []
    for i in range(d):
        a, b, c = (J.part(R, i, j) for j in range(3))
        disc = J.diff(J.mul(b, b), J.scale(J.mul(a, c), 4 % F.p))
        if disc:
            tests.append(disc)
        separate.append(bool(disc))
    alpha = []
    for i in range(d):
        for t in range(4*d+3):
            new = [J.translate(g, i, t, True) for g in tests]
            if all(new):
                alpha.append(t)
                tests = new
                break
        else:
            return
    P = R
    for i, t in enumerate(alpha):
        P = J.translate(P, i, t)
    lead = P[0]
    choices = []
    for i in range(d):
        # Expand R(T+z e_i)/R(T) = 1 + b z + c z² at T=alpha+u.
        b0 = J.part(P, i, 1)
        c0 = J.part(P, i, 2)
        add_scaled(F, b0, 2 % F.p, J.mul(c0, {J.x[i]: 1}))
        b = J.div(b0, P, d-1)
        c = J.div(c0, P, 2*d-2 if F.p == 2 and not separate[i] else d-1)
        if not separate[i]:
            if F.p == 2:
                root = {}
                for k, v in c.items():
                    if any(J.exponent(k, j) % 2 for j in range(d)):
                        return
                    root[k//2] = F.frob(v, -1)
            else:
                root = J.scale(b, F.inv(2))
            choices.append([(root, root)])
            continue
        roots = F.quadratic(b.get(0, 0), c.get(0, 0))
        if not roots or roots[0] == roots[1]:
            return
        r, t = roots
        root = {0: r} if r else {}
        inverse = F.inv(F.sub(t, r))
        for degree in range(1, d):
            # At the next degree, L²-bL+c has coefficient (r-t) on L_new.
            residual = J.diff(J.mul(root, root, degree), J.mul(b, root, degree))
            add_scaled(F, residual, 1, c)
            for k, a in residual.items():
                if k//J.unit == degree:
                    root[k] = F.mul(inverse, a)
        other = J.diff(b, root)
        choices.append([(root, other), (other, root)])

    keys = J.masks(d)

    def side(branch):
        u = {0: 1}
        for mask in range(1, 1 << d):
            i = mask.bit_length()-1
            remain = mask ^ (1 << i)
            a = 0
            sub = remain
            while True:
                a = F.add(a, F.mul(u.get(keys[sub], 0),
                                  branch[i].get(keys[remain ^ sub], 0)))
                if not sub:
                    break
                sub = (sub-1) & remain
            if a:
                u[keys[mask]] = a
        return u

    for pairs in product(*choices):
        first, second = map(side, zip(*pairs))
        if J.scale(J.mul(first, second), lead) != P:
            continue
        for i, t in enumerate(alpha):
            first = J.translate(first, i, F.neg(t))
        yield {i: first[k] for i, k in enumerate(keys) if k in first}


def rayleigh_sides(F, c, coefficients):
    """For a circuit with 0,1 first, return the possible N_10 of POINTS.md."""
    d = c-2
    J = Jets(F, d, 4*d)
    w = J.masks(d)
    blocks = [{} for _ in range(4)]
    for mask, a in coefficients.items():
        blocks[mask & 3][w[mask >> 2]] = a
    p, q, r, s = blocks
    yield from split_product(F, d, J.diff(J.mul(q, r), J.mul(p, s)))

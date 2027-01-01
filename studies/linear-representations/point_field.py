"""Small exact finite fields and linear algebra for POINTS.md, Python 3.10+.

Elements are nonnegative p-adic digit strings (constant coefficient first).
Supply a prime, then use ext() with a known monic irreducible polynomial.
No enumeration of a large ambient field or its multiplicative generators.
"""
from bisect import bisect_right
from functools import lru_cache


class Field:
    def __init__(self, prime, base=None, modulus=None):
        self.p, self.base = prime, base
        self.deg = len(modulus)-1 if base else 1
        self.n = self.deg * (base.n if base else 1)
        self.size = prime**self.n
        self.mask = self.size-1
        self.powers = tuple(prime**j for j in range(self.n))
        if base:
            self.mod = tuple(base.neg(a) for a in modulus[:-1])
        if prime == 2:
            self.add = self.sub = int.__xor__
            self.neg = int.__pos__
        if self.size <= 256:
            # Constant-size shortcut for small examples.
            products = tuple(tuple(self.mul(i, j) for j in range(self.size))
                             for i in range(self.size))
            self.mul = lambda i, j: products[i][j]
            if prime != 2:
                sums = tuple(tuple(self.add(i, j) for j in range(self.size))
                             for i in range(self.size))
                self.add = lambda i, j: sums[i][j]
        else:
            self.mul = lru_cache(16384)(self.mul)
        self.inv = lru_cache(4096)(self.inv)
        self.frob = lru_cache(8192)(self.frob)

    def ext(self, modulus):
        if len(modulus) < 3 or modulus[-1] != 1:
            raise ValueError("supply a monic irreducible polynomial")
        return Field(self.p, self, modulus)

    @lru_cache(16)
    def tower(self, degree):
        """Extend by steps of degree p until the relative degree is enough."""
        H = self
        while H.n < degree*self.n:
            b = next(x for x in H.powers if H.trace(x))
            H = H.ext([H.neg(b), H.neg(1)] + [0]*(self.p-2) + [1])
        return H

    def add(self, x, y):
        p = self.p
        if x == 0 or y == 0:
            return x or y
        if not self.base:
            return (x+y) % p
        z = 0
        for b in self.powers:
            z += ((x//b + y//b) % p)*b
        return z

    def neg(self, x):
        return sum((-((x//b) % self.p) % self.p)*b for b in self.powers)

    def sub(self, x, y):
        return self.add(x, self.neg(y))

    def mul(self, x, y):
        if not x or not y:
            return 0
        if not self.base:
            return (x*y) % self.p
        if x == 1 or y == 1:
            return x*y
        if self.p == 2 and self.base.n == 1:
            poly = self.size + sum(c<<i for i, c in enumerate(self.mod))
            z = 0
            while y:
                if y & 1:
                    z ^= x
                y >>= 1
                x <<= 1
                if x >= self.size:
                    x ^= poly
            return z
        B, d = self.base, self.deg
        q = B.size
        v = [0]*(2*d-1)
        for i in range(d):
            a, x = x % q, x//q
            if a:
                t = y
                for j in range(d):
                    b, t = t % q, t//q
                    if b:
                        v[i+j] = B.add(v[i+j], B.mul(a, b))
        for i in range(2*d-2, d-1, -1):
            if v[i]:
                for j, b in enumerate(self.mod):
                    if b:
                        v[i-d+j] = B.add(v[i-d+j], B.mul(v[i], b))
        return sum(v[i]*q**i for i in range(d))

    def power(self, x, k):
        if k < 0:
            return self.power(self.inv(x), -k)
        y = 1
        while k:
            if k & 1:
                y = self.mul(y, x)
            x = self.mul(x, x)
            k >>= 1
        return y

    def inv(self, x):
        if not x:
            raise ZeroDivisionError
        return self.power(x, self.size-2)

    def div(self, x, y):
        return self.mul(x, self.inv(y))

    def frob(self, x, i):
        return self.power(x, self.p**(i % self.n))

    def trace(self, x):
        t = 0
        for i in range(self.n):
            t = self.add(t, self.frob(x, i))
        return t

    def scalar_basis(self, r):
        if self.n % r:
            raise ValueError(r)
        if r == 1:
            return (1,)
        return tuple(LinearMap(self, lambda x: self.sub(self.frob(x, r), x)).kernel)

    def quadratic(self, a, b):
        """Distinct roots of X²-aX+b, via the prime-field fixed elements."""
        # X^p = uX + v modulo the polynomial.
        u, v = 1, 0
        for _ in range(self.p-1):
            u, v = self.add(self.mul(a, u), v), self.neg(self.mul(b, u))
        lin = LinearMap(self, lambda x: self.sub(self.mul(self.frob(x, 1), u), x))
        if not lin.kernel:
            return ()
        x = lin.kernel[0]
        lin = LinearMap(self, lambda y: self.sub(self.frob(y, 1), y))
        y = lin.lift(self.neg(self.mul(self.frob(x, 1), v)))
        if y is None:
            return ()
        for c in range(self.p):
            t = self.div(self.sub(c, y), x)
            if self.mul(t, self.sub(a, t)) == b:
                return t, self.sub(a, t)
        return ()


class LinearMap:
    """Elimination over the prime field, with packed vectors and preimages."""
    def __init__(self, F, function=None):
        self.F = F
        self.rows = {}
        self.kernel = []
        if function:
            for x in F.powers:
                self.insert(function(x), x)

    def reduce(self, y, x=0):
        F = self.F
        while y:
            j = bisect_right(F.powers, y)-1
            a = y//F.powers[j]
            if j not in self.rows:
                return y, x, j, a
            b, c = self.rows[j]
            y = F.sub(y, F.mul(a, b))
            x = F.sub(x, F.mul(a, c))
        return 0, x, -1, 0

    def insert(self, y, x=0):
        y, x, j, a = self.reduce(y, x)
        if y:
            self.rows[j] = self.F.div(y, a), self.F.div(x, a)
            return True
        if x:
            self.kernel.append(x)
        return False

    def lift(self, y):
        r, x, _, _ = self.reduce(y)
        return None if r else self.F.neg(x)


def relative_basis(F, scalars, vectors):
    """An E-basis from a generating set of an E-space in F."""
    seen = LinearMap(F)
    result = []
    for x in vectors:
        if seen.reduce(x)[0]:
            result.append(x)
            for a in scalars:
                seen.insert(F.mul(a, x))
    return result


def add_scaled(F, a, c, b):
    """In place sparse vector addition a += c*b."""
    if c:
        for j, x in b.items():
            y = F.add(a.get(j, 0), F.mul(c, x))
            if y:
                a[j] = y
            else:
                a.pop(j, None)
    return a


def first_relation(F, columns):
    """Return the first column dependence, or None."""
    rows = {}
    for j, col in enumerate(columns):
        w, expr = col.copy(), {j: 1}
        while w:
            h = min(w)
            if h not in rows:
                rows[h] = w, expr
                break
            v, l = rows[h]
            a = F.neg(F.div(w[h], v[h]))
            add_scaled(F, w, a, v)
            add_scaled(F, expr, a, l)
        else:
            return expr
    return None

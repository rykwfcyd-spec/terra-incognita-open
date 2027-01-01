from math import gcd

def primes(a):
    j = 2
    while j*j <= a:
        if a % j == 0:
            yield j
            while a % j == 0:
                a //= j
        j += 1
    if a > 1:
        yield a


def kernel(rows, m):
    """F2 nullspace, binary rows packed least significant coordinate first."""
    pivots = {}
    for row in rows:
        while row:
            h = row.bit_length()-1
            if h not in pivots:
                pivots[h] = row
                if len(pivots) == m:
                    return []
                break
            row ^= pivots[h]
    result = []
    for j in range(m):
        if j not in pivots:
            x = 1 << j
            for h in sorted(pivots):
                x ^= ((x & pivots[h]).bit_count() & 1) << h
            result.append(x)
    return result


class Field:
    def __init__(self, n):
        self.n = n
        self.mask = N = (1 << n)-1
        factors = list(primes(N))
        self.log = None
        # The order of X is the size of the set of all nonzero residues.
        for poly in range((1 << n)+1, 2 << n, 2):
            self.poly = poly
            if self.power(2, N) == 1 and all(self.power(2, N//p) != 1 for p in factors):
                break
        else:
            raise ArithmeticError("no primitive polynomial found")
        if n <= 18:
            x = 1
            log, exp = [-1]*(N+1), []
            for i in range(N):
                assert x and log[x] == -1
                log[x] = i
                exp.append(x)
                x = self.double(x)
            assert x == 1
            self.log, self.exp = log, exp*2
        self.dual = {}
        for i in range(n):
            v = 1 << i
            t = sum(self.trace(self.mul(v, 1 << j), 1) << j for j in range(n))
            while t:
                h = t.bit_length()-1
                if h in self.dual:
                    a, b = self.dual[h]
                    t ^= a
                    v ^= b
                else:
                    self.dual[h] = (t, v)
                    break
        assert len(self.dual) == n

    def double(self, x):
        y = x << 1
        return y ^ self.poly if y > self.mask else y

    def mul(self, x, y):
        if not x or not y:
            return 0
        if self.log is not None:
            return self.exp[self.log[x]+self.log[y]]
        v = 0
        while y:
            if y & 1:
                v ^= x
            x = self.double(x)
            y >>= 1
        return v

    def power(self, a, j):
        b = 1
        while j:
            if j & 1:
                b = self.mul(b, a)
            a = self.mul(a, a)
            j >>= 1
        return b

    def frob(self, a, j):
        return self.power(a, 1 << (j % self.n))

    def div(self, x, y):
        assert y
        if self.log is not None:
            return self.exp[self.log[x]-self.log[y]] if x else 0
        return self.mul(x, self.power(y, self.mask-1))

    def trace(self, a, d):
        t = 0
        for j in range(0, self.n, d):
            t ^= self.frob(a, j)
        return t

    def basis(self, d):
        assert self.n % d == 0
        g = self.power(2, self.mask//((1 << d)-1))
        return [self.power(g, j) for j in range(d)]

    def unpack(self, t):
        t &= self.mask
        v = 0
        while t:
            a, b = self.dual[t.bit_length()-1]
            t ^= a
            v ^= b
        return v

    def perp(self, U):
        rows = [y | (x << self.n) for x, y in U]
        K = kernel(rows, 2*self.n)
        assert len(K) == self.n
        return [(self.unpack(t), self.unpack(t >> self.n)) for t in K]

    def slopes(self, U):
        # Gray code enumerates all nonzero vectors of the binary subspace.
        x = y = 0
        data = Counter()
        for j in range(1, 1 << len(U)):
            a, b = U[(j & -j).bit_length()-1]
            x ^= a
            y ^= b
            assert x or y
            data[self.div(y, x) if x else -1] += 1
        return data

    def multiplier(self, a):
        if self.log is not None:
            return lambda x: self.mul(x, a)
        assert self.n == 30
        chunks = []
        for j in range(5):
            row = [0]
            for i in range(6):
                row += [t ^ a for t in row]
                a = self.double(a)
            chunks.append(row)
        f, g, h, u, v = chunks
        return lambda x: f[x & 63] ^ g[(x >> 6) & 63] ^ h[(x >> 12) & 63] ^ u[(x >> 18) & 63] ^ v[x >> 24]

    def equivalent(self, U, V):
        n = self.n
        tests = [(self.multiplier(v), self.multiplier(u)) for u, v in self.perp(V)]

        def rows(X):
            for x, y in X:
                for f, g in tests:
                    yield f(x) | (f(y) << n) | (g(x) << (2*n)) | (g(y) << (3*n))

        def nonsingular(t):
            a, b, c, d = (self.unpack(t >> (j*n)) for j in range(4))
            return self.mul(a, d) != self.mul(b, c)

        X = U
        for _ in range(n):
            sol = kernel(rows(X), 4*n)
            if any(map(nonsingular, sol)):
                return True
            # A homogeneous quadratic vanishes on the whole span iff it
            # vanishes on the basis and on every sum of two basis vectors.
            if any(nonsingular(a ^ b) for a, b in combinations(sol, 2)):
                return True
            X = [(self.mul(x, x), self.mul(y, y)) for x, y in X]
        return False

"""Independent support-and-space lists for the algorithm in POINTS.md.

Python 3.10+. No -O. The reference uses the old coordinate arithmetic in
support_max_check, all ranks and RREFs in a quotient by a single fixed vector.
No generating vectors, weights, classifications or counts enter recognize().
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from operator import xor
import argparse

from point_field import Field, LinearMap
from point_recover import recognize, space, direction
from support_max_check import field, rref


def instance(p, n):
    modulus = {(2, 1): None, (2, 2): [1, 1, 1], (2, 3): [1, 1, 0, 1],
               (2, 4): [1, 1, 0, 0, 1], (3, 2): [1, 0, 1], (3, 3): [2, 2, 0, 1]}
    G = Field(p)
    return G if n == 1 else G.ext(modulus[p, n])


class Reference:
    def __init__(self, p, n, h):
        self.p, self.n, self.h = p, n, h
        self.Q = Q = p**n
        self.M = M = Q**h
        self.field = field(p, n)
        self.rows = [[sum(row[(x//Q**i) % Q]*Q**i for i in range(h))
                      for x in range(M)] for row in self.field]
        self.labels = [min(row[x] for row in self.rows[1:]) for x in range(M)]
        self.axes = tuple(sorted(set(self.labels) - {0, 1}))
        self.add = xor if p == 2 else self._add
        self.subfields = {}
        for d in range(1, n+1):
            if n % d:
                continue
            sub = []
            for x in range(Q):
                t = 1
                for _ in range(p**d):
                    t = self.field[x][t]
                if t == x:
                    sub.append(x)
            self.subfields[d] = sub
        self.by_support = defaultdict(lambda: defaultdict(set))
        self.spaces = 0

    @cache
    def _add(self, a, b):
        p = self.p
        return sum(((a//p**i+b//p**i) % p)*p**i for i in range(self.n*self.h))

    def coordinates(self, v):
        return tuple((v//self.Q**i) % self.Q for i in range(self.h))

    def span(self, basis, scalars):
        U = [0]
        for x in basis:
            U = [self.add(y, self.rows[a][x]) for a in scalars for y in U]
        assert len(set(U)) == len(U)
        return U

    def canonical(self, U):
        rows = [self.rows[self.field[x].index(1)] for x in U if 0 < x < self.Q]
        return min(tuple(sorted(row[y] for y in U)) for row in rows)

    def census(self):
        for k in range(2, self.n*self.h+1):
            for lifts in rref(self.p, self.n*self.h-1, k-1):
                self.spaces += 1
                U = self.span([1]+[self.p*x for x in lifts], range(self.p))
                support = frozenset(self.labels[x] for x in U if x)
                if len(support) < 2:
                    continue
                can = self.canonical(U)
                if tuple(sorted(U)) != can:
                    continue
                # Determine scalar stability independently, by the action on U.
                fixed = sum(all(row[x] in U for x in U) for row in self.rows)
                d, = [i for i in range(1, self.n+1) if self.p**i == fixed]
                self.by_support[support][k, d].add(can)

    def compare(self, H, support, r):
        record = self.by_support.get(support, {})
        truth = {(k, d): reps for (k, d), reps in record.items() if d % r == 0}
        result = recognize(H, r, [self.coordinates(x) for x in sorted(support)])
        if not truth:
            assert result is None, (support, result)
            return 0
        assert result is not None, (support, truth.keys())
        degree, bases, counts = result
        max_d = max(d for k, d in truth)
        assert max_d == degree*r, (support, max_d, degree, r)
        actual = Counter()
        expected = set()
        for (k, d), reps in truth.items():
            actual[k//r] += len(reps)
            if d == max_d:
                expected.update(reps)
        assert actual == counts, (support, actual, counts)
        got = set()
        for B in bases:
            packed = [sum(a*self.Q**i for i, a in enumerate(x)) for x in B]
            U = self.span(packed, self.subfields[max_d])
            got.add(self.canonical(U))
        assert len(got) == len(bases) and got == expected, (support, got, expected)
        return len(got)


def examples():
    def compare(K, r, B, expected):
        U = space(K, K.scalar_basis(r), B)
        L = {direction(K, x) for x in U if any(x)}
        log = []
        d, bases, counts = recognize(K, r, L, log)
        assert (len(L), d, len(bases)) == expected
        print("p n r m", K.p, K.n, r, len(L), "counts", counts, "circuit", log[:1])
        return log, bases

    K = Field(2).ext([1, 1, 0, 0, 0, 0, 0, 1])
    T = LinearMap(K, lambda x: K.frob(x, 3) ^ K.frob(x, 2) ^ x).kernel
    log, _ = compare(K, 1, [(0, 1)]+[(x, 0) for x in T], (9, 1, 1))
    assert log[0][:2] == ((0, 2, 3), (0, 1, 2, 4))
    K = Field(2).ext([(285 >> i) & 1 for i in range(9)])
    _, B = compare(K, 1, [(1, 0), (38, 0), (0, 1), (0, 10), (0, 68), (0, 146)], (47, 1, 2))
    counts = [Counter(direction(K, x) for x in space(K, [1], b) if any(x)) for b in B]
    assert counts[0].keys() == counts[1].keys() and counts[0] != counts[1]
    for p in (2, 3):
        K = Field(p).ext([p-1, p-1, 0, 0, 0, 0, 1])

        def vector(x):
            y = K.frob(x, 3)
            return x, K.add(K.mul(p, y), K.frob(K.add(x, y), 1))

        compare(K, 1, [vector(x) for x in K.powers], (2+(p**3-1)**2//(p-1), 1, 4))
        compare(K, 1, [vector(x) for x in LinearMap(K, K.trace).kernel],
                (2+(p**3-1)*(p+1), 1, 2))
        if p == 2:
            compare(K, 2, [(1, 0, 0), (0, 1, 0), (0, 0, 1)], (21, 1, 1))


def plane():
    """All 2^20-1 anchored lists in PG(2,4) modulo the point stabilizer."""
    H = instance(2, 2)
    ref = Reference(2, 2, 3)
    ref.census()
    def images(v):
        a, b, c = ref.coordinates(v)
        # Generate the group (x, y) -> (x + l(y), By) over GF(4).
        for w in (a+4*c+16*b, a+4*ref.field[2][b]+16*c,
                  a+4*(b ^ c)+16*c, (a ^ b)+4*b+16*c):
            yield ref.axes.index(ref.labels[w])
    permutations = list(zip(*(images(v) for v in ref.axes)))
    size = 1 << len(ref.axes)
    visited = bytearray(size)
    visited[0] = 1
    counts, totals = Counter(), Counter()
    # Lookup tables for the two halves keep the exhaustive orbit traversal small.
    tables = []
    for permutation in permutations:
        left, right = [0], [0]
        for i, j in enumerate(permutation):
            target = left if i < 10 else right
            target.extend([v | (1 << j) for v in target])
        tables.append((left, right))
    for mask in range(1, size):
        if visited[mask]:
            continue
        support = frozenset([1]+[v for i, v in enumerate(ref.axes) if mask & (1 << i)])
        matches = ref.compare(H, support, 1)
        counts[matches] += 1
        visited[mask] = 1
        orbit = [mask]
        for x in orbit:
            for left, right in tables:
                y = left[x & 1023] | right[x >> 10]
                if not visited[y]:
                    visited[y] = 1
                    orbit.append(y)
        totals[matches] += len(orbit)
    assert sum(totals.values()) == size-1
    assert size-1-totals[0] == len(ref.by_support)
    print("plane orbits", sorted(counts.items()), "anchored lists", sorted(totals.items()))


def run(p, n, h, r=1, full=True, part=0, parts=1):
    H, ref = instance(p, n), Reference(p, n, h)
    ref.census()
    if full:
        subsets = (frozenset((1, *w)) for j in range(1, len(ref.axes)+1)
                   for w in combinations(ref.axes, j))
    else:
        subsets = iter(ref.by_support)
    checked = Counter()
    for index, support in enumerate(subsets):
        if index % parts == part:
            checked[ref.compare(H, support, r)] += 1
    print("p n h r", p, n, h, r, "spaces", ref.spaces, "lists", sum(checked.values()),
          "classes:frequency", sorted(checked.items()), "part", part, "of", parts, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("case", nargs="*", type=int, help="p n h r")
    ap.add_argument("--positives", action="store_true", help="prime-field supports only")
    ap.add_argument("--plane", action="store_true", help="PG(2,4) up to anchor stabilizer")
    ap.add_argument("--examples", action="store_true", help="additional point-only examples")
    ap.add_argument("--partition", nargs=2, type=int, default=[0, 1], help="part, parts")
    args = ap.parse_args()
    if args.examples:
        examples()
    elif args.plane:
        plane()
    elif args.case:
        run(*args.case, full=not args.positives, part=args.partition[0], parts=args.partition[1])
    else:
        for p, n, h in [(2, 2, 2), (2, 3, 2), (3, 2, 2), (2, 4, 2)]:
            for r in (1, 2) if n % 2 == 0 else (1,):
                run(p, n, h, r)
        for p, n, h in [(2, 1, 4), (2, 2, 3), (3, 2, 3), (3, 3, 2)]:
            run(p, n, h, full=False)

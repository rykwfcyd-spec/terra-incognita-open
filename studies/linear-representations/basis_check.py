"""Direct checks of simultaneous bases and of every one-point deletion.

Run with Python 3.10+ without -O. The small-instance reference is the table
of subspaces in point_check.py. Larger binary examples use packed XOR vectors.
"""
from collections import Counter, defaultdict
from functools import cache
from math import gcd
from operator import xor

from gamma_check import Field
from point_check import Reference


def common(vectors, add, multiply, scalars, k):
    """Search the represented matroids directly. No use of a decomposition."""
    keys = sorted(vectors)
    size = len(next(iter(vectors.values())))

    def extend(chosen, spans, remaining):
        if len(chosen) == k:
            return chosen
        for i, label in enumerate(remaining):
            if len(chosen)+len(remaining)-i < k:
                break
            column = vectors[label]
            if any(x in span for x, span in zip(column, spans)):
                continue
            next_state = [{add(y, multiply(a, x)) for y in span for a in scalars}
                          for x, span in zip(column, spans)]
            answer = extend(chosen+[label], next_state, remaining[i+1:])
            if answer:
                return answer
        return None

    def find(excluded):
        result = extend([], [{0} for _ in range(size)], [x for x in keys if x not in excluded])
        assert result and len(result) == k
        return result

    first = find(set())
    answers = [first]
    required = set(first)
    # A forbidden element outside the current intersection has already been avoided.
    while required:
        more = find({min(required)})
        required.intersection_update(more)
        answers.append(more)
    return answers


def small(p, n, h):
    ref = Reference(p, n, h)
    ref.census()
    rows, Q = ref.rows, ref.Q
    minus = p-1

    @cache
    def projection(P):
        x = ref.coordinates(P)
        j = next(i for i, a in enumerate(x) if a)
        inv = ref.field[x[j]].index(1)
        normal = rows[inv][P]
        return tuple(ref.add(y, rows[minus][rows[(y//Q**j) % Q][normal]])
                     for y in range(ref.M))

    def test(U, d):
        q = p**d
        groups = defaultdict(list)
        for x in U:
            if x:
                groups[ref.labels[x]].append(x)
        good = {}
        for P, w in groups.items():
            if len(w) != q-1:
                continue
            proj = projection(P)
            T = {proj[v] for v in U}
            stab = {a for a, row in enumerate(rows) if all(row[y] in T for y in T)}
            assert set(ref.subfields[d]) <= stab
            if len(stab) == q:
                good[P] = w[0]
        return good, sum(len(w) == q-1 for w in groups.values())-len(good)

    hist, exceptional = Counter(), Counter()
    for records in ref.by_support.values():
        d = max(i for _, i in records)
        k, = {j//d for j, i in records if i == d}
        reps = records[k*d, d]
        columns = []
        for U in sorted(reps):
            good, bad = test(U, d)
            if columns:
                assert good.keys() == columns[0].keys()
            columns.append(good)
        vectors = {P: [col[P] for col in columns] for P in columns[0]}
        common(vectors, ref.add, lambda a, x: rows[a][x], ref.subfields[d], k)
        hist[len(reps)] += 1
        exceptional[bad] += 1
    print("small", p, n, h, "lists", sum(hist.values()), "classes", sorted(hist.items()),
          "extra scalars", sorted(exceptional.items()), flush=True)


def binary(K, spaces, k, show=False):
    """No vertical direction. Extract good points directly from actual vectors."""
    n = K.n
    all_reps, L = [], None
    stabilizers = []
    for U in spaces:
        assert len(U) == (1 << k) and (0, 0) in U
        fibers = defaultdict(list)
        for x, y in U:
            if x or y:
                assert x
                fibers[K.div(y, x)].append(x)
        if L is not None:
            assert L == fibers.keys()
        L = set(fibers)
        good = {}
        exceptional = set()
        for z, row in fibers.items():
            if len(row) != 1:
                continue
            if gcd(k-1, n) > 1:
                T = {y ^ K.mul(z, x) for x, y in U}
                assert len(T) == 1 << (k-1)
                x0 = min(T-{0})
                if any(all(K.mul(K.div(y, x0), t) in T for t in T) for y in T-{0, x0}):
                    exceptional.add(z)
                    continue
            good[z] = row[0]
        if all_reps:
            assert good.keys() == all_reps[0].keys() and exceptional == stabilizers[0]
        all_reps.append(good)
        stabilizers.append(exceptional)
    # Normalize the same light representative to x=1 to exclude duplicate classes.
    base = min(all_reps[0])
    check = {frozenset((K.div(x, col[base]), K.div(y, col[base])) for x, y in U)
             for col, U in zip(all_reps, spaces)}
    assert len(check) == len(spaces)
    columns = {z: [col[z] for col in all_reps] for z in all_reps[0]}
    answers = common(columns, xor, lambda a, x: x if a else 0, (0, 1), k)
    print("binary n k", n, k, "poly", K.poly, "directions", len(L), "good", len(columns),
          "extra scalars", len(stabilizers[0]), "classes", len(spaces),
          "bases", answers if show else len(answers), flush=True)
    return L


def nested():
    K = Field(12)
    d = 3
    a = next(x for x in range(2, K.mask+1) if K.frob(x, 6) == x and K.frob(x, 3) != x)
    b = next(x for x in range(2, K.mask+1) if K.frob(x, 6) != x)
    print("two levels", a, b)
    spaces = []
    for c in (a, K.frob(a, 3)):
        for e in (b, K.frob(b, 6)):
            for exponent in (1, 2):
                U = []
                for x in range(K.mask+1):
                    y = K.frob(x, d) ^ K.frob(x, 3*d)
                    z = K.frob(x, 2*d)
                    f = K.mul(c, y) ^ K.mul(e, z) ^ K.frob(x ^ y ^ z, exponent)
                    U.append((x, f))
                spaces.append(U)
    binary(K, spaces, 12, True)


def high_quotient():
    K = Field(8)
    M = [v for v in range(256) if K.frob(v, 4) == v]
    t = next(v for v in M if K.frob(v, 2) != v)
    r = next(x for x in range(2, 256) if x not in M)
    R = {a ^ K.mul(t, b) ^ K.mul(K.mul(t, t), c): b ^ K.mul(r, c)
         for a in (0, 1) for b in (0, 1) for c in (0, 1)}
    assert len(R) == 8
    print("high quotient", t, r)
    U = [(x, R[x ^ K.frob(x, 4)]) for x in range(256) if x ^ K.frob(x, 4) in R]
    L = binary(K, [U], 7, True)
    from point_field import Field as H
    from point_recover import recognize
    F = H(2).ext([(K.poly >> i) & 1 for i in range(9)])
    d, reps, counts = recognize(F, 1, [(1, z) for z in L])
    assert d == len(reps) == 1 and counts == {7: 1}


if __name__ == "__main__":
    nested()
    high_quotient()
    for case in [(2, 2, 2), (2, 3, 2), (2, 4, 2), (3, 2, 2), (3, 3, 2),
                 (2, 1, 4), (2, 2, 3), (3, 2, 3)]:
        small(*case)
